#!/usr/bin/env python3
import argparse, re, math
from pathlib import Path
from collections import Counter
import matplotlib.pyplot as plt
import numpy as np
import json

def parse_dt_ps(summary_path: Path) -> float:
    dt = None
    for line in summary_path.read_text().splitlines():
        if line.lower().startswith("dt_ps"):
            try:
                dt = float(line.split(":")[1].strip())
                break
            except Exception:
                pass
    if dt is None:
        raise ValueError(f"Could not find dt_ps in {summary_path}")
    return dt

def load_flags(npz_path: Path) -> dict[int, np.ndarray]:
    data = np.load(npz_path, allow_pickle=False)
    flags = {}
    for k in data.files:
        # keys are like "rid_12345"
        m = re.match(r"rid_(\d+)", k)
        rid = int(m.group(1)) if m else k
        flags[rid] = data[k].astype(bool)
    return flags

def lifetimes_from_flags(
    arr: np.ndarray,
    dt_ps: float,
    intermittent_ps: float = 0.0,
    *,
    max_bridged_gaps_per_run: int | None = None,  # e.g., 1 for single-gap rule
    max_cum_off_ps: float | None = None,          # e.g., 80.0 caps total bridged OFF
    min_on_island_ps: float = 0.0                 # e.g., 20.0 ignores 1-frame ON blips
) -> list[float]:
    """
    Return ON-interval lifetimes (ps) from a boolean series.
    Bridging:
      - per-gap: merge OFF gaps <= intermittent_ps
      - optional: limit # of bridged gaps per run and/or cumulative bridged OFF time
      - optional: require ON islands to be at least min_on_island_ps to count/keep
    """
    x = arr.astype(np.int8)
    n = len(x)
    lifetimes: list[float] = []
    if n == 0:
        return lifetimes

    gap_max = int(round(intermittent_ps / dt_ps)) if intermittent_ps > 0 else 0
    min_on_frames = int(round(min_on_island_ps / dt_ps)) if min_on_island_ps > 0 else 0
    max_cum_off_frames = int(round(max_cum_off_ps / dt_ps)) if max_cum_off_ps else None

    i = 0
    while i < n:
        # find start of ON
        while i < n and x[i] == 0:
            i += 1
        if i >= n:
            break

        start = i
        bridged = 0
        cum_off = 0
        while i < n:
            # extend through ON island
            j = i + 1
            while j < n and x[j] == 1:
                j += 1
            on_len = j - i

            # optional: ignore too-short ON blips (don’t let 1-frame positives keep chaining)
            if min_on_frames and on_len < min_on_frames:
                # treat this short ON as OFF (erase it)
                x[i:j] = 0
                i = j
                # do not end the current run; keep searching from j
                continue

            # reached end or next is OFF
            k = j
            # measure OFF gap following this ON island
            off_len = 0
            while k < n and x[k] == 0:
                off_len += 1
                k += 1

            # if end, close the run
            if k >= n:
                i = k
                break

            # decide whether to bridge this OFF gap
            can_bridge = (gap_max > 0 and off_len > 0 and off_len <= gap_max)
            if can_bridge:
                # limits: number of gaps and cumulative OFF
                if (max_bridged_gaps_per_run is not None and bridged >= max_bridged_gaps_per_run):
                    # stop bridging due to gap-count limit
                    i = j  # end run before this OFF gap
                    break
                if (max_cum_off_frames is not None and (cum_off + off_len) > max_cum_off_frames):
                    # stop bridging due to cumulative OFF cap
                    i = j
                    break
                # bridge: include OFF gap and continue with next ON island
                bridged += 1
                cum_off += off_len
                i = k  # continue run after the gap
                continue
            else:
                # OFF gap too large: end run before the gap
                i = j
                break

        # record the run from 'start' to current i
        if i > start:
            lifetimes.append((i - start) * dt_ps)

    return lifetimes


def bootstrap_ci(values: np.ndarray, stat_fn, B: int = 5000, seed: int = 123, pct=(2.5,97.5)):
    v = np.asarray(values, float)
    v = v[~np.isnan(v)]
    if v.size == 0:
        return (math.nan, math.nan, math.nan, math.nan)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, v.size, size=(B, v.size))
    stats = stat_fn(v[idx], axis=1) if hasattr(stat_fn, "__call__") and stat_fn in (np.nanmean, np.nanmedian) \
            else np.apply_along_axis(stat_fn, 1, v[idx])
    stat = float(stat_fn(v))
    lo, hi = np.percentile(stats, pct)
    se = float(np.std(stats, ddof=1))
    return stat, float(lo), float(hi), se


def off_gaps_between_on(arr_bool: np.ndarray):
    x = arr_bool.astype(np.int8)
    gaps = []
    i, L = 0, len(x)
    while i < L:
        # find an ON run
        while i < L and x[i] == 0: i += 1
        if i >= L: break
        j = i + 1
        while j < L and x[j] == 1: j += 1  # end of ON run
        # measure following OFF gap
        k = j
        while k < L and x[k] == 0: k += 1
        gap = k - j
        if gap > 0 and k < L:      # only gaps followed by another ON
            gaps.append(gap)
        i = k
    return gaps


def main():
    ap = argparse.ArgumentParser(description="Sweep intermittent bridging windows on saved flags")
    ap.add_argument("--prefix", required=True, help="Out prefix used by main script (without suffixes)")
    ap.add_argument("--min-ps", type=float, default=0.0, help="Min bridge window (ps), default 0")
    ap.add_argument("--max-ps", type=float, default=200.0, help="Max bridge window (ps), default 200")
    ap.add_argument("--step-ps", type=float, default=10.0, help="Step (ps), default 10")
    ap.add_argument("--bootstrap", type=int, default=5000, help="Bootstrap samples, default 5000")
    ap.add_argument("--seed", type=int, default=123, help="Bootstrap RNG seed")
    args = ap.parse_args()

    prefix = Path(args.prefix)
    print(f"Checking {prefix}...")
    flags_prefix = Path(str(prefix) + "_flags")
    dt_ps_prefix = Path(str(prefix) + "_summary")
    out_csv_prefix = Path(str(prefix) + "_bridge_summary")
    flags = load_flags(flags_prefix.with_suffix(".npz"))
    dt_ps = parse_dt_ps(dt_ps_prefix.with_suffix(".txt"))

    all_gaps = []
    for arr in flags.values():
        all_gaps.extend(off_gaps_between_on(arr))
    all_gaps = np.array(all_gaps, int)
    # convert to ps (dt_ps known)
    gap_ps = all_gaps * dt_ps
    # quick view: counts by gap length (ps)
    #for g in sorted(set(gap_ps)):
    #    print(f"{g:4.0f} ps : {(gap_ps==g).sum()}")
    
    # Histogram (log y to see tail better)
    # bins = np.arange(0, 2001, 10)   # up to 2 ns in 10 ps bins
    # hist, edges = np.histogram(gap_ps, bins=bins)
    # centers = 0.5 * (edges[:-1] + edges[1:])

    # plt.figure(figsize=(8,4))
    # plt.bar(centers, hist, width=10, align='center')
    # plt.yscale("log")
    # plt.xlabel("OFF-gap duration (ps)")
    # plt.ylabel("Counts (log scale)")
    # plt.title("Distribution of OFF-gap lengths")
    #plt.show()

    # --- Cumulative distribution ---
    sorted_gaps = np.sort(gap_ps)
    cum_frac = np.arange(1, len(sorted_gaps)+1) / len(sorted_gaps)

    plt.figure(figsize=(8,4))
    plt.plot(sorted_gaps, cum_frac, lw=2)
    plt.xlabel("OFF-gap duration (ps)")
    plt.ylabel("Cumulative fraction")
    plt.title("Cumulative distribution of OFF-gap lengths")

    # Add vertical markers at candidate bridge windows
    for w in np.arange(100, 1010, 200):
        frac = np.searchsorted(sorted_gaps, w, side="right") / len(sorted_gaps)
        plt.axvline(w, color="k", ls="--", alpha=0.5)
        plt.text(w, frac, f"{frac*100:.1f}%", rotation=90, va="bottom", ha="right")

    plt.ylim(0,1.05)
    plt.show()

    # windows = np.arange(args.min_ps, args.max_ps + 1e-9, args.step_ps)
    # rows = []
    # for w in windows:
    #     runs = []
    #     for arr in flags.values():
    #         runs.extend(lifetimes_from_flags(arr, dt_ps, intermittent_ps=w, max_bridged_gaps_per_run=None, max_cum_off_ps=0, min_on_island_ps=0.0))
    #     runs = np.asarray(runs, float)
    #     mean, lo, hi, se = bootstrap_ci(runs, np.nanmean, B=args.bootstrap, seed=args.seed)
    #     med,  mlo, mhi, mse = bootstrap_ci(runs, np.nanmedian, B=args.bootstrap, seed=args.seed)
    #     rows.append({
    #         "prefix": str(prefix),
    #         "bridge_ps": float(w),
    #         "N_runs": int(runs.size),
    #         "mean_ps": mean,
    #         "mean_95lo": lo, "mean_95hi": hi,
    #         "median_ps": med,
    #         "median_95lo": mlo, "median_95hi": mhi
    #     })
    #     print(f"bridge={w:5.1f} ps  N={runs.size:6d}  mean={mean:8.2f} ps  (95% {lo:7.2f}–{hi:7.2f})")

    # out_csv = out_csv_prefix.with_suffix(".csv")
    # import csv
    # with open(out_csv, "w", newline="") as f:
    #     w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    #     w.writeheader(); w.writerows(rows)
    # print(f"Wrote {out_csv}")

if __name__ == "__main__":
    main()

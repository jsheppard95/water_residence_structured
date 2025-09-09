#!/usr/bin/env python3
"""
bridged_rt_by_quantile.py

Automate per-system, per-geometry residence-time calculation using a
quantile-based OFF-gap cap. For each results_angles/* prefix (paired
*_flags.npz and *_summary.txt), we:

1) Load boolean flags (per-water series) and dt_ps from summary.
2) Compute OFF-gap lengths across all waters.
3) For each requested quantile q (e.g., 0.50..0.90), set
      cap_ps = quantile(gap_ps, q)
   and compute intermittent lifetimes using:
      intermittent_ps = cap_ps
      max_cum_off_ps  = cap_ps
      max_bridged_gaps_per_run = None
      min_on_island_ps = user-specified (default: 0)
4) Bootstrap the mean lifetime to get 95% CI.
5) Write a CSV and Markdown with all results.

Outputs:
  results_angles/rt_quantile_table.csv
  results_angles/rt_quantile_table.md
"""

from __future__ import annotations

import argparse
import numpy as np
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import csv
import re

# ------------------ helpers ------------------

def parse_args():
    p = argparse.ArgumentParser(description="Quantile-based bridged residence times from saved flags")
    p.add_argument("--base", default="results_angles", help="Folder containing *_flags.npz and *_summary.txt (default: results_angles)")
    p.add_argument("--quantiles", default="0.50,0.60,0.70,0.75,0.80,0.85,0.90",
                   help="Comma-separated list of quantiles (0..1). Default: 0.50..0.90")
    p.add_argument("--min-on-island-ps", type=float, default=0.0,
                   help="Ignore ON blips shorter than this (ps). Default 0 (disabled).")
    p.add_argument("--bootstrap", type=int, default=5000, help="Bootstrap samples for 95%% CI (default 5000)")
    p.add_argument("--seed", type=int, default=123, help="RNG seed for bootstrap (default 123)")
    p.add_argument("--out-csv", default=None, help="Override CSV path (default: base/rt_quantile_table.csv)")
    p.add_argument("--out-md",  default=None, help="Override MD  path (default: base/rt_quantile_table.md)")
    return p.parse_args()

def load_flags(npz_path: Path) -> Dict[str, np.ndarray]:
    data = np.load(npz_path, allow_pickle=False)
    flags = {k: data[k].astype(bool) for k in data.files}
    return flags

def parse_dt_ps(summary_path: Path) -> float:
    txt = summary_path.read_text(errors="ignore")
    for line in txt.splitlines():
        if line.lower().startswith("dt_ps"):
            # format: dt_ps           : 10.000000
            try:
                return float(line.split(":")[1].strip().split()[0])
            except Exception:
                pass
    # fallback: try to parse 'frames_sampled' and total time (not always present)
    raise ValueError(f"Could not find dt_ps in {summary_path}")

def extract_angle(summary_path: Path) -> Optional[Tuple[int,int]]:
    txt = summary_path.read_text(errors="ignore")
    lo = hi = None
    for line in txt.splitlines():
        if line.lower().startswith("angle_low"):
            try: lo = float(line.split(":")[1].strip().split()[0])
            except: pass
        if line.lower().startswith("angle_high"):
            try: hi = float(line.split(":")[1].strip().split()[0])
            except: pass
    if lo is not None and hi is not None:
        return int(round(lo)), int(round(hi))
    # else infer from filename
    m = re.search(r'(\d{2,3})[_\-](\d{2,3})', summary_path.stem)
    if m:
        return (int(m.group(1)), int(m.group(2)))
    return None

def system_label_from_stem(stem: str, angle: Optional[Tuple[int,int]]) -> str:
    s = stem.replace("_summary","")
    # remove trailing angle token
    if angle:
        lo, hi = angle
        for tok in (f"{lo}_{hi}", f"{lo}-{hi}"):
            if s.endswith(tok):
                s = s[:-(len(tok))].rstrip("_-")
    # normalize common tokens
    s = s.replace("1bar", "1 bar").replace("3kbar", "3 kbar")
    s = re.sub(r'[_\-]+', ' ', s).strip()
    s = re.sub(r'\bkbar\b', 'kbar', s, flags=re.IGNORECASE)
    return s

def off_gaps_between_on(arr_bool: np.ndarray) -> List[int]:
    """Return OFF-gap lengths in FRAMES, only those between two ON islands."""
    x = arr_bool.astype(np.int8)
    gaps: List[int] = []
    n = len(x)
    i = 0
    while i < n:
        # find ON start
        while i < n and x[i] == 0: i += 1
        if i >= n: break
        # extend ON
        j = i + 1
        while j < n and x[j] == 1: j += 1
        # measure subsequent OFF gap
        k = j
        while k < n and x[k] == 0: k += 1
        off_len = k - j
        if off_len > 0 and k < n:
            gaps.append(off_len)
        i = k
    return gaps

def lifetimes_from_flags(
    arr: np.ndarray,
    dt_ps: float,
    intermittent_ps: float = 0.0,
    *,
    max_bridged_gaps_per_run: Optional[int] = None,
    max_cum_off_ps: Optional[float] = None,
    min_on_island_ps: float = 0.0,
) -> List[float]:
    """Smart bridging lifetimes (ps). See analysis thread for details."""
    x = arr.astype(np.int8)
    n = len(x)
    out: List[float] = []
    if n == 0:
        return out

    gap_max = int(round(intermittent_ps / dt_ps)) if intermittent_ps > 0 else 0
    min_on_frames = int(round(min_on_island_ps / dt_ps)) if min_on_island_ps > 0 else 0
    max_cum_off_frames = int(round(max_cum_off_ps / dt_ps)) if (max_cum_off_ps is not None) else None

    i = 0
    while i < n:
        while i < n and x[i] == 0: i += 1
        if i >= n: break
        start = i
        bridged = 0
        cum_off = 0
        while i < n:
            # ON island
            j = i + 1
            while j < n and x[j] == 1:
                j += 1
            on_len = j - i
            if min_on_frames and on_len < min_on_frames:
                x[i:j] = 0
                i = j
                continue
            # OFF gap
            k = j
            off_len = 0
            while k < n and x[k] == 0:
                off_len += 1
                k += 1
            if k >= n:
                i = k
                break
            can_gap = (gap_max > 0 and off_len > 0 and off_len <= gap_max)
            if can_gap:
                if (max_bridged_gaps_per_run is not None and bridged >= max_bridged_gaps_per_run):
                    i = j; break
                if (max_cum_off_frames is not None and (cum_off + off_len) > max_cum_off_frames):
                    i = j; break
                bridged += 1
                cum_off += off_len
                i = k
                continue
            else:
                i = j
                break
        if i > start:
            out.append((i - start) * dt_ps)
    return out

def bootstrap_ci_mean(samples: np.ndarray, n_boot: int = 5000, seed: int = 123, alpha: float = 0.05) -> Tuple[float,float,float]:
    """Return (mean, lo, hi) where lo/hi are percentile bootstrap CI for the mean."""
    rng = np.random.default_rng(seed)
    if samples.size == 0:
        return (0.0, 0.0, 0.0)
    mean = float(samples.mean())
    idx = rng.integers(0, samples.size, size=(n_boot, samples.size))
    boot = samples[idx].mean(axis=1)
    lo, hi = np.percentile(boot, [100*alpha/2, 100*(1-alpha/2)])
    return (mean, float(lo), float(hi))

# ------------------ main ------------------

def main():
    args = parse_args()
    base = Path(args.base)
    q_list = [float(x) for x in args.quantiles.split(",") if x.strip()]
    q_list = [q for q in q_list if 0.0 < q < 1.0]
    if not q_list:
        raise SystemExit("No valid quantiles. Provide values in (0,1).")
    out_csv = Path(args.out_csv) if args.out_csv else base / "rt_quantile_table.csv"
    out_md  = Path(args.out_md)  if args.out_md  else base / "rt_quantile_table.md"

    # collect summaries and matching flags by prefix
    summaries = sorted(base.glob("*_summary.txt"))
    rows = []
    for s in summaries:
        prefix = s.with_name(s.stem.replace("_summary", ""))  # drop suffix
        flags_path = Path(str(prefix) + "_flags.npz")
        if not flags_path.exists():
            # try alternative: maybe files use same stem before suffix
            continue
        try:
            flags = load_flags(flags_path)
        except Exception as e:
            print(f"[WARN] Failed to load {flags_path}: {e}")
            continue
        try:
            dt_ps = parse_dt_ps(s)
        except Exception as e:
            print(f"[WARN] Failed to parse dt_ps from {s}: {e}")
            continue

        angle = extract_angle(s)
        system = system_label_from_stem(s.stem, angle)

        # OFF gaps (frames) across all waters
        gaps_frames = []
        for arr in flags.values():
            gaps_frames.extend(off_gaps_between_on(arr))
        gaps_frames = np.asarray(gaps_frames, dtype=int)
        if gaps_frames.size == 0:
            print(f"[INFO] No OFF gaps found for {s.name}; skipping.")
            continue
        gaps_ps = gaps_frames * dt_ps

        # For each quantile, pick cap and compute bridged lifetimes
        for q in q_list:
            cap_ps = float(np.quantile(gaps_ps, q))
            lifetimes = []
            for arr in flags.values():
                lifetimes.extend(lifetimes_from_flags(
                    arr, dt_ps,
                    intermittent_ps=cap_ps,
                    max_cum_off_ps=cap_ps,
                    max_bridged_gaps_per_run=None,
                    min_on_island_ps=args.min_on_island_ps
                ))
            lifetimes = np.asarray(lifetimes, float)
            mean, lo, hi = bootstrap_ci_mean(lifetimes, n_boot=args.bootstrap, seed=args.seed)
            median = float(np.median(lifetimes)) if lifetimes.size else 0.0
            q25, q75 = (float(np.percentile(lifetimes, 25)), float(np.percentile(lifetimes, 75))) if lifetimes.size else (0.0, 0.0)
            rows.append({
                "system": system,
                "angle": f"{angle[0]}-{angle[1]}" if angle else "",
                "dt_ps": dt_ps,
                "q": q,
                "cap_ps": cap_ps,
                "N_runs": int(lifetimes.size),
                "mean_ps": mean,
                "mean_95lo_ps": lo,
                "mean_95hi_ps": hi,
                "median_ps": median,
                "iqr_lo_ps": q25,
                "iqr_hi_ps": q75,
                "flags_file": flags_path.name,
                "summary_file": s.name,
            })

    # write CSV
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as cf:
        w = csv.DictWriter(cf, fieldnames=[
            "system","angle","dt_ps","q","cap_ps","N_runs",
            "mean_ps","mean_95lo_ps","mean_95hi_ps",
            "median_ps","iqr_lo_ps","iqr_hi_ps",
            "flags_file","summary_file"
        ])
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # write Markdown (group by system with columns = angle@q entries)
    # For simplicity: one row per (system, angle), multiple quantiles appended.
    # Example cell: mean [lo, hi] @ q=0.75 (cap=200 ps)
    md_lines = []
    md_lines.append("| System | Angle | q | cap (ps) | mean RT [95% CI] (ps) | N_runs |")
    md_lines.append("|--------|-------|---|----------:|-----------------------|-------:|")
    # sort nicely
    rows_sorted = sorted(rows, key=lambda r: (r["system"], r["angle"], r["q"]))
    for r in rows_sorted:
        cell = f"{r['mean_ps']:.2f} [{r['mean_95lo_ps']:.2f}, {r['mean_95hi_ps']:.2f}]"
        md_lines.append(f"| {r['system']} | {r['angle']} | {r['q']:.2f} | {r['cap_ps']:.1f} | {cell} | {r['N_runs']} |")
    out_md.write_text("\n".join(md_lines))

    print(f"Wrote {out_csv}")
    print(f"Wrote {out_md}")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
first_passage_rt.py

Compute FIRST-PASSAGE residence times from saved flags:
- Per-episode: every ON episode until its first OFF (strict) → identical to continuous lifetimes.
- Per-molecule: only the FIRST ON episode for each molecule; later revisits are ignored.

Optionally allow a tiny within-episode OFF-gap tolerance epsilon_ps (default 0 ps).

Inputs:
  results_angles/*_flags.npz   (boolean arrays per molecule)
  results_angles/*_summary.txt (to read dt_ps)

Usage examples:

  # Per-episode (continuous) first-passage for all files
  python first_passage_rt.py --base results_angles --mode episode

  # Per-molecule first-passages with a 10 ps micro-tolerance
  python first_passage_rt.py --base results_angles --mode molecule --epsilon-ps 10

Outputs (per file prefix):
  <prefix>_firstpass_<mode>.csv
  <prefix>_firstpass_<mode>.md
"""

from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import csv
import re

def parse_args():
    p = argparse.ArgumentParser(description="First-passage residence times from saved flags")
    p.add_argument("--base", default="results_angles", help="Folder with *_flags.npz and *_summary.txt")
    p.add_argument("--mode", choices=["episode","molecule"], default="episode",
                   help="episode: use all episodes; molecule: only first episode per molecule")
    p.add_argument("--epsilon-ps", type=float, default=0.0,
                   help="Within-episode OFF-gap tolerance (ps). Default 0 (strict)")
    p.add_argument("--bootstrap", type=int, default=5000, help="Bootstrap resamples for 95% CI (default 5000)")
    p.add_argument("--seed", type=int, default=123, help="RNG seed")
    return p.parse_args()

def load_flags(npz_path: Path) -> dict[str, np.ndarray]:
    data = np.load(npz_path, allow_pickle=False)
    return {k: data[k].astype(bool) for k in data.files}

def parse_dt_ps(summary_path: Path) -> float:
    txt = summary_path.read_text(errors="ignore")
    for line in txt.splitlines():
        if line.lower().startswith("dt_ps"):
            return float(line.split(":")[1].strip().split()[0])
    raise ValueError(f"dt_ps not found in {summary_path}")

def extract_angle(summary_path: Path):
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
        return f"{int(round(lo))}-{int(round(hi))}"
    m = re.search(r'(\d{2,3})[_\-](\d{2,3})', summary_path.stem)
    if m:
        return f"{int(m.group(1))}-{int(m.group(2))}"
    return ""

def run_starts_ends(arr_bool: np.ndarray):
    """Return arrays of start/end indices (in frames) of ON episodes for one series."""
    x = arr_bool.astype(np.uint8)
    if x.size == 0:
        return np.empty(0,int), np.empty(0,int)
    d = np.diff(np.r_[0, x, 0])
    starts = np.flatnonzero(d == 1)
    ends   = np.flatnonzero(d == -1)
    return starts.astype(int), ends.astype(int)

def first_passage_episode_lengths(arr_bool: np.ndarray, dt_ps: float, epsilon_ps: float = 0.0):
    """Return ALL episode first-passages (ps). epsilon_ps bridges only tiny OFF gaps within an episode."""
    eps_frames = int(round(epsilon_ps / dt_ps)) if epsilon_ps > 0 else 0
    x = arr_bool.astype(np.uint8)
    n = x.size
    if n == 0:
        return np.empty(0, float)

    out = []
    i = 0
    while i < n:
        # seek ON
        while i < n and x[i] == 0: i += 1
        if i >= n: break
        start = i
        # stay ON while allowing tiny OFF ≤ eps_frames
        while i < n:
            j = i + 1
            while j < n and x[j] == 1:
                j += 1
            # OFF gap
            k = j
            gap = 0
            while k < n and x[k] == 0:
                gap += 1; k += 1
            if k >= n:      # ends within ON → count and stop
                i = j; break
            if eps_frames > 0 and 0 < gap <= eps_frames and k < n and x[k] == 1:
                # treat as flicker inside same episode
                i = k
                continue
            else:
                # first exit
                i = j
                break
        if i > start:
            out.append((i - start) * dt_ps)
    return np.asarray(out, float)

def first_passage_molecule_length(arr_bool: np.ndarray, dt_ps: float, epsilon_ps: float = 0.0):
    """Return ONLY the first episode's first-passage (ps) for this molecule (or empty if never ON)."""
    eps_frames = int(round(epsilon_ps / dt_ps)) if epsilon_ps > 0 else 0
    x = arr_bool.astype(np.uint8)
    n = x.size
    if n == 0:
        return np.empty(0, float)
    i = 0
    # seek FIRST ON
    while i < n and x[i] == 0: i += 1
    if i >= n:
        return np.empty(0, float)  # never enters
    start = i
    # evolve with tiny-gap tolerance
    while i < n:
        j = i + 1
        while j < n and x[j] == 1:
            j += 1
        k = j
        gap = 0
        while k < n and x[k] == 0:
            gap += 1; k += 1
        if k >= n:
            i = k; break
        if eps_frames > 0 and 0 < gap <= eps_frames and k < n and x[k] == 1:
            i = k
            continue
        else:
            i = j
            break
    return np.asarray([(i - start) * dt_ps], float)

def bootstrap_ci_mean(samples: np.ndarray, n_boot=5000, seed=123, alpha=0.05):
    if samples.size == 0:
        return 0.0, 0.0, 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, samples.size, size=(n_boot, samples.size))
    boot = samples[idx].mean(axis=1)
    lo, hi = np.percentile(boot, [100*alpha/2, 100*(1-alpha/2)])
    return float(samples.mean()), float(lo), float(hi)

def main():
    args = parse_args()
    base = Path(args.base)
    summaries = sorted(base.glob("*_summary.txt"))
    for s in summaries:
        prefix = s.with_name(s.stem.replace("_summary",""))
        flags_path = Path(str(prefix) + "_flags.npz")
        if not flags_path.exists():
            continue

        flags = load_flags(flags_path)
        dt_ps = parse_dt_ps(s)
        angle = extract_angle(s)
        mode = args.mode

        # Collect first-passage samples
        fps = []
        for arr in flags.values():
            if mode == "episode":
                fps.extend(first_passage_episode_lengths(arr, dt_ps, epsilon_ps=args.epsilon_ps))
            else:
                fps.extend(first_passage_molecule_length(arr, dt_ps, epsilon_ps=args.epsilon_ps))
        fps = np.asarray(fps, float)

        mean, lo, hi = bootstrap_ci_mean(fps, n_boot=args.bootstrap, seed=args.seed)
        median = float(np.median(fps)) if fps.size else 0.0
        q25, q75 = (float(np.percentile(fps, 25)), float(np.percentile(fps, 75))) if fps.size else (0.0, 0.0)

        out_csv = Path(f"{prefix}_firstpass_{mode}.csv")
        out_md  = Path(f"{prefix}_firstpass_{mode}.md")

        # Write CSV (one row summary for this file)
        with out_csv.open("w", newline="") as cf:
            w = csv.writer(cf)
            w.writerow(["file","angle","mode","epsilon_ps","N","mean_ps","mean_95lo_ps","mean_95hi_ps","median_ps","iqr_lo_ps","iqr_hi_ps"])
            w.writerow([s.name, angle, mode, args.epsilon_ps, int(fps.size), mean, lo, hi, median, q25, q75])

        # Write Markdown
        md = []
        md.append(f"# First-passage summary for {s.name}")
        md.append(f"- mode        : {mode}")
        md.append(f"- epsilon_ps  : {args.epsilon_ps:.3f}")
        md.append(f"- dt_ps       : {dt_ps:.6f}")
        md.append(f"- angle       : {angle}")
        md.append("")
        md.append("| N | mean (ps) | 95% CI (ps) | median (ps) | IQR (ps) |")
        md.append("|--:|----------:|:------------|------------:|:--------:|")
        md.append(f"| {int(fps.size)} | {mean:.2f} | [{lo:.2f}, {hi:.2f}] | {median:.2f} | [{q25:.2f}, {q75:.2f}] |")
        Path(out_md).write_text("\n".join(md))

        print(f"Wrote {out_csv}")
        print(f"Wrote {out_md}")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
first_passage_rt_perres.py

Compute FIRST-PASSAGE residence times for PER-RESIDUE water flags.

- Mode "molecule": only the FIRST ON episode per water molecule for that residue
  (later revisits ignored). This is the default here.
- Optional epsilon_ps micro-tolerance can bridge tiny OFF flickers *inside*
  that first episode.

Inputs (typical):
  <base>/*_rid<rid>_flags.npz   # boolean series per water for one residue
  <base>/*_summary.txt          # to read dt_ps (fallback if --dt-ps not given)
  <base>/*_perres_summary.csv   # optional: map rid -> human-readable label

Outputs:
  <out_prefix>_firstpass_molecule_perres.csv   # one row per residue
  <out_prefix>_firstpass_molecule_perres.md    # short Markdown summary
  (Optional) per-residue .npy with the raw first-passage samples

Examples:
  # Default: molecule mode, epsilon=0
  python first_passage_rt_perres.py --base rtq_perres_shell --out-prefix rtq_perres_shell

  # With a 10 ps micro-tolerance for flickers and save per-res samples
  python first_passage_rt_perres.py --base rtq_perres_shell \
    --epsilon-ps 10 --save-perres

Notes:
- We infer dt_ps from the first '*_summary.txt' in --base unless overridden by --dt-ps.
- Residue labels are taken from '*_perres_summary.csv' if present (columns must include
  'resindex' and 'label'); otherwise we use 'rid<id>'.
"""

from __future__ import annotations
import argparse
from pathlib import Path
import re
import csv
import numpy as np
from typing import Dict, Tuple, List, Optional

# ---------- CLI ----------
def parse_args():
    p = argparse.ArgumentParser(description="Per-residue first-passage residence times (molecule mode).")
    p.add_argument("--base", required=True,
                   help="Directory containing per-residue *_rid*_flags.npz (and *_summary.txt).")
    p.add_argument("--glob", default="*_rid*_flags.npz",
                   help="Glob to find per-residue flags (default: *_rid*_flags.npz).")
    p.add_argument("--epsilon-ps", type=float, default=0.0,
                   help="Within-episode OFF-gap tolerance (ps) for tiny flickers (default 0).")
    p.add_argument("--dt-ps", type=float, default=None,
                   help="Override frame spacing (ps). If not set, parsed from *_summary.txt in --base.")
    p.add_argument("--bootstrap", type=int, default=5000,
                   help="Bootstrap resamples for 95%% CI of the mean (default 5000).")
    p.add_argument("--seed", type=int, default=123, help="RNG seed (default 123).")
    p.add_argument("--out-prefix", default="perres",
                   help="Prefix for outputs (default 'perres').")
    p.add_argument("--save-perres", action="store_true",
                   help="Also save raw first-passage samples per residue as .npy.")
    return p.parse_args()

# ---------- I/O helpers ----------
def load_flags_npz(p: Path) -> Dict[str, np.ndarray]:
    data = np.load(p, allow_pickle=False)
    return {k: data[k].astype(bool) for k in data.files}

def parse_dt_ps_from_any_summary(base: Path) -> float:
    for s in sorted(base.glob("*_summary.txt")):
        txt = s.read_text(errors="ignore")
        for line in txt.splitlines():
            if line.lower().startswith("dt_ps"):
                return float(line.split(":")[1].strip().split()[0])
    raise RuntimeError("dt_ps not found in any *_summary.txt; use --dt-ps to override.")

def load_label_map_if_any(base: Path) -> Dict[int, str]:
    """
    Look for a '*_perres_summary.csv' with columns including 'resindex' and 'label'.
    Return {resindex: label}. If none found or malformed, return {}.
    """
    for cand in sorted(base.glob("*_perres_summary.csv")):
        try:
            rows = cand.read_text(errors="ignore").splitlines()
            header = [h.strip().lower() for h in rows[0].split(",")]
            i_rid = header.index("resindex")
            i_lab = header.index("label")
            mapping = {}
            for r in rows[1:]:
                parts = [x.strip() for x in r.split(",")]
                if len(parts) <= max(i_rid, i_lab):
                    continue
                rid = int(parts[i_rid])
                lab = parts[i_lab]
                mapping[rid] = lab
            if mapping:
                return mapping
        except Exception:
            continue
    return {}

def rid_from_filename(p: Path) -> Optional[int]:
    # match *_rid123_* anywhere
    m = re.search(r"_rid(\d+)_", p.name)
    if m:
        return int(m.group(1))
    # fallback: *_rid123.flags.npz or *_rid123.npz
    m2 = re.search(r"_rid(\d+)", p.stem)
    return int(m2.group(1)) if m2 else None

# ---------- first passage (molecule mode) ----------
def first_passage_molecule_length(arr_bool: np.ndarray, dt_ps: float, epsilon_ps: float = 0.0) -> np.ndarray:
    """
    Return ONLY the first ON episode length (ps) for this molecule; later revisits ignored.
    Allows bridging of tiny OFF gaps <= epsilon_ps *inside that first episode*.
    """
    eps_frames = int(round(epsilon_ps / dt_ps)) if epsilon_ps > 0 else 0
    x = arr_bool.astype(np.uint8)
    n = x.size
    if n == 0:
        return np.empty(0, float)
    i = 0
    while i < n and x[i] == 0:
        i += 1
    if i >= n:
        return np.empty(0, float)  # never enters
    start = i
    while i < n:
        j = i + 1
        while j < n and x[j] == 1:
            j += 1
        # OFF gap
        k = j
        gap = 0
        while k < n and x[k] == 0:
            gap += 1
            k += 1
        if k >= n:
            i = k
            break
        if eps_frames > 0 and 0 < gap <= eps_frames and x[k] == 1:
            # treat as flicker, continue same episode
            i = k
            continue
        else:
            i = j
            break
    return np.asarray([(i - start) * dt_ps], float)

def bootstrap_ci_mean(samples: np.ndarray, n_boot=5000, seed=123, alpha=0.05) -> Tuple[float,float,float]:
    if samples.size == 0:
        return 0.0, 0.0, 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, samples.size, size=(n_boot, samples.size))
    boot = samples[idx].mean(axis=1)
    lo, hi = np.percentile(boot, [100*alpha/2, 100*(1-alpha/2)])
    return float(samples.mean()), float(lo), float(hi)

# ---------- main ----------
def main():
    args = parse_args()
    base = Path(args.base)
    flag_files = sorted(base.glob(args.glob))
    if not flag_files:
        raise SystemExit(f"No files matched {args.glob} in {base}")

    # dt_ps
    if args.dt_ps is not None:
        dt_ps = float(args.dt_ps)
    else:
        dt_ps = parse_dt_ps_from_any_summary(base)

    # label map (optional)
    label_map = load_label_map_if_any(base)

    rows = []  # aggregated per residue
    out_prefix = args.out_prefix
    perres_dir = base  # write per-res npy alongside inputs

    for npz_path in flag_files:
        rid = rid_from_filename(npz_path)
        if rid is None:
            # skip unknown file
            continue
        label = label_map.get(rid, f"rid{rid}")

        flags = load_flags_npz(npz_path)

        # Collect first-passage (molecule) samples for this residue
        fps_list: List[float] = []
        for arr in flags.values():
            fp = first_passage_molecule_length(arr, dt_ps, epsilon_ps=args.epsilon_ps)
            if fp.size:
                fps_list.append(float(fp[0]))
        fps = np.asarray(fps_list, float)

        N = int(fps.size)
        mean_ps, lo_ps, hi_ps = bootstrap_ci_mean(fps, n_boot=args.bootstrap, seed=args.seed)
        median_ps = float(np.median(fps)) if N else 0.0
        q25, q75 = (float(np.percentile(fps, 25)), float(np.percentile(fps, 75))) if N else (0.0, 0.0)

        rows.append([rid, label, N, mean_ps, lo_ps, hi_ps, median_ps, q25, q75])

        if args.save_perres:
            out_npy = perres_dir / f"{out_prefix}_rid{rid}_firstpass_molecule.npy"
            np.save(out_npy, fps)

    # Sort by descending mean (or change the key)
    rows.sort(key=lambda r: r[3], reverse=True)

    # Write combined CSV
    out_csv = base / f"{out_prefix}_firstpass_molecule_perres.csv"
    with out_csv.open("w", newline="") as cf:
        w = csv.writer(cf)
        w.writerow(["resindex","label","N","mean_ps","mean_95lo_ps","mean_95hi_ps","median_ps","iqr_lo_ps","iqr_hi_ps"])
        for r in rows:
            w.writerow(r)

    # Write a short Markdown summary
    out_md = base / f"{out_prefix}_firstpass_molecule_perres.md"
    total_samples = sum(r[2] for r in rows)
    md = []
    md.append(f"# Per-residue first-passage (molecule) summary")
    md.append(f"- base         : {base}")
    md.append(f"- dt_ps        : {dt_ps:.6f}")
    md.append(f"- epsilon_ps   : {args.epsilon_ps:.3f}")
    md.append(f"- residues     : {len(rows)}")
    md.append(f"- total N      : {total_samples}")
    md.append("")
    md.append("| resindex | label | N | mean (ps) | 95% CI (ps) | median (ps) | IQR (ps) |")
    md.append("|--------:|:------|--:|----------:|:------------|------------:|:--------:|")
    for rid, label, N, mean_ps, lo_ps, hi_ps, med_ps, q25, q75 in rows:
        md.append(f"| {rid} | {label} | {N} | {mean_ps:.2f} | [{lo_ps:.2f}, {hi_ps:.2f}] | {med_ps:.2f} | [{q25:.2f}, {q75:.2f}] |")
    out_md.write_text("\n".join(md))

    print(f"Wrote {out_csv}")
    print(f"Wrote {out_md}")

if __name__ == "__main__":
    main()

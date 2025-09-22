#!/usr/bin/env python3
"""
plot_grouped_rt_perres.py

Make a grouped bar chart of per-residue first-passage RTs from multiple
*_firstpass_molecule_perres.csv files. Each residue gets one group; each file
(one geometry) is a bar within the group. Error bars show 95% CI of the mean.

Usage:
  python plot_grouped_rt_perres.py \
    --csv geom_q.csv geom_ang_100_120.csv geom_ang_120_140.csv geom_icosa_50_70.csv \
    --labels q 100-120 120-140 icosa50-70 \
    --min-N 10 --sort-by mean_ps:0 --out grouped_perres.png

Notes:
- sort-by accepts:
    resindex            (numeric ascending)
    label               (alphabetical)
    mean_ps:<k>         (mean from dataset k, e.g., mean_ps:0 for first file)
- Bars are only drawn where a residue exists in that dataset; missing = no bar.
- No seaborn; single figure; no explicit colors.
"""

from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from typing import List, Tuple

def parse_args():
    p = argparse.ArgumentParser(description="Grouped bar plot of per-residue FP RTs with 95% CI.")
    p.add_argument("--csv", nargs="+", required=True,
                   help="List of *_firstpass_molecule_perres.csv files (>=2).")
    p.add_argument("--labels", nargs="*", default=None,
                   help="Legend labels (same length/order as --csv). Defaults to filename stems.")
    p.add_argument("--metric", choices=["mean_ps","median_ps"], default="mean_ps",
                   help="Bar height metric (default: mean_ps).")
    p.add_argument("--min-N", type=int, default=None,
                   help="Filter residues to those with N >= min_N in ALL datasets (applied after merge).")
    p.add_argument("--sort-by", default="resindex",
                   help="resindex | label | mean_ps:<k> where k is dataset index (0-based).")
    p.add_argument("--top", type=int, default=None,
                   help="Keep only the first K residues after sorting.")
    p.add_argument("--xlabel", default="Residue")
    p.add_argument("--ylabel", default="First-passage RT (ps)")
    p.add_argument("--title", default="Per-residue First-Passage RT (molecule mode) with 95% CI")
    p.add_argument("--out", default=None, help="Optional output PNG path.")
    return p.parse_args()

def load_perres_csv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    # required columns
    for col in ["resindex","N"]:
        if col not in df.columns:
            raise ValueError(f"{path} missing required column '{col}'")
    # label fallback
    if "label" not in df.columns or df["label"].isna().all():
        df["label"] = df["resindex"].astype(str).radd("rid")
    # ensure expected stats exist (filled with NaN if absent)
    for c in ["mean_ps","mean_95lo_ps","mean_95hi_ps","median_ps"]:
        if c not in df.columns:
            df[c] = np.nan
    # keep minimal set
    return df[["resindex","label","N","mean_ps","mean_95lo_ps","mean_95hi_ps","median_ps"]].copy()

def build_union_table(files: List[Path]) -> Tuple[pd.DataFrame, List[pd.DataFrame]]:
    dfs = [load_perres_csv(f) for f in files]
    # Start with union of resindex
    all_res = pd.DataFrame({"resindex": sorted(set().union(*[set(d.resindex) for d in dfs]))})
    # Use first df's labels by default; fill from others where missing
    lbl = pd.Series(index=all_res["resindex"], dtype=object)
    for d in dfs:
        m = d.set_index("resindex")["label"]
        lbl = lbl.fillna(m)
    all_res["label"] = all_res["resindex"].map(lbl.to_dict())
    return all_res, dfs

def main():
    args = parse_args()
    files = [Path(c) for c in args.csv]
    if args.labels is None:
        labels = [p.stem for p in files]
    else:
        if len(args.labels) != len(files):
            raise SystemExit("Length of --labels must match number of --csv files")
        labels = args.labels

    union_res, dfs = build_union_table(files)

    # Merge each df onto union by resindex
    merged = union_res.copy()
    # store per-dataset columns
    Ns, Ys, Ylo, Yhi = [], [], [], []
    for k, d in enumerate(dfs):
        mk = d[["resindex","N","mean_ps","mean_95lo_ps","mean_95hi_ps","median_ps"]].rename(
            columns={
                "N": f"N_{k}",
                "mean_ps": f"mean_ps_{k}",
                "mean_95lo_ps": f"mean_lo_{k}",
                "mean_95hi_ps": f"mean_hi_{k}",
                "median_ps": f"median_ps_{k}",
            }
        )
        merged = merged.merge(mk, on="resindex", how="left")
        Ns.append(f"N_{k}")
        if args.metric == "mean_ps":
            Ys.append(f"mean_ps_{k}")
        else:
            Ys.append(f"median_ps_{k}")
        Ylo.append(f"mean_lo_{k}")
        Yhi.append(f"mean_hi_{k}")

    # Optional filter: residues that meet min-N in ALL datasets present
    if args.min_N is not None:
        mask = np.ones(len(merged), dtype=bool)
        for col in Ns:
            # keep if N >= min_N OR N is NaN (meaning missing in that dataset -> drop later by NaN heights)
            mask &= ((merged[col] >= args.min_N) | merged[col].isna())
        merged = merged.loc[mask].copy()

    # Sorting
    key = args.sort_by.strip().lower()
    if key == "resindex":
        merged = merged.sort_values("resindex", ascending=True)
    elif key == "label":
        merged = merged.sort_values("label", ascending=True)
    elif key.startswith("mean_ps:"):
        try:
            k = int(key.split(":")[1])
            sortcol = f"mean_ps_{k}"
            merged = merged.sort_values(sortcol, ascending=False, na_position="last")
        except Exception:
            raise SystemExit("--sort-by mean_ps:<k> requires integer k (0-based)")
    else:
        raise SystemExit(f"Unknown --sort-by '{args.sort_by}'")

    if args.top is not None:
        merged = merged.head(int(args.top)).copy()

    # Build numeric arrays
    residues = merged["label"].astype(str).to_list()
    X = np.arange(len(merged))
    M = len(files)

    # figure width scales with number of residues
    fig = plt.figure(figsize=(max(10, 0.5 * len(residues)), 6))
    width = 0.8 / M

    # Bars per dataset
    for j in range(M):
        y = merged[Ys[j]].to_numpy()
        lo = (merged[Ys[j]].to_numpy() - merged[Ylo[j]].to_numpy()) if args.metric == "mean_ps" else None
        hi = (merged[Yhi[j]].to_numpy() - merged[Ys[j]].to_numpy()) if args.metric == "mean_ps" else None

        # valid where y is finite
        valid = np.isfinite(y)
        xj = X[valid] + (j - (M - 1) / 2) * width
        yj = y[valid]

        if args.metric == "mean_ps" and np.isfinite(lo).any() and np.isfinite(hi).any():
            # assemble asymmetric yerr only for valid points; replace nonfinite with 0
            loj = np.nan_to_num(lo[valid], nan=0.0)
            hij = np.nan_to_num(hi[valid], nan=0.0)
            yerr = np.vstack([loj, hij])
            plt.bar(xj, yj, width=width, yerr=yerr, capsize=3, label=labels[j])
        else:
            plt.bar(xj, yj, width=width, label=labels[j])

    plt.xticks(X, residues, rotation=90)
    plt.xlabel(args.xlabel)
    plt.ylabel(args.ylabel)
    plt.title(args.title)
    plt.legend(title="Geometry", loc="best")
    #plt.tight_layout()
    if args.out:
        plt.savefig(args.out, dpi=300, bbox_inches="tight")
    plt.show()

if __name__ == "__main__":
    main()

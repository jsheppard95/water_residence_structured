#!/usr/bin/env python3
"""
first_passage_barplots.py

Build grouped bar charts from per-file first-passage outputs produced by:
  first_passage_rt.py  -->  <prefix>_firstpass_<mode>.csv

Expected CSV schema per file:
  file,angle,mode,epsilon_ps,N,mean_ps,mean_95lo_ps,mean_95hi_ps,median_ps,iqr_lo_ps,iqr_hi_ps

This script scans a base folder (default: results_angles/) for *_firstpass_*.csv,
aggregates rows, and generates two figures per mode:

1) firstpass_by_system_mode-<mode>.png
   - X = system (ordered by hypothesis)
   - Grouped bars = geometry (angle windows)
   - Error bars = 95% CI

2) firstpass_by_geometry_mode-<mode>.png
   - X = geometry (angle windows)
   - Grouped bars = system
   - Error bars = 95% CI

You can filter by mode and/or epsilon-ps if multiple variants exist.
"""

import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import re

ANGLE_ORDER = ["150-170", "50-70", "120-140", "100-120"]  # your hypothesized order
ANGLE_LABELS = {
    "50-70": "Icosa (50–70°)",
    "100-120": "Tetra (100–120°)",
    "120-140": "120–140°",
    "150-170": "150–170°",
}

# Hypothesized system order; we will keep only those present
SYSTEM_ORDER_HYP = [
    "3 kbar", "3 kbar200ns", "3 kbar142.750ns", "3 kbar106.170ns",
    "3 kbar55.740ns", "3 kbar24.320ns", "3 kbar10ns", "3 kbar5ns",
    "3 kbar0.030ns", "1 bar"
]

def prettify_system_from_filename(fname: str) -> str:
    """Derive system name from a summary/csv 'file' field or stem.

    Rules:
      - remove trailing '_summary.txt' or similar
      - remove trailing angle tokens like '_100_120' or '_100-120'
      - drop geometry tokens: '_ang', '_tetra', '_icosa'
      - normalize '1bar'->'1 bar', '3kbar'->'3 kbar'
      - keep ns tokens attached to kbar (e.g., '3 kbar200ns') if present
    """
    s = fname
    s = s.replace("_summary.txt", "").replace("_summary", "")
    s = re.sub(r'(_ang|_tetra|_icosa)', '', s)   # drop geometry tags
    s = re.sub(r'[_-]\d{2,3}[_-]\d{2,3}$', '', s)  # drop trailing angle tokens
    s = s.replace("1bar", "1 bar").replace("3kbar", "3 kbar")
    s = re.sub(r'[_\\-]+', ' ', s).strip()
    return s


def load_firstpass(base: Path, mode_filter: str | None, eps_filter: float | None) -> pd.DataFrame:
    rows = []
    for csv_path in base.glob("*_firstpass_*.csv"):
        try:
            df = pd.read_csv(csv_path)
        except Exception:
            continue
        if df.empty: 
            continue
        # Add filename-derived columns
        # Prefer parsing system from the original summary filename stored in 'file' column if present
        if "file" in df.columns and isinstance(df.loc[0, "file"], str):
            sysname = prettify_system_from_filename(df.loc[0, "file"])
        else:
            sysname = prettify_system_from_filename(csv_path.stem)
        df["system"] = sysname
        df["file_path"] = str(csv_path)

        # filters
        if mode_filter is not None and "mode" in df.columns:
            df = df[df["mode"] == mode_filter]
        if eps_filter is not None and "epsilon_ps" in df.columns:
            df = df[np.isclose(df["epsilon_ps"], eps_filter)]
        if df.empty:
            continue
        rows.append(df)
    if not rows:
        return pd.DataFrame(columns=["system","angle","mode","epsilon_ps","N","mean_ps","mean_95lo_ps","mean_95hi_ps"])
    out = pd.concat(rows, ignore_index=True)
    # Clean angle labels/order
    out["angle"] = out["angle"].astype(str)
    out["angle_label"] = out["angle"].map(ANGLE_LABELS).fillna(out["angle"])
    return out

def plot_by_system(df: pd.DataFrame, systems_order: list[str], mode: str, outdir: Path, dpi=200):
    # Keep systems that exist
    systems = [s for s in systems_order if s in df["system"].unique()]
    if not systems:
        systems = sorted(df["system"].unique())
    angles = [a for a in ANGLE_ORDER if a in df["angle"].unique()]
    if not angles:
        angles = sorted(df["angle"].unique())

    # positions
    x = np.arange(len(systems))
    width = min(0.18, 0.7/ max(1,len(angles)))  # bar width per group

    fig, ax = plt.subplots(figsize=(max(10, 1.2*len(systems)), 6))

    for i, ang in enumerate(angles):
        sub = df[df["angle"] == ang]
        means = []
        err_lo = []
        err_hi = []
        for s in systems:
            row = sub[sub["system"] == s]
            if row.empty:
                means.append(np.nan); err_lo.append(0); err_hi.append(0)
            else:
                m = float(row["mean_ps"].values[0])
                lo = float(row["mean_95lo_ps"].values[0])
                hi = float(row["mean_95hi_ps"].values[0])
                means.append(m); err_lo.append(m - lo); err_hi.append(hi - m)
        means = np.array(means, float)
        err = np.vstack([err_lo, err_hi])
        ax.bar(x + (i - (len(angles)-1)/2)*width, means, width=width, label=ANGLE_LABELS.get(ang, ang), yerr=err, capsize=3)

    ax.set_xticks(x)
    ax.set_xticklabels(systems, rotation=45, ha="right")
    ax.set_ylabel("First-passage RT (ps)")
    ax.set_title(f"First-passage vs System (mode={mode})")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(title="Geometry (angle window)")
    fig.tight_layout()
    out = outdir / f"firstpass_by_system_mode-{mode}.png"
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    print(f"Wrote {out}")

def plot_by_geometry(df: pd.DataFrame, systems_order: list[str], mode: str, outdir: Path, dpi=200):
    systems = [s for s in systems_order if s in df["system"].unique()]
    if not systems:
        systems = sorted(df["system"].unique())
    angles = [a for a in ANGLE_ORDER if a in df["angle"].unique()]
    if not angles:
        angles = sorted(df["angle"].unique())

    x = np.arange(len(angles))
    width = min(0.18, 0.7/ max(1,len(systems)))

    fig, ax = plt.subplots(figsize=(max(8, 1.0*len(angles)), 6))

    for i, sys in enumerate(systems):
        sub = df[df["system"] == sys]
        means = []
        err_lo = []
        err_hi = []
        for ang in angles:
            row = sub[sub["angle"] == ang]
            if row.empty:
                means.append(np.nan); err_lo.append(0); err_hi.append(0)
            else:
                m = float(row["mean_ps"].values[0])
                lo = float(row["mean_95lo_ps"].values[0])
                hi = float(row["mean_95hi_ps"].values[0])
                means.append(m); err_lo.append(m - lo); err_hi.append(hi - m)
        means = np.array(means, float)
        err = np.vstack([err_lo, err_hi])
        ax.bar(x + (i - (len(systems)-1)/2)*width, means, width=width, label=sys, yerr=err, capsize=3)

    ax.set_xticks(x)
    ax.set_xticklabels([ANGLE_LABELS.get(a, a) for a in angles], rotation=0, ha="center")
    ax.set_ylabel("First-passage RT (ps)")
    ax.set_title(f"First-passage vs Geometry (mode={mode})")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(title="System", bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()
    out = outdir / f"firstpass_by_geometry_mode-{mode}.png"
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    print(f"Wrote {out}")

def main():
    ap = argparse.ArgumentParser(description="Grouped bar charts for first-passage RTs")
    ap.add_argument("--base", default="results_angles", help="Folder with *_firstpass_*.csv")
    ap.add_argument("--mode", choices=["episode","molecule","both"], default="episode", help="Which mode to plot")
    ap.add_argument("--epsilon-ps", type=float, default=None, help="Filter rows to a specific epsilon_ps (ps); default: no filter")
    ap.add_argument("--dpi", type=int, default=200, help="Figure DPI (default 200)")
    args = ap.parse_args()

    base = Path(args.base)
    outdir = base
    modes = ["episode","molecule"] if args.mode == "both" else [args.mode]

    for mode in modes:
        df = load_firstpass(base, mode_filter=mode, eps_filter=args.epsilon_ps)
        if df.empty:
            print(f"[WARN] No first-passage CSVs found for mode={mode} in {base}")
            continue
        # collapse duplicates if any (e.g., multiple runs wrote the same prefix)
        df = df.sort_values("file").drop_duplicates(subset=["system","angle","mode","epsilon_ps"], keep="last")

        plot_by_system(df, SYSTEM_ORDER_HYP, mode, outdir, dpi=args.dpi)
        plot_by_geometry(df, SYSTEM_ORDER_HYP, mode, outdir, dpi=args.dpi)

if __name__ == "__main__":
    main()

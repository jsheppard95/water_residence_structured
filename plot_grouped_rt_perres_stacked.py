#!/usr/bin/env python3
"""
plot_grouped_rt_perres_stacked.py

Make a vertically stacked (multi-subplot) grouped bar chart of per-residue
first-passage RTs from multiple *_firstpass_molecule_perres.csv files.

Each subplot shows a contiguous chunk of residues (default 29 per panel),
so wide proteins are readable while preserving grouped bars & 95% CIs.

Usage (example):
  python plot_grouped_rt_perres_stacked.py \
    --csv rtq_perres_shell_firstpass_molecule_perres.csv \
          rtang_100_120_perres_shell_firstpass_molecule_perres.csv \
          rtang_120_140_perres_shell_firstpass_molecule_perres.csv \
          rticosa_50_70_perres_shell_firstpass_molecule_perres.csv \
    --labels q 100-120 120-140 icosa50-70 \
    --min-N 10 \
    --chunk-size 29 \
    --sort-by resindex \
    --out grouped_perres_stacked.png

Notes:
- Error bars are asymmetric 95% CI of the mean (for --metric mean_ps).
- Missing residues in a dataset are plotted as height=0 (keeps alignment).
- No seaborn; plain matplotlib; no explicit colors.
"""

from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from math import ceil
from typing import List, Tuple
import re


# top-level constants (near imports is fine)
DEFAULT_COLOR_BY_LABEL = {
    "50°-70°":   "#0080FE",
    "100°-120°": "#EA4E9D",
    "120°-140°": "#63B7B7",
    "150°-170°": "#0018F9",
}

# AsLOV2 Sequence
seq = (
    "FLATTLERIEKNFVITDPRLPDNPIIFASDSFLQLTEYSREEILGRNCRFLQGPETDRATVRKIRDAIDNQTEVTVQLINYTKSGKKFWNLFHLQPMRDQKGDVQYFIGVQLDGTEHVRDAAEREGVMLIKKTAENIDEAAKEL"
)
RESID_OFFSET = 403

def parse_args():
    p = argparse.ArgumentParser(description="Stacked grouped bar plot of per-residue FP RTs with 95% CI.")
    p.add_argument("--csv", nargs="+", required=True,
                   help="List of *_firstpass_molecule_perres.csv files (>=2).")
    p.add_argument("--labels", nargs="*", default=None,
                   help="Legend labels (same length/order as --csv). Defaults to filename stems.")
    p.add_argument("--metric", choices=["mean_ps","median_ps"], default="mean_ps",
                   help="Bar height metric (default: mean_ps).")
    p.add_argument("--min-N", type=int, default=None,
                   help="Keep residues with N >= min_N in ALL datasets (missing treated as drop).")
    p.add_argument("--sort-by", default="resindex",
                   help="resindex | label | mean_ps:<k> where k is dataset index (0-based).")
    p.add_argument("--top", type=int, default=None,
                   help="Keep only first K residues after sorting (applied before chunking).")
    p.add_argument("--chunk-size", type=int, default=29,
                   help="Residues per subplot (default 29 → 1–29, 30–58, ...).")
    p.add_argument("--figwidth", type=float, default=None,
                   help="Figure width in inches (default scales with chunk size).")
    p.add_argument("--figheight-per-panel", type=float, default=3.2,
                   help="Height (inches) per panel (default 3.2).")
    p.add_argument("--xlabel", default="Residue")
    p.add_argument("--ylabel", default="First-passage RT (ps)")
    p.add_argument("--title", default="Per-residue First-Passage Residence Time (RT) with 95% CI")
    p.add_argument("--out", default=None, help="Optional output PNG path.")
    p.add_argument("--colors", nargs="*", default=None,
                help="Hex colors for datasets in the same order as --csv, "
                        "e.g. --colors #0080FE #EA4E9D #63B7B7 #0018F9. "
                        "If omitted, a built-in map tries to match labels like '50-70'.")
    p.add_argument("--annot", nargs="*", default=None,
                help="Residue range annotations like '4-8:A'\\alpha' '119-141:J\\alpha'. "
                        "Use quotes and escape backslashes in the shell.")
    p.add_argument("--annot-pad-frac", type=float, default=0.06,
                help="Vertical padding (fraction of panel max) between bars and annotation line (default 0.06).")
    p.add_argument("--annot-linewidth", type=float, default=1.5,
                help="Annotation line width (default 1.5).")
    p.add_argument("--annot-dash", default="4,2",
                help="Dash pattern as 'on,off' (default '4,2').")
    return p.parse_args()

def _norm_label_for_color(s: str) -> str:
    # pull out an angle window like 50-70, 100_120, etc.
    m = re.search(r"(\d{2,3})\s*[-_]\s*(\d{2,3})", s)
    return f"{m.group(1)}-{m.group(2)}" if m else s


def _parse_annots(specs):
    """Parse ['start-end:label', ...] -> list of (start,end,label)."""
    out = []
    for s in specs or []:
        m = re.match(r"\s*(\d+)\s*[-]\s*(\d+)\s*:(.*)", s)
        if not m:
            continue
        a, b, lab = int(m.group(1)), int(m.group(2)), m.group(3).strip()
        # auto-wrap mathtext if \ present and no $ already
        if ("\\" in lab) and ("$" not in lab):
            lab = f"${lab}$"
        out.append((min(a, b), max(a, b), lab))
    return out

def load_perres_csv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    # Required
    for col in ["resindex","N"]:
        if col not in df.columns:
            raise ValueError(f"{path} missing required column '{col}'")
    # Label fallback
    if "label" not in df.columns or df["label"].isna().all():
        df["label"] = df["resindex"].astype(str).radd("rid")
    # Ensure stat columns exist
    for c in ["mean_ps","mean_95lo_ps","mean_95hi_ps","median_ps"]:
        if c not in df.columns:
            df[c] = np.nan
    return df[["resindex","label","N","mean_ps","mean_95lo_ps","mean_95hi_ps","median_ps"]].copy()

def build_union_table(files: List[Path]) -> Tuple[pd.DataFrame, List[pd.DataFrame]]:
    dfs = [load_perres_csv(f) for f in files]
    union = pd.DataFrame({"resindex": sorted(set().union(*[set(d.resindex) for d in dfs]))})
    # Use first available label per resindex
    lab = pd.Series(index=union.resindex, dtype=object)
    for d in dfs:
        lab = lab.fillna(d.set_index("resindex")["label"])
    union["label"] = union["resindex"].map(lab.to_dict())
    return union, dfs

def main():
    a = parse_args()
    print(a.out)
    files = [Path(c) for c in a.csv]
    labels = a.labels if a.labels else [p.stem for p in files]
    if len(labels) != len(files):
        raise SystemExit("Length of --labels must match number of --csv files")

    annots = _parse_annots(a.annot)
    dash_tuple = tuple(int(x) for x in a.annot_dash.split(",") if x.strip().isdigit())

    # colors
    if a.colors:
        if len(a.colors) != len(files):
            raise SystemExit("Length of --colors must match number of --csv files")
        colors = a.colors
    else:
        colors = []
        for lab in labels:
            key = _norm_label_for_color(lab)
            colors.append(DEFAULT_COLOR_BY_LABEL.get(key, None))  # None → mpl default

    # Build merged union
    union_res, dfs = build_union_table(files)
    merged = union_res.copy()

    Ns, Ys, Ylo, Yhi = [], [], [], []
    for k, d in enumerate(dfs):
        mk = d.rename(columns={
            "N": f"N_{k}",
            "mean_ps": f"mean_ps_{k}",
            "mean_95lo_ps": f"mean_lo_{k}",
            "mean_95hi_ps": f"mean_hi_{k}",
            "median_ps": f"median_ps_{k}",
        })
        merged = merged.merge(
            mk[["resindex", f"N_{k}", f"mean_ps_{k}", f"mean_lo_{k}", f"mean_hi_{k}", f"median_ps_{k}"]],
            on="resindex", how="left"
        )
        Ns.append(f"N_{k}")
        Ys.append(f"{a.metric}_{k}")
        Ylo.append(f"mean_lo_{k}")
        Yhi.append(f"mean_hi_{k}")

    # min-N filter (drop residues missing or below threshold anywhere)
    if a.min_N is not None:
        mask = np.ones(len(merged), dtype=bool)
        for col in Ns:
            mask &= merged[col].ge(a.min_N)
        merged = merged.loc[mask].copy()

    # sort
    key = a.sort_by.strip().lower()
    if key == "resindex":
        merged = merged.sort_values("resindex", ascending=True, kind="mergesort")
    elif key == "label":
        merged = merged.sort_values("label", ascending=True, kind="mergesort")
    elif key.startswith("mean_ps:"):
        try:
            ksort = int(key.split(":")[1])
            merged = merged.sort_values(f"mean_ps_{ksort}", ascending=False, na_position="last", kind="mergesort")
        except Exception:
            raise SystemExit("--sort-by mean_ps:<k> requires integer k (0-based)")
    else:
        raise SystemExit(f"Unknown --sort-by '{a.sort_by}'")

    if a.top is not None:
        merged = merged.head(int(a.top)).copy()

    if merged.empty:
        raise SystemExit("No residues to plot after filtering.")

    # ---------- GLOBAL YLIM (do this ONCE) ----------
    if a.metric == "mean_ps":
        hi_cols = [c for c in merged.columns if c.startswith("mean_hi_")]
        if hi_cols:
            global_ymax = np.nanmax(merged[hi_cols].to_numpy())
        else:
            mean_cols = [c for c in merged.columns if c.startswith("mean_ps_")]
            global_ymax = np.nanmax(merged[mean_cols].to_numpy())
    else:
        med_cols = [c for c in merged.columns if c.startswith("median_ps_")]
        global_ymax = np.nanmax(merged[med_cols].to_numpy())

    if not np.isfinite(global_ymax) or global_ymax <= 0:
        global_ymax = 1.0

    # count how many annotations could stack in the busiest panel
    def annots_in_slice(sl_df):
        if not annots:
            return 0
        rid = sl_df["resindex"].to_numpy()
        cnt = 0
        for (start, end, _lab) in annots:
            if ((rid >= start) & (rid <= end)).any():
                cnt += 1
        return cnt

    chunk = max(1, int(a.chunk_size))
    n_res = len(merged)
    max_annots_any_panel = 0
    for s in range(0, n_res, chunk):
        e = min(s + chunk, n_res)
        max_annots_any_panel = max(max_annots_any_panel, annots_in_slice(merged.iloc[s:e]))

    pad = max(0.12, a.annot_pad_frac * (1 + max_annots_any_panel))  # ≥12% headroom
    global_ylim_top = global_ymax * (1.0 + pad)

    # ---------- FIGURE & AXES ----------
    n_panels = ceil(n_res / chunk)
    fig_w = a.figwidth if a.figwidth else max(10.0, 0.45 * min(chunk, 60))
    fig_h = a.figheight_per_panel * n_panels

    fig, axes = plt.subplots(n_panels, 1, figsize=(fig_w, fig_h), sharey=False, constrained_layout=False)
    if n_panels == 1:
        axes = [axes]

    # set the SAME ylim ONCE on all panels
    #for ax in axes:
    #    ax.set_ylim(0, global_ylim_top)

    M = len(files)
    width = 0.8 / M

    # ---------- PLOT PER PANEL ----------
    for pidx in range(n_panels):
        ax = axes[pidx]
        s = pidx * chunk
        e = min(s + chunk, n_res)
        sl = merged.iloc[s:e].copy()

        X = np.arange(len(sl))
        for j in range(M):
            y = sl[Ys[j]].to_numpy()
            if a.metric == "mean_ps":
                lo = (sl[Ys[j]] - sl[Ylo[j]]).to_numpy()
                hi = (sl[Yhi[j]] - sl[Ys[j]]).to_numpy()
                yj  = np.nan_to_num(y,  nan=0.0)
                loj = np.nan_to_num(lo, nan=0.0)
                hij = np.nan_to_num(hi, nan=0.0)
                yerr = np.vstack([loj, hij])
            else:
                yj = np.nan_to_num(y, nan=0.0)
                yerr = None

            xj = X + (j - (M - 1) / 2) * width
            # ax.bar(
            #     xj, yj, width=width, yerr=yerr, capsize=2 if yerr is not None else 0,
            #     label=labels[j] if pidx == 0 else None, color=colors[j], ecolor=colors[j], error_kw={"alpha": 0.9}, alpha=0.7
            # )
            ax.errorbar(
                X, yj, fmt="o:", yerr=yerr, capsize=2 if yerr is not None else 0,
                label=labels[j] if pidx == 0 else None, color=colors[j], ecolor=to_rgba(colors[j], 0.35), alpha=0.7, ms=4
            )
            ax.margins(x=0.01)

        # xticks as AA+number from your seq
        residx = sl["resindex"].astype(int).to_numpy()
        Lseq = len(seq)
        aa_letters = [seq[i] if 0 <= i < Lseq else "X" for i in residx]
        tick_lbls = [f"{aa_ch}{i + RESID_OFFSET}" for aa_ch, i in zip(aa_letters, residx)]
        ax.set_xticks(X)
        ax.set_xticklabels(tick_lbls, rotation=90)

        # panel title with numeric range
        rmin = int(sl["resindex"].min())
        rmax = int(sl["resindex"].max())
        #ax.set_title(f"Residues {rmin}–{rmax}", fontsize=10, pad=6)

        # y/x labels on edge panels
        #if pidx == 0:
        ax.set_ylabel(a.ylabel, fontsize=14)
        if pidx == n_panels - 1:
            ax.set_xlabel(a.xlabel, fontsize=14)

        # annotations for this slice
        if annots:
            group_half_width = 0.4  # total group width ~0.8
            offset_k = 0
            for (start, end, lab) in annots:
                idx = np.where((sl["resindex"] >= start) & (sl["resindex"] <= end))[0]
                if idx.size == 0:
                    continue
                x0 = X[idx[0]] - group_half_width
                x1 = X[idx[-1]] + group_half_width
                # place line within the global headroom
                if start == 4:  # A'alpha
                    y_line = 0.1*(global_ymax * (1.0 + a.annot_pad_frac * (1 + offset_k)))  # 0.1 for 1 bar, 0.01 for 3kbar
                    y_text_pos = y_line+100
                else:  # Jalpha
                     y_line = 0.05*(global_ymax * (1.0 + a.annot_pad_frac * (1 + offset_k)))  # 0.15 for 1bar, 0.25 for 3kbar
                     y_text_pos = y_line + 50
                ax.hlines(y_line, x0, x1, color="black", linewidth=a.annot_linewidth,
                          linestyles=(0, dash_tuple) if dash_tuple else "dashed")
                ax.text((x0 + x1) * 0.5, y_text_pos, lab, ha="center", va="bottom", fontsize=12)
                offset_k += 1

    # Legend once
    handles, leglabels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, leglabels, title="Geometry", loc="upper center",
                   ncol=min(len(labels), 4), frameon=False, bbox_to_anchor=(0.5, 1.02),
                   title_fontsize=14, fontsize=12)

    fig.suptitle(a.title, y=1.04, fontsize=16)
    plt.subplots_adjust(hspace=0.25, top=0.97)

    if a.out:
        plt.savefig(a.out, dpi=300, bbox_inches="tight")
    plt.show()


if __name__ == "__main__":
    main()

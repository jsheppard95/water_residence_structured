#!/usr/bin/env python3
"""
test_quantile_robustness.py

Make Matplotlib-only robustness plots from:
system,angle,dt_ps,q,cap_ps,N_runs,mean_ps,mean_95lo_ps,mean_95hi_ps,median_ps,iqr_lo_ps,iqr_hi_ps,flags_file,summary_file

Outputs:
- plot_within_system_angles.png   (RT vs quantile; one panel per system; one line per angle)
- plot_across_systems_per_angle.png (RT vs system; one panel per angle; one line per quantile)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

def main(csv_path: str, outdir: str = "results_angles", *, save_dpi=200):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(csv_path)

    # Clean labels for angles
    angle_map = {
        "50-70": "Icosa (50–70°)",
        "100-120": "Tetra (100–120°)",
        "120-140": "120–140°",
        "150-170": "150–170°",
    }
    df["angle_label"] = df["angle"].astype(str).map(angle_map).fillna(df["angle"].astype(str))

    # Optional: provide your hypothesized system order here;
    # we will respect only those that appear in the data.
    hypothesized_system_order = [
        "3 kbar", "3 kbar200ns", "3 kbar142.750ns", "3 kbar106.170ns",
        "3 kbar55.740ns", "3 kbar24.320ns", "3 kbar10ns", "3 kbar5ns",
        "3 kbar0.030ns", "1 bar"
    ]
    present_systems = [s for s in hypothesized_system_order if s in df["system"].unique()]
    if not present_systems:
        present_systems = sorted(df["system"].unique())

    # ---------- Plot 1: Within-system angle ordering ----------
    n_sys = len(present_systems)
    ncols = 3
    nrows = (n_sys + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(15, 4*nrows), sharey=False)
    if nrows*ncols == 1:
        axes = np.array([axes])
    axes = axes.ravel()

    for ax, system in zip(axes, present_systems):
        sub = df[df["system"] == system].copy()
        if sub.empty:
            ax.axis("off")
            continue
        # Sort quantile values for consistent lines
        qvals = sorted(sub["q"].unique())
        for angle in sorted(sub["angle_label"].unique()):
            grp = sub[sub["angle_label"] == angle].sort_values("q")
            ax.plot(grp["q"], grp["mean_ps"], marker="o", label=angle)
            # CI ribbons
            ax.fill_between(
                grp["q"],
                grp["mean_95lo_ps"],
                grp["mean_95hi_ps"],
                color=ax.lines[-1].get_color(),  # match line color
                alpha=0.2
            )
        ax.set_title(system)
        ax.set_xlabel("Quantile")
        ax.set_ylabel("RT (ps)")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8, loc="best")

    # Hide unused axes
    for j in range(len(present_systems), len(axes)):
        axes[j].axis("off")

    fig.suptitle("Angle ordering within each system", y=0.995, fontsize=16)
    fig.tight_layout(rect=[0,0,1,0.97])
    f1 = outdir / "plot_within_system_angles.png"
    fig.savefig(f1, dpi=save_dpi)

    #plt.close(fig)

    # ---------- Plot 2: System ordering across quantiles ----------
    # We want one panel per angle; x-axis = systems in hypothesized order; lines = quantiles
    angles_present = list(dict.fromkeys(df["angle_label"]))  # preserve original order
    n_ang = len(angles_present)
    ncols2 = 2
    nrows2 = (n_ang + ncols2 - 1) // ncols2
    fig2, axes2 = plt.subplots(nrows2, ncols2, figsize=(14, 4*nrows2), sharey=False)
    if nrows2*ncols2 == 1:
        axes2 = np.array([axes2])
    axes2 = axes2.ravel()

    # Map systems to x positions
    x_positions = np.arange(len(present_systems))

    for ax, angle in zip(axes2, angles_present):
        sub = df[df["angle_label"] == angle].copy()
        if sub.empty:
            ax.axis("off")
            continue
        # Reindex by system order for consistent x
        sub["system"] = pd.Categorical(sub["system"], categories=present_systems, ordered=True)
        sub = sub.sort_values(["system", "q"])

        for qval in sorted(sub["q"].unique()):
            gq = sub[sub["q"] == qval]
            # Align y and CI to x positions
            y = gq.set_index("system").loc[present_systems]["mean_ps"].to_numpy()
            lo = gq.set_index("system").loc[present_systems]["mean_95lo_ps"].to_numpy()
            hi = gq.set_index("system").loc[present_systems]["mean_95hi_ps"].to_numpy()
            ax.plot(x_positions, y, marker="o", label=f"q={qval:.2f}")
            # CI ribbons as thin bands
            ax.fill_between(x_positions, lo, hi, alpha=0.2, linewidth=0)

        ax.set_title(angle)
        ax.set_xlabel("System")
        ax.set_ylabel("RT (ps)")
        ax.set_xticks(x_positions)
        ax.set_xticklabels(present_systems, rotation=45, ha="right")
        ax.grid(True, alpha=0.3)

    # Hide unused axes
    for j in range(len(angles_present), len(axes2)):
        axes2[j].axis("off")

    axes2[0].legend(title="Quantile", fontsize=8, loc="best")
    fig2.suptitle("System ordering across quantiles", y=0.995, fontsize=16)
    fig2.tight_layout(rect=[0,0,1,0.97])
    f2 = outdir / "plot_across_systems_per_angle.png"
    fig2.savefig(f2, dpi=save_dpi)
    #plt.close(fig2)

    print(f"Wrote {f1}")
    print(f"Wrote {f2}")
    plt.show()

if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Robustness plots for RT vs quantile and system")
    ap.add_argument("--csv", required=True, help="Path to results_angles/rt_quantile_table.csv")
    ap.add_argument("--outdir", default="results_angles", help="Where to write PNGs")
    ap.add_argument("--dpi", type=int, default=200, help="Figure DPI (default 200)")
    args = ap.parse_args()
    main(args.csv, args.outdir, save_dpi=args.dpi)

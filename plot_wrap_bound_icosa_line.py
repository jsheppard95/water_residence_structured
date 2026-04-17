#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Plot wrap, bound, and icosahedral water populations from three text files
as vertically stacked subplots with shared x-axis.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.transforms import blended_transform_factory

# --------------------- Hard-coded input files ------------------------

datasets = [
    {
        "label": "1",
        "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_10.000ns/Analysis_200-500ns/residues/tetra_frac.txt",
        "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_10.000ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
        "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_10.000ns/Analysis_200-500ns/residues/icosa_frac.txt",
        "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_10.000ns/Analysis_200-500ns/avg_distances_COM_orig.txt",
    },
    {
        "label": "2",
        "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns/Analysis_200-500ns/residues/tetra_frac.txt",
        "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
        "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns/Analysis_200-500ns/residues/icosa_frac.txt",
        "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns/Analysis_200-500ns/avg_distances_COM_orig.txt",
    },
    {
        "label": "3",
        "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_55.740ns/Analysis_200-500ns/residues/tetra_frac.txt",
        "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_55.740ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
        "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_55.740ns/Analysis_200-500ns/residues/icosa_frac.txt",
        "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_55.740ns/Analysis_200-500ns/avg_distances_COM_orig.txt",
    },
    {
        "label": "4",
        "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_106.170ns/Analysis_200-500ns/residues/tetra_frac.txt",
        "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_106.170ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
        "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_106.170ns/Analysis_200-500ns/residues/icosa_frac.txt",
        "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_106.170ns/Analysis_200-500ns/avg_distances_COM_orig.txt",
    },
    {
        "label": "5",
        "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_200.000ns/Analysis_200-500ns/residues/tetra_frac.txt",
        "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_200.000ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
        "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_200.000ns/Analysis_200-500ns/residues/icosa_frac.txt",
        "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_200.000ns/Analysis_200-500ns/avg_distances_COM_orig.txt",
    },
]

# datasets = [
#     {
#         "label": "S1",
#         "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/residues/tetra_frac.txt",
#         "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
#         "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/residues/icosa_frac.txt",
#         "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/avg_distances_COM_orig.txt",
#     },
#     {
#         "label": "S2",
#         "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_0.030ns/Analysis_200-500ns/residues/tetra_frac.txt",
#         "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_0.030ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
#         "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_0.030ns/Analysis_200-500ns/residues/icosa_frac.txt",
#         "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_0.030ns/Analysis_200-500ns/avg_distances_COM_orig.txt",
#     },
#     {
#         "label": "S3",
#         "wrap":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns/Analysis_200-500ns/residues/tetra_frac.txt",
#         "bound": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt",
#         "icosa": "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns/Analysis_200-500ns/residues/icosa_frac.txt",
#         "dist":  "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns/Analysis_200-500ns/avg_distances_COM_orig.txt",
#     },
# ]

# --------------------------- Settings --------------------------------
series_order = ["Wrap", "Bound", "Icosa"]
trace_colors = {
    "Wrap":  "#EA4E9D",
    "Bound": "#0018F9",
    "Icosa": "#0080FE",
}
trace_labels = {
    "Wrap": "Wrap",
    "Bound": "Bound",
    "Icosa": "Icosa",
}

highlight_by_series = {
    "Wrap":  ["V416", "T418", "L496", "I510", "A536"],
    "Bound": ["V416", "T418", "L496", "I510", "A536"],
    "Icosa": ["V416", "T418", "L496", "I510", "A536"],
}

x_spacing = 2

region_labels = ["A'α", "Aβ", "Bβ", "Cα", "Dα", "Eα", "Fα", "Gβ", "Hβ", "Iβ", "Jα"]
region_residues = [
    ("T407", "I411"),
    ("F415", "T418"),
    ("I427", "A430"),
    ("D432", "E439"),
    ("S441", "L446"),
    ("N449", "Q454"),
    ("D459", "N472"),
    ("V476", "Y483"),
    ("K489", "R500"),
    ("V506", "G516"),
    ("R521", "K544"),
]

# --------------------- Data loading helpers --------------------------
def load_tab_file(path):
    """Load a two-column whitespace-delimited file: residue_label value."""
    df = pd.read_csv(path, sep=r"\s+", header=None, names=["Category", "Value"])
    df["Category"] = df["Category"].astype(str).str.strip()
    return df["Category"].tolist(), df["Value"].to_numpy(dtype=float)

def align_to_master(target_categories, target_values, master_categories):
    """Align one series to the category order of the master list."""
    mapping = dict(zip(target_categories, target_values))
    return np.array([mapping.get(cat, np.nan) for cat in master_categories], dtype=float)

def draw_regions_below_axis(ax, region_residues, region_labels, x_vals, residue_labels):
    """
    Draw labeled secondary-structure region bars below the bottom axis.
    x uses data coordinates; y uses axis coordinates so placement is stable.
    """
    trans = blended_transform_factory(ax.transData, ax.transAxes)

    line_y = -0.18
    text_y = -0.28

    for label, (start_res, end_res) in zip(region_labels, region_residues):
        if start_res in residue_labels and end_res in residue_labels:
            start_idx = residue_labels.index(start_res)
            end_idx = residue_labels.index(end_res)

            x_start = x_vals[start_idx]
            x_end = x_vals[end_idx]
            x_center = 0.5 * (x_start + x_end)

            ax.plot(
                [x_start, x_end],
                [line_y, line_y],
                color="black",
                linewidth=3,
                transform=trans,
                clip_on=False,
            )
            ax.text(
                x_center,
                text_y,
                label,
                ha="center",
                va="top",
                fontsize=16,
                fontweight="heavy",
                transform=trans,
                clip_on=False,
            )

ncols = len(datasets)

fig, axes = plt.subplots(
    nrows=len(series_order) + 1,  ## extra row for distance
    ncols=ncols,
    figsize=(10 * ncols, 10),
    sharex=True,
    gridspec_kw={"hspace": 0.08, "wspace": 0.15},
)


# ---------------------------- Plot styling ----------------------------
plt.style.use("seaborn-ticks")
plt.rcParams.update({
    "axes.linewidth": 3,
    "xtick.major.width": 1,
    "ytick.major.width": 5,
    "xtick.major.size": 8,
    "ytick.major.size": 8,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "axes.labelweight": "medium",
    "font.weight": "medium",
    "font.family": "DejaVu Sans",
})

# Load 1 bar COM distance data
file_path_ref = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/avg_distances_COM_orig.txt"
df_ref = pd.read_csv(file_path_ref, delim_whitespace=True, header=None, names=["Category", "Value1", "Value2"])
df_ref = df_ref.iloc[0:145]

# ------------------------------ Plot ---------------------------------
for col, dataset in enumerate(datasets):

    # Load data
    cat_wrap, y_wrap = load_tab_file(dataset["wrap"])
    cat_bound, y_bound = load_tab_file(dataset["bound"])
    cat_icosa, y_icosa = load_tab_file(dataset["icosa"])

    dist_df = pd.read_csv(dataset["dist"], delim_whitespace=True, header=None, names=["Category", "Value1", "Value2"])
    dist_df = dist_df.iloc[0:145]

    categories = cat_wrap
    n = len(categories)
    x = np.arange(n) * x_spacing

    data = {
        "Wrap": y_wrap,
        "Bound": align_to_master(cat_bound, y_bound, categories),
        "Icosa": align_to_master(cat_icosa, y_icosa, categories),
    }

    # Plot each row
    for row, name in enumerate(series_order):
        ax = axes[row, col] if ncols > 1 else axes[row]

        y = data[name]
        color = trace_colors[name]
        label = trace_labels[name]

        ax.plot(x, y, linewidth=6, alpha=0.6, color=color)

        # Highlights
        residues_to_highlight = highlight_by_series.get(name, [])
        mask = np.isin(categories, residues_to_highlight)
        if np.any(mask):
            ax.scatter(
                x[mask],
                y[mask],
                s=250,
                color=color,
                edgecolors=color,
                linewidths=1.5,
                zorder=6,
            )

        # Styling
        if col == 0:
            ax.set_ylabel(f"{name} Fraction", fontsize=12, fontweight="semibold", color=color)

        if row == 0:
            ax.set_title(rf"$t_{{{dataset['label']}}}$", fontsize=24, fontweight="bold")

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        if n > 0:
            ax.set_xlim(x[0] - 5, x[-1] + 5)
        ax.tick_params(labelbottom=False)
        ax.set_xticks([])
    # COM Distance data
    df_percent_change = (dist_df["Value1"] - df_ref["Value1"]) / df_ref["Value1"] * 100
    axes[-1, col].plot(x, df_percent_change, color='#8D9F9B', linewidth=8, alpha=1)
    draw_regions_below_axis(
        axes[-1, col],
        region_residues,
        region_labels,
        x,
        categories
    )
    axes[-1, col].tick_params(labelbottom=False)
    axes[-1, col].set_xticks([])
    axes[-1, col].set_ylim(-50.0, 150.0)
    axes[-1, 0].set_ylabel(r"$\Delta$ (COM Distance) (%)", fontsize=12, fontweight="semibold", color='#8D9F9B')
    

# Leave extra room at bottom for the region bars/text
fig.subplots_adjust(bottom=0.22)

for col in range(ncols):
    ax = axes[-1, col] if ncols > 1 else axes[-1]

    step = max(1, n // 13)
    ax.set_xticks(x[::step])
    ax.set_xticklabels(
        [categories[i] for i in range(0, n, step)],
        rotation=90,
        fontsize=14,
    )

for row in range(len(series_order)-1):
    for col in range(ncols):
        axes[row, col].tick_params(labelbottom=False)

out_path = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/wrap_bound_icosa_lineplots/wrap_bound_icosa.svg"
plt.savefig(out_path, transparent=True, format="svg", dpi=1200, bbox_inches="tight")
plt.show()

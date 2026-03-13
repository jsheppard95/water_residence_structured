#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Plot wrap, bound, and icosahedral water populations from three text files.
Uses the raw data values directly (no scaling or vertical offsets).
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# --------------------- Hard-coded input files ------------------------
wrap_path  = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns/Analysis_200-500ns/residues/tetra_frac.txt"
bound_path = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt"
icosa_path = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_5.000ns/Analysis_200-500ns/residues/icosa_frac.txt"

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
    df["Category"] = df["Category"].astype(str)
    return df["Category"].tolist(), df["Value"].to_numpy(dtype=float)

def align_to_master(target_categories, target_values, master_categories):
    """Align one series to the category order of the master list."""
    mapping = dict(zip(target_categories, target_values))
    return np.array([mapping.get(cat, np.nan) for cat in master_categories], dtype=float)

def draw_regions(region_residues, region_labels, x_vals, residue_labels):
    """Draw labeled secondary-structure region bars beneath the traces."""
    line_y = -0.01
    text_y = -0.03

    for label, (start_res, end_res) in zip(region_labels, region_residues):
        print("Looking for:", start_res, end_res)
        print("Found?", start_res in residue_labels, end_res in residue_labels)
        if start_res in residue_labels and end_res in residue_labels:
            start_idx = residue_labels.index(start_res)
            end_idx = residue_labels.index(end_res)

            x_start = x_vals[start_idx]
            x_end = x_vals[end_idx]
            x_center = 0.5 * (x_start + x_end)

            plt.hlines(
                y=line_y,
                xmin=x_start,
                xmax=x_end,
                colors="black",
                linewidth=3,
            )
            plt.text(
                x_center,
                text_y,
                label,
                ha="center",
                va="top",
                fontsize=18,
                fontweight="heavy",
            )

# ------------------------- Load all series ----------------------------
cat_wrap, y_wrap = load_tab_file(wrap_path)
cat_bound, y_bound = load_tab_file(bound_path)
cat_icosa, y_icosa = load_tab_file(icosa_path)

categories = cat_wrap
n = len(categories)
x = np.arange(n) * x_spacing

data = {
    "Wrap": y_wrap,
    "Bound": align_to_master(cat_bound, y_bound, categories),
    "Icosa": align_to_master(cat_icosa, y_icosa, categories),
}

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

# ------------------------------ Plot ---------------------------------
plt.figure(figsize=(10, 8))

for name in series_order:
    y = data[name]
    color = trace_colors[name]
    label = trace_labels[name]

    plt.plot(x, y, linewidth=6, alpha=0.6, color=color, label=label)

    # Add a direct label near the right side using the last non-NaN point
    # valid = np.where(~np.isnan(y))[0]
    # if len(valid) > 0:
    #     last_idx = valid[-1]
    #     label_x = x[max(0, last_idx - min(10, last_idx))]
    #     label_y = y[last_idx]
    #     plt.text(
    #         label_x,
    #         label_y,
    #         label,
    #         fontsize=32,
    #         va="center",
    #         fontweight="heavy",
    #         color=color,
    #     )

    # Highlight selected residues
    residues_to_highlight = highlight_by_series.get(name, [])
    if residues_to_highlight:
        mask = np.isin(categories, residues_to_highlight)
        if np.any(mask):
            plt.scatter(
                x[mask],
                y[mask],
                color=color,
                s=250,
                edgecolor=color,
                zorder=5,
            )

plt.legend(
    fontsize=18,
    frameon=False,
    loc="upper right"
)

# Region annotations
print(categories[:20])
print(categories[-20:])
draw_regions(region_residues, region_labels, x, categories)

# ------------------------ Axis & Export -------------------------------
plt.ylabel("Water Population Fraction", fontsize=20)

plt.tick_params(direction="out", length=12, width=3)

# Keep x tick logic in case you later want to show them
if n > 0:
    step = max(1, n // 13)
    plt.xticks(
        ticks=x[::step],
        labels=[categories[i] for i in range(0, n, step)],
        rotation=90,
        fontsize=16,
        fontweight="semibold",
    )

# Currently hiding residue tick labels, as in your working version
plt.gca().get_xaxis().set_visible(False)

if n > 0:
    plt.xlim(x[0] - 5, x[-1] + 5)

plt.tight_layout()

out_path = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/water_plots_main/wrap_bound_icosa_3bar5ns.svg"
plt.savefig(out_path, transparent=True, format="svg", dpi=1200, bbox_inches="tight")
plt.show()
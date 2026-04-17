import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from math import ceil

plt.style.use("seaborn-ticks")
plt.rcParams["axes.linewidth"] = 2
plt.rcParams["font.family"] = "DejaVu Sans"

# =========================
# INPUT FILES
# =========================
wrap_file = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/tetrahedral_frac_3kbar_minus_1bar.txt"
bound_file = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/150_170_deg_frac_3kbar_minus_1bar.txt"
icosa_file = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/icosahedral_frac_3kbar_minus_1bar.txt"

chunk_size = 24 # number of residues per panel

colors = {
    "Wrap":  "#EA4E9D",
    "Bound": "#0018F9",
    "Icosa": "#0080FE",
}

# optional annotations in terms of residue numbers
annots = [
    (407, 411, "A′α"),
    (521, 544, "Jα"),
]

# =========================
# LOAD DATA
# =========================
def load_two_col_file(path, value_name):
    df = pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        names=["Residue", value_name]
    )
    return df

def extract_resnum(res_label):
    # F403 -> 403, L404 -> 404, etc.
    return int("".join(ch for ch in str(res_label) if ch.isdigit()))

wrap_df  = load_two_col_file(wrap_file, "Wrap")
bound_df = load_two_col_file(bound_file, "Bound")
icosa_df = load_two_col_file(icosa_file, "Icosa")

# merge using the residue label column
df = wrap_df.merge(bound_df, on="Residue").merge(icosa_df, on="Residue")
df["ResNum"] = df["Residue"].apply(extract_resnum)
df = df.sort_values("ResNum").reset_index(drop=True)

# =========================
# Y LIMITS
# =========================
ymin = df[["Wrap", "Bound", "Icosa"]].min().min()
ymax = df[["Wrap", "Bound", "Icosa"]].max().max()
yabs = max(abs(ymin), abs(ymax))
ylim = 1.15 * yabs if yabs > 0 else 1.0

# =========================
# FIGURE
# =========================
n_res = len(df)
n_panels = ceil(n_res / chunk_size)

fig, axes = plt.subplots(
    n_panels, 1,
    figsize=(14, 2.2 * n_panels),
    sharey=True,
    constrained_layout=False
)

if n_panels == 1:
    axes = [axes]

bar_width = 0.24

for pidx in range(n_panels):
    ax = axes[pidx]

    s = pidx * chunk_size
    e = min(s + chunk_size, n_res)
    sl = df.iloc[s:e].copy()

    X = np.arange(len(sl))

    ax.bar(X - bar_width, sl["Wrap"],  width=bar_width, color=colors["Wrap"],  label="Wrap"  if pidx == 0 else None)
    ax.bar(X,             sl["Bound"], width=bar_width, color=colors["Bound"], label="Bound" if pidx == 0 else None)
    ax.bar(X + bar_width, sl["Icosa"], width=bar_width, color=colors["Icosa"], label="Icosa" if pidx == 0 else None)

    ax.axhline(0, color="black", linewidth=1.2)
    #ax.set_ylim(-ylim, ylim)
    ax.set_ylim(ymin, ymax)
    ax.set_xlim(-0.8, len(sl) - 0.2)

    # use labels like F403, L404, A405 directly
    ax.set_xticks(X)
    ax.set_xticklabels(sl["Residue"], rotation=0, fontsize=8)

    # residue-number range as panel title
    rmin = int(sl["ResNum"].min())
    rmax = int(sl["ResNum"].max())
    #ax.set_title(f"{rmin}–{rmax}", fontsize=10, pad=4)

    # annotations
    # for start, end, label in annots:
    #     idx = np.where((sl["ResNum"] >= start) & (sl["ResNum"] <= end))[0]
    #     if len(idx) == 0:
    #         continue

    #     x0 = idx[0] - 0.5
    #     x1 = idx[-1] + 0.5

    #     if "J" in label:
    #         y_line = -ylim * 0.90
    #         y_text = -ylim * 0.96
    #         va = "top"
    #     else:
    #         y_line = ylim * 0.88
    #         y_text = ylim * 0.93
    #         va = "bottom"

    #     ax.hlines(y_line, x0, x1, color="black", linewidth=1.8)
    #     ax.text((x0 + x1) / 2, y_text, label, ha="center", va=va, fontsize=10)

    for start, end, label in annots:
        idx = np.where((sl["ResNum"] >= start) & (sl["ResNum"] <= end))[0]
        if len(idx) == 0:
            continue

        x0 = idx[0] - 0.5
        x1 = idx[-1] + 0.5
        xmid = (x0 + x1) / 2

        # Convert x (data coords) → axes coords
        x0_ax = (x0 - ax.get_xlim()[0]) / (ax.get_xlim()[1] - ax.get_xlim()[0])
        x1_ax = (x1 - ax.get_xlim()[0]) / (ax.get_xlim()[1] - ax.get_xlim()[0])
        xmid_ax = (xmid - ax.get_xlim()[0]) / (ax.get_xlim()[1] - ax.get_xlim()[0])

        if "J" in label:
            y_line = -0.22
            y_text = -0.27
            va = "top"
        else:
            y_line = 1.07
            y_text = 1.10
            va = "bottom"

        # Draw line (axes coordinates)
        ax.hlines(
            y_line, x0_ax, x1_ax,
            transform=ax.transAxes,
            color="black",
            linewidth=1.8,
            clip_on=False
        )

        # Draw label
        ax.text(
            xmid_ax, y_text, label,
            transform=ax.transAxes,
            ha="center",
            va=va,
            fontsize=16,
            fontweight="heavy",
            clip_on=False
        )

    if pidx == n_panels // 2:
        ax.set_ylabel("Change (3 kbar - 1 bar) in Fraction of Water", fontsize=20)

#axes[-1].set_xlabel("Residue", fontsize=12)

handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper right", ncol=3, frameon=False)

plt.subplots_adjust(hspace=0.45, left=0.10, right=0.98, top=0.95, bottom=0.08)
out_path = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/wrap_bound_icosa_barplot.svg"
plt.savefig(out_path, transparent=True, format="svg", dpi=1200, bbox_inches="tight")
plt.show()
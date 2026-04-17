import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
import matplotlib.collections as mcoll

plt.style.use('seaborn-ticks')
plt.rcParams['axes.linewidth'] = 3
plt.rcParams['axes.labelweight'] = 'medium'
plt.rcParams['font.weight'] = 'medium'
plt.rcParams['font.family'] = 'DejaVu Sans'
plt.rc('ytick', labelsize=20)
plt.rc('xtick', labelsize=20)

# -------------------------
# File paths
# -------------------------
wrap_file = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/tetrahedral_frac_3kbar_minus_1bar.txt"
bound_file = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/150_170_deg_frac_3kbar_minus_1bar.txt"
icosa_file = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/icosahedral_frac_3kbar_minus_1bar.txt"

# -------------------------
# Load data
# Assumes: col 1 = residue, col 2 = value
# delim_whitespace=True works for spaces/tabs
# -------------------------
wrap_data = pd.read_csv(wrap_file, delim_whitespace=True, header=None, names=["Residue", "Value"])
wrap_data["Type"] = "Wrap"

bound_data = pd.read_csv(bound_file, delim_whitespace=True, header=None, names=["Residue", "Value"])
bound_data["Type"] = "Bound"

icosa_data = pd.read_csv(icosa_file, delim_whitespace=True, header=None, names=["Residue", "Value"])
icosa_data["Type"] = "Icosa"

# Combine into one dataframe
df_melted = pd.concat([wrap_data, bound_data, icosa_data], ignore_index=True)

# Separate data
wrap_data = df_melted[df_melted["Type"] == "Wrap"]
bound_data = df_melted[df_melted["Type"] == "Bound"]
icosa_data = df_melted[df_melted["Type"] == "Icosa"]

plt.figure(figsize=(8, 16))

# Three violin plots at different x positions
sns.violinplot(
    x="Type",
    y="Value",
    data=df_melted,
    order=["Wrap", "Bound", "Icosa"],  # ensures correct order
    inner="box",
    palette={
        "Wrap": "#EA4E9D",
        "Bound": "#0018F9",
        "Icosa": "#0080FE"
    }
)

# Adjust violin body transparency
for collection in plt.gca().collections:
    if isinstance(collection, mcoll.PolyCollection):
        collection.set_alpha(0.6)
        collection.set_edgecolor("black")
        collection.set_linewidth(3)

plt.xticks(fontsize=26, fontweight="heavy")
# Style
#plt.xticks([0, 1, 2], ["Wrap", "Bound", "Icosa"], fontsize=26, fontweight="heavy")
plt.xlabel("")
plt.ylabel("Change in Fraction of Water (3 kbar - 1 bar)", fontsize=32, fontweight="medium")
plt.yticks(fontsize=26, fontweight="medium")
plt.tick_params(direction='out', length=15, width=3, color='k')

plt.axhline(y=0, color='black', linestyle='--', linewidth=3)

# No legend needed unless you explicitly want one
# plt.legend(fontsize=30, frameon=False, loc='lower left')

plt.tight_layout()
plt.savefig(
    "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/diff_wrap_bound_icosa_violin.svg",
    transparent=True,
    format="svg",
    dpi=1200,
    bbox_inches="tight"
)
plt.show()
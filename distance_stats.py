"""
distance_stats.py
Reads distance files for desired pairs and plots them in a 3x3 grid,
annotating each series with its mean (μ) and RMSD (σ = std about the mean).
"""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

base_dir_1bar = Path("1bar_dist_out")
base_dir_3kbar = Path("3kbar_dist_out")  # optional overlay if files exist

pair_files = [
    "res406_res413_dist.xvg",
    "res406_res476_dist.xvg",
    "res406_res514_dist.xvg",
    "res406_res527_dist.xvg",
    "res406_res537_dist.xvg",
    "res413_res476_dist.xvg",
    "res413_res514_dist.xvg",
    "res413_res527_dist.xvg",
    "res413_res537_dist.xvg",
    "res476_res514_dist.xvg",
    "res476_res527_dist.xvg",
    "res476_res537_dist.xvg",
    "res514_res527_dist.xvg",
    "res514_res537_dist.xvg",
    "res527_res537_dist.xvg",
]

import numpy as np

def tetra_volume(d12, d13, d14, d23, d24, d34):
    """
    Compute tetrahedron volume from six edge lengths using Cayley–Menger determinant.
    Distances should be floats (e.g. nm or Å).
    """
    d12, d13, d14, d23, d24, d34 = map(float, (d12, d13, d14, d23, d24, d34))
    M = np.array([
        [0,     1,       1,       1,       1],
        [1,     0, d12**2, d13**2, d14**2],
        [1, d12**2,     0, d23**2, d24**2],
        [1, d13**2, d23**2,     0, d34**2],
        [1, d14**2, d24**2, d34**2,     0]
    ], dtype=float)
    det = np.linalg.det(M)
    if det <= 0:
        return 0.0  # degenerate or invalid
    return np.sqrt(det / 288.0)


def load_xvg(path):
    return np.loadtxt(path, comments=('#', '@'), unpack=True)

def stats_str(y):
    mu  = np.nanmean(y)
    sig = np.nanstd(y, ddof=1)
    return mu, sig, f"μ={mu:.2f} nm, σ={sig:.2f} nm"

fig, axes = plt.subplots(3, 5, figsize=(16, 10), sharex=True, sharey=True)
axes = axes.ravel()

for ax, fname in zip(axes, pair_files):
    # --- 1 bar ---
    t1, d1 = load_xvg(base_dir_1bar / fname)
    line1, = ax.plot(t1/1000, d1, lw=1.2)
    mu1, sd1, s1 = stats_str(d1)
    ax.axhline(mu1, ls='--', lw=0.9, alpha=0.7, color=line1.get_color(), label="_nolegend_")

    handles = [line1]
    labels  = [f"1 bar  ({s1})"]

    # --- 3 kbar (optional) ---
    p3 = base_dir_3kbar / fname
    if p3.exists():
        try:
            t3, d3 = load_xvg(p3)
            line3, = ax.plot(t3/1000, d3, lw=1.0, alpha=0.95)  # convert time from ps to ns
            mu3, sd3, s3 = stats_str(d3)
            ax.axhline(mu3, ls='--', lw=0.9, alpha=0.7, color=line3.get_color(), label="_nolegend_")
            handles.append(line3)
            labels.append(f"3 kbar ({s3})")
        except Exception:
            pass

    # Per-axis legend with explicit handles (avoids dashed-mean style)
    ax.legend(handles, labels, loc="upper right", fontsize=8, framealpha=0.5)

    title = fname.replace('_dist.xvg', '').replace('_', '–')
    ax.set_title(title, fontsize=12)
    ax.grid(True, alpha=0.3)

# Axis labels only on the outer plots
for ax in axes[-5:]:
    ax.set_xlabel("Time (ns)", fontsize=12)
for ax in axes[::5]:
    ax.set_ylabel("Distance (nm)", fontsize=12)

# Hide any unused axes if pair_files < 9
for ax in axes[len(pair_files):]:
    ax.axis('off')

fig.suptitle("Pairwise Distances with Mean (μ) and RMSD (σ)", y=0.98, fontsize=14)
#fig.tight_layout(rect=[0, 0, 1, 0.96])
plt.tight_layout()
plt.show()



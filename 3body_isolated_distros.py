import math
import os
import numpy as np
import matplotlib.pyplot as plt

RESID_ID_OFFSET = 402
NBINS = 40
ANGLE_MIN = 40
ANGLE_MAX = 180

EXPERIMENT_DIR = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew"
base_list = [
    "sim-1bar/Analysis_200-500ns",
    "sim-3kbar_0.030ns/Analysis_200-500ns",
    "sim-3kbar_5.000ns/Analysis_200-500ns",
    "sim-3kbar_10.000ns/Analysis_200-500ns",
    "sim-3kbar_24.320ns/Analysis_200-500ns",
    "sim-3kbar_55.740ns/Analysis_200-500ns",
    "sim-3kbar_106.170ns/Analysis_200-500ns",
    "sim-3kbar_142.750ns/Analysis_200-500ns",
    "sim-3kbar_200.000ns/Analysis_200-500ns"
]
plot_titles = [
    "1 bar",
    "3 kbar 0.03 ns",
    "3 kbar 5.00 ns",
    "3 kbar 10.00 ns",
    "3 kbar 24.32 ns",
    "3 kbar 55.74 ns",
    "3 kbar 106.17 ns",
    "3 kbar 142.75 ns",
    "3 kbar 200.00 ns"
]

resids_to_plot = np.array([416, 418, 480, 496, 510, 511, 536])
resids_offset  = resids_to_plot - RESID_ID_OFFSET

seq = (
    "FLATTLERIEKNFVITDPRLPDNPIIFASDSFLQLTEYSREEILGRNCRFLQGPETDRATVRKIRDAIDNQTEVTVQLINYTKSGKKFWNLFHLQPMRDQKGDVQYFIGVQLDGTEHVRDAAEREGVMLIKKTAENIDEAAKEL"
)

def histo_line(data):
    bins = np.linspace(ANGLE_MIN, ANGLE_MAX, NBINS + 1)
    h, edges = np.histogram(data, bins=bins, density=True)
    mids = edges[:-1] + np.diff(edges)/2
    return mids, h

def read_angles(fp):
    with open(fp) as f:
        raw = [list(map(float, L.split())) for L in f if L.strip()]
    return np.array([θ for row in raw for θ in row])

script_dir = os.path.dirname(os.path.abspath(__file__))

# --- set up the grid of subplots ---
n = len(base_list)
ncols = 3
nrows = math.ceil(n / ncols)

fig, axes = plt.subplots(nrows, ncols,
                         figsize=(4*ncols, 3*nrows),
                         sharex=True, sharey=True)
axes = axes.flatten()

for idx, base in enumerate(base_list):
    ax = axes[idx]
    BASE_DIR   = os.path.join(EXPERIMENT_DIR, base)
    data_dir   = os.path.join(script_dir, BASE_DIR, "residues")
    output_dir = os.path.join(script_dir, "angle_distributions", base)
    os.makedirs(output_dir, exist_ok=True)

    ax.set_xlim(ANGLE_MIN, ANGLE_MAX)
#    ax.set_xlabel(r'3-Body Angle ($\theta$)')
#    ax.set_ylabel(r'$P(\theta)$')
#    ax.set_title(base, fontsize=10)
    ax.text(60, 0.025, plot_titles[idx], fontsize=16)

    for resid, offset in zip(resids_to_plot, resids_offset):
        infile = os.path.join(data_dir, f"res{offset}_angles.txt")
        if not os.path.exists(infile):
            print(f"⚠️  Missing {infile}, skipping {resid}")
            continue

        angles = read_angles(infile)
        bins, histo = histo_line(angles)

        aa = seq[offset-1]
        label = f"{aa}{resid}"
        ax.plot(bins, histo, label=label)

    # only show legend on the first panel (or adjust as you like)
    
    ax.legend(fontsize=10, loc='upper right', framealpha=0.5)

# turn off any unused axes
for j in range(n, len(axes)):
    axes[j].axis('off')

axes[0].set_ylabel(r'$P(\theta)$', fontsize=14)
axes[3].set_ylabel(r'$P(\theta)$', fontsize=14)
axes[6].set_ylabel(r'$P(\theta)$', fontsize=14)
axes[6].set_xlabel(r'3-Body Angle ($\theta$)', fontsize=14)
axes[7].set_xlabel(r'3-Body Angle ($\theta$)', fontsize=14)
axes[8].set_xlabel(r'3-Body Angle ($\theta$)', fontsize=14)

plt.tight_layout()
plt.savefig("3body_distros_sasarchpts.png", dpi=300, bbox_inches="tight")
plt.show()

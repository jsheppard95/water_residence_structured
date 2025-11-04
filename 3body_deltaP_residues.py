"""
3body_deltaP_residues.py

Plots difference in 3 body angle distribution (relative) between high and low
pressure. Assumes full-residue resolution (not backbone/sidechain)

Author: Jackson Sheppard
Last Edit: 09/18/24
"""

import numpy as np
import matplotlib.pyplot as plt
import os

# Set offset based on trajectory
#RESID_ID_OFFSET = 403
RESID_ID_OFFSET = 1


def histo_line(data):
    nbins = 40
    min = 40
    max = 180
    bins = np.arange(min,max+(max-min)/nbins,(max-min)/nbins)

    histo_height, bin_edges = np.histogram(data, bins=bins, density=True)
    bin_middle = np.diff(bin_edges)/2
    bin_middle = bin_middle + bin_edges[:len(bin_middle)]
    return bin_middle, histo_height


def read_angles(filepath):
    with open(filepath,'r') as f:
        angles = []
        for i,line in enumerate(f):
            if not line:
                print(f'Line {i} is empty.')
                angles.append([])
                continue
            else:
                angles.append([float(x) for x in line.split()])

    all_angles = np.array([item for sublist in angles for item in sublist])
    return all_angles


seq = 'FLATTLERIEKNFVITDPRLPDNPIIFASDSFLQLTEYSREEILGRNCRFLQGPETDRATVRKIRDAIDNQTEVTVQLINYTKSGKKFWNLFHLQPMRDQKGDVQYFIGVQLDGTEHVRDAAEREGVMLIKKTAENIDEAAKEL'
script_dir = os.path.dirname(__file__) # absolute dir the script is in

helix_idxs = np.concatenate((np.arange(1, 11), np.arange(120, 145)))

## 3 kbar
# Get bulk water distribution
bulk_file_3kbar = f'{script_dir}/2V1A_Unfold_Solvate/sim-3kbar/full_trajec/residues_clusters_0.15nm_helices/bulk_angles.txt'
all_angles_3kbar = read_angles(bulk_file_3kbar)
bins_3kbar, bulk_distro_3kbar = histo_line(all_angles_3kbar)

distros_3kbar = []
distro_names_3kbar = []

# get residue data
for resid in helix_idxs:
    sidechain_file = f'{script_dir}/2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust1/res{resid}_angles.txt'
    if not os.path.exists(sidechain_file):
        continue

    distro_names_3kbar.append(f'{seq[resid - RESID_ID_OFFSET]}{resid+402}')
    all_angles = read_angles(sidechain_file)
    _, histo = histo_line(all_angles)
    distros_3kbar.append(histo)

# Get difference between distributions and bulk
distros_3kbar = np.array(distros_3kbar)
#d_distros_3kbar = distros_3kbar - np.array(bulk_distro_3kbar)

## 1 bar
# Get bulk water distribution
bulk_file_1bar = f'{script_dir}/2V1A_FMN/water_struct/end_helices/residues/bulk_angles.txt'
all_angles_1bar = read_angles(bulk_file_1bar)
bins_1bar, bulk_distro_1bar = histo_line(all_angles_1bar)

distros_1bar = []
distro_names_1bar = []

# get residue data
for resid in helix_idxs:
    sidechain_file = f'{script_dir}/2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust2/res{resid}_angles.txt'
    if not os.path.exists(sidechain_file):
        continue

    distro_names_1bar.append(f'{seq[resid - RESID_ID_OFFSET]}{resid}')
    all_angles = read_angles(sidechain_file)
    _, histo = histo_line(all_angles)
    distros_1bar.append(histo)

# Get difference between distributions and bulk
distros_1bar = np.array(distros_1bar)
#d_distros_1bar = distros_1bar - np.array(bulk_distro_1bar)

# Get difference in relative distributions
#d_d_distros = d_distros_3kbar - d_distros_1bar
d_d_distros = distros_3kbar -distros_1bar
distro_plots = []

fig = plt.figure("Difference in Relative Water 3-Body Angle Distribution, (3kbar 36 ns - 3kbar 136 ns)")
legend_fig = plt.figure("Legend")
ax = fig.add_subplot(111)
for i,distro in enumerate(d_d_distros):
    curr_plot, = ax.plot(bins_1bar,distro)
    distro_plots.append(curr_plot)

legend_fig.legend(distro_plots, distro_names_3kbar, loc="center", fontsize="xx-small", ncol=6)

ax.set_xlim(left=40,right=180)
ax.set_xlabel(r'3-Body Angle ($\theta$)',fontsize=15)
ax.set_ylabel(r'$(P(\theta) - P_{bulk}(\theta))_{3kbar} - (P(\theta) - P_{bulk}(\theta))_{1bar}$',fontsize=15)

plt.show()
"""
3body_deltaP.py

Python script to plot difference in 3 body angle distribution between 1 bar
and 3 kbar systems, each of which is relative to their respective bulk water
distributions.
Based on Sam Lobo`s `3body.py` script to plot relativ 3 body angle distribution

Author: Jackson Sheppard
Last Edit: 07/31/24
"""

import numpy as np
import matplotlib.pyplot as plt
import os


#RESID_ID_OFFSET = 403
RESID_ID_OFFSET = 1  # See water_struct/end_helices/3body.py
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


# Get bulk water distribution for 1 bar and 3kbar systems
# 1 bar
bulk_file = f'{script_dir}/2V1A_FMN/water_struct/bulk_angles.txt'
all_angles = read_angles(bulk_file)
bins, bulk_distro = histo_line(all_angles)
print("Bin Shape:", bins.shape)
print("Bulk Distro Shape:", bulk_distro.shape)

distros_1bar = []
distro_names_1bar = []

helix_idxs = np.concatenate((np.arange(1,11), np.arange(120,145)))

avg_angles_sc_1bar = []
# get sidechain data
sidechain_counter = 0
#for resid in np.arange(403,546+1):
for resid in helix_idxs:
    sidechain_file = f'{script_dir}/2V1A_FMN/water_struct/end_helices/sidechains/sc_res{resid}_angles.txt'
    if not os.path.exists(sidechain_file):
        continue

    distro_names_1bar.append(f'{seq[resid - RESID_ID_OFFSET]}{resid}_sidechain')
    all_angles = read_angles(sidechain_file)
    avg_angle = np.mean(all_angles)
    avg_angles_sc_1bar.append(avg_angle)
    _, histo = histo_line(all_angles)
    #print("histo shape:", histo.shape)
    distros_1bar.append(histo)
    sidechain_counter += 1

avg_angles_bb_1bar = []
# get backbone data
backbone_counter = 0
#for resid in np.arange(403,546+1):
for resid in helix_idxs:
    backbone_file = f'{script_dir}/2V1A_FMN/water_struct/end_helices/backbone/bb_res{resid}_angles.txt'
    if not os.path.exists(backbone_file):
        continue

    distro_names_1bar.append(f'{seq[resid - RESID_ID_OFFSET]}{resid}_backbone')
    all_angles = read_angles(backbone_file)
    avg_angle = np.mean(all_angles)
    avg_angles_bb_1bar.append(avg_angle)
    _, histo = histo_line(all_angles)
    distros_1bar.append(histo)
    backbone_counter += 1


# Get Difference between each distribution and the bulk distribution
distros_1bar = np.array(distros_1bar)
print("distros_1bar shape:", distros_1bar.shape)
d_distros_1bar = distros_1bar - np.array(bulk_distro)
print("d_distros_1bar shape:", d_distros_1bar.shape)

# 3 kbar
# For now assume same bulk distribution as 1 bar

distros_3kbar = []
distro_names_3kbar = []

avg_angles_sc_3kbar = []
# get sidechain data
sidechain_counter = 0
#for resid in np.arange(403,546+1):
for resid in helix_idxs:
    sidechain_file = f'{script_dir}/2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sidechains_helices/sc_res{resid}_angles.txt'
    if not os.path.exists(sidechain_file):
        continue

    distro_names_3kbar.append(f'{seq[resid - RESID_ID_OFFSET]}{resid}_sidechain')
    all_angles = read_angles(sidechain_file)
    avg_angle = np.mean(all_angles)
    avg_angles_sc_3kbar.append(avg_angle)
    _, histo = histo_line(all_angles)
    distros_3kbar.append(histo)
    sidechain_counter += 1

avg_angles_bb_3kbar = []
# get backbone data
backbone_counter = 0
#for resid in np.arange(403,546+1):
for resid in helix_idxs:
    backbone_file = f'{script_dir}/2V1A_Unfold_Solvate/sim-3kbar/full_trajec/backbone_helices/bb_res{resid}_angles.txt'
    if not os.path.exists(backbone_file):
        continue

    distro_names_3kbar.append(f'{seq[resid - RESID_ID_OFFSET]}{resid}_backbone')
    all_angles = read_angles(backbone_file)
    avg_angle = np.mean(all_angles)
    avg_angles_bb_3kbar.append(avg_angle)
    _, histo = histo_line(all_angles)
    distros_3kbar.append(histo)
    backbone_counter += 1

f1, ax1 = plt.subplots()
ax1.plot(avg_angles_bb_1bar, ".", color="red", label="1 bar")
ax1.plot(avg_angles_bb_3kbar, ".", color="blue", label="3 kbar")
ax1.set_xlabel("Residue (#)")
ax1.set_ylabel("Average HOH angle around backbone atom group (Deg)")
ax1.legend()
f1.show()

f2, ax2 = plt.subplots()
ax2.plot(avg_angles_sc_1bar, ".", color="red", label="1 bar")
ax2.plot(avg_angles_sc_3kbar, ".", color="blue", label="3 kbar")
ax2.set_xlabel("Residue (#)")
ax2.set_ylabel("Average HOH angle around sidechain atom group (Deg)")
ax2.legend()
f2.show()

plt.show()


# Get Difference between each distribution and the bulk distribution
distros_3kbar = np.array(distros_3kbar)
d_distros_3kbar = distros_3kbar - np.array(bulk_distro)

# Plot bulk water distribution (1 bar)
fig = plt.figure("Difference in Relative 3-Body Angle Distribution Between 1\
bar and 3 kbar", figsize=(8,7))
legend_fig = plt.figure("Legend")
ax = fig.add_subplot(111)

d_d_distros_1bar_3kbar = d_distros_3kbar - d_distros_1bar

distro_plots = []
for i,distro in enumerate(d_d_distros_1bar_3kbar):
    curr_plot, = ax.plot(bins,distro)
    distro_plots.append(curr_plot)

bulk_plot = ax.hlines(y = 0, xmin = 40, xmax = 180,color='black')

distro_names_1bar.insert(0, "bulk")
distro_plots.insert(0, bulk_plot)
legend_fig.legend(distro_plots, distro_names_1bar, loc="center", fontsize="xx-small", ncol=6)
distro_names_1bar.pop(0)
distro_plots.pop(0)

ax.set_xlim(left=40,right=180)
ax.set_xlabel(r'3-Body Angle ($\theta$)',fontsize=15)
ax.set_ylabel(r'$P(\theta) - P_{bulk}(\theta)$, 1 bar 3kbar Difference',fontsize=15)

fig.show()
plt.show()

# Now plot difference in relative tetrahedrality between the two systems
# INTEGRATE FROM 90-120 DEGREES TO FIND % OF TETRAHEDRAL WATER
# 1 bar:
starti = np.argmin(np.abs(bins-100))
endi   = np.argmin(np.abs(bins-120))

# waters around each residue
tetrahedral_ys = distros_1bar[:,starti:endi]
frac_tetrahedral = np.sum(tetrahedral_ys,axis=1) * (bins[1]-bins[0]) # rectangular integration
frac_tetrahedral = np.around(frac_tetrahedral,3)

# bulk waters
b_tetrahedral_ys = bulk_distro[starti:endi]
b_frac_tetrahedral = np.sum(b_tetrahedral_ys) * (bins[1]-bins[0]) # rectangular integration
b_frac_tetrahedral = np.around(b_frac_tetrahedral,3)

rel_tetrahedrality_1bar = frac_tetrahedral / b_frac_tetrahedral

# Plot relative tetrahedrality of sidechains compared to bulk water by residue
plt.figure(figsize=(14,6))
#residues = [f'{seq[i]}{resid}' for i,resid in enumerate(np.arange(403,546+1))]
residues = [f'{seq[resid-1]}{resid}' for i,resid in enumerate(helix_idxs)]
print(residues)
#residues_no_gly = np.delete(residues,[44, 52, 84, 101, 108, 113, 125])
residues_no_gly = np.delete(residues,[16])
print(residues_no_gly)
print(sidechain_counter)
print(rel_tetrahedrality_1bar)
plt.bar(residues_no_gly,rel_tetrahedrality_1bar[:sidechain_counter])
plt.ylim(bottom=0.8,top=1.2)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.xticks(fontsize=8)
plt.title('Relative tetrahedrality of water around SIDECHAIN heavy atoms',fontsize=20)

# Plot relative tetrahedrality of backbone compared to bulk water by residue
plt.figure(figsize=(14,6))
plt.bar(residues,rel_tetrahedrality_1bar[sidechain_counter:])
plt.ylim(bottom=0.8,top=1.2)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('Relative tetrahedrality of water around BACKBONE heavy atoms',fontsize=20)
plt.xticks(fontsize=8)


# 3 kbar:
starti = np.argmin(np.abs(bins-100))
endi   = np.argmin(np.abs(bins-120))

# waters around each residue
tetrahedral_ys = distros_3kbar[:,starti:endi]
frac_tetrahedral = np.sum(tetrahedral_ys,axis=1) * (bins[1]-bins[0]) # rectangular integration
frac_tetrahedral = np.around(frac_tetrahedral,3)

# bulk waters
b_tetrahedral_ys = bulk_distro[starti:endi]
b_frac_tetrahedral = np.sum(b_tetrahedral_ys) * (bins[1]-bins[0]) # rectangular integration
b_frac_tetrahedral = np.around(b_frac_tetrahedral,3)

rel_tetrahedrality_3kbar = frac_tetrahedral / b_frac_tetrahedral

# Plot relative tetrahedrality of sidechains compared to bulk water by residue
plt.figure(figsize=(14,6))
residues = [f'{seq[i]}{resid}' for i,resid in enumerate(np.arange(403,546+1))]
residues_no_gly = np.delete(residues,[44, 52, 84, 101, 108, 113, 125])
plt.bar(residues_no_gly,rel_tetrahedrality_3kbar[:sidechain_counter])
plt.ylim(bottom=0.8,top=1.2)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.xticks(fontsize=8)
plt.title('Relative tetrahedrality of water around SIDECHAIN heavy atoms',fontsize=20)

# Plot relative tetrahedrality of backbone compared to bulk water by residue
plt.figure(figsize=(14,6))
plt.bar(residues,rel_tetrahedrality_3kbar[sidechain_counter:])
plt.ylim(bottom=0.8,top=1.2)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('Relative tetrahedrality of water around BACKBONE heavy atoms',fontsize=20)
plt.xticks(fontsize=8)

"""
# Request from Shiny:
# Plot average angle of each residue vs residue number, for both 1 bar and 3
# kbar. Show on same plot to capture difference between 1 bar and 3 kbar
# systems
# Start just with backbone atoms
avg_angles = []
idx = 0
for i,distro in enumerate(distros_1bar):
    avg_angle = 0
    for j in range(len(distro)):
        avg_angle += bins[j]*distro[j]
    avg_angles.append(avg_angle)

plt.plot(residues, avg_angles)
"""

plt.show()

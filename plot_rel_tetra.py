"""
Script to plot relative tetrahedrality for Jalpha
and A'alpha helices only
"""

import numpy as np
import matplotlib.pyplot as plt

############################ 1 bar ###########################################
residues_sc = []
rel_tetra_sc = []
residues_bb = []
rel_tetra_bb = []

# Read in sidechain data
with open("2V1A_FMN/water_struct/rel_tetra_sc.txt") as f:
    for line in f:
        data = line.split(" ")
        residues_sc.append(data[0])
        rel_tetra_sc.append(float(data[1]))

print(residues_sc[:10])
print(rel_tetra_sc[:10])

# Read in backbone data
with open("2V1A_FMN/water_struct/rel_tetra_bb.txt") as f:
    for line in f:
        data = line.split(" ")
        residues_bb.append(data[0])
        rel_tetra_bb.append(float(data[1]))

print(len(residues_sc))
print(len(rel_tetra_sc))

# Filter down to Jalpha and A'alpha data
helix_idxs_bb = np.concatenate((np.arange(10), np.arange(119, 144)))
helix_idxs_sc = np.concatenate((np.arange(10), np.arange(113, 137)))


residues_sc_helix = []
rel_tetra_sc_helix = []
residues_bb_helix = []
rel_tetra_bb_helix = []
print(helix_idxs_bb)

for idx in helix_idxs_bb:
    residues_bb_helix.append(residues_bb[idx])
    rel_tetra_bb_helix.append(rel_tetra_bb[idx])

for idx in helix_idxs_sc:
    residues_sc_helix.append(residues_sc[idx])
    rel_tetra_sc_helix.append(rel_tetra_sc[idx])


# Plot bb relative tetrahedrality for Jalpha and A'alpha
plt.figure(figsize=(14,6))
plt.bar(residues_bb_helix,rel_tetra_bb_helix)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('1 bar - Relative tetrahedrality of water around Backbone heavy atoms (Jalpha, A\'alpha)',fontsize=20)
plt.xticks(fontsize=8)
plt.ylim((0.92, 1.01))
# Plot sc relative tetrahedrality for Jalpha and A'alpha
plt.figure(figsize=(14,6))
plt.bar(residues_sc_helix,rel_tetra_sc_helix)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('1 bar - Relative tetrahedrality of water around Sidechain heavy atoms (Jalpha, A\'alpha)',fontsize=20)
plt.xticks(fontsize=8)
plt.ylim((0.92, 1.01))


############################ 3 kbar ##########################################

residues_sc = []
rel_tetra_sc = []
residues_bb = []
rel_tetra_bb = []

# Read in sidechain data
with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/rel_tetra_sc.txt") as f:
    for line in f:
        data = line.split(" ")
        residues_sc.append(data[0])
        rel_tetra_sc.append(float(data[1]))

print(residues_sc[:10])
print(rel_tetra_sc[:10])

# Read in backbone data
with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/rel_tetra_bb.txt") as f:
    for line in f:
        data = line.split(" ")
        residues_bb.append(data[0])
        rel_tetra_bb.append(float(data[1]))

print(len(residues_sc))
print(len(rel_tetra_sc))

# Filter down to Jalpha and A'alpha data
helix_idxs_bb = np.concatenate((np.arange(10), np.arange(119, 144)))
helix_idxs_sc = np.concatenate((np.arange(10), np.arange(113, 137)))


residues_sc_helix = []
rel_tetra_sc_helix = []
residues_bb_helix = []
rel_tetra_bb_helix = []
print(helix_idxs_bb)

for idx in helix_idxs_bb:
    residues_bb_helix.append(residues_bb[idx])
    rel_tetra_bb_helix.append(rel_tetra_bb[idx])

for idx in helix_idxs_sc:
    residues_sc_helix.append(residues_sc[idx])
    rel_tetra_sc_helix.append(rel_tetra_sc[idx])


# Plot bb relative tetrahedrality for Jalpha and A'alpha
plt.figure(figsize=(14,6))
plt.bar(residues_bb_helix,rel_tetra_bb_helix)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('3 kbar - Relative tetrahedrality of water around Backbone heavy atoms (Jalpha, A\'alpha)',fontsize=20)
plt.xticks(fontsize=8)
plt.ylim((0.98, 1.02))

# Plot sc relative tetrahedrality for Jalpha and A'alpha
plt.figure(figsize=(14,6))
plt.bar(residues_sc_helix,rel_tetra_sc_helix)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('3 kbar - Relative tetrahedrality of water around Sidechain heavy atoms (Jalpha, A\'alpha)',fontsize=20)
plt.xticks(fontsize=8)
plt.ylim((0.98, 1.02))

plt.show()

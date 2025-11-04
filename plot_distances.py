"""
plot_distances.py

Plots 406-537 distance for each SASAR determined change point
"""

import MDAnalysis as mda
import numpy as np
import os
import matplotlib.pyplot as plt

residue_3to1 = {
    'ALA': 'A',
    'ARG': 'R',
    'ASN': 'N',
    'ASP': 'D',
    'CYS': 'C',
    'GLN': 'Q',
    'GLU': 'E',
    'GLY': 'G',
    'HIS': 'H',
    'HISE': 'H',
    'ILE': 'I',
    'LEU': 'L',
    'LYS': 'K',
    'MET': 'M',
    'PHE': 'F',
    'PRO': 'P',
    'SER': 'S',
    'THR': 'T',
    'TRP': 'W',
    'TYR': 'Y',
    'VAL': 'V'
}


def running_average(data, window_size):
    """
    Calculates the running average of a NumPy array.

    Args:
      data: A 1D NumPy array.
      window_size: The number of elements to include in each average.

    Returns:
      A NumPy array of the running averages.
    """
    if window_size > len(data) or window_size <= 0:
        raise ValueError("Window size must be positive and not larger than the data length.")

    # Calculate cumulative sum
    cumulative_sum = np.cumsum(data)

    # Calculate running average
    running_average_values = (cumulative_sum[window_size:] - cumulative_sum[:-window_size]) / window_size
    
    # Prepend the mean of the first window_size elements
    running_average_values = np.insert(running_average_values, 0, np.mean(data[:window_size]))
    
    # For window_size > 1, prepend the remaining averages
    for i in range(1, window_size - 1):
        if i < len(data):
            running_average_values = np.insert(running_average_values, 0, np.mean(data[:i+1]))
        
    return running_average_values

data_dirs = [
    "sachpts_dist_out/1bar/",
    "sachpts_dist_out/3kbar5ns/",
    "sachpts_dist_out/3kbar10ns/",
    "sachpts_dist_out/3kbar24.320ns/",
    "sachpts_dist_out/3kbar55.740ns/",
    "sachpts_dist_out/3kbar106.170ns/",
    "sachpts_dist_out/3kbar142.750ns/",
    "sachpts_dist_out/3kbar200ns/"
    ]
distance_file = "res406_res537_dist.xvg"
structure_dirs = [
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_1bar",
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_5ns",
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_10ns",
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_24.320ns",
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_55.740ns",
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_106.170ns",
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_142.750ns",
    "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_200ns"]
structure_file = "npt_200ns.pdb"

sachpts_t = np.array([0.0, 5, 10, 24.320, 55.740, 106.170, 142.750, 200.0])
dist0_vals = np.zeros(len(sachpts_t))

fig1, ax1 = plt.subplots()
cnt = 0
for d in data_dirs:
    # Read data file
    time, distance = np.loadtxt(d + distance_file, comments=["#", "@"], unpack=True)  # time in ps, distance in nm
    time_ns = time / 1000  # convert to ns
    label = d.split("/")[1]
    curve, = ax1.plot(time_ns, distance, label=label)
    dist0_vals[cnt] = distance[0]
    cnt += 1

nrows, ncols = 4, 2
fig, axes = plt.subplots(nrows, ncols, figsize=(12, 20))
axes = axes.flatten()

for i,d in enumerate(structure_dirs):
    ax = axes[i]
    u = mda.Universe(os.path.join(d, structure_file))
    prot = u.select_atoms("protein")
    com = prot.center_of_mass()
    u.atoms.translate(-com)                    # shift all atoms by –COM
    res_ca_atoms = prot.select_atoms(f"name CA")
    res_dists = np.linalg.norm(res_ca_atoms.positions, axis=1)
    if i == 0:
        res_dists_1bar = np.copy(res_dists)
    res_dists_minus1bar = res_dists - res_dists_1bar
    ax.plot(np.arange(403, 547), res_dists_minus1bar)
    ax.set_ylim(-15, 25)
    ax.set_xlabel("Residue (#)")
    ax.set_ylabel("(3kbar - 1bar) COM Dist (Å)",fontsize=10)
    
    ax.text(
        0.05, 0.95,
        os.path.basename(d),
        transform=ax.transAxes,
        fontsize=8,
        va='top', ha='left',
        backgroundcolor='white',
        alpha=0.8
    )

    with open(os.path.join(d, "res_com_dist.txt"), "w") as fout:
        for i in range(len(res_dists)):
            fout.write(residue_3to1[prot.residues[i].resname] + " ")
            fout.write(str(res_dists[i]) + "\n")

# Calculate residue distance from COM over 3 kbar unfolding trajectory with
# overall translation and rotation removed
u_unfold = mda.Universe(
    "implicit_solv/andrea/full_trajec/sim-3kbar/distances/2v1a_min.pdb",
    "implicit_solv/andrea/full_trajec/sim-3kbar/distances/2v1a-MD_0-200ns_no_trans.xtc"
)
prot_ca = u_unfold.select_atoms("protein and name CA")
initial_pos = prot_ca.positions.copy()
initial_com = u_unfold.select_atoms("protein").center_of_mass()
n_frames = len(u_unfold.trajectory)
n_residues = len(prot_ca)
displacements = np.zeros((n_frames, n_residues))
dists_com = np.zeros((n_frames, n_residues))
for ts in u_unfold.trajectory:
    disp = np.linalg.norm(prot_ca.positions - initial_pos, axis=1)
    dist_com = np.linalg.norm(prot_ca.positions - initial_com, axis=1)
    displacements[ts.frame] = disp
    dists_com[ts.frame] = dist_com
plt.figure()
plt.imshow(displacements.T, aspect='auto')
plt.xlabel('Frame index')
plt.ylabel('Residue index')
plt.title('Residue Displacements Over Time')
cbar = plt.colorbar()
cbar.set_label('Displacement (Å)')
sasar_idxs = [1, 2500, 5000, 12160, 27870, 53085, 71375, 100000]

nrows, ncols = 4, 2
fig4, axes4 = plt.subplots(nrows, ncols, figsize=(12, 20))
axes4 = axes4.flatten()
for i, idx in enumerate(sasar_idxs):
    ax = axes4[i]
    disp = displacements[idx-1]
    ax.plot(np.arange(403, 547), disp)
    if i == 0:
        ax.text(
            0.05, 0.95,
            str(i*2/1000)+" ns",
            transform=ax.transAxes,
            fontsize=8,
            va='top', ha='left',
            backgroundcolor='white',
            alpha=0.8
        )
    else:
        ax.text(
            0.05, 0.95,
            str(idx*2/1000)+" ns",
            transform=ax.transAxes,
            fontsize=8,
            va='top', ha='left',
            backgroundcolor='white',
            alpha=0.8
        )
    ax.set_ylim(-10, 60)
    ax.set_xlabel("Residue (#)")
    ax.set_ylabel("Dist From 1 bar (Å)",fontsize=10)
    with open(os.path.join(structure_dirs[i], "res_1bar_dist.txt"), "w") as fout:
        for j in range(len(disp)):
            fout.write(residue_3to1[prot.residues[j].resname] + " ")
            fout.write(str(disp[j]) + "\n")

nrows, ncols = 4, 2
fig5, axes5 = plt.subplots(nrows, ncols, figsize=(12, 20))
axes5 = axes5.flatten()
for i, idx in enumerate(sasar_idxs):
    ax = axes5[i]
    disp = dists_com[idx-1]
    ax.plot(np.arange(403, 547), disp)
    if i == 0:
        ax.text(
            0.05, 0.95,
            str(i*2/1000)+" ns",
            transform=ax.transAxes,
            fontsize=8,
            va='top', ha='left',
            backgroundcolor='white',
            alpha=0.8
        )
    else:
        ax.text(
            0.05, 0.95,
            str(idx*2/1000)+" ns",
            transform=ax.transAxes,
            fontsize=8,
            va='top', ha='left',
            backgroundcolor='white',
            alpha=0.8
        )
    ax.set_ylim(-5, 40)
    ax.set_xlabel("Residue (#)")
    ax.set_ylabel("Dist From COM (Å)",fontsize=10)
    with open(os.path.join(structure_dirs[i], "res_1bar_com_dist.txt"), "w") as fout:
        for j in range(len(disp)):
            fout.write(residue_3to1[prot.residues[j].resname] + " ")
            fout.write(str(disp[j]) + "\n")


# Axes labels and legend
ax1.set_xlabel("Time (ns)")
ax1.set_ylabel("Distance (nm)")
ax1.set_title("406-537 Distance, 3 kbar Unfolded States in Water")
ax1.legend()
fig1.show()

fig2, ax2 = plt.subplots()
ax2.plot(sachpts_t, dist0_vals, "o")
ax2.set_xlabel("Time (ns)")
ax2.set_ylabel("Distance (nm)")
ax2.set_title("406-537 Distance at SASAR Change Points")
fig2.show()

time, dist = np.loadtxt("implicit_solv/andrea/full_trajec/sim-3kbar/distances/dist_out/res406_res537_dist.xvg", comments=["#", "@"], unpack=True)  # time in ps, distance in nm
fig3, ax3 = plt.subplots()
ax3.plot(time/1000, dist, label="data")
ax3.set_xlabel("Time (ns)")
ax3.set_ylabel("Distance (nm)")
ax3.set_title("406-537 Distance, 3 kbar Unfolding")

window_size = 1000
dist_1ns_run_avg = running_average(dist, window_size)
times_1ns_run_avg = np.linspace(0, 200, len(dist_1ns_run_avg))
ax3.plot(times_1ns_run_avg, dist_1ns_run_avg, label="1 ns running average")
ax3.legend()
fig3.show()

plt.tight_layout()
plt.show()
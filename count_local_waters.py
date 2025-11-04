"""
count_local_waters.py

Counts number of waters within solvation shell (specified by input cutoff
distance") over a trajectory and returns the average

Author: Jackson Sheppard
Last Edit: 10/02/24
"""

import MDAnalysis as mda
import numpy as np
from tqdm import tqdm

#topol_file = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust0.pdb"
#traj_file = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clusters_0.15nm.xtc"
topol_file = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/start_200ns.pdb"
traj_file = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/npt_pbc_200-500ns.xtc"
#topol_file = "2V1A_FMN/water_struct/200ns.pdb"
#traj_file = "2V1A_FMN/water_struct/npt_pbc_200-500ns.xtc"
cutoff = "3.8"  # 1bar/3 kbar, Solvation shell cutoff distance in Angstrom

u = mda.Universe(topol_file, traj_file)
waters = "resname SOL and element O"
n_local_waters = np.zeros(len(u.trajectory))

for i,ts in tqdm(enumerate(u.trajectory)):
    local_waters = u.select_atoms(f"({waters}) and around {cutoff} protein")
    n_local_waters[i] = len(local_waters.resnames)

avg_n_local_waters = np.mean(n_local_waters)
print(f"Average number of waters within {cutoff} A: {avg_n_local_waters}")

import numpy as np
import MDAnalysis as mda
import water_properties as wp
from tqdm import tqdm
import sys

BASE_DIR = "/home/jsheppard/research/Gd-sTPATCN/2V1A_FMN/water_struct/"  # Base directory for input/output files
u = mda.Universe(f'{BASE_DIR}200ns.pdb',f'{BASE_DIR}npt_pbc_200-500ns.xtc')

waters = 'resname SOL and element O'

BoxDims = np.array([6.86676,6.86676,4.85553]) * 10 # convert nm to Å
lowCut = 0
highCut = 3.5 # Å

# Create a list of lists of 3-body angles.
# One sublist per configuration.
# Each sublist contains one 3-body angle per water in the first shell.
angles_list = [[] for i in range(len(u.trajectory))]

#%%

for i,ts in tqdm(enumerate(u.trajectory), total=len(u.trajectory), desc="Processing frames"):
    shell_waters = u.select_atoms(f'({waters}) and not around 10 protein')
    subPos = shell_waters.positions[:10]
    Pos = u.select_atoms(waters).positions
    
    three_body_angs, _ = wp.getCosAngs(subPos,Pos,BoxDims,lowCut,highCut)
    #print(three_body_angs)
    angles_list[i] = list(np.around(three_body_angs,1))
    # angles_list.append(np.around(three_body_angs,1))
    
# n_frames = u.trajectory.n_frames
# start = int(u.trajectory[0].time)
# end = int(u.trajectory[-1].time)
# times = np.linspace(start,end,n_frames)

#print(angles_list)

with open(f'{BASE_DIR}residues/bulk_angles.txt','w') as txtfile:
    # each line contains the 3-body angles for one configuration
    # in each line, there is one element per water in the first shell
    for line in angles_list:
        txtfile.write(str(line)[1:-1].replace(",","").replace("\n","  ")+'\n')

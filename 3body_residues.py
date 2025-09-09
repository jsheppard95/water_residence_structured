import numpy as np
import os
import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis as HBA
import water_properties as wp
from tqdm import tqdm
import sys

# Constants
RESID_ID_OFFSET = 0  # Adjust if needed
BOX_DIMS = np.array([6.63458, 6.63458, 4.69135]) * 10  # Box dimensions in Å
LOW_CUT = 0
HIGH_CUT = 3.5  # Å cutoff for three-body angle calculations
WATER_SELECTION = 'resname SOL and element O'
BASE_DIR = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_0.030ns/"  # Base directory for input/output files
HBOND_DIST_CUTOFF = 3.0  # Å
HBOND_ANGLE_CUTOFF = 150  # Degrees
WRAP_CUTOFF = 3.8  # Å, 2nd minimia in protein-solvent RDF

# Input handling
if len(sys.argv) != 2:
    print("Usage: python script.py <resnum>")
    sys.exit(1)
resnum = int(sys.argv[1])

# Load MD trajectory
u = mda.Universe(f"{BASE_DIR}npt_200ns.pdb", f"{BASE_DIR}npt_pbc_200-500ns.xtc")

# Define residue selection
my_residue = f'resid {resnum - RESID_ID_OFFSET} and not element H'
# my_residue_hbonds = f'resid {resnum - RESID_ID_OFFSET}'
res_group = u.select_atoms(my_residue)

if not res_group:
    print(f"Error: No atoms found for selection '{my_residue}'")
    sys.exit(1)

resname = res_group.resnames[0]
print(f'Analyzing residue: {resname} ({res_group[0].resid}) with {len(res_group)} atoms')

# Prepare output lists
angles_list = [[] for _ in range(len(u.trajectory))]
# hbond_angles_list = [[] for _ in range(len(u.trajectory))]


# # Hydrogen bond analysis setup
# hbonds = HBA(
#     universe=u,
#     between=["resname SOL", my_residue_hbonds],
#     hydrogens_sel='element H',
#     donors_sel="resname SOL and element O",
#     acceptors_sel='element O or element N',
#     d_h_cutoff=HBOND_DIST_CUTOFF,
#     d_a_cutoff=HBOND_DIST_CUTOFF,
#     d_h_a_angle_cutoff=HBOND_ANGLE_CUTOFF
# )

# hbonds.run(verbose=True)
# hbond_data = hbonds.results.hbonds
# print(hbond_data)

# Process trajectory

for i, ts in tqdm(enumerate(u.trajectory), total=len(u.trajectory), desc="Processing frames"):
    shell_waters = u.select_atoms(f'({WATER_SELECTION}) and around {WRAP_CUTOFF} ({my_residue})')
    sub_pos = shell_waters.positions
    all_water_pos = u.select_atoms(WATER_SELECTION).positions

    three_body_angs, _ = wp.getCosAngs(sub_pos, all_water_pos, BOX_DIMS, LOW_CUT, HIGH_CUT)
    angles_list[i] = list(np.around(three_body_angs, 1))

    # Hydrogen-bonded waters
#    hbonded_water_ids = {h[2] for h in hbonds.hbonds if h[0] in res_group.indices}
#    hbonded_waters = u.atoms[np.array(list(hbonded_water_ids))]
#    hbonded_sub_pos = hbonded_waters.positions

#    hbonded_three_body_angs, _ = wp.getCosAngs(hbonded_sub_pos, all_water_pos, BOX_DIMS, LOW_CUT, HIGH_CUT)
#    hbond_angles_list[i] = list(np.around(hbonded_three_body_angs, 1))

# Write output file

output_path = f'{BASE_DIR}residues/res{resnum}_angles.txt'

if not os.path.exists(f'{BASE_DIR}residues/'):
    os.makedirs(f'{BASE_DIR}residues/')
with open(output_path, 'w') as txtfile:
    for line in angles_list:
        txtfile.write(' '.join(map(str, line)) + '\n')
print(f"Results saved to {output_path}")

# hbond_output_path = f'{BASE_DIR}residues/res{resnum}_hbond_angles.txt'
# with open(hbond_output_path, 'w') as txtfile:
#     for line in hbond_angles_list:
#         txtfile.write(' '.join(map(str, line)) + '\n')
# print(f"Hydrogen-bonded results saved to {hbond_output_path}")

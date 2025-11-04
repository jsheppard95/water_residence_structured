import numpy as np
import matplotlib.pyplot as plt

res = []
frac_tetra = []
frac_icosa = []

with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/residues/tetra_frac.txt") as f:
    for line in f:
        data = line.split(" ")
        res.append(data[0])
        frac_tetra.append(float(data[1]))

with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/residues/icosa_frac.txt") as f:
    for line in f:
        data = line.split(" ")
        frac_icosa.append(float(data[1]))

frac_tetra = np.asarray(frac_tetra)
frac_icosa = np.asarray(frac_icosa)

with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/residues/combo_frac.txt", "w") as f:
    for i in range(len(frac_tetra)):
        f.write(f"{i+1} {frac_tetra[i]} {frac_icosa[i]}\n")

pymol_object = "clust0"
residues = np.arange(1, len(frac_tetra) + 1)

epsilon = 1e-6  # Small value to prevent division by zero
with open(f"2V1A_Unfold_Solvate/sim-3kbar/full_trajec/residues/blended_heat_map.pml", "w") as f:
    for i, resid in enumerate(residues):
        f_tetra = frac_tetra[i]
        f_icosa = frac_icosa[i]

        # Compute total fraction to normalize
        total = f_tetra + f_icosa + epsilon

        # Normalize colors
        r = f_tetra / total  # Red (Tetrahedral)
        b = f_icosa / total  # Blue (Icosahedral)
        g = 1 - (r+b) # Green (White balance)

        # Ensure RGB values stay in [0,1] range
        r, g, b = max(0, min(r, 1)), max(0, min(g, 1)), max(0, min(b, 1))

        color_name = f"residue_{resid}_color"
        
        # Write PyMOL commands
        f.write(f'alter resid {resid} and not hydrogen, b=0.0\n')  # Dummy b-value
        f.write(f'set_color {color_name}, [{r:.3f}, {g:.3f}, {b:.3f}]\n')
        f.write(f'color {color_name}, (resi {resid} and {pymol_object})\n')

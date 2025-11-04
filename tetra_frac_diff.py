"""
rel_tetra_diff.py

plots difference in relative tetrahedrality between 1 bar and 3 kbar

Author: Jackson Sheppard
Last Edit: 09/26/24
"""

import numpy as np
import matplotlib.pyplot as plt

res = []
tetra_frac_set1 = []
tetra_frac_set2 = []

with open("2V1A_FMN/water_struct/residues/tetra_frac.txt") as f:
    for line in f:
        data = line.split(" ")
        res.append(data[0])
        tetra_frac_set1.append(float(data[1]))

with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust3/residues/tetra_frac.txt") as f:
    for line in f:
        data = line.split(" ")
        tetra_frac_set2.append(float(data[1]))

tetra_frac_set1 = np.asarray(tetra_frac_set1)
tetra_frac_set2 = np.asarray(tetra_frac_set2)

d_tetra = tetra_frac_set2 - tetra_frac_set1  # 3kbar - 1bar
#d_tetra = d_tetra/(rel_tetra_1bar)  # Percent change

print("Min Difference:", min(d_tetra))
print("Max Tetra:", max(d_tetra))

plt.figure(figsize=(14,6))
plt.bar(res, d_tetra)
plt.ylabel("Difference in Water Tetrahedrality", fontsize=15)
plt.xticks(fontsize=7, rotation=90)
plt.title("Difference in Tetrahedrality, [1 bar (Equilibrated) - 3 kbar (30 ns)]", fontsize=16)


f1, ax1 = plt.subplots()
ax1.plot(np.arange(403, 403 + len(d_tetra)), d_tetra, label="Actual Difference")
ax1.set_xlabel("Residue (Number)")
ax1.set_ylabel("Difference in Tetrahedrality")
ax1.set_title("Difference in Tetrahedrality, [1 kbar (Equilibrated) - 3 kbar (30 ns)]", fontsize=16)
ax1.hlines(0, 403, 546, linestyles="dashed", color="red", label="Expected Difference")
ax1.set_xlim(403, 546)
ax1.legend()
f1.show()

# Create heat map PyMol script
def hex_to_rgb(hex_color):
    """Convert hex color (e.g., '#FF5733') to PyMOL RGB format (scaled 0-1)."""
    hex_color = hex_color.lstrip('#')
    return [int(hex_color[i:i+2], 16) / 255.0 for i in (0, 2, 4)]

# Define custom colors using hex codes
low_hex = "#0000FF"   # Blue (low values)
mid_hex = "#FFFFFF"  # White
high_hex = "#FF0000"  # Red (high values)

low_rgb = hex_to_rgb(low_hex)
mid_rgb = hex_to_rgb(mid_hex)
high_rgb = hex_to_rgb(high_hex)

low_val = min(d_tetra)
high_val = max(d_tetra)

pymol_object = "npt_200ns"

with open(f"2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust_diffs/tetra_heat_map_3kbar129ns_minus_1bar.pml", "w") as f:
    for i, resid in enumerate(np.arange(1, len(d_tetra)+1)):
        f.write(f'alter resid {resid} and not hydrogen, b={d_tetra[i]:.8f}\n')  # {resid+402} for 1 bar

    # Set PyMOL colors
    f.write(f"set_color my_low, {low_rgb}\n")
    f.write(f"set_color my_mid, {mid_rgb}\n")
    f.write(f"set_color my_high, {high_rgb}\n")

    # Apply custom spectrum
    f.write(f'spectrum b, my_low my_mid my_high, {pymol_object}, minimum={low_val}, maximum={high_val}\n')

# Write tetrahedrality to file
with open(f"2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust_diffs/tetra_frac_3kbar103ns_minus_1bar.txt", "w") as f:
   for i in range(len(res)):
       f.write(res[i])
       f.write(" ")
       f.write(str(d_tetra[i]))
       f.write("\n")

plt.show()


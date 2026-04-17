"""
angle_frac_diff.py

plots difference in angle populations between 1 bar and 3 kbar
"""

import numpy as np
import matplotlib.pyplot as plt

res = []
angle_frac_set1 = []
angle_frac_set2 = []
BASE_DIR = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew"
DATA_SUBDIR = "Analysis_200-500ns/residues"
DATA_FILE = "150_170_Deg_frac.txt"
ANGLE = "150_170_Deg"  # "Tetrahedral", "Icosahedral", or "Custom°"
set1 = "3 kbar"
set2 = "1 bar"
START_RES = 403
END_RES = 546

with open(f"{BASE_DIR}/sim-{set1.replace(' ', '')}/{DATA_SUBDIR}/{DATA_FILE}") as f:
    for line in f:
        data = line.split(" ")
        res.append(data[0])
        angle_frac_set1.append(float(data[1]))

with open(f"{BASE_DIR}/sim-{set2.replace(' ', '')}/{DATA_SUBDIR}/{DATA_FILE}") as f:
    for line in f:
        data = line.split(" ")
        angle_frac_set2.append(float(data[1]))

angle_frac_set1 = np.asarray(angle_frac_set1)
angle_frac_set2 = np.asarray(angle_frac_set2)

d_angle = angle_frac_set1 - angle_frac_set2  # 3 kbar - 1bar

print(f"Min {ANGLE} Difference: {min(d_angle)}")
print(f"Max {ANGLE} Difference: {max(d_angle)}")

plt.figure(figsize=(14,6))
plt.bar(res, d_angle)
plt.ylabel(f"Difference in {ANGLE} Water", fontsize=15)
plt.xticks(fontsize=7, rotation=90)
plt.title(f"Difference in {ANGLE} Water, [{set1} (Equilibrated) - {set2} (Equilibrated)]", fontsize=16)
plt.savefig(f"{BASE_DIR}/{ANGLE.lower()}_frac_{set1.replace(' ', '')}_minus_{set2.replace(' ', '')}.png")


f1, ax1 = plt.subplots(figsize=(14,6))
ax1.plot(np.arange(START_RES, START_RES + len(d_angle)), d_angle, label="Actual Difference")
ax1.set_xlabel("Residue (Number)")
ax1.set_ylabel(f"Difference in {ANGLE} Water")
ax1.set_title(f"Difference in {ANGLE} Water, [{set1} (Equilibrated) - {set2} (Equilibrated)]", fontsize=16)
ax1.hlines(0, START_RES, END_RES, linestyles="dashed", color="red", label="Expected Difference")
ax1.set_xlim(START_RES, END_RES)
ax1.legend()
f1.savefig(f"{BASE_DIR}/{ANGLE.lower()}_frac_{set1.replace(' ', '')}_minus_{set2.replace(' ', '')}_lineplot.png")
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

low_val = min(d_angle)
high_val = max(d_angle)

pymol_object = "npt_200ns"

with open(f"{BASE_DIR}/{ANGLE.lower()}_heat_map_{set1.replace(' ', '')}_minus_{set2.replace(' ', '')}.pml", "w") as f:
    for i, resid in enumerate(np.arange(1, len(d_angle)+1)):
        f.write(f'alter resid {resid} and not hydrogen, b={d_angle[i]:.8f}\n')  # {resid+402} for 1 bar

    # Set PyMOL colors
    f.write(f"set_color my_low, {low_rgb}\n")
    f.write(f"set_color my_mid, {mid_rgb}\n")
    f.write(f"set_color my_high, {high_rgb}\n")

    # Apply custom spectrum
    f.write(f'spectrum b, my_low my_mid my_high, {pymol_object}, minimum={low_val}, maximum={high_val}\n')

# Write tetrahedrality to file
with open(f"{BASE_DIR}/{ANGLE.lower()}_frac_{set1.replace(' ', '')}_minus_{set2.replace(' ', '')}.txt", "w") as f:
   for i in range(len(res)):
       f.write(res[i])
       f.write(" ")
       f.write(str(d_angle[i]))
       f.write("\n")

plt.show()


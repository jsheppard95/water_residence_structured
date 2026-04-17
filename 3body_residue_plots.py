import numpy as np
import matplotlib.pyplot as plt
import os


NBINS = 40
ANGLE_MIN = 40
ANGLE_MAX = 180
BASE_DIR = "/home/jsheppard/research/aslov2/sim-3kbar_55.740ns/Analysis_200-500ns/"
TETRA_MIN_ANGLE = 100  # degrees
TETRA_MAX_ANGLE = 120  # degrees
ICOSA_MIN_ANGLE = 50
ICOSA_MAX_ANGLE = 70
RESID_START = 403
RESID_STOP = 546
CALC = "150-170°"  # "Tetrahedral", "Icosahedral", or "Custom°"
if CALC == "Tetrahedral":
    name = "tetra"
    calc_min_angle = TETRA_MIN_ANGLE
    calc_max_angle = TETRA_MAX_ANGLE
elif CALC == "Icosahedral":
    name = "icosa"
    calc_min_angle = ICOSA_MIN_ANGLE
    calc_max_angle = ICOSA_MAX_ANGLE
else:
    name = "150_170_Deg"
    calc_min_angle = 150
    calc_max_angle = 170

plot_title = "3 kbar 55.740 ns"

def histo_line(data):
    bins = np.linspace(ANGLE_MIN, ANGLE_MAX, NBINS + 1)
    histo_height, bin_edges = np.histogram(data, bins=bins, density=True)
    bin_middle = bin_edges[:-1] + np.diff(bin_edges) / 2
    return bin_middle, histo_height


def read_angles(filepath):
    with open(filepath, 'r') as f:
        angles = [list(map(float, line.split())) for line in f if line.strip()]
    return np.array([angle for sublist in angles for angle in sublist])


def get_residue_filenames(base_dir, residue_range):
    return [os.path.join(base_dir, f"res{resid}_angles.txt") for resid in residue_range]  # resid+402 for 1 bar, resid for 3kbar


# Define sequence and directories
seq = (
    "FLATTLERIEKNFVITDPRLPDNPIIFASDSFLQLTEYSREEILGRNCRFLQGPETDRATVRKIRDAIDNQTEVTVQLINYTKSGKKFWNLFHLQPMRDQKGDVQYFIGVQLDGTEHVRDAAEREGVMLIKKTAENIDEAAKEL"
)
script_dir = os.path.dirname(os.path.abspath(__file__))
data_dir = os.path.join(script_dir, f"{BASE_DIR}residues/")

# Plot bulk distribution
fig, ax = plt.subplots(figsize=(8, 7))
ax.set_xlim(ANGLE_MIN, ANGLE_MAX)
ax.set_xlabel(r'3-Body Angle ($\theta$)', fontsize=15)
ax.set_ylabel(r'$P(\theta)$', fontsize=15)

# Read and plot residue distributions
residue_files = get_residue_filenames(data_dir, range(1, len(seq)+1))
print(residue_files)
distros, distro_names, distro_plots = [], [], []

for i, filepath in enumerate(residue_files, start=1):
    if not os.path.exists(filepath):
        continue
    all_angles = read_angles(filepath)
    bins, histo = histo_line(all_angles)
    distros.append(histo)
    distro_names.append(f'{seq[i - 1]}{i + 402}')
    distro_plots.append(ax.plot(bins, histo)[0])

# Add legend
ax.legend(distro_plots, distro_names, fontsize="xx-small", ncol=6)
fig.savefig(f"{BASE_DIR}all_distros.png", dpi=300)

# Calculate fraction of tetrahedral water
distros = np.array(distros)
starti = np.argmin(np.abs(bins - calc_min_angle))
endi = np.argmin(np.abs(bins - calc_max_angle))
distro_ys = distros[:, starti:endi]
frac_angle = np.sum(distro_ys, axis=1) * (bins[1] - bins[0])

# Plot fraction tetrahedrality
plt.figure(figsize=(14, 6))
residues = [f'{seq[i]}{resid}' for i, resid in enumerate(np.arange(RESID_START, RESID_STOP + 1))]
my_cmap = plt.get_cmap("bwr_r")
rescale = lambda x: (x - np.min(x)) / (np.max(x) - np.min(x))
plt.bar(residues, frac_angle, color=my_cmap(rescale(frac_angle)), edgecolor="black")
plt.ylabel(f'{CALC} Fraction', fontsize=15)
#plt.ylim(0.04, 0.075)
plt.xticks(fontsize=7, rotation=90)
plt.title(f'{plot_title} - Fraction of {CALC} water around heavy atoms', fontsize=20)

plt.savefig(f"{BASE_DIR}{name}_frac.png")

# Write tetrahedrality to file
with open(f"{BASE_DIR}residues/{name}_frac.txt", "w") as f:
   for i in range(len(residues)):
       f.write(residues[i])
       f.write(" ")
       f.write(str(frac_angle[i]))
       f.write("\n")

# Create heat map PyMol script
def hex_to_rgb(hex_color):
    #Convert hex color (e.g., '#FF5733') to PyMOL RGB format (scaled 0-1).
    hex_color = hex_color.lstrip('#')
    return [int(hex_color[i:i+2], 16) / 255.0 for i in (0, 2, 4)]

# Define custom colors using hex codes
#low_hex = "#0080FE"  # low fraction, blue
#mid_hex = "#FFFFFF"  # White
#high_hex = "#EA4E9D" # high fraction, pink

low_hex = "#0000FF"   # Blue (low values)
mid_hex = "#FFFFFF"  # White
high_hex = "#FF0000"  # Red (high values)

low_rgb = hex_to_rgb(low_hex)
mid_rgb = hex_to_rgb(mid_hex)
high_rgb = hex_to_rgb(high_hex)

low_val = min(frac_angle)
high_val = max(frac_angle)
#low_val = 0.11
#high_val = 0.175

pymol_object = "npt_ri_t200ns"

with open(f"{BASE_DIR}residues/{name}_heat_map.pml", "w") as f:
    for i, resid in enumerate(np.arange(1, len(seq)+1)):
        f.write(f'alter resid {resid+402} and not hydrogen, b={frac_angle[i]:.8f}\n')  # {resid+402} for 1 bar

    # Set PyMOL colors
    f.write(f"set_color my_low, {low_rgb}\n")
    f.write(f"set_color my_mid, {mid_rgb}\n")
    f.write(f"set_color my_high, {high_rgb}\n")

    # Apply custom spectrum
    f.write(f'spectrum b, my_low my_mid my_high, {pymol_object}, minimum={low_val}, maximum={high_val}\n')
    #f.write(f'spectrum b, my_low my_high, {pymol_object}, minimum={low_val}, maximum={high_val}\n')

#plt.show()

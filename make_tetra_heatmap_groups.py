import re

# Function to convert a hex color (e.g., '#FF5733') to PyMOL RGB format (values scaled 0-1)
def hex_to_rgb(hex_color):
    hex_color = hex_color.lstrip('#')
    return [int(hex_color[i:i+2], 16) / 255.0 for i in (0, 2, 4)]

# Define the color endpoints
low_hex = "#0000FF"   # Blue (low values)
mid_hex = "#FFFFFF"   # White (mid values)
high_hex = "#FF0000"  # Red (high values)

low_rgb = hex_to_rgb(low_hex)
mid_rgb = hex_to_rgb(mid_hex)
high_rgb = hex_to_rgb(high_hex)

# Define the PyMOL object name (change if needed)
pymol_object = "npt_200ns"

# Input grouped data file and output PyMOL script file
grouped_filename = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_5ns/residues/tetra_frac_groupby12.txt"
output_pml = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_5ns/residues/tetra_heat_map_groupby12.pml"

# Read grouped data and store tuples: (start_residue, end_residue, average)
groups = []
with open(grouped_filename, "r") as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) != 2:
            continue  # Skip lines that don't match expected format
        group_range, avg_str = parts
        avg = float(avg_str)
        # Expecting a group_range like "F403-L406"
        try:
            start_str, end_str = group_range.split("-")
            # Extract numeric part (e.g., "403" from "F403")
            start_resid = int(re.search(r'\d+', start_str).group())
            end_resid = int(re.search(r'\d+', end_str).group())
            groups.append((start_resid, end_resid, avg))
        except Exception as e:
            print(f"Skipping line due to parsing error: {line}")
            continue

# Determine the minimum and maximum average values for the color spectrum
if groups:
    low_val = min(avg for _, _, avg in groups)
    high_val = max(avg for _, _, avg in groups)
else:
    low_val = 0.0
    high_val = 1.0

# Write the PyMOL script
with open(output_pml, "w") as f:
    # For each group, assign the group's average to every residue in the range
    for start_resid, end_resid, avg in groups:
        for resid in range(start_resid, end_resid + 1):
            f.write(f"alter resid {resid} and not hydrogen, b={avg:.8f}\n")  # {resid-402} for 3kbar
    
    # Define the custom colors in PyMOL
    f.write(f"set_color my_low, {low_rgb}\n")
    f.write(f"set_color my_mid, {mid_rgb}\n")
    f.write(f"set_color my_high, {high_rgb}\n")
    
    # Apply the color spectrum based on the B-factor values
    f.write(f'spectrum b, my_low my_mid my_high, {pymol_object}, minimum={low_val}, maximum={high_val}\n')

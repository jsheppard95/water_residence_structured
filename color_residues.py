from pymol import cmd

def color_residues_by_fraction(selection="all", data_file="combo_frac.txt"):
    """
    Colors protein residues based on water angle fractions from a data file.
    - Blue for 50-70° range
    - Pink for 100-120° range
    - White for low fractions
    """
    # Load fraction data: expected format "residue_index  f_pink  f_blue"
    fraction_data = {}
    with open(data_file) as f:
        for line in f:
            resi, f_pink, f_blue = map(float, line.strip().split())
            fraction_data[int(resi)] = (f_pink, f_blue)
    
    # Apply color per residue
    for resi, (f_pink, f_blue) in fraction_data.items():
        r = f_pink  # Pink (Red component)
        g = 1 - max(f_blue, f_pink)  # White component (reduce green for saturation)
        b = f_blue  # Blue component
        color_name = f"custom_{resi}"
        cmd.set_color(color_name, [r, g, b])  # Define PyMOL color
        cmd.color(color_name, f"resi {resi}")  # Apply to residue

cmd.extend("color_residues_by_fraction", color_residues_by_fraction)

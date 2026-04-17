def process_two_files(file1, file2, output_file):
    data1 = {}
    data2 = {}
    
    # Read file1
    with open(file1, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2:
                residue, value = parts
                data1[residue] = value
    
    # Read file2
    with open(file2, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2:
                residue, value = parts
                data2[residue] = value
    
    # Write combined output
    with open(output_file, 'w') as f:
        for residue in data1:
            if residue in data2:
                f.write(f"{residue[0]} {data1[residue]} {data2[residue]}\n")

def process_one_file(infile, outfile):
    data = {}
    # Read file1
    with open(infile, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2:
                residue, value = parts
                data[residue] = value
    # Write output file
    with open(outfile, 'w') as f:
        for residue in data:
             f.write(f"{residue[0]} {data[residue]}\n")            

def get_non_tetra(infile, outfile):
    residues = []
    tetra_fracs = []
    with open(infile, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2:
                residue, value = parts  # tetra
                residues.append(residue)
                tetra_fracs.append(float(value))
    # Write output file with non-tetra fractions
    with open(outfile, 'w') as f:
        for i, residue in enumerate(residues):
             f.write(f"{residue} {1 - tetra_fracs[i]}\n")

def get_non_tetra_heat_map(infile, outfile):
    tetra_fracs = []
    with open(infile, 'r') as fin:
        with open(outfile, 'w') as fout:
            for line in fin:
                if line.startswith(("alter", " alter")):
                    parts = line.split(" ")
                    tetra_frac = float(parts[-1].split("=")[1])
                    #tetra_fracs.append(float(tetra_frac))
                    parts[-1] = f"b={1 - tetra_frac}\n"
                    for part in parts:
                        fout.write(part + " ")
                elif line.startswith("spectrum"):
                    parts = line.split(" ")
                    min_frac = float(parts[-2].split("=")[1].strip(","))
                    max_frac = float(parts[-1].split("=")[1])
                    parts[-2] = f"minimum={1-max_frac},"  # min/max invert after 1 -
                    parts[-1] = f"maximum={1-min_frac}\n"
                    for part in parts:
                        fout.write(part + " ")
                else:
                    fout.write(line)

    # Write output file with non-tetra fractions
#    with open(outfile, 'w') as f:
#        for i, frac in enumerate(tetra_fracs):
#             f.write(f"alter resid {i+403} and not hydrogen, b={1 - frac}\n")

# Example usage
process_one_file("/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns/Analysis_200-500ns/residues/tetra_frac.txt", "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/3kbar_24.320ns_tetra_frac.txt")
process_one_file("/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns/Analysis_200-500ns/residues/150_170_Deg_frac.txt", "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/3kbar_24.320ns_150_170_Deg_frac.txt")
process_one_file("/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_24.320ns/Analysis_200-500ns/residues/icosa_frac.txt", "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/3kbar_24.320ns_icosa_frac.txt")

# process_two_files('tetra_frac_diff_clust1.txt', 'icosa_frac_diff_clust1.txt', 'diff_SM_clust1.txt')
# get_non_tetra_heat_map("water_data/tetra_heat_maps/1bar_tetra_heat_map.pml", "water_data/nontetra_heat_maps/1bar_nontetra_heat_map.pml")

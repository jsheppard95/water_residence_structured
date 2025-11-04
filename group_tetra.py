# Define the input and output file names
input_filename = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_5ns/residues/tetra_frac.txt"   # your input file
output_filename = "2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_5ns/residues/tetra_frac_groupby12.txt" # desired output file
group_size = 12

# Read and parse the data file
data = []
with open(input_filename, "r") as file:
    for line in file:
        parts = line.split()
        if len(parts) >= 2:
            identifier = parts[0]
            value = float(parts[1])
            data.append((identifier, value))

# Process the data in groups and compute averages
with open(output_filename, "w") as out:
    for i in range(0, len(data), group_size):
        group = data[i:i + group_size]
        if group:  # if group is not empty
            # Get the first and last identifiers for the group range
            start_id = group[0][0]
            end_id = group[-1][0]
            # Compute the average of the group values
            average = sum(val for _, val in group) / len(group)
            # Write the range and average to the output file
            out.write(f"{start_id}-{end_id} {average}\n")
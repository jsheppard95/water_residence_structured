import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

# Define residue sites (same ones from sites.txt)
sites = np.loadtxt("sites.txt", dtype=int)

# Adjust numbering back (if necessary)

# Initialize distance matrix
num_sites = len(sites)
distance_matrix = np.full((num_sites, num_sites), np.nan)  # Start with NaNs

# Fill the matrix with average distances
for i, res1 in enumerate(sites):
    for j, res2 in enumerate(sites):
        if i < j:  # Avoid duplicates, since d(A,B) = d(B,A)
            filename = f"3kbar_dist_out/res{res1}_res{res2}_dist.xvg"  # Convert back for filenames
            
            # Extract average distance
            with open(filename) as f:
                data = np.array([float(line.split()[1]) for line in f if not line.startswith(("#", "@"))])
                avg_distance = np.mean(data)
            
            distance_matrix[i, j] = avg_distance
            distance_matrix[j, i] = avg_distance  # Symmetric matrix

# Plot heatmap
plt.figure(figsize=(12, 10))
sns.heatmap(distance_matrix, xticklabels=sites, yticklabels=sites, cmap="viridis", annot=False, fmt=".2f", cbar_kws={'label': 'Distance (nm)'})
plt.xlabel("Residue Index")
plt.ylabel("Residue Index")
plt.title("Average Distance Heatmap (3 kbar)")
plt.tight_layout()
plt.show()

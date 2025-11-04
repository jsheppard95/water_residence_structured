"""
Script to plot relative tetrahedrality for Jalpha
and A'alpha helices only
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

############################ 1 bar ###########################################
residues_1bar = []
rel_tetra_1bar = []

# Read in tetra data
with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust1/residues/tetra_frac.txt") as f:
    for line in f:
        data = line.split(" ")
        residues_1bar.append(data[0])
        rel_tetra_1bar.append(float(data[1]))


# Plot bb relative tetrahedrality for Jalpha and A'alpha
plt.figure(figsize=(14,6))
plt.bar(residues_1bar,rel_tetra_1bar)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('3 kbar 31.086ns - Relative tetrahedrality of water around heavy atoms',fontsize=20)
plt.xticks(fontsize=8)

# Swarm Plot with Seaborn
# tetra_df = pd.DataFrame({"residue_number": residues, "tetrahedrality": rel_tetra})
# plt.figure(figsize=(15,6))
# sns.swarmplot(x="residue_number", y="tetrahedrality", data=tetra_df, size=4)
# # Enhance readability
# plt.xticks(rotation=90)
# plt.xlabel("Residue Number")
# plt.ylabel("Tetrahedrality")
# plt.title("Tetrahedrality Distribution Across Residues")
# plt.tight_layout()

# Define secondary structure ranges
secondary_structures = {
    "A'alpha": range(407, 411),
    "Abeta": range(415, 419),
    "Bbeta": range(427, 431),
    "Calpha": range(432, 439),
    "Dalpha": range(442, 445),
    "Ealpha": range(451, 454),
    "Falpha": range(460, 473),
    "Gbeta": range(476, 484),
    "Hbeta": range(489, 501),
    "Ibeta": range(506, 517),
    "Jalpha": range(522, 545),
}

# Map each residue number to its secondary structure
def get_secondary_structure(residue):
    for structure, residues in secondary_structures.items():
        if residue in residues:
            return structure
    return "Other"  # Default to "Other" if not found in any range

data_1bar = {
    'residue_number': residues_1bar,
    'tetrahedrality': rel_tetra_1bar,
    'secondary_structure': [get_secondary_structure(int(r[1:])) for r in residues_1bar]
}

df_1bar = pd.DataFrame(data_1bar)

# Display the first few rows
print(df_1bar.head())

plt.figure(figsize=(12, 6))
sns.violinplot(x='secondary_structure', y='tetrahedrality', data=df_1bar, scale='count', inner='box')

# Overlay individual points using swarmplot
sns.swarmplot(
    x='secondary_structure',
    y='tetrahedrality',
    data=df_1bar,
    color='black',  # Color of the points
    size=3          # Size of the points
)

plt.xticks(rotation=45)  # Rotate labels if necessary
plt.xlabel("Secondary Structure")
plt.ylabel("tetrahedrality")
plt.title("Tetrahedrality by Secondary Structure (3 kbar 31.086ns)")


############################ 3 kbar ###########################################
residues_3kbar = []
rel_tetra_3kbar = []

# Read in tetra data
with open("2V1A_Unfold_Solvate/sim-3kbar/full_trajec/clust2/residues/tetra_frac.txt") as f:
    for line in f:
        data = line.split(" ")
        residues_3kbar.append(data[0])
        rel_tetra_3kbar.append(float(data[1]))


# Plot bb relative tetrahedrality for Jalpha and A'alpha
plt.figure(figsize=(14,6))
plt.bar(residues_3kbar,rel_tetra_3kbar)
plt.ylabel('Relative tetrahedrality',fontsize=15)
plt.title('3 kbar 136ns - Relative tetrahedrality of water around heavy atoms',fontsize=20)
plt.xticks(fontsize=8)

data_3kbar = {
    'residue_number': residues_3kbar,
    'tetrahedrality': rel_tetra_3kbar,
    'secondary_structure': [get_secondary_structure(int(r[1:])) for r in residues_3kbar]
}

df_3kbar = pd.DataFrame(data_3kbar)

# Display the first few rows
print(df_3kbar.head())

plt.figure(figsize=(12, 6))
sns.violinplot(x='secondary_structure', y='tetrahedrality', data=df_3kbar, scale='count', inner='box')

# Overlay individual points using swarmplot
sns.swarmplot(
    x='secondary_structure',
    y='tetrahedrality',
    data=df_3kbar,
    color='black',  # Color of the points
    size=3          # Size of the points
)

plt.xticks(rotation=45)  # Rotate labels if necessary
plt.xlabel("Secondary Structure")
plt.ylabel("Tetrahedrality")
plt.title("Tetrahedrality by Secondary Structure (3 kbar)")


# Combine 1 bar and 3 kbar data for split violin plot
# Example: Two datasets
df_3kbar['pressure'] = '3 kbar 136ns'  # Add a column to indicate pressure
df_1bar['pressure'] = '3 kbar 31.086ns'   # Add a column to indicate pressure
#df_combined = pd.concat([df_3kbar, df_1bar])
df_combined = pd.concat([df_1bar, df_3kbar])
print(df_combined.head())
print(df_combined.tail())

# Create the violin plot with hue
plt.figure(figsize=(14, 7))
sns.violinplot(
    x='secondary_structure',
    y='tetrahedrality',
    hue='pressure',  # Differentiate by pressure
    data=df_combined,
    scale='width',   # Scale violins to the same width
    inner='box',     # Show boxplot inside the violin
    bw=0.2,          # Bandwidth for smoother violins
    split=True       # Split the violins for better comparison
)

sns.swarmplot(
    x='secondary_structure',
    y='tetrahedrality',
    hue='pressure',  # Differentiate by pressure (automatic coloring)
    data=df_combined,
    dodge=True,      # Separate points by hue
    size=4,          # Size of the points
    alpha=0.8        # Transparency
)

# Fix legend to avoid duplication
handles, labels = plt.gca().get_legend_handles_labels()
plt.legend(handles[:2], labels[:2], title='Pressure')
# Add labels and title
plt.xticks(rotation=45)
plt.xlabel("Secondary Structure")
plt.ylabel("Tetrahedrality")
plt.title("Tetrahedrality Comparison by Secondary Structure (3 kbar 31.086ns vs 3 kbar)")
plt.legend(title='Pressure')

# Group the data by secondary structure and pressure, then calculate the mean
avg_tetrahedrality = df_combined.groupby(['secondary_structure', 'pressure'], as_index=False)['tetrahedrality'].mean()

# Create the bar plot
plt.figure(figsize=(10, 6))
sns.barplot(
    x='secondary_structure',
    y='tetrahedrality',
    hue='pressure',  # Differentiate by pressure
    data=avg_tetrahedrality,
    palette='Set2'   # Choose a nice color palette
)

# Add labels and title
plt.xticks(rotation=45)
plt.xlabel("Secondary Structure")
plt.ylabel("Average Tetrahedrality")
plt.title("Average Tetrahedrality by Secondary Structure (3 kbar 31.086ns vs 3 kbar)")
plt.legend(title="Pressure")
plt.tight_layout()


# Step 1: Remove outliers based on 1.5 * IQR rule
def remove_outliers(group):
    q1 = group['tetrahedrality'].quantile(0.25)  # First quartile
    q3 = group['tetrahedrality'].quantile(0.75)  # Third quartile
    iqr = q3 - q1                               # Interquartile range
    lower_bound = q1 - 1.5 * iqr                # Lower bound
    upper_bound = q3 + 1.5 * iqr                # Upper bound
    # Filter out values outside the bounds
    return group[(group['tetrahedrality'] >= lower_bound) & (group['tetrahedrality'] <= upper_bound)]

# Apply outlier removal within each secondary structure and pressure group
df_no_outliers = df_combined.groupby(['secondary_structure', 'pressure'], group_keys=False).apply(remove_outliers)

# Step 2: Calculate the mean tetrahedrality for each group (after outlier removal)
avg_tetrahedrality_cleaned = df_no_outliers.groupby(['secondary_structure', 'pressure'], as_index=False)['tetrahedrality'].mean()

# Step 3: Create the bar plot
plt.figure(figsize=(10, 6))
sns.barplot(
    x='secondary_structure',
    y='tetrahedrality',
    hue='pressure',  # Differentiate by pressure
    data=avg_tetrahedrality_cleaned,
    palette='Set2'   # Choose a nice color palette
)

# Add labels and title
plt.xticks(rotation=45)
plt.xlabel("Secondary Structure")
plt.ylabel("Average Tetrahedrality")
plt.title("Average Tetrahedrality by Secondary Structure (Outliers Removed)")
plt.legend(title="Pressure")
plt.tight_layout()

# Step 1: Extract the numeric part of the residue number
df_combined['residue_number_numeric'] = df_combined['residue_number'].str[1:].astype(int)

# Step 2: Adjust the residue group logic to start at the actual first residue (403)
df_combined['residue_group'] = ((df_combined['residue_number_numeric'] - 403) // 12)  # Bins of 12 residues starting from 403
df_combined['residue_group'] = df_combined['residue_group'].apply(
    lambda x: f"{x * 12 + 403}-{x * 12 + 414}"  # Correctly label each bin
)

# Step 3: Create the split violin plot
plt.figure(figsize=(14, 7))
sns.violinplot(
    x='residue_group',
    y='tetrahedrality',
    hue='pressure',  # Differentiate by pressure
    data=df_combined,
    scale='width',
    inner='box',
    bw=0.2,
    split=True,
    palette='Set2'  # Choose a nice color palette
)

# Add labels and title
plt.xticks(rotation=45)
plt.xlabel("Residue Group (12 Residues)")
plt.ylabel("Tetrahedrality")
plt.title("Tetrahedrality Distribution by Residue Group (3 kbar 31.086ns vs 3 kbar)")
plt.legend(title="Pressure")
plt.tight_layout()
plt.show()


plt.show()

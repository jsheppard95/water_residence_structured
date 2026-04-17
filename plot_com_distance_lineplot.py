#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 30 18:05:00 2025

@author: shinymaity
"""
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from matplotlib.patches import Patch

plt.style.use('seaborn-ticks')

plt.rcParams['axes.linewidth'] = 3
plt.rcParams['xtick.major.width'] = 1
plt.rcParams['ytick.major.width'] = 1
plt.rcParams['xtick.major.size'] = 8
plt.rcParams['ytick.major.size'] = 8
plt.rcParams['xtick.direction'] = 'out'
plt.rcParams['ytick.direction'] = 'out'
plt.rcParams['axes.labelweight'] = 'medium'
plt.rcParams['font.weight'] = 'medium'
plt.rcParams['font.family'] = 'DejaVu Sans'

# Load data
# Reference 1 bar data
file_path_ref = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-1bar/Analysis_200-500ns/avg_distances_COM_orig.txt"
df_ref = pd.read_csv(file_path_ref, delim_whitespace=True, header=None, names=["Category", "Value1", "Value2"])
df_ref = df_ref.iloc[0:145]
print(df_ref)

file_path = "/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_200.000ns/Analysis_200-500ns/avg_distances_COM_orig.txt"
df = pd.read_csv(file_path, delim_whitespace=True, header=None, names=["Category", "Value1", "Value2"])
df = df.iloc[0:145]
print(df)

df_percent_change = (df["Value1"] - df_ref["Value1"]) / df_ref["Value1"] * 100

x_spacing = 2
x = np.arange(len(df)) * x_spacing

# Define thresholds
#high_threshold = 0.320428232
#low_threshold = 0.106809411

#high_threshold = mean_value + mean_value*0.5
#low_threshold = mean_value - mean_value*0.5

# Identify scatter points
#high_points = df["Value1"] > high_threshold
#low_points = df["Value1"] < low_threshold

#low_residues = df["Category"][low_points].tolist()
#high_residues = df["Category"][high_points].tolist()
#print(low_residues)
#print(high_residues)

# Your custom list of residues to highlight
#highlight_residues = ['V416', 'T418', 'L496', 'I510', 'A536']  # replace with any you want
#highlight_residues = ['I510', 'G511', 'A536']

# Boolean mask for selected residues
#selected_points = df["Category"].isin(highlight_residues)

# Plotting
plt.figure(figsize=(11.5, 8))

# Line for values between thresholds
plt.plot(x, df_percent_change, color='#8D9F9B', linewidth=8, alpha=1, label="Distance from COM")

# Scatter for high wrap
#plt.scatter(x[high_points], df["Value1"][high_points], color='#0080FE', label='', zorder=5, s=150)

# Scatter for low wrap
#plt.scatter(x[low_points], df["Value1"][low_points], color='#0080FE', label='', zorder=5, s=150)

# Highlight only selected residues
#plt.scatter(x[selected_points], df["Value1"][selected_points], color='#0080FE', s=400, zorder=5, label='')

# Optional: mean line
#plt.axhline(mean_value, color='gray', linestyle='--', linewidth=2, label=f'Mean = {mean_value:.3f}')

# Axis styling
# Get xtick positions and labels based on region centers


plt.ylabel("Change in Distance (%)", fontsize=38)
plt.yticks(np.arange(0, 230, step=50), fontsize=32)
plt.ylim([-65, 230])
plt.xlim([-6, 290])
plt.tick_params(direction='out', length=15, width=5)
#plt.gca().get_xaxis().set_visible(False)  # This mutes the x-axis
#plt.gca().spines['right'].set_color('#0080FE')  # This sets the y-axis line color
#plt.gca().spines['right'].set_linewidth(5)    # Set y-axis line thickness
#plt.gca().get_yaxis().set_visible(False)  # This mutes the x-axis

#plt.gca().yaxis.tick_right()                # Move tick marks to right
#plt.gca().yaxis.set_label_position("right") # Move y-axis label to right
#plt.yticks(fontsize=24)

# Legend
plt.legend(fontsize=36, frameon=False, handlelength=1.6, handletextpad=0.4, loc='upper left')

plt.tight_layout()

# Region annotation setup
region_labels = ["A'α", "Aβ", "Bβ", "Cα", "Dα", "Eα", "Fα", "Gβ", "Hβ", "Iβ", "Jα"]
region_residues = [
    ("T407", "I411"), ("F415", "T418"), ("I427", "A430"), ("D432", "E439"),
    ("S441", "L446"), ("N449", "Q454"), ("D459", "N472"), ("V476", "Y483"),
    ("K489", "R500"), ("V506", "G516"), ("R521", "K544")
]

def draw_regions(region_residues, region_labels, x_vals, residue_labels, y_max):
    line_y = -48
    text_y = -45
    for label, (start_res, end_res) in zip(region_labels, region_residues):
        if start_res in residue_labels and end_res in residue_labels:
            start_idx = residue_labels.index(start_res)
            end_idx = residue_labels.index(end_res)
            x_start = x_vals[start_idx]
            x_end = x_vals[end_idx]
            x_center = (x_start + x_end) / 2
            plt.hlines(y=line_y, xmin=x_start, xmax=x_end, colors='black', linewidth=3)
            #plt.text(x_center, text_y, label, ha='center', va='top', fontsize=18, fontweight="heavy")
        else:
            print(f"❗ Skipped {label}: {start_res} or {end_res} not in residue_labels")

draw_regions(region_residues, region_labels, x, df["Category"].tolist(), y_max=0.3)

# Get xtick positions and labels based on region centers
xtick_positions = []
for (start_res, end_res) in region_residues:
    residue_labels = df["Category"].tolist()
    if start_res in residue_labels and end_res in residue_labels:
        start_idx = residue_labels.index(start_res)
        end_idx = residue_labels.index(end_res)
        x_start = x[start_idx]
        x_end = x[end_idx]
        x_center = (x_start + x_end) / 2
        xtick_positions.append(x_center)
    else:
        print(f"❗ Skipped tick: {start_res} or {end_res} not in residue_labels")

# Apply ticks
plt.xticks(ticks=xtick_positions, labels=region_labels, rotation=90, fontsize=28, fontweight="bold")


# Save (optional)
plt.savefig('/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/results/com_distance_lineplots/200ns_com_percent_diff_1bar.svg', transparent=True, format='svg', dpi=1200, bbox_inches='tight')
plt.show()


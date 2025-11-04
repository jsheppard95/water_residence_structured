#!/bin/bash

# Input files
PDB="2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_200ns/npt_prot_200ns.pdb"
XTC="2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_200ns/npt_pbc_prot_200-500ns.xtc"
SITES_FILE="sites_406-537_510-536.txt"

# Read the sites into an array and adjust numbering
mapfile -t sites < "$SITES_FILE"

# Convert site numbers to match the PDB numbering
for i in "${!sites[@]}"; do
    original_sites[i]="${sites[i]}"
    sites[i]=$(( sites[i] - 402 ))
done

# Loop through all unique residue pairs
for ((i=0; i<${#sites[@]}; i++)); do
    for ((j=i+1; j<${#sites[@]}; j++)); do
        res1="${sites[i]}"
        res2="${sites[j]}"

        original_res1="${original_sites[i]}"  # Original numbering for output naming
        original_res2="${original_sites[j]}"
        
        echo "Processing pair: Residue $res1 - Residue $res2"

        # Generate index file for CA atoms of both residues
        #echo -e "del 10\na CA & r $res1\na CA & r $res2" | gmx_mpi make_ndx -f "$PDB" -o index.ndx
        echo -e "del 10\nri $res1 & 3 | ri $res2 & 3\nq" | gmx_mpi make_ndx -f "$PDB" -o index.ndx  # Group 3 = Ca atoms
        # Run gmx distance
        OUTFILE="sachpts_dist_out/3kbar200ns/res${original_res1}_res${original_res2}_dist.xvg"
        echo "10" | gmx_mpi distance -f "$XTC" -s "$PDB" -n index.ndx -oall "$OUTFILE"
        # Clean up old index file
        rm \#index.ndx.*
    done
done


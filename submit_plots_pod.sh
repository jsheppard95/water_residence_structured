#!/bin/bash -l
#SBATCH -J 2v1a3kbar55.740ns150-170Plots         # Job name
#SBATCH -p batch
#SBATCH -o /home/jsheppard/research/aslov2/sim-3kbar_55.740ns/Analysis_200-500ns/output.o%j                  # stdout output file
#SBATCH -e /home/jsheppard/research/aslov2/sim-3kbar_55.740ns/Analysis_200-500ns/error.e%j                   # stderr error file
#SBATCH -N 1                           # Total # of nodes (1 for serial)
#SBATCH -n 1                          # Total # of mpi tasks
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH -t 12:00:00                    # Run time (hh:mm:ss)
#SBATCH --mail-user=sheppard@ucsb.edu
#SBATCH --mail-type=all                # Send email at job start and job end

# Other commands follow #SBATCH directives...
module list
pwd
date
conda activate MDanalysis

export MPLBACKEND=Agg

srun python -u 3body_residue_plots.py

#!/bin/bash -l

#SBATCH -A mca05s027
#SBATCH -p shared
#SBATCH -J 2v1a3kbar0.030nsWaterStructResidues         # Job name
#SBATCH -o ./2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_0.030ns/output.o%j                  # stdout output file
#SBATCH -e ./2V1A_Unfold_Solvate/sim-3kbar/full_trajec/sasar_chpts/2v1a-MD_0.030ns/error.e%j                   # stderr error file
#SBATCH -N 1                           # Total # of nodes (1 for serial)
#SBATCH -n 16                          # Total # of mpi tasks
#SBATCH -t 36:00:00                    # Run time (hh:mm:ss)
#SBATCH --mail-user=sheppard@ucsb.edu
#SBATCH --mail-type=all                # Send email at job start and job end

# Other commands follow #SBATCH directives...
module load conda
module list
pwd
date
conda activate MDanalysis

for i in $(seq 1 144);
do
    srun --ntasks 1 --exclusive -c 1 python 3body_residues.py $i &
done

wait

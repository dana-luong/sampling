#!/bin/bash
#SBATCH --partition normal
#SBATCH --job-name=sample_conv
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

# Per-subject convergence diagnostics. Optional arguments, in order:
#   sbatch submitJob_sample_conv.sh [sample_dir] [id_file] [output_dir]
# Defaults: personalized recon2608 models, all subject IDs, <sample_dir>/convergence

module load R

srun -u Rscript /gs/gsfs0/users/dluong/ctx/scripts/sampling/sampling_convergence.r "$@"

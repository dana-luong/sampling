#!/bin/bash
#SBATCH --partition quick
#SBATCH --job-name=plot_convergence
#SBATCH --time=4:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

# Supplemental convergence figure: biomass traces and ACF across models (plot_convergence.py).
# Default sets: personalized and group recon2608 models (a set without sample files is skipped).
# Output: ctx/results/sampling_convergence/. Extra arguments go to the script, e.g.
#   sbatch submitJob_plot_convergence.sh --set Personalized=<dir> --set Group=<dir>

set -eo pipefail
source ~/.bashrc
while [[ -n "${CONDA_DEFAULT_ENV:-}" ]]; do conda deactivate 2>/dev/null || break; done
conda activate cobra-env-new
set -u

cd /gs/gsfs0/users/dluong/ctx/scripts/sampling
srun -u python plot_convergence.py --workers "${SLURM_CPUS_PER_TASK:-8}" "$@"

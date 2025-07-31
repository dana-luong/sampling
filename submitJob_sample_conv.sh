#!/bin/bash
#SBATCH --partition normal
#SBATCH --job-name=sample_conv
#SBATCH --time=48:00:00
#SBATCH --ntasks=6
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=20gb

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

module load R

group_names=('w_cac0' 'w_cac400' 'aa_cac0' 'aa_cac400' 'his_cac0' 'his_cac400')
MODEL_VERSION="models_071425_binary_rich"

for group in "${group_names[@]}"
do
  echo "Running for group: $group"
  srun --ntasks=1 --cpus-per-task=2 --mem=40G -u Rscript /gs/gsfs0/users/dluong/ctx/scripts/sampling/sampling_convergence.r "$group" "$MODEL_VERSION" &
done

wait 

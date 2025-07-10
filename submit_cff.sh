#!/bin/bash
#SBATCH --partition=normal
#SBATCH --time=04:00:00
#SBATCH --mem=128GB
#SBATCH --cpus-per-task=50
#SBATCH --ntasks=1
#SBATCH --job-name nci_cff 
#SBATCH --output /gs/gsfs0/users/jusepulved/modeling/sampling/logs/%x.%J.out
#SBATCH --error /gs/gsfs0/users/jusepulved/modeling/sampling/logs/%x.%J.err

cd /gs/gsfs0/users/jusepulved/modeling/sampling

module load git
module load matlab

matlab -nodisplay -nosplash -r "cff_correct '250617_NCI_serumMedia_1e4.csv' '25.06.11.mr_NCI_serumMedia.mat' '/gs/gsfs0/users/jusepulved/modeling/Brain/' '250708_cff_NCI_serumMedia'"

#!/bin/bash
#SBATCH --partition normal
#SBATCH --job-name=sample_thin_his_cac400
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=20gb
#SBATCH --array=1-15

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

module load matlab/R2024a-Update6
module load gurobi/11.03 
module unload git

# Set the group to generate models for
GROUP_NAME="his_cac400"
MODEL_VERSION="models_071425_binary_rich"

# End the batch if the slurm array ID exceeds the number of subject IDs in the list
ID_FILE="/gs/gsfs0/users/dluong/ctx/data/mesa/${GROUP_NAME}_subject_ids.txt"
# Count the number of lines (subjects)
NUM_SUBJECTS=$(wc -l < "$ID_FILE")
# Check if SLURM_ARRAY_TASK_ID exceeds number of subjects
if [ "$SLURM_ARRAY_TASK_ID" -gt "$NUM_SUBJECTS" ]; then
    echo "SLURM_ARRAY_TASK_ID (${SLURM_ARRAY_TASK_ID}) exceeds number of subjects ($NUM_SUBJECTS). Exiting."
    exit 0
fi

# Proceed with extracting the subject ID
SUBJ_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$ID_FILE")

srun -u matlab -nodisplay -nosplash -r \
        "SUBJECT_ID = '$SUBJ_ID'; GROUP_NAME = '$GROUP_NAME'; MODEL_VERSION = '$MODEL_VERSION'; \
        run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sample_ctx_mesa.mlx'); \
        quit;" 



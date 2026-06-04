#!/bin/bash
#SBATCH --partition normal
#SBATCH --job-name=sample_ind
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=20gb
#SBATCH --array=1-400%5

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

module load matlab/R2024a-Update6
module unload git

#MOSEK
# export MOSEK_PATH="/gs/gsfs0/users/dluong/tools/mosek/11.0/toolbox/r2019b"
# export MOSEKLM_LICENSE_FILE="/gs/gsfs0/users/dluong/tools/mosek/mosek.lic"

# Set the group to generate models for
MODEL_DIR='/gs/gsfs0/users/dluong/ctx/models/mesa/model_032726_batchcorrect'
SAMPLE_DIR="/gs/gsfs0/users/dluong/ctx/samples/mesa/model_032726_batchcorrect"

# End the batch if the slurm array ID exceeds the number of subject IDs in the list
ID_FILE="/gs/gsfs0/users/dluong/ctx/data/mesa/ids/all_subject_ids.txt"
# Count the number of lines (subjects)
NUM_SUBJECTS=$(wc -l < "$ID_FILE")
# Check if SLURM_ARRAY_TASK_ID exceeds number of subjects
if [ "$SLURM_ARRAY_TASK_ID" -gt "$NUM_SUBJECTS" ]; then
    echo "SLURM_ARRAY_TASK_ID (${SLURM_ARRAY_TASK_ID}) exceeds number of subjects ($NUM_SUBJECTS). Exiting."
    exit 0
fi

# Proceed with extracting the subject ID
SUBJ_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$ID_FILE")
MODEL_FILE="$MODEL_DIR/${SUBJ_ID}.mat"
if [ ! -f "$MODEL_FILE" ]; then
    echo "Model file not found: $MODEL_FILE. Exiting."
    exit 0
fi

srun -u matlab -nodisplay -nosplash -r \
        "SUBJECT_ID = '$SUBJ_ID'; \
        MODEL_DIR = '$MODEL_DIR'; \
        SAMPLE_DIR = '$SAMPLE_DIR'; \
        run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sample_ctx_mesa_ind.mlx'); \
        quit;" 



#!/bin/bash

#SBATCH --partition unlimited
#SBATCH --job-name=sample_ind
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=12gb
#SBATCH --array=0-399%20

#SBATCH --output=jobs/%A_%a_%x.out
#SBATCH --error=jobs/%A_%a_%x.err

#MOSEK
# export MOSEK_PATH="/gs/gsfs0/users/dluong/tools/mosek/11.0/toolbox/r2019b"
# export MOSEKLM_LICENSE_FILE="/gs/gsfs0/users/dluong/tools/mosek/mosek.lic"

source ~/.bashrc
module unload matlab 2>/dev/null   # ~/.bashrc loads the default MATLAB; samples use R2024a
module load matlab/R2024a
module load gurobi/11.03 
export GRB_LICENSE_FILE="/gs/gsfs0/users/dluong/gurobi.lic"

# Set the group to generate models for
MODEL_DIR='/gs/gsfs0/users/dluong/ctx/models/mesa/models_recon2608_atptmfix_ind'
SAMPLE_DIR="/gs/gsfs0/users/dluong/ctx/samples/mesa/media_constrained_80/models_recon2608_atptmfix_ind"

# One task per line of ID_FILE (400 subjects). A task exits at once if the subject's CFF samples
# exist, so resubmitting the full array only redoes unfinished subjects.
# If a job dies, delete that subject's sample files before resubmitting.
ID_FILE="/gs/gsfs0/users/dluong/ctx/data/mesa/ids/all_subject_ids.txt"

mkdir -p "$SAMPLE_DIR"

if [ ! -f "$ID_FILE" ]; then
    echo "ID file not found: $ID_FILE"
    exit 1
fi

cd "$SLURM_SUBMIT_DIR"

mapfile -t SUBJECT_IDS < "$ID_FILE"
TASK_ID=${SLURM_ARRAY_TASK_ID:-0}
if [[ "$TASK_ID" -lt 0 || "$TASK_ID" -ge ${#SUBJECT_IDS[@]} ]]; then
    echo "Invalid SLURM_ARRAY_TASK_ID: $TASK_ID" >&2
    exit 2
fi

SUBJ_ID="${SUBJECT_IDS[$TASK_ID]}"
MODEL_FILE="$MODEL_DIR/${SUBJ_ID}.mat"
if [ ! -f "$MODEL_FILE" ]; then
    echo "Model file not found: $MODEL_FILE. Skipping subject $SUBJ_ID."
    exit 0
fi

SAMPLE_FILE="$SAMPLE_DIR/cff_corrected_${SUBJ_ID}_samples.csv"
if [ -f "$SAMPLE_FILE" ]; then
    echo "Sample file already exists: $SAMPLE_FILE. Skipping subject $SUBJ_ID."
    exit 0
fi

echo "Starting job for subject $SUBJ_ID with model $MODEL_FILE and sample output $SAMPLE_FILE"
srun -u matlab -batch \
    "SUBJECT_ID='$SUBJ_ID'; MODEL_DIR='$MODEL_DIR'; SAMPLE_DIR='$SAMPLE_DIR'; run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sample_ctx_mesa_ind.m');"

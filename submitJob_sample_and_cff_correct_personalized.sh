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

# Set the directory containing models to sample from and directory to save samples to
GROUP_NAME="his_cac400"
MODEL_VERSION="models_071425_binary_rich"
MODEL_DIR="/gs/gsfs0/users/dluong/ctx/models/mesa/$MODEL_VERSION/ind/$GROUP_NAME"
SAMPLE_DIR="/gs/gsfs0/users/dluong/ctx/samples/mesa/$MODEL_VERSION/ind/$GROUP_NAME"
NSTEPSPERPOINT=2000
MEDIA_FILE='/gs/gsfs0/users/dluong/ctx/data/mesa/media/binary_rich_media.csv'
COBRATOOLBOX_DIR='/gs/gsfs0/users/dluong/cobratoolbox/'

# Read in subject IDs from file, with each subject ID separated by a newline
ID_FILE="/gs/gsfs0/users/dluong/ctx/data/mesa/${GROUP_NAME}_subject_ids.txt"
# Count the number of lines (subjects)
NUM_SUBJECTS=$(wc -l < "$ID_FILE")
# Check if SLURM_ARRAY_TASK_ID exceeds number of subjects
# end the batch if the slurm array ID exceeds the number of subject IDs in the list
if [ "$SLURM_ARRAY_TASK_ID" -gt "$NUM_SUBJECTS" ]; then
    echo "SLURM_ARRAY_TASK_ID (${SLURM_ARRAY_TASK_ID}) exceeds number of subjects ($NUM_SUBJECTS). Exiting."
    exit 0
fi

# Proceed with extracting the subject ID
SUBJ_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$ID_FILE")

srun -u matlab -nodisplay -nosplash -r \
        "MODEL_NAME = '$SUBJ_ID'; MODEL_DIR = '$MODEL_DIR'; SAMPLE_DIR = '$SAMPLE_DIR'; \
        NSTEPSPERPOINT=$NSTEPSPERPOINT; MEDIA_FILE = $MEDIA_FILE; COBRATOOLBOX_DIR=$COBRATOOLBOX_DIR; \
        run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sample_ctx_mesa.mlx'); \
        quit;" 



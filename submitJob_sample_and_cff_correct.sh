#!/bin/bash
#SBATCH --partition unlimited
#SBATCH --job-name=sample_array
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=20gb
#SBATCH --array=1-50

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

module load matlab/R2024a-Update6
module load gurobi/11.03 
module unload git

group_names=('w_cac0' 'w_cac400' 'aa_cac0' 'aa_cac400' 'his_cac0' 'his_cac400')
MODEL_VERSION="models_071425_binary_rich"
NSTEPSPERPOINT=2000

for GROUP_NAME in "${group_names[@]}"
    do
    MODEL_DIR="/gs/gsfs0/users/dluong/ctx/models/mesa/${MODEL_VERSION}/ind/${GROUP_NAME}"
    SAMPLE_DIR="/gs/gsfs0/users/dluong/ctx/samples/mesa/${MODEL_VERSION}/ind/${GROUP_NAME}_thin${NSTEPSPERPOINT}_minmedia"
    mkdir -p $SAMPLE_DIR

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

    srun --job-name="sample_cff_correct_${GROUP_NAME}_${SUBJ_ID}" -u matlab -nodisplay -nosplash -r \
            "SUBJECT_ID='$SUBJ_ID'; modelDir='$MODEL_DIR' ; sampleDir='$SAMPLE_DIR'; NSTEPSPERPOINT=$NSTEPSPERPOINT; \
            run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sampling/sample_ctx_and_cff_correct.mlx'); \
            quit;" 
done


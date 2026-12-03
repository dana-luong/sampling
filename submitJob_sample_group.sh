#!/bin/bash
#SBATCH --partition normal
#SBATCH --job-name=sample_mesa_group
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=20gb
#SBATCH --array=0-23%8

#SBATCH --output=jobs/%A_%a_%x.out
#SBATCH --error=jobs/%A_%a_%x.err

source ~/.bashrc
module unload matlab 2>/dev/null   # ~/.bashrc loads the default MATLAB; samples use R2024a
module load matlab/R2024a
module load gurobi/11.03 
export GRB_LICENSE_FILE="/gs/gsfs0/users/dluong/gurobi.lic"

MODEL_DIR="${MODEL_DIR:-/gs/gsfs0/users/dluong/ctx/models/mesa/models_recon2608_atptmfix_group_v2}"
OUTPUT_DIR="${OUTPUT_DIR:-/gs/gsfs0/users/dluong/ctx/samples/mesa/media_constrained_80/models_recon2608_atptmfix_group_v2}"

# Specify thinning factor, increase this number if your samples are not converging
NSTEPSPERPOINT=2000;
# Specify percent of optimum biomass to restrict samples to
OPT_BIOMASS_PERCENT=80;

mapfile -t MODEL_FILES < <(find "$MODEL_DIR" -maxdepth 1 -type f -name '*.mat' | sort)

if [[ ${#MODEL_FILES[@]} -eq 0 ]]; then
        echo "No model files found in ${MODEL_DIR}" >&2
        exit 1
fi

TASK_ID=${SLURM_ARRAY_TASK_ID:-0}
if [[ "$TASK_ID" -lt 0 || "$TASK_ID" -ge ${#MODEL_FILES[@]} ]]; then
        echo "Invalid SLURM_ARRAY_TASK_ID: $TASK_ID" >&2
        exit 2
fi

MODEL_FILE="${MODEL_FILES[$TASK_ID]}"

if [[ ! -f "$MODEL_FILE" ]]; then
        echo "Missing model file: $MODEL_FILE" >&2
        exit 0
fi

mkdir -p "$OUTPUT_DIR"

echo "### Running sampling for $MODEL_FILE ###"
srun -u matlab -nodisplay -nosplash -r \
        "MODEL_FILE='$MODEL_FILE'; \
        OUTPUT_DIR = '$OUTPUT_DIR'; \
        NSTEPSPERPOINT = $NSTEPSPERPOINT; \
        OPT_BIOMASS_PERCENT = $OPT_BIOMASS_PERCENT; \
        run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sample_ctx_mesa_group.m'); \
        quit;" 



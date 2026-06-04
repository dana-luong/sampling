#!/bin/bash
#SBATCH --partition normal
#SBATCH --job-name=sample_mesa_group
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=20gb

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

module load matlab/R2024a-Update6
module load gurobi/11.03 
module unload git

MODEL_FILE='/gs/gsfs0/users/dluong/ctx/models/mesa/models_121125/cacgt0.mat'
# Specify thinning factor, increase this number if your samples are not converging
NSTEPSPERPOINT=1000;
# Specify percent of optimum biomass to restrict samples to
OPT_BIOMASS_PERCENT=95;

# Specify directory to save samples files to
# NOTE: make sure to include the backslash at the end of the filepath
OUTPUT_DIR="/gs/gsfs0/users/dluong/ctx/samples/mesa/models_121125/"

echo "### Running sampling for $MODEL_FILE ###"
srun -u matlab -nodisplay -nosplash -r \
        "MODEL_FILE='$MODEL_FILE'; \
        OUTPUT_DIR = '$OUTPUT_DIR'; \
        NSTEPSPERPOINT = $NSTEPSPERPOINT; \
        OPT_BIOMASS_PERCENT = $OPT_BIOMASS_PERCENT; \
        run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sample_ctx_mesa_group.mlx'); \
        quit;" 



#!/bin/bash
#SBATCH --partition normal
#SBATCH --job-name=sample               
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=20gb
#SBATCH --array=0-1                    # TODO: set to the number of models you are sampling

#SBATCH --output=jobs/%j_%x.out
#SBATCH --error=jobs/%j_%x.err

module load matlab/R2024a-Update6
module load gurobi/11.03 
module unload git

# Set the directory containing models to sample from
MODEL_VERSION="models_071425_binary_rich"
MODEL_DIR="/gs/gsfs0/users/dluong/ctx/models/mesa/$MODEL_VERSION/group/"
SAMPLE_DIR="/gs/gsfs0/users/dluong/ctx/samples/mesa/$MODEL_VERSION/group/"
NSTEPSPERPOINT=2000
MEDIA_FILE='/gs/gsfs0/users/dluong/ctx/data/mesa/media/binary_rich_media.csv'
COBRATOOLBOX_DIR='/gs/gsfs0/users/dluong/cobratoolbox/'

# Specify prefixes of models, also used for saving samples to sample directory
MODEL_NAMES=('fixed_cac0' 'fixed_cac400')
MODEL_NAME=${MODEL_NAMES[$SLURM_ARRAY_TASK_ID]}

echo "----- Starting array job for ${MODEL_NAME} -----"

srun -u matlab -nodisplay -nosplash -r \
        "MODEL_NAME = '$MODEL_NAME'; MODEL_DIR = '$MODEL_DIR'; SAMPLE_DIR = '$SAMPLE_DIR'; \
        NSTEPSPERPOINT=$NSTEPSPERPOINT; MEDIA_FILE = '$MEDIA_FILE'; COBRATOOLBOX_DIR = '$COBRATOOLBOX_DIR'; \
        run('/gs/gsfs0/users/dluong/ctx/scripts/sampling/sampling/sample_ctx_and_cff_correct.mlx'); \
        quit;" 



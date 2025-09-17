#!/bin/bash
# #SBATCH --partition=large-mem
#SBATCH --partition=normal
#SBATCH --time=48:00:00
#SBATCH --mem=128GB
#SBATCH --array=1-1000
# #SBATCH --array=1-5
#SBATCH --ntasks-per-node=1
#SBATCH --job-name cff_ctl 
#SBATCH --output /gs/gsfs0/users/jusepulved/modeling/sampling/logs/%x.%J.out
#SBATCH --error /gs/gsfs0/users/jusepulved/modeling/sampling/logs/%x.%J.err

# Declare starting variables
echo 'start'
wdir=/gs/gsfs0/users/jusepulved/modeling/RGC/
sample_name=250710_control_closeAll_1e4.csv
model_name=250609_control_closeAll.mat
tmp=tmp_ctl/

cd $wdir
if [ -d "${wdir}${tmp}" ]; then
    echo "directory exists"
else
    mkdir $tmp
fi

sub_sample=file_${SLURM_ARRAY_TASK_ID}.csv
if [ ! -f "${wdir}${tmp}full_${sub_sample}" ]; then
	line_count=$(wc -l < $sample_name)
	step_size=$(((line_count-1)/$SLURM_ARRAY_TASK_COUNT))
	echo $line_count, $step_size
	awk 'NR==1' "$sample_name" > ${tmp}header.csv
	first_line=$((($SLURM_ARRAY_TASK_ID - 1) * step_size + 2))
	last_line=$(($SLURM_ARRAY_TASK_ID * step_size + 1))
	echo $first_line, $last_line, $line_count, $step_size

	awk -v start=$first_line -v end=$last_line 'NR>=start && NR<=end' "$sample_name" > $tmp${sub_sample}
	echo 'sub samples made'

	# Move to tmp/ to combine header and sub sample
	cd $tmp
	cat header.csv $sub_sample > full_${sub_sample}
fi

# Move to where this was excecuted and run cff correct on sub sample
cd $SLURM_SUBMIT_DIR
module load git
module load matlab
echo 'starting CFF correction'

if [ ! -f "${wdir}${tmp}cff_${SLURM_ARRAY_TASK_ID}.csv" ];then
	matlab -nodisplay -nosplash -r "cff_correct ${wdir}${tmp}full_${sub_sample} ${wdir}${model_name} ${wdir}${tmp}cff_${SLURM_ARRAY_TASK_ID}.csv; exit"
fi

# Move to tmp/ for clean up
echo 'clean up'
cd $wdir$tmp
# rm ${sub_sample} full_${sub_sample}
echo 'Done!'


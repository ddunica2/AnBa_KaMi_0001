#!/bin/bash
#$ -N scrublet_array
#$ -cwd
#$ -V
#$ -pe sharedmem 2
#$ -l h_rt=01:00:00
#$ -l h_vmem=24G
#$ -t 1-2
#$ -o logs/$JOB_NAME.$JOB_ID.$TASK_ID.out
#$ -e logs/$JOB_NAME.$JOB_ID.$TASK_ID.err
#$ -m beas
#$ -M ddunica2@ed.ac.uk

. /etc/profile.d/modules.sh
MODULEPATH=$MODULEPATH:/exports/igmm/software/etc/el7/modules

source /exports/igmm/software-rl9/apps/miniconda3/24.9.2/etc/profile.d/conda.sh
conda activate /exports/igmm/eddie/ddunica2-proj/donncha_conda_envs/scrublet_env


# Specifiy the sample codes to run in batch, from metadata table
# e.g. Two samples.
sample_codes=("43" "64")

# Set task_ids
sample_code=${sample_codes[$((SGE_TASK_ID-1))]}

echo "SGE_TASK_ID: $SGE_TASK_ID"
echo "Sample code: $sample_code"
echo "which python: $(which python)"

python /exports/cmvm/eddie/sbms/groups/bhf-bio-core/AnBa_KaMi_0001/02_scrublet_array.py "$sample_code"

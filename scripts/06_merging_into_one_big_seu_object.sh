#!/bin/bash
#$ -N seurat_merge_array
#$ -cwd
#$ -V
#$ -l h_rt=01:00:00
#$ -l h_vmem=16G
#$ -pe sharedmem 2
#$ -t 1-10
#$ -o logs/
#$ -e logs/

. /etc/profile.d/modules.sh
MODULEPATH=$MODULEPATH:/exports/igmm/software/etc/el7/modules

source /exports/igmm/software-rl9/apps/miniconda3/24.9.2/etc/profile.d/conda.sh
conda activate /exports/igmm/eddie/ddunica2-proj/donncha_conda_envs/seurat_env

Rscript scripts/merging_into_one_big_seu_object.R
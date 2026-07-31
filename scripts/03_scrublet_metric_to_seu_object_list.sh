#!/bin/bash
#$ -N scrublet_job
#$ -cwd
#$ -V
#$ -l h_rt=08:00:00          # runtime limit, adjust as needed
#$ -l h_vmem=24G             # memory per core, adjust as needed. Reduced from 48 to 24 after qacct -j | grep maxrss
# -pe sharedmem 2          # number of cores
#$ -o logs/
#$ -e logs/

# Load conda/module system
module load anaconda/2024.02

# Activate env
source activate seurat_env

# Run the script
Rscript 03_scrublet_metric_to_seu_object_list.R

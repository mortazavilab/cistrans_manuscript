#!/bin/sh
#SBATCH --job-name=filt_ase
#SBATCH -A SEYEDAM_LAB
#SBATCH --nodes=1
#SBATCH -p standard
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/R-%x.%j.out
#SBATCH --error=logs/R-%x.%j.err
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --array=1

tissues=("Heart")
#tissues=("Adrenal" "CortexHippocampus" "DiencephalonPituitary" "Gastrocnemius" "GonadsFemale" "GonadsMale" "Heart" "Kidney" "Liver")
tissue="${tissues[$SLURM_ARRAY_TASK_ID-1]}"

source /data/homezvol1/weberrl/miniconda3/bin/activate singlecell

python filter_xgener_inputs.py \
    --tissue "${tissue}" \
    --base_path ../xgeneR_inputs/subtype \
    --total_expression_filtered_path ../total_expression_expressed_genes \
    --ase_filtered_path ../ASE_expression_filtered/subtype/both

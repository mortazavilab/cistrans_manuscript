#!/bin/sh
#SBATCH --job-name=exp_ase
#SBATCH -A SEYEDAM_LAB
#SBATCH --nodes=1
#SBATCH -p standard
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/R-%x.%j.out
#SBATCH --error=logs/R-%x.%j.err
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --array=1

tissues=("Heart")
#tissues=("Adrenal" "CortexHippocampus" "DiencephalonPituitary" "Gastrocnemius" "GonadsFemale" "GonadsMale" "Heart" "Kidney" "Liver")
tissue="${tissues[$SLURM_ARRAY_TASK_ID-1]}"

source /data/homezvol1/weberrl/miniconda3/bin/activate singlecell

python find_allele_specific_expressed_genes.py \
    -t "${tissue}" \
    -i ../xgeneR_inputs/subtype \
    -o ../ASE_expression_filtered/subtype/both/${tissue}/ \
    -n 10

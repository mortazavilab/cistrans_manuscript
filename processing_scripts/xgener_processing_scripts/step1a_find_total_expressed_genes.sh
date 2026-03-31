#!/bin/sh
#SBATCH --job-name=count   ## Name of the job
#SBATCH -A SEYEDAM_LAB            ## account to charge
#SBATCH --nodes=1 ## (-N) number of nodes to use
#SBATCH -p standard
#SBATCH --cpus-per-task=1         ## number of cores the job needsi
#SBATCH --output=logs/R-%x.%j.out
#SBATCH --error=logs/R-%x.%j.err
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --array=1

source /data/homezvol1/weberrl/miniconda3/bin/activate singlecell
subtypes=("Heart")
#subtypes=("Adrenal" "CortexHippocampus" "Gastrocnemius" "GonadsFemale" "GonadsMale" "Heart" "Kidney" "Liver" "DiencephalonPituitary")
#subtypes=("DiencephalonPituitary")
subtype="${subtypes[$SLURM_ARRAY_TASK_ID-1]}"


python find_total_expressed_genes.py -t $subtype -r subtype --out_dir ../total_expression_expressed_genes --pbulk_path /dfs9/seyedam-lab/weberrl/crsp_transfer/ryantransfer/F1_IGVF/standard_processing/anndatas/subtype_pseudobulks


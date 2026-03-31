#!/bin/sh
#SBATCH --job-name=xgener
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
module load R/4.4.2

Rscript run_XgeneR_tissue.r \
  --data_base_path "../xgeneR_inputs/subtype/filtered" \
  --out_path       "../xgeneR_output" \
  --tissue         "${tissue}" \
  --alpha          0.01 \
  --dpi            300 \
  --subtype_col    "subtype"

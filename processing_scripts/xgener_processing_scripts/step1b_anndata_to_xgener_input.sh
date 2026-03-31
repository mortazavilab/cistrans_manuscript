#!/bin/sh
#SBATCH --job-name=pbulk_xgener   ## Name of the job
#SBATCH -A CCBS_LAB            ## account to charge
#SBATCH --nodes=1 ## (-N) number of nodes to use
#SBATCH -p standard
#SBATCH --cpus-per-task=1         ## number of cores the job needsi
#SBATCH --output=logs/R-%x.%j.out
#SBATCH --error=logs/R-%x.%j.err
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --array=1

tissues=("Heart")
#tissues=("Adrenal" "CortexHippocampus" "DiencephalonPituitary" "Gastrocnemius" "GonadsFemale" "GonadsMale" "Heart" "Kidney" "Liver")
#tissues=("CortexHippocampus")
#tissues=("Heart" "Gastrocnemius" "DiencephalonPituitary" "CortexHippocampus")
tissue="${tissues[$SLURM_ARRAY_TASK_ID-1]}"



source /data/homezvol1/weberrl/miniconda3/bin/activate singlecell

python anndata_to_xgener_input.py \
  --tissue ${tissue} \
  --ct-level subtype \
  --b6j_source both \
  --base-dir  /dfs9/seyedam-lab/weberrl/crsp_transfer/ryantransfer/F1_IGVF/allele_specific_processing/g36/tissue_ASE_adatas_processed \
  --outdir  ../xgeneR_inputs/subtype

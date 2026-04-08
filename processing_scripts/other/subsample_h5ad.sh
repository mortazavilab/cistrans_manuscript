#!/bin/sh
#SBATCH --job-name=downsample_h5ad
#SBATCH -A SEYEDAM_LAB
#SBATCH --nodes=1
#SBATCH -p standard
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --array=1-18
#SBATCH --output=logs/R-%x.%A_%a.out
#SBATCH --error=logs/R-%x.%A_%a.err

set -euo pipefail

# -----------------------
# USER SETTINGS
# -----------------------
INDIR="/dfs9/seyedam-lab/weberrl/crsp_transfer/ryantransfer/F1_IGVF/standard_processing/anndatas/annotated_processed"
OUTDIR="/dfs9/seyedam-lab/weberrl/crsp_transfer/ryantransfer/F1_IGVF/standard_processing/anndatas/annotated_processed_subset100k"
N=100000
SEED=0

# Activate environment if needed
# module load anaconda
# source activate <your_env>

mkdir -p logs "${OUTDIR}"

# -----------------------
# FILE LIST (STATIC)
# -----------------------
FILELIST="${INDIR}/h5ad_files.txt"

if [ ! -f "${FILELIST}" ]; then
  ls -1 "${INDIR}"/*.h5ad | sort > "${FILELIST}"
fi

FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${FILELIST}")

if [ -z "${FILE}" ]; then
  echo "No file found for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
  exit 1
fi

echo "Processing file:"
echo "${FILE}"

# -----------------------
# RUN
# -----------------------
python3 subsample_h5ad.py \
  --input "${FILE}" \
  --outdir "${OUTDIR}" \
  --n "${N}" \
  --seed "${SEED}"

echo "Done."


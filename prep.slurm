#!/bin/bash
# Preprocessing (CPU only): RNA PCA, ATAC LSI, guidance graph.
#SBATCH --job-name=glue-prep
#SBATCH --account=cshu0237_1136
#SBATCH --partition=main          # CPU jobs; max 48 h
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
set -eo pipefail   # no -u: conda activate.d scripts read unset vars
module purge
module load conda                 # CARC Miniforge module (also provides mamba)
eval "$(conda shell.bash hook)"
conda activate /scratch1/jingyux/conda_envs/glue
export TMPDIR=/scratch1/$USER     # CARC guidance: temp files on scratch, not home
mkdir -p "$TMPDIR"
cd "$SLURM_SUBMIT_DIR"
python run_glue.py prep

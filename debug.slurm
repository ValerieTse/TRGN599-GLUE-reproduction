#!/bin/bash
# Quick end-to-end test on 10% of cells, 1 seed. Do NOT report this FOSCTTM.
#SBATCH --job-name=glue-debug
#SBATCH --account=cshu0237_1136
#SBATCH --partition=debug         # max 1 h
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gpus-per-task=a40:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
set -eo pipefail   # no -u: conda activate.d scripts read unset vars
module purge
module load conda
eval "$(conda shell.bash hook)"
conda activate /scratch1/jingyux/conda_envs/glue
export TMPDIR=/scratch1/$USER
cd "$SLURM_SUBMIT_DIR"
nvidia-smi
python run_glue.py prep --subset 0.1
python run_glue.py train --seed 0

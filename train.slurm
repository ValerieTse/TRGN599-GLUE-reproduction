#!/bin/bash
# Train GLUE with 8 model seeds (Fig. 2c used n = 8), one GPU each.
#SBATCH --job-name=glue-train
#SBATCH --account=cshu0237_1136
#SBATCH --partition=gpu           # max 48 h; max 36 GPUs per user
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gpus-per-task=1          # any GPU type (l40s, a100, a40, v100, p100); type is recorded per seed
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --array=0-7
#SBATCH --output=logs/%x_%A_%a.out
set -eo pipefail   # no -u: conda activate.d scripts read unset vars
module purge
module load conda
eval "$(conda shell.bash hook)"
conda activate /scratch1/jingyux/conda_envs/glue
export TMPDIR=/scratch1/$USER
mkdir -p "$TMPDIR"
cd "$SLURM_SUBMIT_DIR"
nvidia-smi
python run_glue.py train --seed "$SLURM_ARRAY_TASK_ID"

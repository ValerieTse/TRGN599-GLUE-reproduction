# GLUE partial reproduction: TRGN 599 Module 3

Reproduces one result of Cao & Gao, *Nat Biotechnol* 2022 (GLUE): **Fig. 2c, FOSCTTM of GLUE on SNARE-seq** (mean ± s.d. over 8 model seeds). It uses the authors' `scglue` package and their docs tutorial.

## Run (USC CARC Discovery)
Work on scratch, not `/home1` (CARC: no I/O-heavy jobs from home). This run used `/scratch1/$USER/glue_repro`; scratch is not backed up, so copy `results/` off afterward:
```bash
mkdir -p /scratch1/$USER && cd /scratch1/$USER
git clone https://github.com/ValerieTse/TRGN599-GLUE-reproduction.git glue_repro && cd glue_repro
module purge && module load conda
conda env create -p /scratch1/$USER/conda_envs/glue -f environment.yml
bash download_data.sh                 # login node
jid=$(sbatch --parsable prep.slurm)            # -> work/rna-pp.h5ad, work/atac-pp.h5ad, work/guidance.graphml.gz
sbatch --dependency=afterok:$jid train.slurm   # 8 seeds (array 0-7) -> results/foscttm_seed{0..7}.json
eval "$(conda shell.bash hook)" && conda activate /scratch1/$USER/conda_envs/glue
python run_glue.py summarize                   # -> results/per_seed.csv, results/summary.csv
```
Quick debug run on 10% of cells, interactively on the debug partition (1 h max):
```bash
salloc --account=cshu0237_1136 --partition=debug --ntasks=1 --cpus-per-task=8 --mem=32G --gpus-per-task=a40:1 --time=1:00:00
module purge && module load conda && eval "$(conda shell.bash hook)" && conda activate /scratch1/$USER/conda_envs/glue
python run_glue.py prep --subset 0.1 && python run_glue.py train --seed 0
```
This only checks that the pipeline runs. Don't compare its FOSCTTM with the paper: subsampling changes both the training data and the cells being scored.

## Result
| | FOSCTTM (mean ± s.d., 8 seeds) |
|---|---|
| Published (Suppl. Data 1, `Baseline` sheet, Chen-2019) | 0.0351 ± 0.0009 |
| This run (CARC, 8 × Tesla P100, scglue 0.2.3) | 0.0373 ± 0.0005 |

This run is 0.0022 higher (+6.3%; Welch t = 5.8, df ≈ 11). The ranking holds: GLUE stays 3.4× better than the published second-best method (CCA anchor, 0.1269), against 3.6× in the paper. Per-seed values are in `results/per_seed.csv`; job logs are in `logs/`.

See `PLAN.md` for deviations and `prompt_log.md` for the AI-use log.

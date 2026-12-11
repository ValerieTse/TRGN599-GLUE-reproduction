# Module 3 — GLUE partial reproduction plan

**Paper.** Cao Z-J, Gao G. *Multi-omics single-cell data integration and regulatory inference with graph-linked embeddings.* Nat Biotechnol 40, 1458–1466 (2022). doi:10.1038/s41587-022-01284-4 · open access: PMC9546775
**Code.** https://github.com/gao-lab/GLUE (package `scglue`) · docs: https://scglue.readthedocs.io
**Topic area.** Multi-omics

---

## 1. The one result to reproduce

**Fig. 2c, the SNARE-seq bar for GLUE:** FOSCTTM (single-cell alignment error) when the RNA and ATAC data are integrated *as if unpaired*.

- **FOSCTTM** (fraction of samples closer than the true match): every SNARE-seq cell has a known RNA profile and a known ATAC profile. After integration, for each cell's RNA embedding we ask what fraction of ATAC cells sit closer to it than its true partner (and vice versa). 0 = perfect, 0.5 = random. Lower is better.
- Legend (verbatim): "Single-cell level alignment error (quantified by FOSCTTM) of different integration methods (n = 8 repeats with different model random seeds)." Error bars are mean ± s.d.
- Results text: GLUE had the lowest FOSCTTM on all three datasets, "3.6-fold" lower than the second-best method on SNARE-seq.

**Why this result:** the docs tutorial uses exactly this dataset (Chen et al. 2019 SNARE-seq, 9,190 cells), so the authors' own released preprocessing and training code applies directly, and the ground-truth pairing gives an objective number.

### TODO before running: get the published number
The paper text gives only fold-changes, not the absolute FOSCTTM. Get it from:
1. **Supplementary Data 1** (the paper says all benchmark source data are there): open the Nature article → Supplementary information → download, then find the SNARE-seq / GLUE / FOSCTTM rows and average the 8 seeds; **or**
2. Read it off Fig. 2c (state in the report that it was read from the plot, ± precision).

**Published (Supplementary Data 1, sheet `Baseline`, dataset `Chen-2019`, method `GLUE`, seeds 0–7): FOSCTTM = 0.0351 ± 0.0009** (range 0.0335–0.0365). The second-best method, CCA_anchor, scored 0.1269, which gives 3.62×. That matches the paper's "3.6-fold". The rows are saved in `published/suppl_data1_baseline_Chen-2019.csv`.

---

## 2. What to run

| Step | Where | Command | Time |
|---|---|---|---|
| Create environment | CARC login node | `conda env create -f environment.yml` | ~15 min |
| Download data + GTF | login node (compute nodes may lack internet) | `bash download_data.sh` | ~5 min |
| Quick test (10% cells, 1 seed) | `debug` partition via `salloc` (see README) | `python run_glue.py prep --subset 0.1 && python run_glue.py train --seed 0` | ~10 min |
| Preprocess (full) | Slurm | `sbatch prep.slurm` | ~20–40 min (LSI on 241k peaks) |
| Train 8 seeds | Slurm array | `sbatch --dependency=afterok:<prep_jobid> train.slurm` | 15–60 min each on GPU |
| Summarize | login node | `python run_glue.py summarize` | seconds |

Output: `results/foscttm_seed{0..7}.json` and `results/summary.csv` (mean ± s.d. over 8 seeds) → your number beside the published one.

**Note:** the 10% subset is only to debug. FOSCTTM depends on the number of cells, so report only the full-data number.

---

## 3. Known deviations to document (Part 2 of the report)

| Item | Paper | This run | Expected effect |
|---|---|---|---|
| `scglue` version | v0.2.0 (Methods) | v0.2.3 (bioconda solver's pick; PyTorch 1.11 / CUDA 11.1; anndata 0.8.0, scanpy 1.9.1) | very small: same 0.2.x API and defaults ("prior graph" naming) |
| HVG method | Seurat "vst", 2,000 genes | scanpy `flavor="seurat_v3"`, 2,000 genes (tutorial) | small; same algorithm family |
| Guidance graph | gene body + 2 kb promoter overlap | `rna_anchored_guidance_graph` defaults (tutorial) | should match; check the defaults |
| Seeds | 8 | 8 (0–7) | same |
| Hardware | not specified | CARC GPU (record model) | nondeterminism only |
| Preprocessing | authors' Snakemake pipeline (tag v0.2.0) | docs tutorial (Stage 1–2) | possible small differences |

Version note: an unpinned env pulled anndata 0.11, which breaks `import scglue` 0.2.3. anndata/scanpy/pandas/matplotlib were pinned to 2022-era versions (see `environment.yml`).

---

## 4. Critique ideas (Part 3): verify each one before you use it

- **Pairing used only for evaluation:** SNARE-seq is truly paired. GLUE trains as if unpaired, but the benchmark uses only 3 paired datasets, all small. Do the results carry over to truly unpaired atlases, where there's no ground truth?
- **Default hyperparameters for baselines:** "For each method, we used the default hyperparameter settings…" Tuning all methods equally isn't guaranteed, so a weak-baseline concern is possible.
- **The guidance graph depends on prior knowledge:** Fig. 2d tests corrupted priors. Note that real regulatory priors (promoter overlap) are imperfect, especially for distal enhancers.
- **Seed variance only:** error bars come from model seeds. There's no resampling of cells/datasets.
- **The metric is sensitive to the number of cells**, which makes comparing datasets of different sizes harder.

---

## 5. AI interaction log (Part 4)

Save every prompt you use, along with what was wrong in each answer, to `prompt_log.md` as you go. The assignment needs one prompt that failed and how you fixed it. An example from this planning step: the first attempt to read the paper hit Nature's login wall, and the fix was to use the open-access Europe PMC full text (PMC9546775).

---

## 6. Things to check in the repo, not assumed

- [ ] Does `scglue.models.fit_SCGLUE(..., init_kws={"random_seed": s})` set the seed in your installed version? Check the `SCGLUEModel.__init__` signature in `scglue/models/scglue.py`. The script checks this at runtime and stops with an error if it isn't supported.
- [ ] Do `rna.obs_names` and `atac.obs_names` share barcodes, so cells can be paired for FOSCTTM? The script checks this and reports the overlap.
- [ ] Does `scglue.metrics.foscttm(x, y)` return per-cell arrays `(foscttm_x, foscttm_y)`? The script averages both directions; confirm this matches the authors' `evaluation/workflow/scripts` metric code.
- [x] CARC settings (checked against carc.usc.edu user guides): account `cshu0237_1136`; `main` for CPU prep; `gpu` with `--gpus-per-task=a40:1` for training; `debug` (1 h, A40/P100) for the quick test; `module purge; module load conda; eval "$(conda shell.bash hook)"`; work under `/scratch1/jingyux/glue_repro` (`/project2/cshu0237_1136` is not writable for this user); TMPDIR on `/scratch1/$USER`. The docs don't say whether compute nodes have internet, so downloads run on the login node.

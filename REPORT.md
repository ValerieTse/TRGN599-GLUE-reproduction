---
title: "Critique and Partial Reproduction of GLUE (Cao & Gao, Nat Biotechnol 2022)"
subtitle: "TRGN 599 · Module 3 Assignment"
date: "December 2026"
---

**Paper.** Cao Z-J, Gao G. Multi-omics single-cell data integration and regulatory inference with graph-linked embeddings. *Nat Biotechnol* 40, 1458–1466 (2022). doi:10.1038/s41587-022-01284-4  
**Area.** Multi-omics · **Code.** github.com/gao-lab/GLUE (`scglue`) · **My repository.** https://github.com/ValerieTse/TRGN599-GLUE-reproduction

## 1. The claim

**Question.** Single-cell assays measure one layer of a cell at a time: scRNA-seq measures gene expression, and scATAC-seq measures which DNA regions are open. To study gene regulation, we need to put expression and chromatin accessibility profiles into one shared space where matching cell states line up. Most experiments measure the two layers in *different* cells, so integration methods have to do this without any cell-to-cell pairing. That is hard because the two data types don't share features: one has genes and the other has genomic peaks.

**What GLUE does.** GLUE trains one variational autoencoder per data type and places all cells in a shared space. The link between data types is a **guidance graph** built from prior biology: a gene is connected to the ATAC peaks that overlap its gene body or its promoter. GLUE learns an embedding for each gene and each peak from this graph and uses them to decode both data types. An adversarial discriminator pushes the RNA and ATAC cells to mix in the shared space. In short, GLUE uses known regulatory biology as the "translation" between modalities.

**The result I chose.** Fig. 2c reports single-cell alignment error, measured by the **fraction of samples closer than the true match (FOSCTTM)**, on three datasets where RNA and ATAC were measured in the same cells. GLUE is given the data as if it were unpaired, and the true pairing is used only to score the result. For each cell, FOSCTTM is the fraction of cells in the other modality that sit closer to it than its true partner. 0 is perfect and about 0.5 is random. The paper states that GLUE had the lowest FOSCTTM on all three datasets, and a "3.6-fold" lower FOSCTTM than the second-best method on SNARE-seq (Chen et al. 2019; 9,190 mouse brain cells), with n = 8 model seeds. The paper doesn't print absolute values. I took them from Supplementary Data 1 (sheet `Baseline`, dataset `Chen-2019`): **GLUE FOSCTTM = 0.0351 ± 0.0009** (mean ± s.d., 8 seeds). The second-best method there is Seurat's CCA anchor at 0.1269, which gives 3.62× and confirms I read the right rows.

## 2. The reproduction

**Data.** These are the authors' released SNARE-seq files (`Chen-2019-RNA.h5ad`, 9,190 × 28,930 genes; `Chen-2019-ATAC.h5ad`, 9,190 × 241,757 peaks) plus the GENCODE vM25 mouse annotation file, as linked in the `scglue` tutorial. The cell names end in `_RNA` or `_ATAC`. After stripping the suffix, all 9,190 cells pair one-to-one, and the authors' cell-type labels agree for 100% of pairs. Pair identities and cell-type labels are not used for training or for choosing hyperparameters (no cell-type or batch guidance is turned on); the pairing is used only to compute FOSCTTM after training.

**Method.** GLUE is fitted per dataset, and I found no released pretrained model for this benchmark, so I fitted it with the authors' `scglue` package, following their docs tutorial, in one script (`run_glue.py`):

- RNA: 2,000 HVGs (scanpy `seurat_v3`), normalize, log, scale, 100-component PCA.
- ATAC: 100-component LSI.
- Guidance graph: `rna_anchored_prior_graph` (gene body + 2 kb promoter overlap), giving 270,687 nodes and 590,267 edges.
- Training: `fit_SCGLUE` with default hyperparameters. The software chose max_epochs = 186, the same as the tutorial's log.
- Each seed then encodes all cells and computes `scglue.metrics.foscttm`, averaged over both directions (RNA→ATAC and ATAC→RNA).

**Commands and compute (USC CARC Discovery).**
```
conda env create -p /scratch1/$USER/conda_envs/glue -f environment.yml
bash download_data.sh                              # h5ad files + GENCODE GTF, login node
jid=$(sbatch --parsable prep.slurm)                # main partition, 8 CPU: 2.5 min
sbatch --dependency=afterok:$jid train.slurm       # gpu partition, array 0-7, 1 GPU each
conda activate /scratch1/$USER/conda_envs/glue && python run_glue.py summarize
```
All 8 seeds ran on Tesla P100 (16 GB) GPUs and took 19–28 min each. Before the full run, I ran a 10% test on the debug partition (919 cells, FOSCTTM 0.160). It only checked that the pipeline runs; I don't compare it with the paper, because subsampling changes both the training data and the cells being scored. On that subset the `seurat_v3` HVG step failed, so I moved HVG selection before subsetting. The full run uses all cells either way, so this change doesn't affect it. Each seed also passed the authors' own integration-consistency check (0.061–0.070 at 200 meta-cells; their threshold is 0.05).

**Result.**

| | FOSCTTM, SNARE-seq (mean ± s.d., n = 8 seeds) | vs. CCA anchor (0.1269) |
|---|---|---|
| Published (Suppl. Data 1) | **0.0351 ± 0.0009** (range 0.0335–0.0365) | 3.6-fold lower |
| **My run** | **0.0373 ± 0.0005** (range 0.0365–0.0380) | 3.4-fold lower |

**Deviations from the authors' protocol.**

1. `scglue` 0.2.3 instead of 0.2.0. Conda picked 0.2.3, and it only imported after I pinned anndata 0.8.0, scanpy 1.9.1, pandas 1.4 and matplotlib 3.5.
2. Docs-tutorial preprocessing in Python, instead of the authors' Snakemake benchmark pipeline, which selects HVGs with Seurat "vst" in R.
3. P100 GPUs; the paper doesn't state its hardware.

Seeds 0–7 and all other settings are the authors' defaults. Every code change I made is listed in `RUN_NOTES.md`. None of them touch the model.

## 3. Critique

**Explaining the gap.** My mean is 0.0022 higher than the published one (+6.3%). The gap is larger than the seed-to-seed spread in either set (Welch t = 5.8, df ≈ 11; my best seed equals their worst), so a systematic difference between the two protocols probably contributes. Seeds are computational replicates on one dataset, though, so the test can't say *which* difference. The gap doesn't change the conclusion: my GLUE score is still 3.4-fold lower than the published CCA anchor score, and every other method in Suppl. Data 1 scores above 0.12. (I didn't rerun the baselines, so this is a comparison with their published numbers.) I rank the likely causes:

1. **Preprocessing path (most likely).** The paper's numbers come from the authors' benchmark workflow (`evaluation/`, tag v0.2.0). I used the simpler docs tutorial. HVG selection affects the guidance graph directly: in the 0.2.x code, a peak is "highly variable" only if it links to an HVG, so the 25,488 peaks GLUE modeled depend on the 2,000 genes chosen.
2. **Package version.** 0.2.3 versus 0.2.0, with dependencies that are similar but not identical.
3. **Hardware and nondeterminism.** This is probably the smallest effect. Across my 8 seeds the s.d. is only 0.0005, which is a quarter of the gap.

To isolate cause 1, change one factor at a time with the same data, seeds and scoring: (A) my run, tutorial preprocessing + 0.2.3; (B) the authors' R benchmark preprocessing + 0.2.3; (C) tutorial + 0.2.0; (D) benchmark + 0.2.0. A vs. B tests preprocessing alone, and comparing their HVG lists shows how many genes differ.

**Limitation 1: uncertain fairness of baseline tuning.** The Methods state that "for each method, we used the default hyperparameter settings". GLUE's defaults were designed by the same authors on this type of data, while competitors' defaults were set for other settings, so defaults don't guarantee that every method was equally well tuned. Supplementary Data 1 also shows uneven repetition: on SNARE-seq, GLUE, CCA anchor, LIGER and others have 8 seeds, but Harmony, bindSC and Pamona have one row each. That is fine if those methods are deterministic, but the paper doesn't say. It is therefore unclear whether the "3.6-fold" margin would hold if every method were tuned equally hard.

**Limitation 2: limited generalizability of the paired-data benchmark.** Hiding the pairing gives a valid benchmark with known ground truth, but it is easier than the real use case: every FOSCTTM number comes from paired data. The RNA and ATAC "datasets" are the same cells, from the same sample and batch, so the cell-type mix is identical. Real unpaired data usually come from different samples, with different cell-type proportions and batch effects. The paper tests robustness to corrupted guidance graphs (Fig. 2d) and to subsampling (Fig. 2e), but there is no accuracy number for truly unpaired data with known differences in composition. Each of the three paired datasets is also a single experiment. So the FOSCTTM results show that GLUE aligns matched cells well, but they may not carry over directly to more heterogeneous unpaired data.

## 4. AI interaction log

I used Claude Code (Anthropic) as an agent with shell access to my laptop and to CARC over SSH. I checked the AI's work myself: I compared the published values with Supplementary Data 1, recomputed the mean, s.d. and Welch test from `results/per_seed.csv`, checked job completion, GPU type and run times in the Slurm logs, and reviewed the cell-pairing step and its 100% cell-type agreement. I also used ChatGPT once, to review the draft. 

**Prompt that failed, and the fix.**

> "Can you run step 3 and 4"

This prompt is what I sent after AI return a analysis plan for me, however, this prompt was underspecified: it gave no constraints on where to write and no plan for testing step by step, so the AI's untested assumptions surfaced only when jobs ran. Some failures came from those assumptions; others (dependency conflicts, HPC limits) would have happened with any prompt. In sequence:

- The conda build crashed because of the login node's thread limit.
- The resolved `scglue` 0.2.3 couldn't import under anndata 0.11.
- The script assumed RNA and ATAC cells share names, but 0 matched because of the `_RNA`/`_ATAC` suffixes.
- The `seurat_v3` HVG step failed on the small test subset.
- A `set -u` line in the job script broke `conda activate`.

The AI had also considered my group's `/project2` directory. It turned out not to be writable and was never written to, but I hadn't told it where it could work. I fixed this in two ways. First, I added a hard constraint: *"please do not edit anything in /project2, you can either work on /scratch 1 or 2"*. Second, every fix was checked on a 10% test job before the full run. The pairing fix, for example, was confirmed by 100% cell-type agreement across all 9,190 pairs, not just by "no error". The lesson: tell the agent where it may write, and require a cheap test run before spending GPU hours.

**Prompt that worked: giving constraints and the authority to look things up.**

> Since we are trying to reproducr Figure 2c of this paper, and work on CARC, can you first access to CARC official site to decide how many GPU we are gonna use and how to write a slurm job. Here is the account information for slurm job: #SBATCH \-\-account=cshu0237_1136. For the other parts, such as \-\-partition, modules, environment, etc., you can decide by yourself. But before you run anything, please let me to review your scripts first.

Since the prompt is after AI ran a smoke test in CARC without any detailed information (which part of the paper we are reproducing for, the exact account, etc.), I give it more details. the AI read CARC's user guides and found a mistake in its own earlier draft. It had used `--gres=gpu:1`, but CARC documents `--gpus-per-task=<type>:<n>`. It set `main` for preprocessing, `gpu` for training and `debug` for testing, and copied the `module load conda` plus `eval "$(conda shell.bash hook)"` pattern from CARC's own job-script example. Telling it to use the official site, rather than asking it to guess, is what fixed the job scripts.



## References

1. Cao Z-J, Gao G. Multi-omics single-cell data integration and regulatory inference with graph-linked embeddings. *Nat Biotechnol* 40, 1458–1466 (2022). doi:10.1038/s41587-022-01284-4 (Supplementary Data 1: benchmark source data).
2. Chen S, Lake BB, Zhang K. High-throughput sequencing of the transcriptome and chromatin accessibility in the same cell. *Nat Biotechnol* 37, 1452–1457 (2019).
3. scglue documentation and tutorials, https://scglue.readthedocs.io; code, https://github.com/gao-lab/GLUE.
4. USC CARC user guides, https://www.carc.usc.edu/user-guides.


## Appendix A. AI interaction log (AI-Use Disclosure)

Tools: Claude Code (Anthropic), desktop app, with shell access to my laptop and to USC CARC via SSH; ChatGPT (OpenAI) for one review of the draft (row 11). Prompts are quoted verbatim. Pasted material (the assignment file, the class paper list, an external review) is described, not reproduced.

| # | Date | Prompt (verbatim) | What the AI did · what I checked |
|-|---|----------|----------|
| 1 | 2026-12-09 | *[attached the Module 3 assignment .docx and the class's list of claimed papers]* "First, could you please do a comprehensive literature research and select a paper for this assignment. " | It read the assignment and flagged that the attached paper list is outside the choice. It proposed GLUE (multi-omics, unclaimed). I checked GLUE against the claimed list. |
| 2 | 2026-12-09 | "Can you double check this paper fit the requirement and find some backups." | It confirmed GLUE as the choice and named CellTypist and Tangram as backups. |
| 3 | 2026-12-09 | "Great, can you now give me a analysis plan? You can decide which part to reproduce. And please check the feasibility, whether we can get the data, and whether we have enough compute to run the analysis." | It read the GLUE repo, docs and the open-access paper. Its first attempt hit Nature's login wall, and it switched to Europe PMC (PMC9546775). It chose Fig. 2c, SNARE-seq, and wrote the plan, environment, script and Slurm drafts. It also confirm that data is touchable and we have enough compute to run the analysis. |
| 4 | 2026-12-09 | "Can you run step 3 and 4?" | It connected over SSH, downloaded the data, and built the env. The failures and fixes are in §4. |
| 5 | 2026-12-09 | "Since we are trying to reproducr Figure 2c of this paper, and work on CARC, can you first access to CARC official site to decide how many GPU we are gonna use and how to write a slurm job. Here is the account information for slurm job: #SBATCH \-\-account=cshu0237_1136. For the other parts, such as \-\-partition, modules, environment, etc., you can decide by yourself. But before you run anything, please let me to review your scripts first." | It read the CARC guides and corrected `--gres` to `--gpus-per-task`. It set the partitions and the conda module|
| 6 | 2026-12-09 | "please do not edit anything in /project2, you can either work on /scratch 1 or 2" | IIt confirmed nothing had been written to `/project2` and moved the env and all work to `/scratch1`. It ran the 10% debug job, then prep and 8 seeds.|
| 7 | 2026-12-09 | "In Download, I just download the Supplementary Data 141587_2022_1284_MOESM3_ESM.xlsx" | It parsed the xlsx (sheet `Baseline`, Chen-2019, GLUE = 0.0351 ± 0.0009) and confirmed the 3.62× ratio against the paper's 3.6×. I opened the sheet and checked the 8 values. |
| 8 | 2026-12-10 | "Have you finished all the analysis, if yes, please start to draft the report" | It drafted this report from `RUN_NOTES.md`, `results/` and the paper. I reviewed and edited the text and checked the numbers (§4). |
| 9 | 2026-12-10 | *[ChatGPT, separate tool]* **Please based on the course guideline to review my report, point out which should be improved** *[with REPORT.pdf and the assignment attached]* | ChatGPT reviewed the report against the assignment, recomputed the summary statistics, flagged the missing GitHub link, and suggested more careful wording. |
| 10 | 2026-12-10 | "You don't need 100% follow this review, but you can treat it as reference:" *[pasted the ChatGPT review]* | Claude Code revised the wording (FOSCTTM name, "fold lower", t-test interpretation, both limitations, controlled follow-up experiment, pretrained weights, subset explanation) and the formatting. I checked each change against the code before accepting it; I did not adopt the suggestion to redact the allocation ID, which is also in the job scripts. |

## Appendix B. Per-seed results

| seed | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | mean ± s.d. |
|---|---|---|---|---|---|---|---|---|---|
| Published | 0.0356 | 0.0344 | 0.0365 | 0.0355 | 0.0335 | 0.0345 | 0.0357 | 0.0350 | 0.0351 ± 0.0009 |
| Mine | 0.0369 | 0.0380 | 0.0370 | 0.0380 | 0.0375 | 0.0371 | 0.0374 | 0.0365 | 0.0373 ± 0.0005 |

Seed numbers in the two rows are labels only. Different code paths don't give identical random streams, so the seeds aren't expected to correspond.
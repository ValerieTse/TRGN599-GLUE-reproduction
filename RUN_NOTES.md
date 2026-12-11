# Run notes: what was run on CARC, and what had to change

All work is under `/scratch1/jingyux/` on CARC Discovery: `glue_repro/` holds the real run, `glue_debug/` the 10% test, and `conda_envs/glue` the environment. Nothing was written under `/project2`. Account: `cshu0237_1136`.

## Environment
- `conda env create` with an unpinned `scglue` resolved to **scglue 0.2.3**, PyTorch 1.11.0 and CUDA 11.1. That is close to the paper's v0.2.0.
- With that version, `import scglue` failed under anndata 0.11 (`SparseDataset` was removed). Fixed by pinning anndata 0.8.0, scanpy 1.9.1, pandas 1.4, numpy 1.22 and matplotlib 3.5, the 2022-era stack the authors used.
- `scikit-misc` was added because scanpy's `flavor="seurat_v3"` HVG selection needs it.
- The first env build on the login node crashed with "Resource temporarily unavailable" (thread limit). Fixed by setting `CONDA_FETCH_THREADS=2` and `CONDA_EXTRACT_THREADS=1`, with the package cache on `/scratch1`.

## Code changes against the docs tutorial
| Issue | Fix | Affects the result? |
|---|---|---|
| Tutorial names (`rna_anchored_guidance_graph`, `check_graph`) are from scglue ≥0.3 | use `rna_anchored_prior_graph` on 0.2.x (same function, older name) | No |
| `scglue.metrics` isn't imported by `scglue/__init__` in 0.2.x | `import scglue.metrics` explicitly; the function body is identical to the current docs | No |
| RNA/ATAC cell names differ (`…_RNA` vs `…_ATAC`) | pair by the shared barcode prefix: all 9,190 cells pair, with 100% cell-type label agreement | No: pairing is used only to compute FOSCTTM |
| seurat_v3 loess fit fails on the 919-cell debug subset | select HVGs on all cells before subsetting | No for the full run (same order as the tutorial) |
| `integration_consistency` needs the raw counts layer | pass `count_layers={"rna": "counts"}` | No: diagnostic only |
| `set -u` in the job scripts broke `conda activate` | removed `-u` | No |

## Debug run (job 16003160, not for the report)
919 cells (10%), seed 0, NVIDIA A40, 17 min wall time. FOSCTTM = 0.160 (RNA→ATAC 0.156, ATAC→RNA 0.164). This only confirms the pipeline runs end to end. FOSCTTM depends on the number of cells, so this number isn't comparable to the paper.

## Full run
- Prep: job 16003461 (`main`). Training: array job 16005693, seeds 0–7 (`gpu`, any GPU type, recorded per seed). The first submission, 16003462, asked specifically for A40s and sat in the queue for over an hour, so it was cancelled before it ran.
- Results: `results/per_seed.csv`, `results/summary.csv`; logs in `logs/`.

## Result
| seed | FOSCTTM | RNA→ATAC | ATAC→RNA | GPU | wall time |
|---|---|---|---|---|---|
| 0 | 0.0369 | 0.0362 | 0.0376 | P100 | 27:50 |
| 1 | 0.0380 | 0.0365 | 0.0395 | P100 | 20:33 |
| 2 | 0.0370 | 0.0357 | 0.0383 | P100 | 21:27 |
| 3 | 0.0380 | 0.0372 | 0.0388 | P100 | 19:22 |
| 4 | 0.0375 | 0.0367 | 0.0384 | P100 | 19:33 |
| 5 | 0.0371 | 0.0353 | 0.0389 | P100 | 20:59 |
| 6 | 0.0374 | 0.0360 | 0.0388 | P100 | 23:57 |
| 7 | 0.0365 | 0.0345 | 0.0385 | P100 | 23:08 |

- **This run: 0.0373 ± 0.0005** (mean ± s.d., n = 8). **Published: 0.0351 ± 0.0009** (Suppl. Data 1, n = 8).
- Difference: +0.0022 (+6.3%). Welch t = 5.8, df ≈ 11. The gap is small but consistent: my best seed (0.0365) equals the published worst seed (0.0365).
- Conclusion unchanged: GLUE stays 3.4× better than the published second-best method (CCA anchor, 0.1269), against 3.6× in the paper.
- Integration consistency (authors' diagnostic; >0.05 is OK) ranged from 0.061 to 0.070 at 200 meta-cells for all seeds. Passed.
- All 8 seeds ran on Tesla P100 GPUs (Slurm's pick once any GPU type was allowed), 19–28 min each.

### Candidate explanations for the gap (to test or discuss in Part 3)
1. **Preprocessing path:** the docs tutorial, not the authors' Snakemake benchmark pipeline at tag v0.2.0. HVG selection (scanpy seurat_v3, not Seurat "vst" in R), the LSI settings and the guidance-graph construction may differ in detail.
2. **Package version:** scglue 0.2.3, not 0.2.0, with 2022-era dependencies but not the exact lockfile.
3. **Hardware/nondeterminism:** P100 vs unknown GPU. This alone usually moves results by about the seed s.d. (~0.0005), less than the observed gap.


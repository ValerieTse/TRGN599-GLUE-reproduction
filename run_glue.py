"""Partial reproduction of GLUE (Cao & Gao, Nat Biotechnol 2022), Fig. 2c:
FOSCTTM of GLUE on SNARE-seq (Chen et al. 2019), mean over 8 model seeds.

Follows the authors' docs tutorial (Stage 1 preprocessing, Stage 2 training):
  https://scglue.readthedocs.io/en/latest/preprocessing.html
  https://scglue.readthedocs.io/en/latest/training.html

Usage:
  python run_glue.py prep [--subset 0.1]
  python run_glue.py train --seed 0
  python run_glue.py summarize
"""
import argparse
import inspect
import json
import os
import random
from itertools import chain
from pathlib import Path

import numpy as np

DATA = Path("data")
WORK = Path("work")
RES = Path("results")
GTF = DATA / "gencode.vM25.chr_patch_hapl_scaff.annotation.gtf.gz"


def set_seeds(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    import torch
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def prep(subset: float | None) -> None:
    import anndata as ad
    import networkx as nx
    import pandas as pd
    import scanpy as sc
    import scglue

    set_seeds(0)
    WORK.mkdir(exist_ok=True)
    rna = ad.read_h5ad(DATA / "Chen-2019-RNA.h5ad")
    atac = ad.read_h5ad(DATA / "Chen-2019-ATAC.h5ad")

    # HVG selection on all cells, before any debug subsetting (the seurat_v3 loess fit
    # fails on ~900 cells). For the full run this is identical to the tutorial order.
    sc.pp.highly_variable_genes(rna, n_top_genes=2000, flavor="seurat_v3")

    # Pair cells by barcode, needed later for FOSCTTM. GLUE itself never sees the pairing.
    # Cell names look like "09L_GTTAGAACAGAT_RNA" / "..._ATAC"; the part before the suffix is shared.
    rna.obs["pair_id"] = rna.obs_names.str.replace(r"_RNA$", "", regex=True)
    atac.obs["pair_id"] = atac.obs_names.str.replace(r"_ATAC$", "", regex=True)
    shared = pd.Index(rna.obs["pair_id"]).intersection(pd.Index(atac.obs["pair_id"]))
    print(f"RNA {rna.n_obs} cells, ATAC {atac.n_obs} cells, shared barcodes {len(shared)}")
    if len(shared) == 0:
        raise SystemExit("No shared barcodes: inspect obs_names / obs columns to pair cells.")
    if subset:
        rng = np.random.default_rng(0)
        shared = shared[np.sort(rng.choice(len(shared), int(len(shared) * subset), replace=False))]
        print(f"DEBUG subset: {len(shared)} cells (do not report this FOSCTTM)")
    rna = rna[rna.obs_names[pd.Index(rna.obs["pair_id"]).get_indexer(shared)]].copy()
    atac = atac[atac.obs_names[pd.Index(atac.obs["pair_id"]).get_indexer(shared)]].copy()
    assert (rna.obs["pair_id"].values == atac.obs["pair_id"].values).all()
    agree = (rna.obs["cell_type"].astype(str).values == atac.obs["cell_type"].astype(str).values).mean()
    print(f"cell_type agreement across paired cells: {agree:.3f}")

    # --- RNA (tutorial Stage 1) ---
    rna.layers["counts"] = rna.X.copy()
    sc.pp.normalize_total(rna)
    sc.pp.log1p(rna)
    sc.pp.scale(rna)
    sc.tl.pca(rna, n_comps=100, svd_solver="auto")

    # --- ATAC ---
    scglue.data.lsi(atac, n_components=100, n_iter=15)

    # --- Guidance graph ---
    scglue.data.get_gene_annotation(rna, gtf=str(GTF), gtf_by="gene_name")
    rna = rna[:, rna.var["chrom"].notna()].copy()  # drop genes not found in the GTF
    split = atac.var_names.str.split(r"[:-]")
    atac.var["chrom"] = split.map(lambda x: x[0])
    atac.var["chromStart"] = split.map(lambda x: x[1]).astype(int)
    atac.var["chromEnd"] = split.map(lambda x: x[2]).astype(int)
    # scglue >=0.3 calls it the "guidance" graph; 0.2.x (the paper's version) calls it the "prior" graph.
    if hasattr(scglue.genomics, "rna_anchored_guidance_graph"):
        guidance = scglue.genomics.rna_anchored_guidance_graph(rna, atac)
    else:
        guidance = scglue.genomics.rna_anchored_prior_graph(rna, atac)
    if hasattr(scglue.graph, "check_graph"):
        scglue.graph.check_graph(guidance, [rna, atac])

    # Strip columns that h5ad cannot write
    for a in (rna, atac):
        for col in list(a.var.columns):
            if a.var[col].dtype == object and not all(isinstance(v, str) for v in a.var[col].dropna()):
                a.var[col] = a.var[col].astype(str)
    rna.write(WORK / "rna-pp.h5ad", compression="gzip")
    atac.write(WORK / "atac-pp.h5ad", compression="gzip")
    nx.write_graphml(guidance, WORK / "guidance.graphml.gz")
    print("scglue version:", scglue.__version__)


def train(seed: int) -> None:
    import anndata as ad
    import networkx as nx
    import scglue
    import scglue.metrics  # not imported by scglue/__init__ in 0.2.x
    import torch

    set_seeds(seed)
    RES.mkdir(exist_ok=True)
    rna = ad.read_h5ad(WORK / "rna-pp.h5ad")
    atac = ad.read_h5ad(WORK / "atac-pp.h5ad")
    guidance = nx.read_graphml(WORK / "guidance.graphml.gz")

    # --- Tutorial Stage 2 ---
    scglue.models.configure_dataset(rna, "NB", use_highly_variable=True,
                                    use_layer="counts", use_rep="X_pca")
    scglue.models.configure_dataset(atac, "NB", use_highly_variable=True, use_rep="X_lsi")
    guidance_hvf = guidance.subgraph(chain(
        rna.var.query("highly_variable").index,
        atac.var.query("highly_variable").index,
    )).copy()

    # Check, rather than assume, that the model accepts a random_seed argument.
    if "random_seed" not in inspect.signature(scglue.models.SCGLUEModel.__init__).parameters:
        raise SystemExit("SCGLUEModel has no random_seed argument in this version; "
                         "check scglue/models/scglue.py and update this script.")
    glue = scglue.models.fit_SCGLUE(
        {"rna": rna, "atac": atac}, guidance_hvf,
        init_kws={"random_seed": seed},
        fit_kws={"directory": str(WORK / f"glue_seed{seed}")},
    )
    glue.save(WORK / f"glue_seed{seed}.dill")

    # Integration consistency diagnostic recommended by the authors (>0.05 is OK)
    try:
        dx = scglue.models.integration_consistency(
            glue, {"rna": rna, "atac": atac}, guidance_hvf, count_layers={"rna": "counts"})
        consistency = dx.to_dict(orient="list")
    except Exception as e:  # diagnostic only; never block the FOSCTTM result
        consistency = f"failed: {e!r}"

    x = glue.encode_data("rna", rna)
    y = glue.encode_data("atac", atac)
    assert (rna.obs["pair_id"].values == atac.obs["pair_id"].values).all(), "cells must be paired in order"
    fx, fy = scglue.metrics.foscttm(x, y)
    out = {
        "seed": seed,
        "n_cells": int(rna.n_obs),
        "foscttm": float(np.concatenate([fx, fy]).mean()),
        "foscttm_rna_to_atac": float(np.mean(fx)),
        "foscttm_atac_to_rna": float(np.mean(fy)),
        "consistency": consistency,
        "scglue_version": scglue.__version__,
        "torch_version": torch.__version__,
        "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu",
    }
    with open(RES / f"foscttm_seed{seed}.json", "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: out[k] for k in ("seed", "n_cells", "foscttm", "gpu")}))


def summarize() -> None:
    import pandas as pd

    rows = [json.load(open(p)) for p in sorted(RES.glob("foscttm_seed*.json"))]
    df = pd.DataFrame(rows)[["seed", "n_cells", "foscttm", "foscttm_rna_to_atac",
                             "foscttm_atac_to_rna", "scglue_version", "gpu"]]
    df.to_csv(RES / "per_seed.csv", index=False)
    print(df.to_string(index=False))
    print(f"\nFOSCTTM over {len(df)} seeds: mean {df.foscttm.mean():.4f} "
          f"± s.d. {df.foscttm.std(ddof=1):.4f}")
    pd.DataFrame([{"n_seeds": len(df), "mean": df.foscttm.mean(),
                   "sd": df.foscttm.std(ddof=1)}]).to_csv(RES / "summary.csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    sp = sub.add_parser("prep"); sp.add_argument("--subset", type=float, default=None)
    st = sub.add_parser("train"); st.add_argument("--seed", type=int, default=0)
    sub.add_parser("summarize")
    a = p.parse_args()
    os.chdir(Path(__file__).resolve().parent)
    {"prep": lambda: prep(a.subset), "train": lambda: train(a.seed),
     "summarize": summarize}[a.cmd]()

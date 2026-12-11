#!/usr/bin/env bash
# Run on a CARC login node (compute nodes may have no internet).
# URLs are the ones given in the authors' docs tutorial (Stage 1).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p data && cd data
wget -nc http://download.gao-lab.org/GLUE/tutorial/Chen-2019-RNA.h5ad
wget -nc http://download.gao-lab.org/GLUE/tutorial/Chen-2019-ATAC.h5ad
wget -nc ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.chr_patch_hapl_scaff.annotation.gtf.gz
ls -lh

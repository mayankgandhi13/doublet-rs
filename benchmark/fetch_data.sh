#!/usr/bin/env bash
# Downloads the benchmark datasets and converts them to the .rds files
# run_one.R reads. Safe to re-run: finished steps are skipped.
#
# Usage (from the repository root):
#   benchmark/fetch_data.sh                 # download + prepare everything
#   benchmark/fetch_data.sh download        # download only (e.g. on a login node)
#
# Environment:
#   DATA_DIR  where everything goes               [benchmark/data]
#   RSCRIPT   how to run R with hdf5r and Seurat  [Rscript]
#             e.g. "docker run --rm -v $PWD:$PWD -w $PWD doubletrs-bench Rscript"
#
# Datasets (about 6 GB downloaded, 10 GB after preparation):
#   pdx-MULTI, pbmc-ch, HMEC-orig-MULTI   Xi & Li (2021) benchmark, Zenodo 4062232:
#                                         10k / 15k / 26k cells with experimentally
#                                         identified doublets (accuracy)
#   pbmc-68k      10x Genomics "Fresh 68k PBMCs (Donor A)", Zheng et al. 2017
#   brain-*       10x Genomics "1.3 Million Brain Cells from E18 Mice",
#                 nested random subsamples of 10k, 25k, 50k, 100k and 200k cells
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
DATA_DIR=${DATA_DIR:-$repo/benchmark/data}
RSCRIPT=${RSCRIPT:-Rscript}
step=${1:-all}
raw=$DATA_DIR/raw
mkdir -p "$raw"

tenx=https://cf.10xgenomics.com/samples/cell-exp
brain_url=$tenx/1.3.0/1M_neurons/1M_neurons_filtered_gene_bc_matrices_h5.h5
pbmc_url=$tenx/1.1.0/fresh_68k_pbmc_donor_a/fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz

fetch() { # url dest
  if [ -s "$2" ]; then echo "have $(basename "$2")"; return; fi
  echo "downloading $(basename "$2")"
  if ! curl -fL --retry 5 -C - -o "$2.part" "$1"; then
    echo "Download failed: $1" >&2
    echo "Find the file on https://www.10xgenomics.com/datasets and save it as $2" >&2
    exit 1
  fi
  mv "$2.part" "$2"
}

# ---- Download --------------------------------------------------------------

python3 -I "$repo/validation/fetch_dataset.py" --out "$DATA_DIR" pdx-MULTI pbmc-ch HMEC-orig-MULTI
fetch "$brain_url" "$raw/1M_neurons_filtered_gene_bc_matrices_h5.h5"
fetch "$pbmc_url" "$raw/fresh_68k_pbmc_donor_a.tar.gz"
(cd "$raw" && sha256sum 1M_neurons_filtered_gene_bc_matrices_h5.h5 fresh_68k_pbmc_donor_a.tar.gz \
  > SHA256SUMS && cat SHA256SUMS)
[ "$step" = download ] && exit 0

# ---- Prepare ---------------------------------------------------------------

if [ ! -s "$DATA_DIR/pbmc-68k.rds" ]; then
  mkdir -p "$raw/pbmc-68k"
  tar -xzf "$raw/fresh_68k_pbmc_donor_a.tar.gz" -C "$raw/pbmc-68k"
  mtx_dir=$(dirname "$(find "$raw/pbmc-68k" -name matrix.mtx | head -n 1)")
  $RSCRIPT "$repo/benchmark/prepare_data.R" mtx "$mtx_dir" "$DATA_DIR/pbmc-68k.rds"
fi

if [ ! -s "$DATA_DIR/brain-200k.rds" ]; then
  $RSCRIPT "$repo/benchmark/prepare_data.R" h5 "$raw/1M_neurons_filtered_gene_bc_matrices_h5.h5" \
    "$DATA_DIR/brain" 10000 25000 50000 100000 200000
fi

ls -lh "$DATA_DIR"/*.rds

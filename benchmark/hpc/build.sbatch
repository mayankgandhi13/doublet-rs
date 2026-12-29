#!/bin/bash
# Builds the benchmark Apptainer image on Explorer. From the repository root:
#
#   mkdir -p /scratch/$USER/doublet-rs/logs
#   sbatch benchmark/hpc/build.sbatch
#
# If unprivileged (--fakeroot) builds are not allowed, build the Docker image
# on your laptop and convert it instead (see benchmark/README.md):
#   docker save doubletrs-bench -o doubletrs-bench.tar
#   apptainer build doubletrs-bench.sif docker-archive://doubletrs-bench.tar
#SBATCH --job-name=doubletrs-build
#SBATCH --partition=short
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/scratch/%u/doublet-rs/logs/%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load apptainer 2>/dev/null || true
SIF=${SIF:-/scratch/$USER/doublet-rs/doubletrs-bench.sif}
export APPTAINER_CACHEDIR=/scratch/$USER/apptainer-cache APPTAINER_TMPDIR=/scratch/$USER/apptainer-tmp
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR" "$(dirname "$SIF")"

apptainer build --fakeroot --force "$SIF" benchmark/container/doubletrs-bench.def
apptainer exec "$SIF" Rscript -e 'for (p in c("Seurat", "DoubletFinder", "doubletrs")) cat(p, as.character(packageVersion(p)), "\n")'

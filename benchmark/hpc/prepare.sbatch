#!/bin/bash
# Downloads and prepares every benchmark dataset into $DATA_DIR. From the
# repository root, after hpc/build.sbatch:
#
#   sbatch benchmark/hpc/prepare.sbatch
#
# Runs on a compute node because the 1.3M-cell brain file is 4 GB and
# subsampling it takes ~10 GB of memory. Compute nodes need outbound internet;
# if they have none, run benchmark/fetch_data.sh on a login node first (it
# only downloads) and then submit this job, which skips finished downloads.
#SBATCH --job-name=doubletrs-prepare
#SBATCH --partition=short
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --output=/scratch/%u/doublet-rs/logs/%x-%j.out

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load apptainer 2>/dev/null || true
export SIF=${SIF:-/scratch/$USER/doublet-rs/doubletrs-bench.sif}
export DATA_DIR=${DATA_DIR:-/scratch/$USER/doublet-rs/data}
export RSCRIPT="apptainer exec -B $DATA_DIR -B $SLURM_SUBMIT_DIR $SIF Rscript"
bash benchmark/fetch_data.sh

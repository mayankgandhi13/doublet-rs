#!/bin/bash
# Runs benchmark cases as a Slurm array on Explorer, one case per task, inside
# the Apptainer image. Slurm's --mem is enforced by the job's memory cgroup,
# and run_case.sh refuses to start unless that cap is really in force.
#
# From the repository root, after hpc/build.sbatch and hpc/prepare.sbatch:
#
#   # headline grid, hard 16 GiB cap
#   sbatch --mem=16G --array=1-$(grep -vc '^#' benchmark/cases/capped.tsv)%12 \
#     benchmark/hpc/bench.sbatch benchmark/cases/capped.tsv capped-16G
#
#   # uncapped reference runs on a large-memory node
#   sbatch --mem=256G --array=1-$(grep -vc '^#' benchmark/cases/reference.tsv) \
#     benchmark/hpc/bench.sbatch benchmark/cases/reference.tsv reference
#
# Timings vary between node types. To keep them comparable, pin one CPU type:
# list the features with  sinfo -p short -o "%f" | sort -u  and add, e.g.,
# --constraint=<feature> to both sbatch commands. Each result records its CPU.
#SBATCH --job-name=doubletrs-bench
#SBATCH --partition=short
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --output=/scratch/%u/doublet-rs/logs/%x-%A_%a.out

set -euo pipefail
cases=${1:?usage: bench.sbatch <cases.tsv> <results subdir>}
label=${2:?usage: bench.sbatch <cases.tsv> <results subdir>}
cd "$SLURM_SUBMIT_DIR"

SIF=${SIF:-/scratch/$USER/doublet-rs/doubletrs-bench.sif}
DATA_DIR=${DATA_DIR:-/scratch/$USER/doublet-rs/data}
OUT_DIR=$SLURM_SUBMIT_DIR/benchmark/results/$label
mkdir -p "$OUT_DIR"

line=$(grep -v '^#' "$cases" | sed -n "${SLURM_ARRAY_TASK_ID}p")
IFS=$'\t' read -r dataset tool seed <<< "$line"
echo "task $SLURM_ARRAY_TASK_ID: $dataset $tool seed $seed on $(hostname), --mem=${SLURM_MEM_PER_NODE}M"

# Require the cap only for capped grids (memory requests up to 64 GiB).
mem_gib=$((SLURM_MEM_PER_NODE / 1024))
require=""
[ "$mem_gib" -le 64 ] && require=$mem_gib

module load apptainer 2>/dev/null || true
apptainer exec --cleanenv \
  --env BENCH_REQUIRE_CAP_GIB="$require",BENCH_PK="${BENCH_PK:-0.09}",BENCH_ALLOW_SWAP="${BENCH_ALLOW_SWAP:-0}" \
  --env SLURM_JOB_ID="$SLURM_ARRAY_JOB_ID",SLURM_ARRAY_TASK_ID="$SLURM_ARRAY_TASK_ID" \
  -B "$SLURM_SUBMIT_DIR/benchmark:/bench:ro" -B "$DATA_DIR:/data:ro" -B "$OUT_DIR:/out" \
  "$SIF" bash /bench/run_case.sh "$tool" "/data/$dataset.rds" "$seed" "$SLURM_CPUS_PER_TASK" /out

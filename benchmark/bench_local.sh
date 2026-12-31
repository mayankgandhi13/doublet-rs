#!/usr/bin/env bash
# Runs a list of benchmark cases one after another on this machine, each in
# its own container (or cgroup) with a hard memory cap and swap disabled.
#
# Usage (from the repository root):
#   benchmark/bench_local.sh benchmark/cases/smoke.tsv
#   benchmark/bench_local.sh benchmark/cases/laptop.tsv
#
# Environment (defaults in brackets):
#   MODE      docker | systemd | native                          [docker]
#             docker:  docker run --memory=$CAP --memory-swap=$CAP
#             systemd: systemd-run --user --scope -p MemoryMax=$CAP
#                      -p MemorySwapMax=0 (Linux without Docker; needs R and
#                      both packages installed natively)
#             native:  no cap, for macOS; the machine itself is the limit.
#                      Records peak RSS with /usr/bin/time -l. Not a hard cap:
#                      macOS compresses and swaps memory instead of failing.
#   CAP       memory cap                                         [16g]
#   CPUS      CPUs given to each run, and doubletrs threads      [8]
#   IMAGE     container image                                    [doubletrs-bench]
#   DATA_DIR  directory with <dataset>.rds                       [benchmark/data]
#   OUT_DIR   results directory                                  [benchmark/results/laptop-$CAP]
#
# Docker Desktop (macOS/Windows) runs containers in a VM: give the VM more
# memory than CAP (Settings > Resources), or the VM, not CAP, is the limit.
set -euo pipefail

cases=${1:?usage: bench_local.sh <cases.tsv>}
MODE=${MODE:-docker}
CAP=${CAP:-16g}
CPUS=${CPUS:-8}
IMAGE=${IMAGE:-doubletrs-bench}
repo=$(cd "$(dirname "$0")/.." && pwd)
DATA_DIR=$(cd "${DATA_DIR:-$repo/benchmark/data}" && pwd)
OUT_DIR=${OUT_DIR:-$repo/benchmark/results/laptop-$CAP}
mkdir -p "$OUT_DIR"
OUT_DIR=$(cd "$OUT_DIR" && pwd)
cap_gib=$(echo "$CAP" | awk '/[gG]$/ {sub(/[gG]$/, ""); print; exit} {print $0 / 2^30}')

grep -v '^#' "$cases" | while IFS=$'\t' read -r dataset tool seed; do
  [ -n "$dataset" ] || continue
  if [ ! -f "$DATA_DIR/$dataset.rds" ]; then
    echo "skip $dataset: $DATA_DIR/$dataset.rds not found" >&2
    continue
  fi
  case $MODE in
    docker)
      docker run --rm --memory="$CAP" --memory-swap="$CAP" --cpus="$CPUS" \
        -e BENCH_REQUIRE_CAP_GIB="$cap_gib" -e BENCH_PK="${BENCH_PK:-0.09}" \
        -e BENCH_PREPROCESS="${BENCH_PREPROCESS:-seurat}" \
        -v "$repo/benchmark:/bench:ro" -v "$DATA_DIR:/data:ro" -v "$OUT_DIR:/out" \
        "$IMAGE" bash /bench/run_case.sh "$tool" "/data/$dataset.rds" "$seed" "$CPUS" /out \
        < /dev/null
      ;;
    systemd)
      systemd-run --user --scope --quiet -p MemoryMax="$CAP" -p MemorySwapMax=0 \
        env BENCH_REQUIRE_CAP_GIB="$cap_gib" \
        bash "$repo/benchmark/run_case.sh" "$tool" "$DATA_DIR/$dataset.rds" "$seed" "$CPUS" "$OUT_DIR" \
        < /dev/null
      ;;
    native)
      run_id="${dataset}__${tool}__seed${seed}"
      flag=-v; [ "$(uname)" = Darwin ] && flag=-l
      echo "$run_id: native run, no cap"
      /usr/bin/time "$flag" Rscript "$repo/benchmark/run_one.R" "$tool" "$DATA_DIR/$dataset.rds" \
        "$seed" "$CPUS" "$OUT_DIR" > "$OUT_DIR/$run_id.log" 2> "$OUT_DIR/$run_id.time" < /dev/null || true
      { echo "run_id=$run_id"; echo "host=$(hostname)"; echo "cap_gib=NA"
        [ "$(uname)" = Darwin ] && echo "host_ram_gib=$(sysctl -n hw.memsize | awk '{printf "%.2f", $1 / 2^30}')"
        [ "$(uname)" = Darwin ] && echo "swap_used_after=$(sysctl -n vm.swapusage | tr ' ' '_')"
      } > "$OUT_DIR/$run_id.meta"
      ;;
    *) echo "unknown MODE=$MODE" >&2; exit 2 ;;
  esac
done
echo "results in $OUT_DIR; summarise with: Rscript benchmark/report.R benchmark/results"

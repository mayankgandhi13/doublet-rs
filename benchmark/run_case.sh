#!/usr/bin/env bash
# Runs one benchmark case (run_one.R) in a fresh R process and records the
# evidence that makes its memory number trustworthy:
#
#   - the memory cap actually in force, read from the cgroup (Docker
#     --memory, systemd MemoryMax, or Slurm --mem all end up there)
#   - whether swap was possible (a "16 GB" run that swaps proves nothing)
#   - the cgroup's OOM-kill counter before and after, so a killed run is
#     reported as OOM only when the kernel says so
#   - resident memory sampled once a second, for memory-over-time plots
#
# Usage: run_case.sh <tool> <data.rds> <seed> <threads> <out_dir>
#
# Environment:
#   BENCH_REQUIRE_CAP_GIB=16  refuse to run unless a cap <= 16 GiB is in force
#   BENCH_ALLOW_SWAP=1        run even if the process could swap (not for
#                             headline numbers)
set -uo pipefail

if [ $# -ne 5 ]; then
  echo "usage: run_case.sh <tool> <data.rds> <seed> <threads> <out_dir>" >&2
  exit 2
fi
tool=$1 data=$2 seed=$3 threads=$4 out=$5
here=$(cd "$(dirname "$0")" && pwd)
dataset=$(basename "${data%.rds}")
run_id="${dataset}__${tool}__seed${seed}"
mkdir -p "$out"
meta="$out/$run_id.meta"

# ---- Find the memory cap in force ------------------------------------------
# Walk from this process's cgroup up to the root and keep the smallest limit,
# since a limit may sit on a parent (Slurm job vs step, Docker's root view).

unlimited=9223372036854771712
min_limit() { # prints the smaller of two byte counts ("max" = none)
  local a=$1 b=$2
  [ "$a" = max ] && { echo "$b"; return; }
  [ "$b" = max ] && { echo "$a"; return; }
  [ "$a" -le "$b" ] && echo "$a" || echo "$b"
}

cg_version=none cg_dir="" mem_limit=max swap_limit=max
if [ -f /sys/fs/cgroup/cgroup.controllers ]; then
  cg_version=2
  rel=$(awk -F: '$1 == "0" {print $3}' /proc/self/cgroup)
  dir=/sys/fs/cgroup$rel
  [ -d "$dir" ] || dir=/sys/fs/cgroup
  while :; do
    if [ -f "$dir/memory.max" ]; then
      v=$(cat "$dir/memory.max")
      new=$(min_limit "$mem_limit" "$v")
      if [ "$new" != "$mem_limit" ]; then mem_limit=$new; cg_dir=$dir; fi
    fi
    [ -f "$dir/memory.swap.max" ] && swap_limit=$(min_limit "$swap_limit" "$(cat "$dir/memory.swap.max")")
    [ "$dir" = /sys/fs/cgroup ] && break
    dir=$(dirname "$dir")
  done
elif [ -d /sys/fs/cgroup/memory ]; then
  cg_version=1
  rel=$(awk -F: '$2 ~ /(^|,)memory(,|$)/ {print $3}' /proc/self/cgroup)
  dir=/sys/fs/cgroup/memory$rel
  [ -d "$dir" ] || dir=/sys/fs/cgroup/memory
  memsw=max
  while :; do
    if [ -f "$dir/memory.limit_in_bytes" ]; then
      v=$(cat "$dir/memory.limit_in_bytes"); [ "$v" -ge "$unlimited" ] && v=max
      new=$(min_limit "$mem_limit" "$v")
      if [ "$new" != "$mem_limit" ]; then mem_limit=$new; cg_dir=$dir; fi
    fi
    if [ -f "$dir/memory.memsw.limit_in_bytes" ]; then
      v=$(cat "$dir/memory.memsw.limit_in_bytes"); [ "$v" -ge "$unlimited" ] && v=max
      memsw=$(min_limit "$memsw" "$v")
    fi
    [ "$dir" = /sys/fs/cgroup/memory ] && break
    dir=$(dirname "$dir")
  done
  # cgroup v1 limits memory+swap together; swap allowed = memsw - mem.
  if [ "$memsw" != max ] && [ "$mem_limit" != max ]; then
    swap_limit=$((memsw - mem_limit))
  fi
fi

mem_total=$(awk '/^MemTotal/ {print $2 * 1024}' /proc/meminfo)
swap_total=$(awk '/^SwapTotal/ {print $2 * 1024}' /proc/meminfo)
# No swap device means no swap, whatever the cgroup allows.
[ "${swap_total:-0}" -eq 0 ] && swap_limit=0
to_gib() { [ "$1" = max ] && echo NA || awk -v b="$1" 'BEGIN {printf "%.2f", b / 2^30}'; }

oom_kills() { # kernel's OOM-kill count for the capped cgroup
  [ -n "$cg_dir" ] || { echo NA; return; }
  local f
  for f in "$cg_dir/memory.events" "$cg_dir/memory.oom_control"; do
    if [ -f "$f" ]; then
      awk '$1 == "oom_kill" {print $2; found = 1} END {if (!found) print "NA"}' "$f"
      return
    fi
  done
  echo NA
}
cgroup_peak() { # cgroup's own peak usage; includes page cache, so >= RSS
  local f
  for f in "$cg_dir/memory.peak" "$cg_dir/memory.max_usage_in_bytes"; do
    [ -n "$cg_dir" ] && [ -f "$f" ] && { to_gib "$(cat "$f")"; return; }
  done
  echo NA
}

cap_gib=$(to_gib "$mem_limit")
swap_gib=$(to_gib "$swap_limit")
echo "$run_id: memory cap ${cap_gib} GiB (cgroup v$cg_version), swap allowed ${swap_gib} GiB," \
     "host RAM $(to_gib "$mem_total") GiB"

# ---- Refuse runs whose cap would not back the claim ------------------------

refuse() { # records the refusal, so it shows in the report instead of vanishing
  printf '%s\n' "REFUSING: $*" >&2
  printf 'run_id=%s\nexit_code=3\nrefused=%s\ncap_gib=%s\nswap_allowed_gib=%s\nhost=%s\n' \
    "$run_id" "$*" "$cap_gib" "$swap_gib" "$(hostname)" > "$meta"
  exit 3
}

if [ -n "${BENCH_REQUIRE_CAP_GIB:-}" ]; then
  if [ "$mem_limit" = max ] || awk -v c="$cap_gib" -v r="$BENCH_REQUIRE_CAP_GIB" 'BEGIN {exit !(c > r + 0.01)}'; then
    refuse "BENCH_REQUIRE_CAP_GIB=$BENCH_REQUIRE_CAP_GIB but the cap in force is ${cap_gib} GiB." \
      "Run under docker --memory, systemd-run -p MemoryMax, or sbatch --mem."
  fi
fi
if [ "$swap_limit" != 0 ] && [ "${BENCH_ALLOW_SWAP:-0}" != 1 ]; then
  refuse "this process could use ${swap_gib} GiB of swap, so a completed run would not prove" \
    "it fits in RAM. Use docker --memory-swap equal to --memory, systemd-run -p MemorySwapMax=0," \
    "or set BENCH_ALLOW_SWAP=1 for runs that are not headline numbers."
fi

# ---- Run, sampling resident memory -----------------------------------------

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
rm -f "$out/$run_id.pid" "$out/$run_id.csv"
oom_before=$(oom_kills)
t0=$(date +%s.%N)

Rscript "$here/run_one.R" "$tool" "$data" "$seed" "$threads" "$out" > "$out/$run_id.log" 2>&1 &
rpid=$!

(
  # RSS splits into anonymous memory (the process's own allocations) and
  # mapped file pages, which the kernel can drop whenever memory is short
  # (doubletrs maps its large scaled matrices from a file).
  printf 'seconds\trss_gib\tswap_gib\tanon_gib\tfile_gib\n'
  while kill -0 "$rpid" 2>/dev/null; do
    pid=$(cat "$out/$run_id.pid" 2>/dev/null || echo "$rpid")
    awk -v t="$(date +%s.%N)" -v t0="$t0" '
      /^VmRSS/ {r = $2} /^VmSwap/ {s = $2} /^RssAnon/ {a = $2} /^RssFile/ {f = $2}
      END {if (r != "") printf "%.1f\t%.3f\t%.3f\t%.3f\t%.3f\n", t - t0, r / 2^20, s / 2^20, a / 2^20, f / 2^20}' \
      "/proc/$pid/status" 2>/dev/null
    sleep 1
  done
) > "$out/$run_id.rss.tsv" &
sampler=$!

wait "$rpid"
code=$?
t1=$(date +%s.%N)
wait "$sampler" 2>/dev/null
oom_after=$(oom_kills)

oom_killed=NA
if [ "$oom_before" != NA ] && [ "$oom_after" != NA ]; then
  [ "$oom_after" -gt "$oom_before" ] && oom_killed=1 || oom_killed=0
fi
# R refuses a single allocation larger than the memory it can get (e.g.
# DoubletFinder's distance matrix) with an error instead of being killed.
alloc_refused=$(grep -o 'cannot allocate vector of size [0-9.]* [GMK]b' "$out/$run_id.log" | head -n 1 |
  awk '{print $(NF-1), $NF}')

cat > "$meta" <<EOF
run_id=$run_id
exit_code=$code
oom_killed=$oom_killed
alloc_refused=${alloc_refused:-NA}
wall_seconds=$(awk -v a="$t0" -v b="$t1" 'BEGIN {printf "%.1f", b - a}')
cap_gib=$cap_gib
swap_allowed_gib=$swap_gib
cgroup_version=$cg_version
cgroup_peak_gib=$(cgroup_peak)
host_ram_gib=$(to_gib "$mem_total")
host=$(hostname)
cpu_model=$(awk -F': ' '/^model name/ {print $2; exit}' /proc/cpuinfo)
cpus_available=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc)
slurm_job=${SLURM_JOB_ID:-NA}${SLURM_ARRAY_TASK_ID:+_$SLURM_ARRAY_TASK_ID}
EOF

if [ "$code" -eq 0 ]; then
  echo "$run_id: ok ($(tail -n 1 "$out/$run_id.log"))"
elif [ "$oom_killed" = 1 ] || [ "$code" -eq 137 ]; then
  echo "$run_id: killed, out of memory (exit $code, OOM kill recorded: $oom_killed)"
elif [ -n "$alloc_refused" ]; then
  echo "$run_id: out of memory: R could not allocate $alloc_refused"
else
  echo "$run_id: FAILED (exit $code); see $out/$run_id.log" >&2
fi
exit 0

#!/bin/bash
# run-study.sh: the measurements of README.md, one at a time (use an idle machine).
#   ./run-study.sh [OUTDIR]     default ./study
#   ONLY=REGEX ./run-study.sh   only the runs whose name matches
# Builds must exist (make cpu gpu).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${1:-$HERE/study}; mkdir -p "$OUT"

# A laptop slows down by 5-10 times under sustained load, and its temperature and clocks do not
# say when it has recovered. So a short probe runs before and after every measurement, on the
# same processor: the run starts once the probe is at full speed (waiting up to WAIT minutes)
# and is repeated if it is not afterwards. Set the limits (s) a little above what an idle, cool
# machine gives.
GPU_OK=${GPU_OK:-1.4}     # amr-gpu-8-fp32 --n 64 --levels 0
CPU_OK=${CPU_OK:-0.95}    # amr-cpu-8 --n 32 --levels 0, all hardware threads
WAIT=${WAIT:-60}
TRIES=${TRIES:-3}
export OMP_PROC_BIND=true

ALL=$(env -u OMP_NUM_THREADS nproc)   # nproc follows OMP_NUM_THREADS

probe() { # probe gpu|cpu: wall time in s
    if [ "$1" = gpu ]; then "$HERE/amr-gpu-8-fp32" --n 64 --levels 0 --out /dev/null
    else OMP_NUM_THREADS=$ALL "$HERE/amr-cpu-8" --n 32 --levels 0 --out /dev/null
    fi | awk '$1=="wall" {print $2}'
}
fast() { awk -v t="$1" -v m="$2" 'BEGIN {exit !(t > 0 && t <= m)}'; }

run() { # run <name> <program> <options...>
    local name=$1 dev=cpu ok=$CPU_OK before after k try; shift
    case $1 in amr-gpu*) dev=gpu; ok=$GPU_OK;; esac
    if [ -n "${ONLY:-}" ] && ! [[ $name =~ $ONLY ]]; then return; fi
    for try in $(seq "$TRIES"); do
        for k in $(seq "$WAIT"); do before=$(probe $dev); fast "$before" "$ok" && break; sleep 60; done
        "$HERE/$1" "${@:2}" --out "$OUT/$name.txt" > "$OUT/$name.log" 2>&1 || echo "$name FAILED"
        after=$(probe $dev)
        fast "$before" "$ok" && fast "$after" "$ok" && break
    done
    echo "== $name (probe before $before s, after $after s$(fast "$before" "$ok" && fast "$after" "$ok" || echo ': SLOWED'))"
    sed -n '2,4p' "$OUT/$name.log"
}

# Short runs first: the long ones heat the machine.
for p in 4-fp32 8-fp32 4 8; do
    for l in 1 2; do run gpu-$p-L$l amr-gpu-$p --levels $l; done
done
run gpu-8-fp32-u64 amr-gpu-8-fp32 --n 64 --levels 0
run gpu-8-fp32-u128 amr-gpu-8-fp32 --n 128 --levels 0
# Where the time goes (waits for the device after every kernel).
for p in 4-fp32 8-fp32 4 8; do run gpu-$p-L2-timers amr-gpu-$p --levels 2 --timers; done
run gpu-8-fp32-L3 amr-gpu-8-fp32 --levels 3
run gpu-4-fp32-L3 amr-gpu-4-fp32 --levels 3
# One launch per block, as chicken does.
for p in 8-fp32 8 4-fp32 4; do run gpu-$p-L2-perblock amr-gpu-$p --levels 2 --per-block; done
run gpu-8-u128 amr-gpu-8 --n 128 --levels 0
# The same source on the CPU: every hardware thread, and one per physical core.
for t in $ALL $(( ALL / 2 )); do
    for p in 4-fp32 8-fp32 4 8; do OMP_NUM_THREADS=$t run cpu$t-$p-L2 amr-cpu-$p --levels 2; done
done
OMP_NUM_THREADS=$ALL run cpu$ALL-8-u128 amr-cpu-8 --n 128 --levels 0
OMP_NUM_THREADS=1 run cpu1-8-L2 amr-cpu-8 --levels 2
python3 "$HERE/validate.py" "$OUT"/*.txt

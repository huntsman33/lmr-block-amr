#!/bin/bash
# run-study.sh: the structured-wedge AMR validation study.
#
#   ./run-study.sh uniform N     uniform mesh, N cells per unit length (32, 64, 128)
#   ./run-study.sh amr           base N=32, then adapt + restart twice (finest level = 128);
#                                leaf size WEDGE_BS (default 8), run in study/amr-bs<WEDGE_BS>
#   ./run-study.sh all           uniform 32, 64, 128, then amr with 8x8 and 16x16 leaves
#   ./run-study.sh validate      validate.py on every finished run, plus the cost table
#
# Runs go in ./study/<name>, one at a time (benchmark on an idle machine).
# Each AMR cycle restarts from the solution transferred by lmr-amr.
# LMR_AMR_ARGS adds lmr-amr adapt options (e.g. --f-refine=0.3 --buffer=0); AMR_TAG suffixes the run directory.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"

# Cells, last NK step and stop reason of the run in lmrsim/ of the current directory.
run_stats() {
    local cells steps reason
    cells=$(awk '!/^#/ {n += $4} END {print n}' lmrsim/blocks.list)
    steps=$(awk 'NR > 1 {s = $1} END {print s}' lmrsim/diagnostics/nk-diagnostics)
    reason=$(grep -o 'STOP-REASON: [a-z-]*' "$1" | sed 's/STOP-REASON: //' || echo "failed")
    echo "$cells $steps $reason"
}

solve() { # solve <log>
    local t0 t1
    t0=$(date +%s.%N)
    lmr run > "$1" 2>&1 || true
    t1=$(date +%s.%N)
    echo "$t1 - $t0" | bc
}

prep_case() { # prep_case <dir> <N>
    rm -rf "$1"; mkdir -p "$1"; cd "$1"
    cp "$HERE"/{grid.lua,job.lua,ideal-air.lua} .
    lmr prep-gas -i ideal-air.lua -o ideal-air.gas > /dev/null
    WEDGE_N=$2 lmr prep-grid --job=grid.lua > prep-grid.log
    lmr prep-sim --job=job.lua > prep-sim.log
}

uniform() {
    local N=$1 dir="$STUDY/uniform-$1"
    prep_case "$dir" "$N"
    local wall; wall=$(solve run.log)
    read -r cells steps reason <<< "$(run_stats run.log)"
    echo "uniform-$N cells=$cells steps=$steps cell_steps=$((cells * steps)) wall=$wall stop=$reason" | tee summary.txt
}

amr() {
    local dir="$STUDY/amr-bs${WEDGE_BS:-8}${AMR_TAG:-}"
    prep_case "$dir" 32
    local total_cs=0 total_wall=0 c
    for c in 0 1 2; do
        if [ "$c" -gt 0 ]; then
            lmr-amr adapt ${LMR_AMR_ARGS:-} --out=lmrsim-next > "adapt-$c.log"
            mv lmrsim "lmrsim-cycle$((c - 1))"
            mv lmrsim-next lmrsim
        fi
        local wall; wall=$(solve "run-$c.log")
        read -r cells steps reason <<< "$(run_stats "run-$c.log")"
        total_cs=$((total_cs + cells * steps))
        total_wall=$(echo "$total_wall + $wall" | bc)
        echo "amr-cycle$c cells=$cells steps=$steps cell_steps=$((cells * steps)) wall=$wall stop=$reason"
    done | tee summary-cycles.txt
    total_cs=$(awk -F'cell_steps=' '{split($2, a, " "); s += a[1]} END {print s}' summary-cycles.txt)
    total_wall=$(awk -F'wall=' '{split($2, a, " "); s += a[1]} END {print s}' summary-cycles.txt)
    local last; last=$(tail -1 summary-cycles.txt)
    echo "amr $(echo "$last" | grep -o 'cells=[0-9]*') steps=all-cycles cell_steps=$total_cs wall=$total_wall stop=$(echo "$last" | grep -o 'stop=.*' | cut -d= -f2)" | tee summary.txt
}

validate() {
    local d
    for d in "$STUDY"/uniform-32 "$STUDY"/uniform-64 "$STUDY"/uniform-128 "$STUDY"/amr-bs*; do
        [ -f "$d/summary.txt" ] || continue
        (cd "$d" && printf "%-12s %s\n    %s\n" "$(basename "$d")" "$(python3 "$HERE/validate.py")" "$(cat summary.txt)")
    done
}

case "${1:-}" in
    uniform) uniform "${2:?N}" ;;
    amr) amr ;;
    all) uniform 32; uniform 64; uniform 128; WEDGE_BS=8 amr; WEDGE_BS=16 amr ;;
    validate) validate ;;
    *) sed -n '2,10p' "$0"; exit 1 ;;
esac

#!/bin/bash
# run-study.sh: the forward-step (Mach 3) study for in-loop block AMR (Stage B).
#
#   ./run-study.sh uniform N     fixed mesh, N cells per unit (40, 80, 160, 320), split into ~32x32 blocks
#   ./run-study.sh amr [TAG]     base 40 + 2 levels with in-loop AMR; STEP_* variables
#                                (STEP_FREFINE, STEP_FCOARSEN, STEP_LEVELS, STEP_REGRID, STEP_N) change it;
#                                the run goes in study/amr<TAG>
#   ./run-study.sh all           uniform 40, 80, 160, then amr
#   ./run-study.sh validate [--ref=DIR]   validate.py over every finished run
#
# Runs go in ./study/<name> (STUDY overrides), one at a time (benchmark on an idle machine).
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"

prep_case() { # prep_case <dir> <N> <split> <amr>
    rm -rf "$1"; mkdir -p "$1"; cd "$1"
    cp "$HERE"/{grid.lua,job.lua,ideal-air.lua} .
    lmr prep-gas -i ideal-air.lua -o ideal-air.gas > /dev/null
    STEP_N=$2 STEP_SPLIT=$3 lmr prep-grid --job=grid.lua > prep-grid.log
    STEP_AMR=$4 lmr prep-sim --job=job.lua > prep-sim.log
}

solve() { # solve <log>; prints the wall time in seconds
    local t0 t1
    t0=$(date +%s.%N)
    lmr run > "$1" 2>&1 || true
    t1=$(date +%s.%N)
    echo "$t1 - $t0" | bc
}

summary() { # summary <name> <wall>
    local steps reason
    steps=$(grep -o 'FINAL-STEP: [0-9]*' run.log | awk '{print $2}' || echo 0)
    reason=$(grep -o 'STOP-REASON: [a-z-]*' run.log | sed 's/STOP-REASON: //' || echo "failed")
    echo "$1 steps=${steps:-0} wall=$2 stop=${reason:-failed}" | tee summary.txt
}

uniform() {
    local N=$1 dir="$STUDY/uniform-$1"
    prep_case "$dir" "$N" 1 0
    local wall; wall=$(solve run.log)
    summary "uniform-$N" "$wall"
}

amr() {
    local dir="$STUDY/amr${1:-}"
    prep_case "$dir" "${STEP_N:-40}" 0 1
    local wall; wall=$(solve run.log)
    summary "amr${1:-}" "$wall"
}

case "${1:-}" in
    uniform) uniform "${2:?N}" ;;
    amr) amr "${2:-}" ;;
    all) uniform 40; uniform 80; uniform 160; amr ;;
    validate) shift; python3 "$HERE/validate.py" "$@" "$STUDY"/*/ ;;
    *) sed -n '2,12p' "$0"; exit 1 ;;
esac

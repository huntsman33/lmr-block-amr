#!/bin/bash
# run-study.sh: the 3D Sedov blast (one octant) with in-loop block AMR, against
# uniform meshes and the exact solution (Stage D).
#
#   ./run-study.sh uniform N     fixed mesh, N cells per side (32, 64, 128), in (N/16)^3 blocks
#   ./run-study.sh amr [TAG]     base 32 + 2 levels (4^3-cell leaves) with in-loop AMR; SEDOV_* variables
#                                change it (SEDOV_LEVELS, SEDOV_FREFINE, SEDOV_FCOARSEN, SEDOV_BS, SEDOV_CFL, ...);
#                                the run goes in study/amr<TAG>
#   ./run-study.sh all           uniform 32 and 64, then amr with 1 level (amr-L1) and 2 levels (amr-L2)
#   ./run-study.sh validate      validate.py over every finished run
#
# NP=n runs with mpirun -np n lmr-mpi-run (the base is then split into enough
# blocks); otherwise lmr run uses every core. Runs go in ./study/<name> (STUDY
# overrides), one at a time.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"

prep_case() { # prep_case <dir> <N> <split> <amr>
    rm -rf "$1"; mkdir -p "$1"; cd "$1"
    cp "$HERE"/{grid.lua,job.lua,ideal-sedov.gas} .
    SEDOV_N=$2 SEDOV_SPLIT=$3 lmr prep-grid --job=grid.lua > prep-grid.log
    SEDOV_AMR=$4 lmr prep-sim --job=job.lua > prep-sim.log
}

solve() { # solve <log>; prints the wall time in seconds
    local t0 t1
    t0=$(date +%s.%N)
    if [ -n "${NP:-}" ]; then mpirun -np "$NP" lmr-mpi-run > "$1" 2>&1 || true
    else lmr run > "$1" 2>&1 || true; fi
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
    prep_case "$dir" "$N" "$(( N / 16 ))" 0
    local wall; wall=$(solve run.log)
    summary "uniform-$N" "$wall"
}

amr() {
    local dir="$STUDY/amr${1:-}" split=1
    if [ -n "${NP:-}" ]; then # at least one base block per rank, each a whole number of leaves
        local n=$(( ${SEDOV_N:-32} / ${SEDOV_BS:-4} )) s
        for (( s = 2; s <= n; s++ )); do
            (( n % s == 0 && s * s * s >= NP )) && { split=$s; break; }
        done
        (( split > 1 )) || { echo "a $n^3-leaf base cannot be split over $NP ranks" >&2; exit 1; }
    fi
    prep_case "$dir" "${SEDOV_N:-32}" "$split" 1
    local wall; wall=$(solve run.log)
    summary "amr${1:-}" "$wall"
}

case "${1:-}" in
    uniform) uniform "${2:?N}" ;;
    amr) amr "${2:-}" ;;
    all) uniform 32; uniform 64; SEDOV_LEVELS=1 amr -L1; SEDOV_LEVELS=2 amr -L2 ;;
    validate) python3 "$HERE/validate.py" "$STUDY"/*/ ;;
    *) sed -n '2,16p' "$0"; exit 1 ;;
esac

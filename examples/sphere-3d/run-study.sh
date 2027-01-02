#!/bin/bash
# run-study.sh: Mach 6 argon over a sphere in 3D, with in-loop block AMR against uniform meshes and exact relations.
#
#   ./run-study.sh uniform N     fixed mesh, scale N (8, 16, 32), in blocks of about 16^3 cells
#   ./run-study.sh amr [TAG]     base N = 8 (SPHERE_N) with in-loop AMR; the SPHERE_* variables of job.lua change it;
#                                the run goes in study/amr<TAG>
#   ./run-study.sh all           uniform 8, 16 and 32, then amr with 1 level (amr-L1), 2 levels (amr-L2) and
#                                2 levels refining at a 30% jump (amr-L2-f0.3)
#   ./run-study.sh validate      validate.py over every finished run
#
# NP=n runs with mpirun -np n lmr-mpi-run (the base is then split into enough blocks); otherwise lmr run uses
# every core. Runs go in ./study/<name> (STUDY overrides), one at a time.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"
. "$HERE/../run-case.sh"

prep_case() { # prep_case <dir> <N> <split> <rsplit> <amr>
    rm -rf "${1:?}"; mkdir -p "$1"; cd "$1"
    cp "$HERE"/{grid.lua,job.lua,ideal-argon.lua} .
    lmr prep-gas -i ideal-argon.lua -o ideal-argon.gas > /dev/null
    SPHERE_N=$2 SPHERE_SPLIT=$3 SPHERE_RSPLIT=$4 lmr prep-grid --job=grid.lua > prep-grid.log
    SPHERE_AMR=$5 lmr prep-sim --job=job.lua > prep-sim.log
}

uniform() {
    local s=$(( $1 > 16 ? $1 / 16 : 1 ))
    prep_case "$STUDY/uniform-$1" "$1" "$s" $(( 2 * $1 > 16 ? $1 / 8 : 1 )) 0
    solve "${NP:-}"
    summary "uniform-$1"
}

amr() {
    local s=1
    while [ $(( 3 * s * s )) -lt "${NP:-1}" ]; do s=$(( 2 * s )); done
    prep_case "$STUDY/amr${1:-}" "${SPHERE_N:-8}" "$s" 1 1
    solve "${NP:-}"
    summary "amr${1:-}"
}

case "${1:-}" in
    uniform) uniform "${2:?N}" ;;
    amr) amr "${2:-}" ;;
    all) (uniform 8); (uniform 16); (uniform 32); (SPHERE_LEVELS=1 amr -L1); (SPHERE_LEVELS=2 amr -L2)
         (SPHERE_LEVELS=2 SPHERE_FREFINE=0.3 amr -L2-f0.3) ;;
    validate) python3 "$HERE/validate.py" "$STUDY"/*/ ;;
    *) sed -n '2,12p' "$0"; exit 1 ;;
esac

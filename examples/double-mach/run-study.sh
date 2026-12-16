#!/bin/bash
# run-study.sh: double Mach reflection, in-loop block AMR against uniform meshes and three-shock theory.
#
#   ./run-study.sh uniform N     fixed mesh, N cells per unit (48, 96, 192, 384), in ~32 x 32 blocks
#   ./run-study.sh amr L [TAG]   base 48 + L levels (finest 48*2^L per unit); DMR_* variables change it
#   ./run-study.sh validate      validate.py over every finished run
#
# NP=n runs on n MPI ranks. Runs go in ./study/<name> (STUDY overrides), one at a time.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"
source "$HERE/../run-case.sh"

prep() { # prep <dir> <N> <split> <amr> <levels>
    rm -rf "$1"; mkdir -p "$1"; cd "$1"
    cp "$HERE"/{grid.lua,job.lua,top-bc.lua,ideal-air.lua} .
    lmr prep-gas -i ideal-air.lua -o ideal-air.gas > /dev/null
    DMR_N=$2 DMR_SPLIT=$3 lmr prep-grid --job=grid.lua > prep-grid.log
    DMR_AMR=$4 DMR_LEVELS=$5 lmr prep-sim --job=job.lua > prep-sim.log
}

case "${1:-}" in
    uniform) prep "$STUDY/uniform-$2" "$2" 1 0 0; solve; summary "uniform-$2" ;;
    amr) prep "$STUDY/amr-L$2${3:-}" "${DMR_N:-48}" "$([ -n "${NP:-}" ] && echo 1 || echo 0)" 1 "$2"
         solve "${NP:-}"; summary "amr-L$2${3:-}" ;;
    validate) python3 "$HERE/validate.py" "$STUDY"/*/ ;;
    *) sed -n '2,9p' "$0"; exit 1 ;;
esac

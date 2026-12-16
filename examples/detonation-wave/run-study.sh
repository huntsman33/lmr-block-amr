#!/bin/bash
# run-study.sh: the Powers-Aslam oblique detonation: in-loop block AMR and uniform meshes against the exact solution.
#
#   ./run-study.sh uniform N     fixed mesh, N x N cells (64, 128, 256)
#   ./run-study.sh amr L [TAG]   base 64 + L levels; ODW_* variables change it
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
    cp "$HERE"/*.lua .
    ODW_N=$2 ODW_SPLIT=$3 lmr prep-grid --job=grid.lua > prep-grid.log
    ODW_AMR=$4 ODW_LEVELS=$5 lmr prep-sim --job=job.lua > prep-sim.log
}

case "${1:-}" in
    uniform) prep "$STUDY/uniform-$2" "$2" 1 0 0; solve; summary "uniform-$2" ;;
    amr) prep "$STUDY/amr-L$2${3:-}" "${ODW_N:-64}" "$([ -n "${NP:-}" ] && echo 1 || echo 0)" 1 "$2"
         solve "${NP:-}"; summary "amr-L$2${3:-}" ;;
    validate) python3 "$HERE/validate.py" "$STUDY"/*/ ;;
    *) sed -n '2,9p' "$0"; exit 1 ;;
esac

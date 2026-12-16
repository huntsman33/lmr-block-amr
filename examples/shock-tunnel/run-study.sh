#!/bin/bash
# run-study.sh: planar reflected shock tunnel, block AMR and uniform meshes against exact shock-tube theory.
#
#   ./run-study.sh uniform N [TAG]   fixed mesh, N cells per tube half-height (16, 32, 64, 128)
#   ./run-study.sh amr L [TAG]       base 16 + L levels; TUNNEL_* variables change it
#   ./run-study.sh validate          validate.py over every finished run
#
# NP=n runs transient cases on n MPI ranks. Runs go in ./study/<name> (STUDY overrides), one at a time.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"
source "$HERE/../run-case.sh"

prep() { # prep <dir> <N> <split> <amr> <levels>
    rm -rf "$1"; mkdir -p "$1"; cd "$1"
    cp "$HERE"/*.lua .
    lmr prep-gas -i ideal-air.lua -o ideal-air.gas > /dev/null
    export TUNNEL_N=$2 TUNNEL_SPLIT=$3 TUNNEL_AMR=$4 TUNNEL_LEVELS=$5
    lmr prep-grid --job=grid.lua > prep-grid.log
    lmr prep-sim --job=job.lua > prep-sim.log
}

case "${1:-}" in
    uniform) prep "$STUDY/uniform-$2${3:-}" "$2" 1 0 0; solve; summary "uniform-$2${3:-}" ;;
    amr) prep "$STUDY/amr-L$2${3:-}" "${TUNNEL_N:-16}" "$([ -n "${NP:-}" ] && echo 1 || echo 0)" 1 "$2"
         solve "${NP:-}"; summary "amr-L$2${3:-}" ;;
    validate) python3 "$HERE/validate.py" "$STUDY"/*/ ;;
    *) sed -n '2,9p' "$0"; exit 1 ;;
esac

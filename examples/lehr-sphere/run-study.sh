#!/bin/bash
# run-study.sh: Lehr's Mach 3.55 sphere in hydrogen-oxygen: in-loop block AMR and fixed meshes against the photograph.
#
#   ./run-study.sh uniform N     fixed mesh, N cells from the boundary to the body, 2N around (32, 64, 128)
#   ./run-study.sh amr L [TAG]   base 32 + L levels; LEHR_* variables change it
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
    lmr prep-gas -i species.lua -o h2o2.gas > prep-gas.log
    lmr prep-reactions -g h2o2.gas -i reactions.lua -o h2o2.chem >> prep-gas.log
    LEHR_N=$2 LEHR_SPLIT=$3 lmr prep-grid --job=grid.lua > prep-grid.log
    LEHR_AMR=$4 LEHR_LEVELS=$5 lmr prep-sim --job=job.lua > prep-sim.log
}

case "${1:-}" in
    uniform) prep "$STUDY/uniform-$2${3:-}" "$2" 1 0 0; solve; summary "uniform-$2${3:-}" ;;
    amr) prep "$STUDY/amr-L$2${3:-}" "${LEHR_N:-32}" "$([ -n "${NP:-}" ] && echo 1 || echo 0)" 1 "$2"
         solve "${NP:-}"; summary "amr-L$2${3:-}" ;;
    validate) python3 "$HERE/validate.py" "$STUDY"/*/ ;;
    *) sed -n '2,9p' "$0"; exit 1 ;;
esac

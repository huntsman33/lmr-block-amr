#!/bin/bash
# run-study.sh: EAST shock tube and nozzle, two-temperature N2: block AMR and fixed meshes against measurements.
#
#   ./run-study.sh uniform F [TAG]   fixed mesh, the base mesh refined F times (1, 2, 4)
#   ./run-study.sh amr L [TAG]       the base mesh + L levels; EAST_* variables change it
#   ./run-study.sh validate          validate.py over every finished run
#
# NP=n runs on n MPI ranks. Runs go in ./study/<name> (STUDY overrides), one at a time.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"
source "$HERE/../run-case.sh"

prep() { # prep <dir> <F> <split> <amr> <levels>
    rm -rf "$1"; mkdir -p "$1"; cd "$1"
    cp "$HERE"/*.lua .
    lmr prep-gas -i two-temp-n2.lua -o two-temp-n2.gas > /dev/null
    lmr prep-reactions -g two-temp-n2.gas -i chem.lua -o chem.chem > /dev/null
    lmr prep-energy-exchange -g two-temp-n2.gas -i VT-relaxation-time-selection.lua -o VT-relaxation-time-selection.kin > /dev/null
    export EAST_F=$2 EAST_SPLIT=$3 EAST_AMR=$4 EAST_LEVELS=$5
    lmr prep-grid --job=grid.lua > prep-grid.log
    lmr prep-sim --job=job.lua > prep-sim.log
}

case "${1:-}" in
    uniform) prep "$STUDY/uniform-$2${3:-}" "$2" 1 0 0; solve "${NP:-}"; summary "uniform-$2${3:-}" ;;
    amr) prep "$STUDY/amr-L$2${3:-}" "${EAST_F:-1}" 0 1 "$2"; solve "${NP:-}"; summary "amr-L$2${3:-}" ;;
    validate) python3 "$HERE/validate.py" "$STUDY"/*/ ;;
    *) sed -n '2,9p' "$0"; exit 1 ;;
esac

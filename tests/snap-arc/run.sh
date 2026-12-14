#!/bin/bash
# run.sh: curved-boundary snapping test. Two refinements of every block of a quarter
# annulus, with and without the boundary data; then two NK steps to check that lmr
# accepts the refined blocks and their joins.  Usage: ./run.sh [workdir]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
W=${1:-$PWD/snap-arc-work}
rm -rf "${W:?}"; mkdir -p "$W"; cd "$W"
cp "$HERE"/{grid.lua,job.lua,ideal-air.lua} .
lmr prep-gas -i ideal-air.lua -o ideal-air.gas > /dev/null
lmr prep-grid --job=grid.lua > prep-grid.log
lmr prep-sim --job=job.lua > prep-sim.log
echo "base:              $(python3 "$HERE/check.py")"
for mode in snapped cubic; do
    rm -rf "${W:?}/$mode"; mkdir "$mode"; cp -r lmrsim ideal-air.gas "$mode/"
    ( cd "$mode"
      [ "$mode" = cubic ] && rm -f lmrsim/grid/amr-boundary.json
      for c in 1 2; do
          lmr-amr adapt --f-refine=-1 --f-coarsen=-2 --out=lmrsim-next > adapt-$c.log
          rm -rf lmrsim; mv lmrsim-next lmrsim
      done
      printf "%-18s %s\n" "$mode (2 levels):" "$(python3 "$HERE/check.py")"
      lmr run > run.log 2>&1 && echo "    lmr run: $(grep -c 'step=' run.log) steps, initialisation and joins accepted" \
          || { echo "    lmr run FAILED"; tail -5 run.log; } )
done

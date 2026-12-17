#!/bin/bash
# run.sh: in-loop AMR on a base grid whose blocks are exactly one leaf each (under a minute).
#
# Runs on many MPI ranks need a base split this finely. Base blocks of the size of a leaf are kept or
# reused by the first regrid, larger ones are replaced. The Sedov blast (examples/sedov) on a 16^3 base
# with one level, in one block and in 4^3 blocks of 4^3 cells, must give the same leaves and the same
# solution to round-off, in shared memory and on 4 ranks. Runs go in $STUDY (default ./study).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
CASE=$HERE/../../examples/sedov

run() { # run <name> <blocks per side> <ranks, or 0 for shared memory>
    local d="$STUDY/$1"
    rm -rf "$d"; mkdir -p "$d"; cd "$d"
    cp "$CASE"/{grid.lua,job.lua,ideal-sedov.gas} .
    export SEDOV_N=16 SEDOV_LEVELS=1 SEDOV_BS=4 SEDOV_TEND=0.1 SEDOV_AMR=1
    SEDOV_SPLIT=$2 lmr prep-grid --job=grid.lua > prep.log
    lmr prep-sim --job=job.lua >> prep.log
    if [ "$3" = 0 ]; then lmr run > run.log 2>&1 || true; else mpirun -np "$3" lmr-mpi-run > run.log 2>&1 || true; fi
    grep -q "STOP-REASON: maximum-time" run.log || { echo "FAIL: $1 did not finish:"; grep -m1 "rror" run.log || tail -3 run.log; exit 1; }
}

run one-block 1 0
run leaf-sized 4 0
run leaf-sized-np4 4 4

cd "$STUDY"
PYTHONPATH="$HERE/../../examples" python3 - <<'PY'
import sys
import numpy as np
import lmrsnap

def ordered(case):
    s = lmrsnap.Snapshot(case)
    o = np.lexsort([np.round(s[k] * 1e7) for k in ("pos.x", "pos.y", "pos.z")])
    return s, o

a, oa = ordered("one-block")
ok = True
for name in ("leaf-sized", "leaf-sized-np4"):
    b, ob = ordered(name)
    if len(a) != len(b):
        print("FAIL: %s has %d cells, one-block %d" % (name, len(b), len(a))); ok = False; continue
    worst = max(np.abs(a[k][oa] - b[k][ob]).max() / np.ptp(a[k])
                for k in ("pos.x", "pos.y", "pos.z", "rho", "p", "vel.x", "vel.y", "vel.z"))
    good = worst < 1e-11
    ok &= good
    print("%s: %s against one block: %d blocks, largest difference %.1e of the range"
          % ("pass" if good else "FAIL", name, b.nblocks, worst))
sys.exit(0 if ok else 1)
PY

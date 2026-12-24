#!/bin/bash
# run.sh: the Löhner sensor in the loop, in shared memory and on 4 MPI ranks (about a minute).
#
# The forward step (examples/forward-step, base 40, split into 20-cell blocks, 2 levels, 400 steps) with
# sensor = "lohner" on density, pressure and velocity. Both runs must choose the same leaves at every
# regrid and give every variable of every cell bit for bit; the block numbering may differ (MPI orders
# the blocks by rank). Runs go in $STUDY (default ./study), never in this directory.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
E=$HERE/../../examples
STUDY=${STUDY:-$PWD/study}
D=$STUDY/test-lohner # deleted and made again: nothing else may live there
rm -rf "$D"; mkdir -p "$D/shm"
cd "$D/shm"
cp "$E"/forward-step/*.lua .
export STEP_N=40 STEP_SPLIT=1 STEP_SPLIT_CELLS=20 STEP_AMR=1 STEP_LEVELS=2 STEP_TEND=4
export STEP_SENSOR=lohner STEP_LOHNER_VARS=rho,p,vel
lmr prep-gas -i ideal-air.lua -o ideal-air.gas > /dev/null
echo "config.max_step = 400" >> job.lua
lmr prep-grid --job=grid.lua > prep.log 2>&1
lmr prep-sim --job=job.lua >> prep.log 2>&1
cp -r "$D/shm" "$D/np4"
lmr run > run.log 2>&1
(cd "$D/np4" && mpirun -np 4 lmr-mpi-run > run.log 2>&1)
cd "$D"
python3 - "$E" <<'PY'
import json, os, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import lmrsnap
bad = 0
idx = lmrsnap.indices("shm")
if idx != lmrsnap.indices("np4") or len(idx) < 3:
    print("FAIL: the runs wrote different snapshots", idx, lmrsnap.indices("np4"))
    sys.exit(1)
for i in idx:
    a, b = lmrsnap.Snapshot("shm", i), lmrsnap.Snapshot("np4", i)
    fa, fb = (f"{c}/lmrsim/snapshots/{i:04d}/amr-forest.json" for c in ("shm", "np4"))
    same = True
    if os.path.exists(fa):
        same = sorted(map(str, json.load(open(fa))["leaves"])) == sorted(map(str, json.load(open(fb))["leaves"]))
    oa, ob = np.lexsort((a["pos.y"], a["pos.x"])), np.lexsort((b["pos.y"], b["pos.x"]))
    eq = len(a) == len(b) and np.array_equal(a.data[:, oa], b.data[:, ob])
    if not (same and eq):
        bad += 1
    print(f"  snapshot {i}: {len(a)} cells; same leaves {same}; every variable equal bit for bit {eq}")
levels = max(lmrsnap.Snapshot("shm", idx[-1]).level)
if levels < 2:
    print(f"FAIL: the sensor refined to level {levels} only")
    bad += 1
print("pass: Löhner sensor, 4 ranks against shared memory" if bad == 0 else f"FAIL: {bad} snapshot(s) differ")
sys.exit(1 if bad else 0)
PY

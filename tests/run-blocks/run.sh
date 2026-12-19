#!/bin/bash
# run.sh: run blocks (EILMER_PATCH_AMR.md §19) give the solution of one block per leaf (about 5 minutes).
#
# With LMR_AMR_LEAF_EDGE_SLOPES=1 the coarse-fine prolongation treats leaf edges inside a run block as
# block edges, as it must without merging; every snapshot of a merged run must then equal the unmerged
# run's, cell for cell, bit for bit. Cases: the forward step (2D, two levels of 8x8 leaves, run blocks of
# 16x16) in shared memory, on 4 ranks, subcycled and restarted halfway; the Sedov blast (3D, one level of
# 4^3 leaves, run blocks of 8^3) on 4 ranks. Without the switch, merged runs must stay close (the slopes
# inside coarse run blocks are then second order). The viscous flat plate (two levels, run blocks of
# 16x16) checks hooks H15-H17: on 4 ranks it must equal shared memory bit for bit, and it must stay close
# to one block per leaf (not equal: the core treats a block's boundary faces apart from its interior
# ones when it works out viscous gradients). The hooks change its solution too little to show there, so
# LMR_AMR_CHECK_COPY_FLUX=1 also checks that both sides of every same-level copy carry the same fluxes
# (about 1e-12 with the hooks, of order 1 without). Runs go in $STUDY (default ./study).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
E=$HERE/../../examples
source "$E/run-case.sh"

step() { # step <name> <ranks or ""> <run block size or ""> [env...]
    local name=$1 d="$STUDY/$1" np=$2 rb=$3; shift 3
    rm -rf "$d"; mkdir -p "$d"; cd "$d"
    cp "$E"/forward-step/{grid.lua,job.lua,ideal-air.lua} .
    ( export STEP_N=40 STEP_SPLIT=1 STEP_SPLIT_CELLS=16 STEP_LEVELS=2 STEP_TEND=1 STEP_DTPLOT=0.25 "$@"
      if [ -n "$rb" ]; then export STEP_RUNBS=$rb; fi
      { lmr prep-gas -i ideal-air.lua -o ideal-air.gas && lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua; } > prep.log 2>&1 \
          || { echo "FAIL: prep of $name:"; tail -3 prep.log; exit 1; }
      solve "$np"; summary "$name" > /dev/null )
    grep -q "STOP-REASON: maximum-time" run.log || { echo "FAIL: $name did not finish:"; grep -m1 "rror" run.log || tail -3 run.log; exit 1; }
}
sedov() { # sedov <name> <ranks or ""> <run block size or "">
    local d="$STUDY/$1" np=$2 rb=$3
    rm -rf "$d"; mkdir -p "$d"; cd "$d"
    cp "$E"/sedov/{grid.lua,job.lua,ideal-sedov.gas} .
    ( export SEDOV_N=16 SEDOV_LEVELS=1 SEDOV_BS=4 SEDOV_SPLIT=2 SEDOV_TEND=0.1 SEDOV_DTPLOT=0.05 SEDOV_AMR=1
      if [ -n "$rb" ]; then export SEDOV_RUNBS=$rb; fi
      { lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua; } > prep.log 2>&1 \
          || { echo "FAIL: prep of $1:"; tail -3 prep.log; exit 1; }
      solve "$np"; summary "$1" > /dev/null )
    grep -q "STOP-REASON: maximum-time" run.log || { echo "FAIL: $1 did not finish:"; grep -m1 "rror" run.log || tail -3 run.log; exit 1; }
}
plate() { # plate <name> <ranks or ""> <run block size or "">
    local d="$STUDY/$1" np=$2 rb=$3
    rm -rf "$d"; mkdir -p "$d"; cd "$d"
    cp "$E"/flat-plate/{grid.lua,job.lua,ideal-air.lua} .
    ( export PLATE_NY=24 PLATE_NX=96 PLATE_SPLIT=1 PLATE_LEVELS=2 PLATE_TEND=0.2
      if [ -n "$rb" ]; then export PLATE_RUNBS=$rb; fi
      { lmr prep-gas -i ideal-air.lua -o ideal-air.gas && lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua; } > prep.log 2>&1 \
          || { echo "FAIL: prep of $1:"; tail -3 prep.log; exit 1; }
      solve "$np"; summary "$1" > /dev/null )
    grep -q "STOP-REASON: maximum-time" run.log || { echo "FAIL: $1 did not finish:"; grep -m1 "rror" run.log || tail -3 run.log; exit 1; }
}

export LMR_AMR_LEAF_EDGE_SLOPES=1 LMR_AMR_CHECK_COPY_FLUX=1
step step-leaves "" ""
step step-merged "" 16
step step-merged-np4 4 16
step step-sub-leaves "" "" STEP_SUBCYCLE=1
step step-sub-merged "" 16 STEP_SUBCYCLE=1
rm -rf "$STUDY/step-restart"; cp -r "$STUDY/step-merged" "$STUDY/step-restart"
( cd "$STUDY/step-restart" && lmr run --snapshot-start=2 > run.log 2>&1 )
sedov sedov-leaves "" ""
sedov sedov-merged-np4 4 8
plate plate-leaves "" ""
plate plate-merged "" 16
plate plate-merged-np4 4 16
unset LMR_AMR_LEAF_EDGE_SLOPES
step step-merged-slopes "" 16

cd "$STUDY"
PYTHONPATH="$E" python3 - <<'PY'
import json, os, sys
import numpy as np
import lmrsnap

def ordered(case, i):
    s = lmrsnap.Snapshot(case, i)
    o = np.lexsort([np.round(s[k] * 1e7) for k in ("pos.x", "pos.y", "pos.z") if k in s.names])
    return s, o

def merged_share(case, i):
    j = json.load(open(os.path.join(case, "lmrsim", "snapshots", "%04d" % i, "amr-forest.json")))
    if "blocks" not in j: return 0, j["nblocks"], len(j["leaves"])
    big = sum(1 for b in j["blocks"] if b[5] > j["block_size"][0])
    return big, len(j["blocks"]), len(j["leaves"])

ok = True
def compare(a, b, tol, what):
    global ok
    worst, nsnap, info = 0.0, 0, ""
    for i in lmrsnap.indices(a)[1:]:
        sa, oa = ordered(a, i)
        sb, ob = ordered(b, i)
        if len(sa) != len(sb):
            print("FAIL: %s, snapshot %d: %d cells against %d" % (what, i, len(sb), len(sa))); ok = False; return
        for k in sa.names:
            x, y = sa[k][oa], sb[k][ob]
            if tol == 0.0:
                if not np.array_equal(x, y): worst = max(worst, np.abs(x - y).max() / max(np.ptp(x), 1e-300))
            else:
                worst = max(worst, np.abs(x - y).max() / max(np.ptp(x), 1e-300))
        nsnap += 1
        big, nb, nl = merged_share(b, i)
        info = "last: %d blocks for %d leaves, %d merged" % (nb, nl, big)
    good = (worst == 0.0) if tol == 0.0 else (worst < tol)
    ok &= good
    print("%s: %s, %d snapshots, %s; largest difference %.1e of the range"
          % ("pass" if good else "FAIL", what, nsnap, info, worst))

compare("step-leaves", "step-merged", 0.0, "forward step, merged against one block per leaf")
compare("step-leaves", "step-merged-np4", 0.0, "forward step, merged on 4 ranks")
compare("step-sub-leaves", "step-sub-merged", 0.0, "forward step subcycled, merged")
compare("step-merged", "step-restart", 1e-6, "forward step, merged, restarted halfway")
compare("sedov-leaves", "sedov-merged-np4", 0.0, "Sedov 3D, merged on 4 ranks")
compare("plate-merged", "plate-merged-np4", 0.0, "flat plate (viscous), merged on 4 ranks against shared memory")
compare("plate-leaves", "plate-merged", 1e-2, "flat plate (viscous), merged against one block per leaf (close, not equal)")
def copy_flux(case, need):
    global ok
    lines = [l for l in open(os.path.join(case, "run.log")) if l.startswith("AMR copy-flux check")]
    worst = float(lines[-1].split()[-1]) if lines else 0.0
    good = worst < 1e-6 and (lines or not need)
    ok &= bool(good)
    print("%s: %s, fluxes on both sides of same-level copies: worst mismatch %.1e%s"
          % ("pass" if good else "FAIL", case, worst, "" if lines else " (no mismatch reported)"))

for case in ("step-merged", "step-merged-np4", "step-sub-merged", "sedov-merged-np4"):
    copy_flux(case, False)
copy_flux("plate-merged", True)
copy_flux("plate-merged-np4", True)
compare("step-leaves", "step-merged-slopes", 2e-2, "forward step, merged with second-order slopes inside run blocks (close, not equal)")
sys.exit(0 if ok else 1)
PY

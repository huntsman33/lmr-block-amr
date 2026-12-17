#!/bin/bash
# run.sh: history points and surface loads with in-loop AMR (about 3 minutes).
#
# The forward step (examples/forward-step) to t = 0.5, with five history points and loads on the step's two
# walls: in shared memory, on 2 ranks, subcycled, restarted halfway, and on the uniform mesh of the finest
# cells. check.py then checks the output. Runs go in $STUDY (default ./study), never in this directory.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STEP=$HERE/../../examples/forward-step
STUDY=${STUDY:-$PWD/study}
source "$HERE/../../examples/run-case.sh"

run() { # run <name> <cells per unit> <amr> <split> <ranks>
    local d="$STUDY/$1"
    rm -rf "$d"; mkdir -p "$d"; cd "$d"
    cp "$STEP"/{grid.lua,job.lua,ideal-air.lua} .
    # Name the step's walls, and ask for the output.
    sed -i 's/^local tags = .*/local tags = {{west="INFLOW", east="FACE"}, {west="INFLOW"}, {east="OUTFLOW", south="TOP"}}/' grid.lua
    sed -i 's/^bcDict = {/bcDict = {\n   FACE = WallBC_WithSlip:new{group="face"},\n   TOP = WallBC_WithSlip:new{group="top"},/' job.lua
    cat "$HERE/output.lua" >> job.lua
    export STEP_N=$2 STEP_AMR=$3 STEP_SPLIT=$4 STEP_TEND=0.5
    { lmr prep-gas -i ideal-air.lua -o ideal-air.gas; lmr prep-grid --job=grid.lua; lmr prep-sim --job=job.lua; } > prep.log 2>&1
    solve "$5"; summary "$1"
}

run amr 40 1 0 ""
run amr-np2 40 1 0 2
STEP_SUBCYCLE=1 run amr-sub 40 1 0 ""
run uniform-160 160 0 1 ""
rm -rf "$STUDY/restart"; cp -r "$STUDY/amr" "$STUDY/restart"; cd "$STUDY/restart"
lmr run --snapshot-start=2 > run.log 2>&1
python3 "$HERE/check.py" "$STUDY"

#!/bin/bash
# run.sh: the first refined mesh takes its state from the initial function (config.amr.exact_start, §23; under a minute).
#
#  1. Double Mach (examples/double-mach, base 48 + 3 levels), in shared memory and on 4 MPI ranks. After one tiny step
#     every cell must be on its own side of the slanted shock; with exact_start = false it is not (the staircase
#     of the base mesh). Both runs must give every variable of every cell bit for bit after 40 steps.
#  2. A quarter annulus with snapped curved walls and a slanted jump: the same, and the places at which prep took the
#     state must be the cell centres of the run, to a small part of a cell.
#  3. A uniform initial state, even given by a function, stores nothing.
# Runs go in $STUDY/test-exact-start (default ./study), never in this directory.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
E=$HERE/../../examples
STUDY=${STUDY:-$PWD/study}
D=$STUDY/test-exact-start # deleted and made again: nothing else may live there
rm -rf "$D"; mkdir -p "$D"/{dmr,arc}

prep() { lmr prep-gas -i ideal-air.lua -o ideal-air.gas > /dev/null; lmr prep-grid --job=grid.lua > prep.log 2>&1; lmr prep-sim --job=job.lua >> prep.log 2>&1; }
cd "$D/dmr"
cp "$E"/double-mach/{grid.lua,job.lua,top-bc.lua,ideal-air.lua} .
printf 'config.write_flow_solution_at_step = 1\nconfig.max_step = tonumber(os.getenv("STEPS"))\n' >> job.lua
cp -r "$D/dmr" "$D/stairs"
export DMR_SPLIT=1 DMR_SPLIT_CELLS=16
STEPS=40 prep
cp -r "$D/dmr" "$D/np4"
(cd "$D/stairs"; echo 'config.amr.exact_start = false' >> job.lua; STEPS=1 prep; lmr run > run.log 2>&1)
lmr run > run.log 2>&1
(cd "$D/np4" && mpirun -np 4 lmr-mpi-run > run.log 2>&1)

cd "$D/arc"
cp "$E"/double-mach/ideal-air.lua .
cat > grid.lua <<'L'
require 'amr'
config.grid_format = "rawbinary"
local o = Vector3:new{x=0, y=0}
local function at(r, a) return Vector3:new{x=r*math.cos(a), y=r*math.sin(a)} end
local q = math.pi/2
registerFluidGrid{grid=StructuredGrid:new{psurface=CoonsPatch:new{
   south=Line:new{p0=at(1, 0), p1=at(2, 0)}, north=Line:new{p0=at(1, q), p1=at(2, q)},
   west=Arc:new{p0=at(1, 0), p1=at(1, q), centre=o}, east=Arc:new{p0=at(2, 0), p1=at(2, q), centre=o}}, niv=17, njv=25},
   fsTag="initial"}
L
cat > job.lua <<'L'
require 'amr'
config.dimensions = 2
config.solver_mode = "transient"
config.grid_format, config.field_format = "rawbinary", "rawbinary"
setGasModel('ideal-air.gas')
if os.getenv("UNIFORM") then
   flowDict = {initial=function(x, y, z) return FlowState:new{p=1.0e5, T=300.0} end}
else
   flowDict = {initial=function(x, y, z) return _FlowState.new{p=(x + 0.4*y < 1.3) and 1.0e6 or 1.0e5, T=300.0} end}
end
makeFluidBlocks({}, flowDict)
config.dt_init, config.max_time, config.dt_history = 1.0e-12, 1.0, 10.0
config.write_flow_solution_at_step, config.max_step = 1, 1
config.amr = {enabled=true, max_level=3, block_size={8, 8}, sensor="pressure_jump"}
L
UNIFORM=1 prep
test -z "$(find lmrsim/amr -name 'box*')" && echo "pass: a uniform state stores nothing" || { echo "FAIL: a uniform state was stored"; exit 1; }
prep
lmr run > run.log 2>&1
cd "$D"
python3 "$HERE/check.py" "$E"

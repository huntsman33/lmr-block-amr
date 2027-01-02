#!/bin/bash
# run.sh: regridding of curved 3D blocks (EILMER_PATCH_AMR.md §24), on an octant of a spherical shell whose three
# blocks meet with rotated index directions.
#  1. A uniform stream through a mesh that refines and coarsens around a faint moving ball stays uniform to
#     round-off: regrids, coarse-fine joins and hanging vertices leave no trace. On 2 and 3 MPI ranks the run is
#     identical, byte for byte. Restarted halfway from the 2-rank run on 3 ranks, it ends on the same mesh, as uniform.
#  2. Refined vertices on the curved walls lie on the spheres, from the runtime's regrid and from lmr-amr adapt.
# Takes about two minutes. Usage: [STUDY=dir] ./run.sh    (runs go in $STUDY/test-curved-3d, which is replaced)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
W=${STUDY:-$PWD/study}/test-curved-3d
rm -rf "${W:?}"; mkdir -p "$W"; cd "$W"
prep() { # prep DIR [VAR=value...]
    mkdir -p "$1"; cp "$HERE"/{grid,job,ideal-air}.lua "$1"
    (cd "$1"; shift; export "$@"
     lmr prep-gas -i ideal-air.lua -o ideal-air.gas && lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua) > "$1/prep.log" 2>&1
}
prep shared A=1; prep np2 A=1; prep np3 A=1
prep walls LMR_FILE_FORMAT=gziptext SHELL_STEPS=5
(cd shared; OMP_NUM_THREADS=4 lmr run > run.log 2>&1) &
(cd np2; mpirun -np 2 lmr-mpi-run > run.log 2>&1) &
(cd np3; mpirun -np 3 lmr-mpi-run > run.log 2>&1) &
(cd walls; lmr-amr adapt --f-refine=-1 --f-coarsen=-2 --out=adapted > adapt.log 2>&1; OMP_NUM_THREADS=2 lmr run > run.log 2>&1) &
wait
cp -r np2 restart
(cd restart; rm -r lmrsim/snapshots/{011[1-9],01[2-9]?,02??}; mpirun -np 3 lmr-mpi-run -s 110 > run.log 2>&1)
python3 "$HERE/check.py" stream shared np2 np3
python3 "$HERE/check.py" restart shared restart
python3 "$HERE/check.py" walls walls/lmrsim/snapshots/0001 walls/adapted/grid

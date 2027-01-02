#!/bin/bash
# fig3-runs.sh: the runs behind docs/img/savings.png (figure 3). Builds lmr from tag $TAG, on gdtk commit $GDTK
# (full hash) patched with the tag's patches, then times each AMR run against the
# uniform mesh of its finest cells, whole runs on $NP MPI ranks, one at a time, and validates them.
# Results go in $W/results/whole.csv; then: python3 docs/figures/savings.py $W/results/whole.csv
#   ./fig3-runs.sh [CASE...]   default: the inviscid and reacting cases; the README's figure also uses viscous-L1
#   LOCAL=1 uses the installed lmr and this checkout instead (PREP_ONLY=1: prepare only).
set -uo pipefail
[ -f /etc/profile.d/cfd.sh ] && { set +u; . /etc/profile.d/cfd.sh; set -u; }
TAG=${TAG:-v0.2.1}; NP=${NP:-4}
# v0.1.0 needs e8d014b59a9cf82c48ba00307cee039775c95960, v0.2.0 and v0.2.1 the default.
GDTK=${GDTK:-65ea885bc0a24fb8bc962b739329caa87f5dd922}
W=${W:-$HOME/fig3}; mkdir -p $W/runs $W/results; cd $W; export OMP_NUM_THREADS=1
CPU=$(grep -m1 "model name" /proc/cpuinfo | sed 's/.*: *//; s/,/ /g') # Azure gives one VM size different processors
say() { echo "[$(date +%H:%M:%S)] $*" | tee -a $W/progress.log; }
I=$W/inst; S=$W/src/lmr-block-amr; X=$S/examples
# LOCAL=1 (testing): the installed lmr and this checkout's examples, no build.
if [ -n "${LOCAL:-}" ]; then S=$HOME/lmr-block-amr; X=$S/examples; I=$HOME/gdtkinst; fi
if [ -z "${LOCAL:-}" ] && [ ! -x $I/bin/lmr-mpi-run ]; then
    say "building $TAG"
    rm -rf src inst; mkdir -p src
    git clone -q --branch $TAG https://github.com/huntsman33/lmr-block-amr.git $S || { say "clone failed"; exit 1; }
    (git init -q src/gdtk && cd src/gdtk && git fetch -q --depth 1 https://github.com/gdtk-uq/gdtk.git $GDTK \
        && git checkout -q FETCH_HEAD && for p in $S/patches/*.diff; do git apply "$p" || exit 1; done) \
        || { say "fetching gdtk or applying the patches failed"; exit 1; }
    (cd src/gdtk/src/lmr && make -j${JOBS:-8} FLAVOUR=fast OPT=-O3 MCPU=x86-64-v3 WITH_AMR=1 AMR_DIR=$S INSTALL_DIR=$I install \
        > $W/build.log 2>&1) || { say "build failed"; tail -5 build.log | cut -c1-300; exit 1; }
    cp $S/lua/amr.lua $I/lib/
    say "built $(git -C $S describe --tags)"
fi
export DGD=$I PATH=$I/bin:$PATH DGD_LUA_PATH="$I/lib/?.lua" DGD_LUA_CPATH="$I/lib/?.so" PYTHONPATH=$X

files() { # the example's input files and gas preparation, as its run-study.sh does
    case $1 in
    double-mach) cp $X/$1/{grid.lua,job.lua,top-bc.lua,ideal-air.lua} .; lmr prep-gas -i ideal-air.lua -o ideal-air.gas ;;
    forward-step) cp $X/$1/{grid.lua,job.lua,ideal-air.lua} .; lmr prep-gas -i ideal-air.lua -o ideal-air.gas ;;
    sedov) cp $X/$1/{grid.lua,job.lua,ideal-sedov.gas} . ;;
    detonation-wave) cp $X/$1/*.lua . ;;
    lehr-sphere) cp $X/$1/*.lua .; lmr prep-gas -i species.lua -o h2o2.gas && lmr prep-reactions -g h2o2.gas -i reactions.lua -o h2o2.chem ;;
    east-nozzle) cp $X/$1/*.lua .; lmr prep-gas -i two-temp-n2.lua -o two-temp-n2.gas &&
        lmr prep-reactions -g two-temp-n2.gas -i chem.lua -o chem.chem &&
        lmr prep-energy-exchange -g two-temp-n2.gas -i VT-relaxation-time-selection.lua -o VT-relaxation-time-selection.kin ;;
    *) cp $X/$1/*.lua .; lmr prep-gas -i ideal-air.lua -o ideal-air.gas ;;
    esac
}
one() { # one EXAMPLE NAME VAR=VALUE...: prepare, spread the blocks over $NP ranks, run to the end, record
    local c=$1 n=$2 d=$W/runs/$1/$2; shift 2
    if grep -qs "^$c,$n,.*maximum-time" $W/results/whole.csv; then say "$c $n: already done"; return; fi
    say "$c $n"; rm -rf $d; mkdir -p $d; cd $d
    ( export "$@"; files $c && { [ -z "${GRID_SED:-}" ] || sed -i "$GRID_SED" grid.lua; } && lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua ) > prep.log 2>&1 \
        || { say "prep of $c $n failed"; tail -3 prep.log | tee -a $W/progress.log; return; }
    python3 - $NP <<'PY'
import sys
n = int(sys.argv[1]); L = open('lmrsim/mpimap').read().split('\n'); ids = [l.split()[0] for l in L[1:] if l.strip()]
if len(ids) < n: sys.exit("fewer blocks than ranks")
open('lmrsim/mpimap', 'w').write(L[0] + '\n' + ''.join('%5s %4d\n' % (b, i * n // len(ids)) for i, b in enumerate(ids)))
PY
    [ -n "${PREP_ONLY:-}" ] && { say "$c $n: prepared, $(($(wc -l < lmrsim/mpimap) - 1)) blocks"; cd $W; return; }
    sleep 3
    local t0 t1; t0=$(date +%s.%N)
    mpirun --map-by core --bind-to core -np $NP lmr-mpi-run > run.log 2>&1 || true
    t1=$(date +%s.%N)
    python3 - $c $n $NP "$(echo "$t1 - $t0" | bc)" "$CPU" <<'PY' | tee -a $W/results/whole.csv
import re, sys, lmrsnap
c, n, np_, wall = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
t = open("run.log").read()
stop = (re.findall(r"STOP-REASON: (\S+)", t) or ["failed"])[-1]
steps = (re.findall(r"FINAL-STEP: (\d+)", t) or ["0"])[-1]
open("summary.txt", "w").write("%s steps=%s wall=%.3f stop=%s\n" % (n, steps, wall, stop))
try:
    k = lmrsnap.cost(".")
except Exception as e:
    k = dict(steps=0, cellsteps=0, cells=0); print("cost:", e, file=sys.stderr)
print("%s,%s,%s,%d,%.4g,%d,%.1f,%s,%s" % (c, n, np_, k["steps"], k["cellsteps"], k["cells"], wall, stop, sys.argv[5]))
PY
    cd $W
}
validate() { # validate EXAMPLE [extra args]: the example's validate.py over its runs here
    local c=$1; shift
    (cd $X/$c && python3 validate.py "$@" $W/runs/$c/*/) > $W/results/validate-$c.txt 2>&1 || say "validate $c failed"
}
[ -f $W/results/whole.csv ] || echo "example,case,ranks,steps,cell_steps,cells_at_end,wall_s,stop,processor" > $W/results/whole.csv

pair() {
    case $1 in
    forward-step)
        one forward-step uniform-160 STEP_N=160 STEP_AMR=0 STEP_SPLIT=1 STEP_TEND=4
        one forward-step amr-40-L2 STEP_N=40 STEP_AMR=1 STEP_LEVELS=2 STEP_SPLIT=1 STEP_SPLIT_CELLS=16 STEP_TEND=4
        validate forward-step ;;
    double-mach)
        one double-mach uniform-192 DMR_N=192 DMR_SPLIT=1 DMR_AMR=0
        one double-mach amr-L2 DMR_N=48 DMR_SPLIT=1 DMR_SPLIT_CELLS=16 DMR_AMR=1 DMR_LEVELS=2
        one double-mach uniform-384 DMR_N=384 DMR_SPLIT=1 DMR_AMR=0
        one double-mach amr-L3 DMR_N=48 DMR_SPLIT=1 DMR_SPLIT_CELLS=16 DMR_AMR=1 DMR_LEVELS=3
        validate double-mach ;;
    sedov)
        one sedov uniform-64 SEDOV_N=64 SEDOV_SPLIT=4 SEDOV_AMR=0
        one sedov amr-L1 SEDOV_N=32 SEDOV_SPLIT=2 SEDOV_AMR=1 SEDOV_LEVELS=1
        one sedov uniform-128 SEDOV_N=128 SEDOV_SPLIT=8 SEDOV_AMR=0
        one sedov amr-L2 SEDOV_N=32 SEDOV_SPLIT=2 SEDOV_AMR=1 SEDOV_LEVELS=2
        validate sedov ;;
    shock-tunnel)
        one shock-tunnel uniform-128 TUNNEL_N=128 TUNNEL_SPLIT=1 TUNNEL_AMR=0 TUNNEL_LEVELS=0
        one shock-tunnel amr-L3 TUNNEL_N=16 TUNNEL_SPLIT=1 TUNNEL_AMR=1 TUNNEL_LEVELS=3
        validate shock-tunnel ;;
    detonation-wave)
        one detonation-wave uniform-256 ODW_N=256 ODW_SPLIT=1 ODW_AMR=0 ODW_LEVELS=0
        one detonation-wave amr-L2 ODW_N=64 ODW_SPLIT=1 ODW_AMR=1 ODW_LEVELS=2
        validate detonation-wave ;;
    east-nozzle)
        one east-nozzle uniform-4 EAST_F=4 EAST_SPLIT=1 EAST_AMR=0 EAST_LEVELS=0
        one east-nozzle amr-L2 EAST_F=1 EAST_SPLIT=0 EAST_AMR=1 EAST_LEVELS=2
        validate east-nozzle ;;
    scramjet-inlet)
        one scramjet-inlet uniform-128-tr INLET_N=128 INLET_SPLIT=1 INLET_AMR=0 INLET_LEVELS=0
        one scramjet-inlet amr-L3-tr INLET_N=16 INLET_SPLIT=1 INLET_AMR=1 INLET_LEVELS=3
        validate scramjet-inlet ;;
    lehr-sphere)
        one lehr-sphere uniform-128 LEHR_N=128 LEHR_SPLIT=1 LEHR_AMR=0 LEHR_LEVELS=0
        one lehr-sphere amr-L2 LEHR_N=32 LEHR_SPLIT=1 LEHR_NJB=4 LEHR_AMR=1 LEHR_LEVELS=2
        validate lehr-sphere ;;
    flat-plate)
        one flat-plate uniform-96 PLATE_NY=96 PLATE_NX=384 PLATE_SPLIT=1 PLATE_AMR=0 PLATE_LEVELS=0
        one flat-plate amr-L2 PLATE_NY=24 PLATE_NX=96 PLATE_SPLIT=1 PLATE_AMR=1 PLATE_LEVELS=2
        validate flat-plate ;;
    flat-plate-L1)
        one flat-plate uniform-48 PLATE_NY=48 PLATE_NX=192 PLATE_SPLIT=1 PLATE_AMR=0 PLATE_LEVELS=0
        one flat-plate amr-L1 PLATE_NY=24 PLATE_NX=96 PLATE_SPLIT=1 PLATE_AMR=1 PLATE_LEVELS=1
        validate flat-plate ;;
    hakkinen-swbli-L1)
        # The 32-cell base splits into 3 blocks: split it into two 16-cell rows for 4 ranks (whole 8x8 leaves).
        one hakkinen-swbli uniform-64 SWBLI_NY=64 SWBLI_SPLIT=1 SWBLI_AMR=0 SWBLI_LEVELS=0
        one hakkinen-swbli amr-L1 SWBLI_NY=32 SWBLI_SPLIT=1 SWBLI_AMR=1 SWBLI_LEVELS=1 'GRID_SED=s|nj // 32|nj // 16|'
        validate hakkinen-swbli ;;
    viscous-u16)
        # The uniform meshes above split into 7 and 10 unequal blocks: 4 ranks get 1.23x and 1.41x the mean load.
        # Split them into 16-cell blocks (39 and 40 equal blocks) for a balanced uniform reference.
        one flat-plate uniform-48-s16 PLATE_NY=48 PLATE_NX=192 PLATE_SPLIT=1 PLATE_AMR=0 PLATE_LEVELS=0 'GRID_SED=s|// 32|// 16|g'
        one hakkinen-swbli uniform-64-s16 SWBLI_NY=64 SWBLI_SPLIT=1 SWBLI_AMR=0 SWBLI_LEVELS=0 'GRID_SED=s|// 32|// 16|g'
        validate flat-plate; validate hakkinen-swbli ;;
    viscous-L1)
        # The figure's two viscous pairs: 1-level AMR against the balanced uniform mesh, back to back.
        one flat-plate uniform-48-s16 PLATE_NY=48 PLATE_NX=192 PLATE_SPLIT=1 PLATE_AMR=0 PLATE_LEVELS=0 'GRID_SED=s|// 32|// 16|g'
        one flat-plate amr-L1 PLATE_NY=24 PLATE_NX=96 PLATE_SPLIT=1 PLATE_AMR=1 PLATE_LEVELS=1
        one hakkinen-swbli uniform-64-s16 SWBLI_NY=64 SWBLI_SPLIT=1 SWBLI_AMR=0 SWBLI_LEVELS=0 'GRID_SED=s|// 32|// 16|g'
        one hakkinen-swbli amr-L1 SWBLI_NY=32 SWBLI_SPLIT=1 SWBLI_AMR=1 SWBLI_LEVELS=1 'GRID_SED=s|nj // 32|nj // 16|'
        validate flat-plate; validate hakkinen-swbli ;;
    hakkinen-swbli)
        one hakkinen-swbli uniform-128 SWBLI_NY=128 SWBLI_SPLIT=1 SWBLI_AMR=0 SWBLI_LEVELS=0
        one hakkinen-swbli amr-L2 SWBLI_NY=32 SWBLI_SPLIT=1 SWBLI_AMR=1 SWBLI_LEVELS=2
        validate hakkinen-swbli ;;
    esac
}
CASES=${@:-forward-step double-mach shock-tunnel detonation-wave east-nozzle sedov scramjet-inlet lehr-sphere}
say "$CPU"
for c in $CASES; do pair $c; done
# Logs and tables, and the double Mach 48 + 3 run for figure 1.
tar -czf $W/results.tgz -C $W results
tar -czf $W/logs.tgz --exclude='*/lmrsim/*' -C $W runs 2>/dev/null
tar -czf $W/regrid.tgz -C $W $(cd $W && ls runs/*/*/lmrsim/amr/regrid.log 2>/dev/null) 2>/dev/null
tar -czf $W/dmr-L3.tgz --exclude='*/lmrsim/amr/work' -C $W runs/double-mach/amr-L3 2>/dev/null
say "FIG3 DONE"

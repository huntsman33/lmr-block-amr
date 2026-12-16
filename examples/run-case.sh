# run-case.sh: helpers shared by the run-study.sh scripts of the stress cases (source it).
#
#   solve [np]        run the case in $PWD with lmr run, or on np MPI ranks; sets WALL (seconds)
#   summary NAME      write summary.txt: steps, wall time, stop reason
solve() {
    local t0 t1
    t0=$(date +%s.%N)
    if [ -n "${1:-}" ]; then mpirun -np "$1" lmr-mpi-run > run.log 2>&1 || true
    else lmr run > run.log 2>&1 || true; fi
    t1=$(date +%s.%N)
    WALL=$(echo "$t1 - $t0" | bc)
}

summary() {
    local steps reason
    steps=$(grep -o 'FINAL-STEP: [0-9]*' run.log | awk '{print $2}' || true)
    reason=$(grep -o 'STOP-REASON: [a-z-]*' run.log | sed 's/STOP-REASON: //' || true)
    echo "$1 steps=${steps:-0} wall=$WALL stop=${reason:-failed}" | tee summary.txt
}

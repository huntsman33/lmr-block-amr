#!/usr/bin/env python3
"""
The Richardson sensor on MPI ranks against shared memory, bit for bit (see run.sh).

  ranks.py EXAMPLES STUDY plate NP    flat plate, 2 levels, NP = 1, 2 or 4
  ranks.py EXAMPLES STUDY swbli       Hakkinen's interaction, 2 levels, 300 steps: 3 ranks; a restart from the middle on
                                      2 ranks; and the sensor joined to the jump sensors with a tolerance that never
                                      refines, which must leave their solution exactly as it is without it

Each comparison takes the leaves, every variable of every cell in every snapshot, and the sensor's values at the last
regrid (LMR_AMR_RICHARDSON_DUMP=1).
"""
import glob, json, os, re, shutil, subprocess, sys
import numpy as np
EX, STUDY, CASE = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
sys.path.insert(0, EX)
import lmrsnap

NP = int(sys.argv[4]) if CASE == "plate" else 3
top = os.path.join(STUDY, f"ranks-{CASE}-{NP}"); shutil.rmtree(top, ignore_errors=True)
if CASE == "plate":
    folder, settings, steps = "flat-plate", dict(PLATE_NY="24", PLATE_NX="96", PLATE_SPLIT="1", PLATE_AMR="1", PLATE_LEVELS="2",
        PLATE_CYCLES="0", PLATE_SENSOR="richardson", PLATE_TEND="0.03"), None
else:
    folder, settings, steps = "hakkinen-swbli", dict(SWBLI_NY="32", SWBLI_SPLIT="1", SWBLI_AMR="1", SWBLI_LEVELS="2",
        SWBLI_CYCLES="0", SWBLI_SENSOR="richardson"), 300
env = dict(os.environ, LMR_AMR_RICHARDSON_DUMP="1", **settings)

def lmr(d, cmd):
    r = subprocess.run(cmd, shell=True, cwd=d, env=env, capture_output=True, text=True)
    open(d + "/run.log", "a").write(r.stdout + r.stderr)
    if r.returncode or ("run" in cmd and "STOP-REASON" not in r.stdout): sys.exit(f"FAIL: '{cmd}' in {d} (run.log)")
def edit(d, name, **kw):
    f = f"{d}/lmrsim/{name}"; j = json.load(open(f)); j.update(kw); json.dump(j, open(f, "w"), indent=1)
def order(x, y): return np.lexsort((y, x))
def leaves(c, i):
    f = f"{c}/lmrsim/snapshots/{i:04d}/amr-forest.json"
    return sorted(map(str, json.load(open(f))["leaves"])) if os.path.exists(f) else None
def dump(c):
    v = np.vstack([np.loadtxt(f) for f in glob.glob(c + "/lmrsim/amr/richardson*.txt")]); return v[order(v[:, 0], v[:, 1])]

failed = 0
def compare(a, b, what, sensor=True):
    global failed
    idx = lmrsnap.indices(a); ok = idx == lmrsnap.indices(b) and len(idx) > 2
    if ok:
        for i in idx:
            s, t = lmrsnap.Snapshot(a, i), lmrsnap.Snapshot(b, i)
            ok &= leaves(a, i) == leaves(b, i) and len(s) == len(t) and np.array_equal(
                s.data[:, order(s["pos.x"], s["pos.y"])], t.data[:, order(t["pos.x"], t["pos.y"])])
        finest = max(s.level)
        ok &= finest == 2
        if sensor: ok &= np.array_equal(dump(a), dump(b))
        what += f": {len(idx)} snapshots, {len(s)} cells at the end, finest level {finest}"
    failed += not ok
    print(f"  [{'pass' if ok else 'FAIL'}] {what}", flush=True)

a = top + "/shm"; os.makedirs(a)
for f in glob.glob(f"{EX}/{folder}/*.lua"): shutil.copy(f, a)
for c in ("prep-gas -i ideal-air.lua -o ideal-air.gas", "prep-grid --job=grid.lua", "prep-sim --job=job.lua"): lmr(a, "lmr " + c)
if steps: edit(a, "control", max_step=steps, write_flow_solution_at_step=steps // 2)
new = {n: shutil.copytree(a, f"{top}/{n}") for n in (("np",) if CASE == "plate" else ("np", "jump", "passive"))}
lmr(a, "lmr run"); lmr(new["np"], f"mpirun -np {NP} lmr-mpi-run")
compare(a, new["np"], f"{CASE}: {NP} rank(s) against shared memory")
if CASE == "swbli":
    b, c = (shutil.copytree(a, f"{top}/restart-{n}") for n in ("shm", "np"))
    for d in (b, c):
        for f in glob.glob(d + "/lmrsim/amr/richardson*.txt"): os.remove(f)
    lmr(b, "lmr run --snapshot-start=1"); lmr(c, "mpirun -np 2 lmr-mpi-run --snapshot-start=1")
    compare(b, c, "swbli: restarted on 2 ranks against shared memory")
    jumps = "pressure_jump+velocity_jump"
    edit(new["jump"], "amr/amr.json", sensor=jumps)
    edit(new["passive"], "amr/amr.json", sensor=jumps + "+richardson", richardson=dict(tolerance=1.0, coarsen=3.9, order=2))
    lmr(new["jump"], "lmr run"); lmr(new["passive"], "lmr run")
    compare(new["jump"], new["passive"], "swbli: evaluating the sensor leaves a jump-sensor run as it is", sensor=False)
sys.exit(1 if failed else 0)

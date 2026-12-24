#!/usr/bin/env python3
"""The Richardson sensor's values in a run against tau from separate one-step runs (see run.sh)."""
import json, os, shutil, subprocess, sys
import numpy as np
EX, STUDY = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
sys.path.insert(0, EX)
from lmrsnap import Snapshot
from richardson import coarse_average

R = 8.314462618 / 0.02896 * 1.000005698744727; G = 1.4; CV = R / (G - 1)  # the ideal-air model's
KEYS = ("rho", "mx", "my", "E")

def prep(name, ny, amr=0, **env):
    d = os.path.join(STUDY, name); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    e = dict(os.environ, PLATE_NY=str(ny), PLATE_NX=str(4 * ny), PLATE_SPLIT="1", PLATE_AMR=str(amr), PLATE_LEVELS="1",
             PLATE_CYCLES="0", **env)
    for f in os.listdir(EX + "/flat-plate"):
        if f.endswith(".lua"): shutil.copy(EX + "/flat-plate/" + f, d)
    for cmd in ("prep-gas -i ideal-air.lua -o ideal-air.gas", "prep-grid --job=grid.lua", "prep-sim --job=job.lua"):
        subprocess.run(["lmr"] + cmd.split(), cwd=d, env=e, check=True, capture_output=True)
    return d, e

def control(d, **kw):
    f = d + "/lmrsim/control"; j = json.load(open(f)); j.update(kw); json.dump(j, open(f, "w"), indent=1)

def run(d, e):
    r = subprocess.run(["lmr", "run"], cwd=d, env=e, capture_output=True, text=True)
    open(d + "/run.log", "w").write(r.stdout + r.stderr)
    if r.returncode or "STOP-REASON" not in r.stdout: sys.exit(f"FAIL: {d} did not finish (run.log)")
    return r.stdout

def conserved(s):
    u, v = s["vel.x"], s["vel.y"]
    return dict(zip(KEYS, (s["rho"], s["rho"] * u, s["rho"] * v, s["rho"] * (s["e"] + 0.5 * (u * u + v * v)))))

def write_state(d, q):
    """The conserved state q (in cell order) as the initial snapshot of case d."""
    s0 = Snapshot(d, 0); rho = q["rho"]; u, v = q["mx"] / rho, q["my"] / rho
    e = q["E"] / rho - 0.5 * (u * u + v * v); T = e / CV
    mu = 1.716e-5 * (T / 273.0) ** 1.5 * (273.0 + 111.0) / (T + 111.0)
    st = {"rho": rho, "vel.x": u, "vel.y": v, "e": e, "T": T, "p": rho * R * T, "a": np.sqrt(G * R * T), "mu": mu,
          "k": mu * G * CV / 0.71}
    start = 0
    for b in range(s0.nblocks):
        f = d + "/lmrsim/snapshots/0000/fluid-%04d" % b
        raw = np.fromfile(f).reshape(len(s0.names), -1); n = raw.shape[1]
        for i, name in enumerate(s0.names):
            if name in st: raw[i] = st[name][start:start + n]
        raw.tofile(f); start += n

def rate(d, e):
    control(d, dt_init=1e-12, dt_max=1e-12, fixed_time_step=True, max_step=1, write_flow_solution_at_step=1, max_time=1.0)
    run(d, e); a, b = conserved(Snapshot(d, 0)), conserved(Snapshot(d))
    return {k: (b[k] - a[k]) / 1e-12 for k in KEYS}

class Fields(dict): names = []
def average(s, q, onto):
    return coarse_average(Fields(q, **{k: s[k] for k in ("pos.x", "pos.y", "vol")}), onto, list(q))[0]

ok = True
def check(good, what):
    global ok
    print("  [%s] %s" % ("pass" if good else "FAIL", what)); ok &= bool(good)

# A state with a boundary layer and the leading-edge shock, on the 48 mesh.
d, e = prep("state-48", 48, PLATE_TEND="0.15"); run(d, e)
U48 = conserved(Snapshot(d))
d48, e48 = prep("step-48", 48); write_state(d48, U48); s48 = Snapshot(d48, 0); r48 = rate(d48, e48)
d24, e24 = prep("step-24", 24); s24 = Snapshot(d24, 0); write_state(d24, average(s48, U48, s24)); r24 = rate(d24, e24)
c = Snapshot(d24, 0); s = np.hypot(c["vel.x"], c["vel.y"]) + c["a"]; Ir = average(s48, r48, s24)
tau = np.max([abs(r24[k] - Ir[k]) / (c["rho"] * s ** p) for k, p in zip(KEYS, (0, 1, 1, 2))], axis=0)
# The sensor on the same state; a tolerance of 1 changes nothing in the mesh.
d, e = prep("sensor-48", 48, 1, PLATE_SENSOR="richardson", PLATE_RICHARDSON_TOL="1", LMR_AMR_RICHARDSON_DUMP="1")
write_state(d, U48)
control(d, dt_init=1e-12, dt_max=1e-12, fixed_time_step=True, max_step=2, max_time=1.0); run(d, e)
f = d + "/lmrsim/amr/richardson.txt"; x = np.loadtxt(f); dt = float(open(f).readline().split("dt_ref")[1].split(":")[0])
got = average({"pos.x": x[:, 0], "pos.y": x[:, 1], "vol": np.ones(len(x))}, {"v": x[:, 4]}, s24)["v"]; tau *= dt
big = tau > 1e-3 * tau.max(); err = abs(got - tau)[big] / tau[big]
check(big.sum() > 100, "%d of %d coarse cells have a clear estimate (largest %.1e per step of the base mesh)" % (big.sum(), len(tau), tau.max()))
check(np.percentile(err, 99) < 1e-3, "in-loop and separate runs agree there: relative difference %.1e (median), %.1e (99%%)"
      % (np.median(err), np.percentile(err, 99)))
# An adapting run: the shadow follows the mesh, and the run refines at the wall.
d, e = prep("adapt", 24, 1, PLATE_SENSOR="richardson", PLATE_RICHARDSON_TOL="2e-5", PLATE_TEND="0.15", LMR_AMR_RICHARDSON_DUMP="1")
run(d, e); x = np.loadtxt(d + "/lmrsim/amr/richardson.txt")
wall = x[(x[:, 0] > 0.02) & (x[:, 1] < 1e-3)]
check(np.all(np.isfinite(x[:, 4])) and np.all(wall[:, 3] == 1) and np.any(x[:, 3] == 0),
      "an adapting run refines the wall (all of %d cells there) and leaves %.0f%% of the cells coarse"
      % (len(wall), 100 * np.mean(x[:, 3] == 0)))
sys.exit(0 if ok else 1)

"""check.py STUDY: the history and loads output of run.sh's runs. Exits with 1 if any check fails."""

import filecmp
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../examples"))
from lmrsnap import Snapshot, force, history, loads, snapshot_times

study = sys.argv[1]
failed = 0


def check(ok, what):
    global failed
    failed += not ok
    print("  [%s] %s" % ("pass" if ok else "FAIL", what))


def case(name):
    return os.path.join(study, name)


# The places asked for; the last point was given by block and cell: the centre of that cell of the base mesh.
places = [(0.601, 0.203), (0.497, 0.01), (0.3, 0.5), (0.0, 1.0), (0.8625, 0.4625)]

files = [f for d in ("hist/*", "loads/*/*") for f in glob.glob(case("amr/lmrsim/" + d))]
other = [f.replace(case("amr") + "/", case("amr-np2") + "/") for f in files]
check(len(files) > 50 and all(os.path.exists(g) and filecmp.cmp(f, g, False) for f, g in zip(files, other)),
      "2 ranks write the same %d files as shared memory, byte for byte" % len(files))

for name in ("amr", "amr-sub"):
    hist, n, same, near = history(case(name)), 0, True, True
    for k, t in snapshot_times(case(name)).items():
        s = Snapshot(case(name), k)
        for h, (px, py) in zip(hist, places):
            for i in np.where(h["time"] == t)[0]:
                d = np.hypot(s["pos.x"] - px, s["pos.y"] - py)
                c = np.where((s["pos.x"] == h["pos.x"][i]) & (s["pos.y"] == h["pos.y"][i]))[0]
                same &= len(c) == 1 and all(s[v][c[0]] == h[v][i] for v in s.names)
                near &= len(c) == 1 and d[c[0]] <= d.min() + 1.0e-9
                n += 1
    check(n >= 20 and same, "%s: history lines equal the snapshots' cells (%d compared)" % (name, n))
    check(near, "%s: each point is in the cell nearest to its place" % name)
    areas = [(c["face"]["area"].sum(), c["top"]["area"].sum()) for _, c in loads(case(name))]
    check(np.allclose(areas, (0.2, 2.4), rtol=1e-12), "%s: the loads cover each wall once" % name)

# From t = 0.15 (times a_inf / L): the flow starts uniform, so AMR refines around the corner only once waves have
# left it (about 30 steps), and a shock crosses point 2 at 0.11, where a sample a fraction of a step later differs.
t_ref = 1.0 / 347.2511
h, u = history(case("amr")), history(case("uniform-160"))
for k in range(2):
    late = u[k]["time"] > 0.15 * t_ref
    p, q = np.interp(u[k]["time"], h[k]["time"], h[k]["p"])[late], u[k]["p"][late]
    e = np.sqrt(np.mean((p - q) ** 2) / np.mean(q ** 2))
    check(e < 0.05, "point %d: pressure from t = 0.15 within %.1f%% (rms) of uniform 160 (allowed: 5%%)" % (k + 1, 100 * e))
(_, a), (_, b) = loads(case("amr"))[-1], loads(case("uniform-160"))[-1]
for g, d in (("face", 0), ("top", 1)):
    e = abs(force(a[g])[d] / force(b[g])[d] - 1)
    check(e < 0.005, "force on the %s within %.2f%% of uniform 160 (allowed: 0.5%%)" % (g, 100 * e))

first, again = history(case("restart"), 0), history(case("restart"), -1)
e = 0.0
for x, y in zip(first, again):
    i = np.argmin(np.abs(x["time"][:, None] - y["time"]), axis=0)
    e = max(e, np.max(np.abs(x["p"][i] / y["p"] - 1)), np.max(np.abs(x["pos.x"][i] - y["pos.x"])))
check(len(again[0]["time"]) > 10 and e < 1e-10, "restart: the history goes on within %.0e" % e)
L = loads(case("restart"))
n = len(loads(case("amr")))
e = max(np.max(np.abs(force(c[g]) - force(c0[g]))) / np.max(np.abs(force(c0[g])))
        for t, c in L[n:] for t0, c0 in [min(L[:n], key=lambda r: abs(r[0] - t))] for g in c)
check(len(L) > n and e < 1e-10, "restart: the loads go on within %.0e" % e)
print("All checks passed." if not failed else "%d checks failed." % failed)
sys.exit(1 if failed else 0)

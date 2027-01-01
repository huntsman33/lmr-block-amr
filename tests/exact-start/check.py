"""check.py EXAMPLES: the checks of run.sh, on the runs in the current directory."""
import glob
import json
import math
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import lmrsnap  # noqa: E402

bad = 0


def check(ok, what):
    global bad
    bad += not ok
    print(("pass: " if ok else "FAIL: ") + what)


def first(case):
    return lmrsnap.Snapshot(case, lmrsnap.indices(case)[1])


def misplaced(s, behind, split):
    """Cells whose pressure is not that of their side of the jump."""
    return int(((s["p"] > split) != behind(s["pos.x"], s["pos.y"])).sum())


shock = lambda x, y: x < 1 / 6 + y / math.sqrt(3)  # noqa: E731
s, w = first("dmr"), first("stairs")
check(s.level.max() == 3 and misplaced(s, shock, 5.0e6) == 0, f"double Mach: every one of {len(s)} cells starts on its side of the shock")
check(misplaced(w, shock, 5.0e6) > 0, f"exact_start = false starts from the base cells ({misplaced(w, shock, 5.0e6)} cells on the wrong side)")
idx = lmrsnap.indices("dmr")
same = idx == lmrsnap.indices("np4") and len(idx) > 2
for i in idx if same else []:
    a, b = lmrsnap.Snapshot("dmr", i), lmrsnap.Snapshot("np4", i)
    oa, ob = np.lexsort((a["pos.y"], a["pos.x"])), np.lexsort((b["pos.y"], b["pos.x"]))
    same = same and len(a) == len(b) and np.array_equal(a.data[:, oa], b.data[:, ob])
check(same, f"4 ranks equal shared memory bit for bit in {len(idx)} snapshots")

s = first("arc")
side = lambda x, y: x + 0.4 * y < 1.3  # noqa: E731
n = misplaced(s, side, 3.0e5)
check(s.level.max() == 3 and n == 0, f"annulus: {n} of {len(s)} cells start on the wrong side of the jump")
names = lmrsnap._variables("arc")
worst = 0.0
for d in glob.glob("arc/lmrsim/amr/start/root-*"):
    for k, b in enumerate(json.load(open(d + "/boxes.json"))["boxes"]):
        box = np.fromfile(f"{d}/box-{k:06d}").reshape(len(names), -1)
        x, y = box[names.index("pos.x")], box[names.index("pos.y")]
        c = s.nearest(x, y)
        m = s.level[c] == b[0] + 1  # the leaves that the run has at this level
        if m.any():
            off = np.hypot(s["pos.x"][c] - x, s["pos.y"][c] - y) / np.sqrt(s["vol"][c])
            worst = max(worst, off[m].max())
check(0 < len(s) and worst < 0.05, f"annulus: prep took the state within {worst:.1e} of a cell of the cells' centres")
sys.exit(1 if bad else 0)

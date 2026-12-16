#!/usr/bin/env python3
"""
validate.py: compare ray files of the GPU spike with the exact Sedov solution, by the
measures of examples/sedov/validate.py (mean shock-radius error, spread over the rays,
L1 errors for r < 1.2 R, peak density).

Usage: python3 validate.py RAYS [RAYS ...]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(HERE, "..", "examples", "sedov"))
from sedov_exact import Sedov  # noqa: E402
from validate_rays import summary  # noqa: E402


def read(fname):
    t, rays = None, {}
    for line in open(fname):
        s = line.split()
        if s[0] == "#":
            t = float(s[2])
        else:
            rays.setdefault(s[0], []).append(tuple(map(float, s[1:])))
    return t, rays


sedov = Sedov(1.4)
print("%-26s %8s %8s %8s %22s %6s" % ("rays", "t", "R err", "spread", "L1 rho/p/|u| [%]", "peak"))
for fname in sys.argv[1:]:
    t, rays = read(fname)
    a = summary(sedov, t, rays)
    print("%-26s %8.4f %+7.2f%% %7.2f%% %6.1f /%5.1f /%5.1f %7.2f" % (
        os.path.basename(fname), t, a["Rerr"], a["spread"], a["rho"], a["p"], a["u"], a["peak"]))

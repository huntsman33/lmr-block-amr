#!/usr/bin/env python3
"""
theory.py: exact inviscid solution of a planar two-ramp scramjet inlet at its design point.

Ramps turn the flow by d1 and then d2 more; both shocks meet the cowl lip. The cowl turns the flow back
to the axis in one shock, and the ramp's shoulder sits where that shock lands, so it is cancelled and the
isolator flow is uniform. Every region is then given by the oblique-shock relations. Lengths in units of
the capture height H (the ramp tip is at the origin, the cowl lip at y = H). Standard library only.

    python3 theory.py [Mach] [d1, deg] [d2, deg]
"""
import math
import sys

G = 1.4


def deflection(M, b, g=G):
    s2 = (M * math.sin(b)) ** 2
    return math.atan(2 / math.tan(b) * (s2 - 1) / (M * M * (g + math.cos(2 * b)) + 2))


def shock(M, d, g=G):
    """Weak oblique shock turning a Mach M flow by d: (angle, p ratio, rho ratio, T ratio, M2, p0 ratio)."""
    lo, hi = math.asin(1 / M), None
    for k in range(1, 9000):
        b = lo + (math.pi / 2 - lo) * k / 9000
        if deflection(M, b, g) >= d:
            hi = b
            break
    if hi is None:
        raise ValueError("detached")
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if deflection(M, mid, g) < d else (lo, mid)
    b = 0.5 * (lo + hi)
    n2 = (M * math.sin(b)) ** 2
    p = 1 + 2 * g / (g + 1) * (n2 - 1)
    r = (g + 1) * n2 / ((g - 1) * n2 + 2)
    M2 = math.sqrt((1 + 0.5 * (g - 1) * n2) / (g * n2 - 0.5 * (g - 1))) / math.sin(b - d)
    p0 = r ** (g / (g - 1)) * p ** (-1 / (g - 1))
    return b, p, r, p / r, M2, p0


def inlet(M0=6.0, d1=8.0, d2=8.0, g=G):
    d1, d2 = math.radians(d1), math.radians(d2)
    s1 = shock(M0, d1, g)
    s2 = shock(s1[4], d2, g)
    s3 = shock(s2[4], d1 + d2, g)
    lip = (1 / math.tan(s1[0]), 1.0)
    # The kink: on ramp 1, and on the line back from the lip at the second shock's angle to the axis.
    t1, t2 = math.tan(d1), math.tan(d1 + s2[0])
    xk = (t2 * lip[0] - lip[1]) / (t2 - t1)
    kink = (xk, t1 * xk)
    # The shoulder: on ramp 2, where the cowl shock (angle b3 - (d1 + d2) below the axis) lands.
    tc, tr = math.tan(s3[0] - d1 - d2), math.tan(d1 + d2)
    xs = (lip[1] + tc * lip[0] - kink[1] + tr * kink[0]) / (tr + tc)
    shoulder = (xs, kink[1] + tr * (xs - kink[0]))
    regions, p, r, p0, M = [dict(name="free stream", M=M0, p=1.0, rho=1.0, p0=1.0, angle=0.0)], 1.0, 1.0, 1.0, M0
    for name, s, ang in (("ramp 1", s1, d1), ("ramp 2", s2, d1 + d2), ("isolator", s3, 0.0)):
        p, r, p0, M = p * s[1], r * s[2], p0 * s[5], s[4]
        regions.append(dict(name=name, M=M, p=p, rho=r, p0=p0, angle=ang, beta=s[0]))
    return dict(lip=lip, kink=kink, shoulder=shoulder, regions=regions, d1=d1, d2=d2, M0=M0)


def region_of(sol, x, y):
    """Which region a point of the inlet lies in: 0 free stream, 1 ramp 1, 2 ramp 2, 3 isolator."""
    (xl, yl), (xk, yk), (xs, ys) = sol["lip"], sol["kink"], sol["shoulder"]
    b1 = sol["regions"][1]["beta"]
    if x < xl:
        if y > math.tan(b1) * x:
            return 0
        return 2 if x > xk and y < yk + (yl - yk) / (xl - xk) * (x - xk) else 1
    return 3 if x > xs or y > yl + (ys - yl) / (xs - xl) * (x - xl) else 2


if __name__ == "__main__":
    s = inlet(*[float(a) for a in sys.argv[1:]])
    for k in ("kink", "lip", "shoulder"):
        print(f"{k:9s} x {s[k][0]:.6f}  y {s[k][1]:.6f}")
    for r in s["regions"]:
        print(f"{r['name']:12s} M {r['M']:.4f}  p/p_inf {r['p']:.4f}  rho/rho_inf {r['rho']:.4f}  p0/p0_inf {r['p0']:.4f}"
              + (f"  shock {math.degrees(r['beta']):.3f} deg" if "beta" in r else ""))
    y = s["shoulder"][1]
    r3 = s["regions"][3]
    a = math.sqrt(r3["p"] / r3["rho"])
    print(f"mass check: isolator flow / captured flow = {r3['rho'] * r3['M'] * a * (1 - y) / s['M0']:.6f}")

#!/usr/bin/env python3
"""
theory.py: three-shock theory for the pseudo-steady Mach reflection of a planar shock from a wedge.

In the frame of the triple point T the flow ahead of the incident shock is uniform, and three oblique
shocks meet at T: incident (0->1), reflected (1->2) and Mach stem (0->3). Across the slipstream the
pressures and flow directions match: p2 = p3 and theta1 - theta2 = theta3. Closure: the stem is
straight and normal to the wedge (Law & Glass 1971), which gives the triple-point angle chi (measured
from the wedge surface). Standard library only.

    python3 theory.py [Ms] [wedge angle, deg] [gamma]
"""
import math
import sys


def oblique(M, phi, g):
    """Shock at angle phi to the flow: (deflection, p ratio, rho ratio, M behind)."""
    mn2 = (M * math.sin(phi)) ** 2
    if mn2 < 1.0:
        raise ValueError("no shock")
    pr = 1 + 2 * g / (g + 1) * (mn2 - 1)
    rr = (g + 1) * mn2 / ((g - 1) * mn2 + 2)
    th = math.atan2(math.cos(phi) * (mn2 - 1) * 2,
                    math.sin(phi) * (2 + M * M * (g + math.cos(2 * phi))))
    m2n2 = (1 + 0.5 * (g - 1) * mn2) / (g * mn2 - 0.5 * (g - 1))
    return th, pr, rr, math.sqrt(m2n2) / math.sin(phi - th)


def bisect(f, a, b, n=200):
    fa = f(a)
    for _ in range(n):
        c = 0.5 * (a + b)
        fc = f(c)
        if (fc > 0) == (fa > 0):
            a, fa = c, fc
        else:
            b = c
    return 0.5 * (a + b)


def state(chi, Ms, tw, g):
    """The three-shock state at T for a trial chi: pressure mismatch across the slipstream, and the states."""
    M0 = Ms / math.cos(tw + chi)
    phi1 = 0.5 * math.pi - (tw + chi)
    th1, p1, r1, M1 = oblique(M0, phi1, g)
    th3, p3, r3, M3 = oblique(M0, 0.5 * math.pi - chi, g)
    need = th1 - th3  # the reflected shock turns the flow back by this much
    # Weak solution: the smallest shock angle that gives the deflection.
    lo, hi = math.asin(1 / M1) * (1 + 1e-9), None
    n = 4000
    for k in range(1, n):
        phi = lo + (0.5 * math.pi - lo) * k / n
        if oblique(M1, phi, g)[0] >= need:
            hi = phi
            break
    if hi is None:
        return None
    phi2 = bisect(lambda q: oblique(M1, q, g)[0] - need, lo, hi)
    th2, p2, r2, M2 = oblique(M1, phi2, g)
    return dict(mismatch=p1 * p2 / p3 - 1, M1=M1, p1=p1, r1=r1, p2=p1 * p2, r2=r1 * r2, M2=M2, p3=p3, r3=r3,
                M3=M3, M0=M0)


def solve(Ms=10.0, tw_deg=30.0, g=1.4):
    tw = math.radians(tw_deg)
    prev = None
    for k in range(1, 3000):
        chi = math.radians(0.01 * k)
        if tw + chi > 0.5 * math.pi - 0.02:
            break
        s = state(chi, Ms, tw, g)
        if s is None:
            prev = None
            continue
        if prev and (prev[1] > 0) != (s["mismatch"] > 0):
            c = bisect(lambda q: state(q, Ms, tw, g)["mismatch"], prev[0], chi, 80)
            s = state(c, Ms, tw, g)
            s["chi"] = math.degrees(c)
            # Foot of a straight stem: it moves along the wedge at Ms/cos(tw+chi)*cos(chi), in units of a0.
            s["Mfoot"] = Ms * math.cos(c) / math.cos(tw + c)
            return s
        prev = (chi, s["mismatch"])
    return None


def at_triple_point(chi_deg, Ms=10.0, tw_deg=30.0, g=1.4):
    """
    The three-shock state at a triple point whose path is known (chi, degrees above the wedge): no assumption
    about the stem, whose angle at T comes out as well (lean: degrees by which the stem at T leans forward of
    the normal to the triple point's path from the corner; a straight stem normal to the wedge: -chi).
    """
    tw, chi = math.radians(tw_deg), math.radians(chi_deg)
    M0 = Ms / math.cos(tw + chi)
    th1, p1, r1, M1 = oblique(M0, 0.5 * math.pi - (tw + chi), g)
    best = None
    # Along the reflected shock polar from the weakest shock: the stem with the same pressure, then the angle.
    lo, n, prev = math.asin(1 / M1), 4000, None
    for k in range(1, n):
        phi2 = lo + (0.5 * math.pi - lo) * k / n

        def miss(q):
            th2, p2, r2, M2 = oblique(M1, q, g)
            mn2 = ((p1 * p2 - 1) * (g + 1) / (2 * g) + 1) / (M0 * M0)
            if mn2 > 1:
                return None
            phi3 = math.asin(math.sqrt(mn2))
            return th1 - th2 - oblique(M0, phi3, g)[0], phi3, p1 * p2, r1 * r2, oblique(M0, phi3, g)[2]

        m = miss(phi2)
        if m is None:
            break
        if prev is not None and (prev[1] > 0) != (m[0] > 0):
            q = bisect(lambda z: miss(z)[0], prev[0], phi2, 80)
            m = miss(q)
            best = dict(chi=chi_deg, M0=M0, p1=p1, r1=r1, p2=m[2], r2=m[3], r3=m[4], lean=math.degrees(m[1]) - 90)
            break
        prev = (phi2, m[0])
    return best


if __name__ == "__main__":
    a = [float(x) for x in sys.argv[1:]] + [10.0, 30.0, 1.4][len(sys.argv) - 1:]
    s = solve(*a)
    for k in ("chi", "Mfoot", "p1", "r1", "M1", "p2", "r2", "M2", "p3", "r3", "M3"):
        print(f"{k:6s} {s[k]:.5f}")

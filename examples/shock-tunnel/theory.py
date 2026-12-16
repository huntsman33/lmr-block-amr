#!/usr/bin/env python3
"""
theory.py: exact one-dimensional theory of an ideal-gas reflected shock tunnel.

Driver (4) and driven gas (1) are the same gas (gamma = 1.4). The driver's temperature is chosen so that
the gas it expands to (3) matches the shocked gas (2) in density as well as in pressure and speed. The
contact surface is then no discontinuity at all (a perfectly tailored tunnel): the reflected shock runs
through it unchanged and the reservoir stays steady until the driver's expansion arrives.

The tube ends in a nozzle whose throat is a fraction f of the tube's area. Behind the reflected shock the
gas drifts towards the nozzle at the subsonic Mach number that chokes the throat, M5 with A/A* = 1/f,
which sets the reflected shock's speed. Reservoir: the stagnation state of region 5.

Units: p1 = 1, T1 = 1, a1 = 1 (so rho1 = gamma p1/a1^2 = 1.4), lengths in tube half-heights.
"""
import math
import sys

G = 1.4


def area_ratio(M, g=G):
    return (1 / M) * ((2 / (g + 1)) * (1 + 0.5 * (g - 1) * M * M)) ** ((g + 1) / (2 * (g - 1)))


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


def mach_of_area(ar, supersonic, g=G):
    return bisect(lambda m: area_ratio(m, g) - ar, 1.0 + 1e-9, 50.0) if supersonic \
        else bisect(lambda m: area_ratio(m, g) - ar, 1e-6, 1.0 - 1e-9)


def normal(M, g=G):
    p = 1 + 2 * g / (g + 1) * (M * M - 1)
    r = (g + 1) * M * M / ((g - 1) * M * M + 2)
    return p, r, p / r


def tunnel(Ms=3.0, f=0.25, g=G):
    p2, r2, T2 = normal(Ms, g)
    a2 = math.sqrt(T2)
    u2 = Ms * (1 - 1 / r2)
    # Tailored driver: state 3 = state 2, reached by an expansion from 4.
    a4 = a2 + 0.5 * (g - 1) * u2
    T4 = a4 * a4
    p4 = p2 * (a4 / a2) ** (2 * g / (g - 1))
    # Reflected shock, leaving a drift M5 towards the choked throat.
    M5 = mach_of_area(1 / f, False, g)

    def drift(Mr):
        pr, rr, Tr = normal(Mr, g)
        u5 = u2 - Mr * a2 * (1 - 1 / rr)
        return u5 / (a2 * math.sqrt(Tr)) - M5

    Mr = bisect(drift, 1.0 + 1e-9, 20.0)
    pr, rr, Tr = normal(Mr, g)
    p5, T5 = p2 * pr, T2 * Tr
    k = 1 + 0.5 * (g - 1) * M5 * M5
    p0, T0 = p5 * k ** (g / (g - 1)), T5 * k
    # Full reflection, for comparison.
    return dict(Ms=Ms, p2=p2, T2=T2, rho2=r2, u2=u2, p4=p4, T4=T4, Mr=Mr, Wr=Mr * a2 - u2, p5=p5, T5=T5, M5=M5,
                p0=p0, T0=T0, f=f,
                mdot=f * g * p0 / math.sqrt(T0) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1))))


def nozzle(p0, T0, ar, g=G):
    M = mach_of_area(ar, True, g)
    k = 1 + 0.5 * (g - 1) * M * M
    return M, p0 * k ** (-g / (g - 1)), T0 / k


if __name__ == "__main__":
    s = tunnel(*[float(a) for a in sys.argv[1:]])
    for k, v in s.items():
        print(f"{k:5s} {v:.6f}")
    for ar in (2, 4, 6):
        print("nozzle A/A* %g: M %.4f, p %.5f, T %.5f" % ((ar,) + nozzle(s["p0"], s["T0"], ar)))

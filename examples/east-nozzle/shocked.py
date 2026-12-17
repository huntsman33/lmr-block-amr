#!/usr/bin/env python3
"""
shocked.py: nitrogen behind the incident and reflected shocks of the EAST tube (Sharma et al. 1993), in
thermal equilibrium and undissociated, from the CEA polynomials of gdtk's two-temperature N2 model.

Fill 150 torr, 300 K; incident shock 2.6 km/s. Prints the states used in job.lua and validate.py.
"""
import math

R = 8.31446261815324 / 2.80134e-2
SEG = [(200.0, 1000.0, [2.210371497e+04, -3.818461820e+02, 6.082738360e+00, -8.530914410e-03, 1.384646189e-05,
                        -9.625793620e-09, 2.519705809e-12, 7.108460860e+02]),
       (1000.0, 6000.0, [5.877124060e+05, -2.239249073e+03, 6.066949220e+00, -6.139685500e-04, 1.491806679e-07,
                         -1.923105485e-11, 1.061954386e-15, 1.283210415e+04]),
       (6000.0, 20000.0, [8.310139160e+08, -6.420733540e+05, 2.020264635e+02, -3.065092046e-02, 2.486903333e-06,
                          -9.705954110e-11, 1.437538881e-15, 4.938707040e+06])]


def h(T):
    a = next(s for lo, hi, s in SEG if T <= hi or hi == 20000.0)
    return R * T * (-a[0] / T ** 2 + a[1] * math.log(T) / T + a[2] + a[3] * T / 2 + a[4] * T ** 2 / 3 + a[5] * T ** 3 / 4
                    + a[6] * T ** 4 / 5 + a[7] / T)


def shock(p1, T1, w):
    """State behind a shock moving at w into gas at rest (p1, T1), shock frame: (p2, T2, rho2, w2)."""
    r1 = p1 / R / T1
    eps = 0.1
    for _ in range(500):
        p2 = p1 + r1 * w * w * (1 - eps)
        h2 = h(T1) + 0.5 * w * w * (1 - eps * eps)
        lo, hi = T1, 19000.0
        for _ in range(80):
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if h(m) < h2 else (lo, m)
        new = r1 / (p2 / R / lo)
        if abs(new - eps) < 1e-13:
            break
        eps = 0.5 * (eps + new)
    return p2, lo, r1 / eps, w * eps


def reflected(p2, T2, ug):
    """State behind the shock reflected from an end wall: gas arrives at ug and stops."""
    lo, hi = 10.0, 20 * ug
    for _ in range(100):
        wr = 0.5 * (lo + hi)  # shock speed in the laboratory
        p5, T5, r5, w5 = shock(p2, T2, wr + ug)
        lo, hi = (lo, wr) if w5 < wr else (wr, hi)
    return p5, T5, r5, wr


def solve():
    p1, T1, w = 150.0 / 760.0 * 101325.0, 300.0, 2600.0
    p2, T2, r2, w2 = shock(p1, T1, w)
    ug = w - w2
    p5, T5, r5, wr = reflected(p2, T2, ug)
    return dict(p1=p1, T1=T1, Ws=w, p2=p2, T2=T2, rho2=r2, ug=ug, p5=p5, T5=T5, rho5=r5, Wr=wr)


if __name__ == "__main__":
    for k, v in solve().items():
        print(f"{k:5s} {v:.6g}")

#!/usr/bin/env python3
"""sedov_exact.py: exact Sedov-Taylor point-blast solution (spherical, strong shock, p0 = 0).

Self-similar form, with xi = r/R(t), R = xi0*(E t^2/rho0)^(1/5), shock speed D = 2R/(5t):
    u = D f(xi),  rho = rho0 g(xi),  p = rho0 D^2 h(xi)
The Euler equations reduce to three ODEs in xi, integrated here with RK4 from the
strong-shock (Rankine-Hugoniot) state at xi = 1 inwards. xi0 follows from energy
conservation: E = 4 pi (4/25) xi0^5 E I, with I = int_0^1 (g f^2/2 + h/(gamma-1)) xi^2 dxi.
E is the energy of the full sphere.

Pure Python (no numpy), so it runs with the system python3.
"""
import math


def _rhs(xi, y, gamma):
    f, g, h = y
    w = f - xi
    gp = g*(1.5*f + 2*w*f/xi - 3*h/(g*w)) / (gamma*h/g - w*w)
    fp = -2*f/xi - w*gp/g
    hp = h*(3/w + gamma*gp/g)
    return (fp, gp, hp)


class Sedov:
    """Profiles on a xi grid; call .at(r, t, E, rho0) for the dimensional state."""

    def __init__(self, gamma=1.4, n=20000, xi_min=1e-3):
        self.gamma = gamma
        y = (2/(gamma + 1), (gamma + 1)/(gamma - 1), 2/(gamma + 1))
        dxi = -(1 - xi_min)/n
        xi = 1.0
        rows = [(xi,) + y]
        for _ in range(n):
            k1 = _rhs(xi, y, gamma)
            k2 = _rhs(xi + dxi/2, tuple(a + dxi/2*b for a, b in zip(y, k1)), gamma)
            k3 = _rhs(xi + dxi/2, tuple(a + dxi/2*b for a, b in zip(y, k2)), gamma)
            k4 = _rhs(xi + dxi, tuple(a + dxi*b for a, b in zip(y, k3)), gamma)
            y = tuple(a + dxi/6*(b1 + 2*b2 + 2*b3 + b4) for a, b1, b2, b3, b4 in zip(y, k1, k2, k3, k4))
            xi += dxi
            rows.append((xi,) + y)
        rows.reverse()                       # increasing xi
        self.xi = [r[0] for r in rows]
        self.f = [r[1] for r in rows]
        self.g = [r[2] for r in rows]
        self.h = [r[3] for r in rows]
        # energy integral (trapezoid; the part below xi_min is negligible)
        I = 0.0
        for i in range(len(rows) - 1):
            e = [(self.g[j]*self.f[j]**2/2 + self.h[j]/(gamma - 1))*self.xi[j]**2 for j in (i, i + 1)]
            I += (self.xi[i + 1] - self.xi[i])*(e[0] + e[1])/2
        self.I = I
        self.alpha = 16*math.pi/25*I        # E = alpha rho0 R^5 / t^2 (Kamm & Timmes' alpha)
        self.xi0 = (1/self.alpha)**0.2

    def radius(self, t, E=1.0, rho0=1.0):
        return self.xi0*(E*t*t/rho0)**0.2

    def time_at(self, R, E=1.0, rho0=1.0):
        return (R/self.xi0)**2.5*math.sqrt(rho0/E)

    def _interp(self, arr, x):
        xs = self.xi
        if x <= xs[0]:
            return arr[0]
        n = len(xs)
        # uniform grid in xi
        k = int((x - xs[0])/(xs[-1] - xs[0])*(n - 1))
        k = min(max(k, 0), n - 2)
        a = (x - xs[k])/(xs[k + 1] - xs[k])
        return arr[k] + a*(arr[k + 1] - arr[k])

    def at(self, r, t, E=1.0, rho0=1.0, p0=0.0):
        """(rho, u, p) at radius r and time t. Ambient (rho0, 0, p0) outside the shock."""
        R = self.radius(t, E, rho0)
        if r > R:
            return rho0, 0.0, p0
        D = 0.4*R/t
        x = r/R
        return (rho0*self._interp(self.g, x), D*self._interp(self.f, x),
                rho0*D*D*self._interp(self.h, x))


if __name__ == "__main__":
    for gam in (1.4, 5/3):
        s = Sedov(gam)
        print("gamma %.4f: alpha = %.6f, xi0 = %.5f" % (gam, s.alpha, s.xi0))
    s = Sedov(1.4)
    t = 0.5
    R = s.radius(t)
    print("t = %g: R = %.4f, shock speed %.4f" % (t, R, 0.4*R/t))
    for x in (0.0, 0.2, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0):
        rho, u, p = s.at(x*R, t)
        print("  r/R = %.2f: rho %.4f  u %.4f  p %.4f" % (x, rho, u, p))

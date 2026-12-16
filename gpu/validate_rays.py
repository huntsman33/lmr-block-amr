"""The measures of examples/sedov/validate.py, from rays given as lists of (r, p, rho, |u|)."""

E, RHO0, P0 = 1.0, 1.0, 1.0e-3


def shock_radius(r, p):
    pm = max(p)
    for i in range(len(r) - 1, 0, -1):
        if p[i - 1] >= pm / 2 > p[i]:
            return r[i - 1] + (pm / 2 - p[i - 1]) * (r[i] - r[i - 1]) / (p[i] - p[i - 1])
    return float("nan")


def summary(sedov, t, rays):
    R = sedov.radius(t, E, RHO0)
    radii, peak, errs = [], 0.0, {"rho": [], "p": [], "u": []}
    for rows in rays.values():
        rows = sorted(rows)
        radii.append(shock_radius([x[0] for x in rows], [x[1] for x in rows]))
        peak = max(peak, max(x[2] for x in rows))
        num, den = dict.fromkeys(errs, 0.0), dict.fromkeys(errs, 0.0)
        for r, p, rho, u in rows:
            if r > 1.2 * R:
                break
            ex = sedov.at(r, t, E, RHO0, P0)
            for k, a, b in (("rho", rho, ex[0]), ("p", p, ex[2]), ("u", u, ex[1])):
                num[k] += abs(a - b)
                den[k] += abs(b)
        for k in errs:
            errs[k].append(100 * num[k] / den[k])
    out = {k: sum(v) / len(v) for k, v in errs.items()}
    out.update(Rerr=100 * (sum(radii) / len(radii) - R) / R, spread=100 * (max(radii) - min(radii)) / R,
               peak=peak, radii=radii)
    return out

/**
 * gridinterp.d: evaluate a structured base grid at fractional index
 * coordinates, and build the grid of a forest leaf from it.
 *
 * A leaf's vertices are found by tensor-product Lagrange interpolation of the
 * root (base) grid in index space (EILMER_PATCH_AMR.md §4.1):
 *   - order 3 (default): 4-point cubic, so refinement adds no kinks;
 *   - order 1: (bi/tri)linear.
 * Properties that the rest of the package relies on:
 *   - at integer index coordinates the weights are exactly 0 or 1, so base
 *     vertices are reproduced bit for bit and level-0 leaves are exact
 *     subgrids of their root;
 *   - on a root face the normal-direction weights collapse to that face's
 *     vertices, and the stencil choice is symmetric under index reversal, so
 *     two roots that share a face produce the same face vertices (to round-off)
 *     whatever their relative orientation;
 *   - collinear (or coplanar) base vertices give collinear (coplanar) leaf
 *     vertices, so straight walls stay straight. Curved walls are interpolated,
 *     not snapped (see EILMER_PATCH_AMR.md §4.1, option (b), still to do).
 */

module lmr.amr.gridinterp;

import std.algorithm;
import std.conv;
import std.format;
import std.math;

import geom;
import nm.number;

/**
 * Lagrange weights for the nodes s .. s+m-1 of a line of nv nodes, at
 * fractional position f. The stencil is centred on f's interval and shifted
 * inward at the ends.
 */
@nogc
void lagrangeWeights(double f, size_t nv, int order, out size_t s, out size_t m, ref double[4] w)
{
    m = min(cast(size_t)(order + 1), nv);
    if (m <= 1) { s = 0; m = 1; w[0] = 1.0; return; }
    long k = cast(long) floor(f);
    long s0 = k - (cast(long) m / 2 - 1);
    s0 = max(0L, min(s0, cast(long)(nv - m)));
    s = cast(size_t) s0;
    foreach (a; 0 .. m) {
        double wa = 1.0;
        foreach (b; 0 .. m) {
            if (b == a) continue;
            wa *= (f - cast(double)(s + b)) / (cast(double) a - cast(double) b);
        }
        w[a] = wa;
    }
}

/// Point at fractional base index f along a fine boundary edge sampled 2^level times per base cell.
Vector3 alongEdge(const Vector3[] pts, int level, double f)
{
    immutable double u = f * (1 << level);
    long k = cast(long) floor(u);
    k = max(0L, min(k, cast(long) pts.length - 2));
    immutable double a = u - k;
    const p0 = pts[k], p1 = pts[k + 1];
    return Vector3((1.0 - a) * p0.x.re + a * p1.x.re, (1.0 - a) * p0.y.re + a * p1.y.re,
                   (1.0 - a) * p0.z.re + a * p1.z.re);
}

/**
 * Curved-boundary correction at fractional base index (fi, fj) of a 2D root
 * (EILMER_PATCH_AMR.md §4.1 option (b)). Each edge's displacement d(.) is the
 * fine edge point minus the cubic interpolant of the base grid there; the
 * correction is their transfinite (Coons) blend, so boundary vertices land on
 * the fine edges, the root's corners stay fixed, and the change fades smoothly
 * into the interior (keeping near-wall cells unskewed).
 * edge[] is ordered west, east, south, north.
 */
Vector3 snapCorrection(const StructuredGrid g, const Vector3[][4] edge, int level,
                       double fi, double fj, int order)
{
    immutable double ni = g.niv - 1, nj = g.njv - 1;
    Vector3 disp(int which, double f)
    {
        double[3] at = 0.0;
        final switch (which) {
        case 0: at[0] = 0.0; at[1] = f; break;   // west
        case 1: at[0] = ni;  at[1] = f; break;   // east
        case 2: at[0] = f;   at[1] = 0.0; break; // south
        case 3: at[0] = f;   at[1] = nj; break;  // north
        }
        auto e = alongEdge(edge[which], level, f);
        auto b = evalIndexSpace(g, at, order);
        return Vector3(e.x.re - b.x.re, e.y.re - b.y.re, e.z.re - b.z.re);
    }
    immutable double s = fi / ni, t = fj / nj;
    auto dW = disp(0, fj), dE = disp(1, fj), dS = disp(2, fi), dN = disp(3, fi);
    auto c00 = disp(2, 0.0), c10 = disp(2, ni), c01 = disp(3, 0.0), c11 = disp(3, ni);
    double[3] r;
    foreach (k; 0 .. 3) {
        double comp(Vector3 v) { return (k == 0) ? v.x.re : (k == 1) ? v.y.re : v.z.re; }
        r[k] = (1 - s) * comp(dW) + s * comp(dE) + (1 - t) * comp(dS) + t * comp(dN)
            - ((1 - s) * (1 - t) * comp(c00) + s * (1 - t) * comp(c10) + (1 - s) * t * comp(c01) + s * t * comp(c11));
    }
    return Vector3(r[0], r[1], r[2]);
}

/// Position at fractional index (f[0], f[1], f[2]) of a structured grid.
Vector3 evalIndexSpace(const StructuredGrid g, const double[3] f, int order)
{
    size_t[3] nv = [g.niv, g.njv, g.nkv];
    size_t[3] s, m;
    double[4][3] w;
    foreach (d; 0 .. 3) lagrangeWeights(f[d], nv[d], order, s[d], m[d], w[d]);
    double x = 0.0, y = 0.0, z = 0.0;
    foreach (c; 0 .. m[2]) {
        foreach (b; 0 .. m[1]) {
            immutable double wbc = w[1][b] * w[2][c];
            if (wbc == 0.0) continue;
            foreach (a; 0 .. m[0]) {
                immutable double ww = w[0][a] * wbc;
                if (ww == 0.0) continue;
                const Vector3* v = &g.vertices[g.single_index(s[0] + a, s[1] + b, s[2] + c)];
                x += ww * v.x.re;
                y += ww * v.y.re;
                z += ww * v.z.re;
            }
        }
    }
    return Vector3(x, y, z);
}

// amr_gpu.cu: a GPU spike for tree-of-blocks AMR (EILMER_PATCH_AMR.md §13, E2).
//
// The 3D Sedov blast of examples/sedov (one octant, unit cube, Cartesian cells), with the
// block forest and leaf choice of lmr-amr (D, forest_c.d) on the host and everything that
// touches cells on the device. One source, two builds (makefile): CUDA, and OpenMP on the
// CPU from the same kernels.
//
// What it is for: to measure what block AMR costs on a GPU (stepping per cell, kernels over
// all blocks at once against one launch per block, regridding and its host-device traffic).
// It is not a solver: ideal gas, inviscid, slip walls and outflow, uniform cubic cells only.
//
// Numerics follow lmr, so results compare with examples/sedov: second-order van Albada
// reconstruction of rho, e and velocity with clipping (onedinterp.d), AUSMDV with its entropy
// fix (Wada & Liou, after gdtk's fluxcalc.d), predictor-corrector, and the conservative
// coarse-fine joins of coarsefine.d (limited linear prolongation, conservative restriction,
// coarse face flux = mean of the fine ones).
//
// Memory: a pool of equal blocks ("slots"). A block that survives a regrid keeps its slot
// and is not copied. All arrays are indexed [slot][variable][cell].

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef __CUDACC__
#include <cuda_runtime.h>
#define HD __host__ __device__
#define DEV __device__
#else
#include <omp.h>
#define HD
#define DEV
#endif

#ifdef FP32
typedef float real;
#else
typedef double real;
#endif

extern "C" {
int amrf_init(int n, int bs, int maxLevel, double fRefine, double fCoarsen, int bufferBlocks);
void amrf_leaves(int* out);
int amrf_faces(int* kind, int* nb);
int amrf_adapt(const double* smax);
void amrf_sources(int* kind, int* source);
}

#ifndef BS
#define BS 8
#endif
constexpr int NB = BS;              // cells per block side
constexpr int NG = 2;               // ghost layers
constexpr int NS = NB + 2 * NG;     // side with ghosts
constexpr int NC = NB * NB * NB;
constexpr int NCG = NS * NS * NS;
constexpr int NV = 5;               // rho, vx, vy, vz, e (primitives W) or mass, momentum, energy (U)
constexpr int NF = (NB + 1) * NB * NB; // faces per direction
constexpr real GAM = (real)1.4;

enum { BOUNDARY = 0, SAME = 1, COARSER = 2, FINER = 3 };

// --- Launching work ---

static bool perBlock = false; // one launch per block (as chicken does) instead of one for all
static long nLaunches = 0;

#ifdef __CUDACC__
static void check(cudaError_t e, const char* what)
{
    if (e != cudaSuccess) { fprintf(stderr, "CUDA: %s: %s\n", what, cudaGetErrorString(e)); exit(1); }
}

template <class F> __global__ void kernelFor(long first, long n, F f)
{
    long i = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) f(first + i);
}

template <class F> void launch(long first, long n, F f)
{
    constexpr int T = 256;
    if (n <= 0) return;
    kernelFor<<<(unsigned)((n + T - 1) / T), T>>>(first, n, f);
    check(cudaGetLastError(), "launch");
    ++nLaunches;
}
static void sync() { check(cudaDeviceSynchronize(), "kernel"); }
template <class T> T* devAlloc(size_t n)
{
    T* p = nullptr;
    check(cudaMalloc(&p, n * sizeof(T)), "out of device memory");
    return p;
}
template <class T> void devFree(T* p) { if (p) check(cudaFree(p), "free"); }
template <class T> void toDev(T* d, const T* h, size_t n) { check(cudaMemcpy(d, h, n * sizeof(T), cudaMemcpyHostToDevice), "copy to device"); }
template <class T> void toHost(T* h, const T* d, size_t n) { check(cudaMemcpy(h, d, n * sizeof(T), cudaMemcpyDeviceToHost), "copy to host"); }
#else
template <class F> void launch(long first, long n, F f)
{
    #pragma omp parallel for schedule(static)
    for (long i = 0; i < n; ++i) f(first + i);
    ++nLaunches;
}
static void sync() {}
template <class T> T* devAlloc(size_t n) { return (T*)malloc(n * sizeof(T)); }
template <class T> void devFree(T* p) { free(p); }
template <class T> void toDev(T* d, const T* h, size_t n) { memcpy(d, h, n * sizeof(T)); }
template <class T> void toHost(T* h, const T* d, size_t n) { memcpy(h, d, n * sizeof(T)); }
#endif

/// Run f(i) for `per` items of each of nblk blocks: i = block * per + item.
template <class F> void overBlocks(long nblk, long per, F f)
{
    if (!perBlock) { launch(0, nblk * per, f); return; }
    for (long b = 0; b < nblk; ++b) launch(b * per, per, f);
}

// --- What the kernels see ---

struct Tables {
    int n;            // active blocks
    int* slot;        // [n]
    int* kind;        // [6n]: neighbour kind per face
    int* nb;          // [24n]: neighbour slots per face (4 if finer, by quadrant)
    int* par;         // [n]: index parity bits (x, y, z) of the leaf, for coarser neighbours
    real* dx;         // [n]
};

struct Pool {
    real* W;          // [slot][NV][NCG]
    real* U0;         // [slot][NV][NC]
    real* U1;         // [slot][NV][NC]
    real* F;          // [slot][3][NV][NF]
    HD real& w(int s, int v, int c) const { return W[((long)s * NV + v) * NCG + c]; }
    HD real& u0(int s, int v, int c) const { return U0[((long)s * NV + v) * NC + c]; }
    HD real& u1(int s, int v, int c) const { return U1[((long)s * NV + v) * NC + c]; }
    HD real& flux(int s, int d, int v, int f) const { return F[(((long)s * 3 + d) * NV + v) * NF + f]; }
};

HD inline int gidx(int i, int j, int k) { return (i + NG) + NS * ((j + NG) + NS * (k + NG)); }
HD inline int cidx(int i, int j, int k) { return i + NB * (j + NB * k); }
HD inline int stride(int d) { return d == 0 ? 1 : (d == 1 ? NS : NS * NS); }
/// Cell index (with ghosts) of depth `n` along direction d, at (a, b) across it (a: the first
/// of the other two directions).
HD inline int gidxD(int d, int n, int a, int b)
{
    return d == 0 ? gidx(n, a, b) : (d == 1 ? gidx(a, n, b) : gidx(a, b, n));
}
/// Face index in direction d: face n of NB+1 along d, at (a, b) across it.
HD inline int fidx(int n, int a, int b) { return n + (NB + 1) * (a + NB * b); }

HD inline real rmin(real a, real b) { return a < b ? a : b; }
HD inline real rmax(real a, real b) { return a > b ? a : b; }
HD inline real rabs(real a) { return a < 0 ? -a : a; }

struct Prim { real q[NV]; };

HD inline Prim getW(const Pool& P, int s, int c)
{
    Prim w;
    for (int v = 0; v < NV; ++v) w.q[v] = P.w(s, v, c);
    return w;
}
HD inline void setW(const Pool& P, int s, int c, const Prim& w)
{
    for (int v = 0; v < NV; ++v) P.w(s, v, c) = w.q[v];
}
HD inline void encode(const Prim& w, real* U)
{
    U[0] = w.q[0];
    for (int d = 0; d < 3; ++d) U[1 + d] = w.q[0] * w.q[1 + d];
    U[4] = w.q[0] * (w.q[4] + (real)0.5 * (w.q[1] * w.q[1] + w.q[2] * w.q[2] + w.q[3] * w.q[3]));
}
HD inline Prim decode(const real* U)
{
    Prim w;
    real ri = (real)1 / U[0];
    w.q[0] = U[0];
    for (int d = 0; d < 3; ++d) w.q[1 + d] = U[1 + d] * ri;
    w.q[4] = U[4] * ri - (real)0.5 * (w.q[1] * w.q[1] + w.q[2] * w.q[2] + w.q[3] * w.q[3]);
    return w;
}
HD inline real pressure(const Prim& w) { return (GAM - 1) * w.q[0] * w.q[4]; }

// --- Reconstruction and flux ---

HD inline void interpL2R2(real qL1, real qL0, real qR0, real qR1, real& qL, real& qR)
{
    constexpr real eps = (real)1.0e-12;
    real dm = qL0 - qL1, d = qR0 - qL0, dp = qR1 - qR0;
    real sL = (dm * d + rabs(dm * d) + eps) / (dm * dm + d * d + eps);
    real sR = (d * dp + rabs(d * dp) + eps) / (d * d + dp * dp + eps);
    qL = qL0 + sL * (real)0.125 * (3 * d + dm);
    qR = qR0 - sR * (real)0.125 * (dp + 3 * d);
    real lo = rmin(qL0, qR0), hi = rmax(qL0, qR0);
    qL = rmin(hi, rmax(lo, qL));
    qR = rmin(hi, rmax(lo, qR));
}

/// AUSMDV through a face normal to direction d.
HD inline void ausmdv(const Prim& L, const Prim& R, int d, real* F)
{
    const int t1 = (d + 1) % 3, t2 = (d + 2) % 3;
    real rL = L.q[0], rR = R.q[0], uL = L.q[1 + d], uR = R.q[1 + d];
    real pL = pressure(L), pR = pressure(R);
    real pLrL = pL / rL, pRrR = pR / rR;
    real keL = (real)0.5 * (L.q[1] * L.q[1] + L.q[2] * L.q[2] + L.q[3] * L.q[3]);
    real keR = (real)0.5 * (R.q[1] * R.q[1] + R.q[2] * R.q[2] + R.q[3] * R.q[3]);
    real HL = L.q[4] + pLrL + keL, HR = R.q[4] + pRrR + keR;
    real aL = 2 * pLrL / (pLrL + pRrR), aR = 2 * pRrR / (pLrL + pRrR);
    real am = sqrt(GAM * rmax(pLrL, pRrR));
    real ML = uL / am, MR = uR / am;
    real pLp, uLp, pRm, uRm;
    real duL = (real)0.5 * (uL + rabs(uL)), duR = (real)0.5 * (uR - rabs(uR));
    if (rabs(ML) <= 1) {
        pLp = pL * (ML + 1) * (ML + 1) * (2 - ML) * (real)0.25;
        uLp = aL * ((uL + am) * (uL + am) / (4 * am) - duL) + duL;
    } else { pLp = pL * duL / uL; uLp = duL; }
    if (rabs(MR) <= 1) {
        pRm = pR * (MR - 1) * (MR - 1) * (2 + MR) * (real)0.25;
        uRm = aR * (-(uR - am) * (uR - am) / (4 * am) - duR) + duR;
    } else { pRm = pR * duR / uR; uRm = duR; }
    real mL = uLp * rL, mR = uRm * rR, m = mL + mR;
    real s = (real)0.5 * rmin((real)1, (real)10 * rabs(pL - pR) / rmin(pL, pR));
    real ruuV = mL * uL + mR * uR;
    real ruuD = (real)0.5 * (m * (uL + uR) - rabs(m) * (uR - uL));
    const Prim& up = (m >= 0) ? L : R;
    F[0] = m;
    F[1 + d] = ((real)0.5 + s) * ruuV + ((real)0.5 - s) * ruuD + pLp + pRm;
    F[1 + t1] = m * up.q[1 + t1];
    F[1 + t2] = m * up.q[1 + t2];
    F[4] = m * ((m >= 0) ? HL : HR);
    // Entropy fix (section 3.5 of the paper), on by default in lmr.
    real cL = sqrt(GAM * pLrL), cR = sqrt(GAM * pRrR);
    const bool A = (uL - cL < 0) && (uR - cR > 0), B = (uL + cL < 0) && (uR + cR > 0);
    if (A != B) {
        const real k = (real)0.125 * (A ? (uR - cR) - (uL - cL) : (uR + cR) - (uL + cL));
        F[0] -= k * (rR - rL);
        for (int v = 1; v < 4; ++v) F[v] -= k * (rR * R.q[v] - rL * L.q[v]);
        F[4] -= k * (rR * HR - rL * HL);
    }
}

// --- Ghost cells ---

/// The limited slope per cell (coarsefine.d): van Albada on primitives.
HD inline real limitedSlope(real a, real b, real scale)
{
    real eps = scale * (real)1.0e-12;
    return (a * b + rabs(a * b) + eps) / (a * a + b * b + eps) * (real)0.5 * (a + b);
}
/// rho, velocity, p: the variables the joins work in.
HD inline void toRhoP(Prim& w) { w.q[4] = pressure(w); }
HD inline void fromRhoP(Prim& w) { w.q[4] = w.q[4] / ((GAM - 1) * w.q[0]); }

/// Fill ghost layer l (0 nearest) of face f of block b at (a1, a2) across the face.
HD inline void fillGhost(const Pool& P, const Tables& T, int b, int f, int l, int a1, int a2)
{
    const int s = T.slot[b], d = f / 2, plus = f % 2;
    const int kind = T.kind[6 * b + f];
    const int* nb = T.nb + 4 * (6 * b + f);
    const int g = gidxD(d, plus ? NB + l : -1 - l, a1, a2);
    if (kind == SAME) {
        setW(P, s, g, getW(P, nb[0], gidxD(d, plus ? l : NB - 1 - l, a1, a2)));
        return;
    }
    if (kind == BOUNDARY) {
        if (plus) { // outflow: copy the last cell
            setW(P, s, g, getW(P, s, gidxD(d, NB - 1, a1, a2)));
        } else {    // slip wall (symmetry): mirror
            Prim w = getW(P, s, gidxD(d, l, a1, a2));
            w.q[1 + d] = -w.q[1 + d];
            setW(P, s, g, w);
        }
        return;
    }
    if (kind == FINER) {
        // Conservative average of the 8 fine cells under the ghost cell.
        const int q = (a1 >= NB / 2) + 2 * (a2 >= NB / 2);
        const int c1 = 2 * (a1 % (NB / 2)), c2 = 2 * (a2 % (NB / 2));
        real Us[NV] = {0, 0, 0, 0, 0};
        for (int m = 0; m < 8; ++m) {
            const int dep = 2 * l + (m & 1);
            real U[NV];
            encode(getW(P, nb[q], gidxD(d, plus ? dep : NB - 1 - dep, c1 + ((m >> 1) & 1), c2 + (m >> 2))), U);
            for (int v = 0; v < NV; ++v) Us[v] += (real)0.125 * U[v];
        }
        setW(P, s, g, decode(Us));
        return;
    }
    // COARSER: the ghost lies in a coarse cell touching the face; both layers lie in the same one.
    const int d1 = (d == 0) ? 1 : 0, d2 = (d == 2) ? 1 : 2;
    const int o1 = ((T.par[b] >> d1) & 1) * (NB / 2), o2 = ((T.par[b] >> d2) & 1) * (NB / 2);
    const int c1 = o1 + a1 / 2, c2 = o2 + a2 / 2, cn = plus ? 0 : NB - 1;
    const int c = gidxD(d, cn, c1, c2), cs = nb[0];
    Prim q0 = getW(P, cs, c);
    Prim keep = q0;
    toRhoP(q0);
    real vmag = sqrt(q0.q[1] * q0.q[1] + q0.q[2] * q0.q[2] + q0.q[3] * q0.q[3])
              + sqrt(GAM * q0.q[4] / q0.q[0]);
    // The fine cells beyond the coarse face, averaged (for the normal slope).
    Prim ac = {{0, 0, 0, 0, 0}};
    for (int m = 0; m < 8; ++m) {
        const int dep = m & 1;
        Prim w = getW(P, s, gidxD(d, plus ? NB - 1 - dep : dep, (a1 & ~1) + ((m >> 1) & 1), (a2 & ~1) + (m >> 2)));
        toRhoP(w);
        for (int v = 0; v < NV; ++v) ac.q[v] += (real)0.125 * w.q[v];
    }
    Prim far = getW(P, cs, c + (plus ? stride(d) : -stride(d)));
    toRhoP(far);
    Prim m1 = q0, p1 = q0, m2 = q0, p2 = q0;
    const bool in1 = c1 > 0 && c1 < NB - 1, in2 = c2 > 0 && c2 < NB - 1;
    if (in1) { m1 = getW(P, cs, c - stride(d1)); p1 = getW(P, cs, c + stride(d1)); toRhoP(m1); toRhoP(p1); }
    if (in2) { m2 = getW(P, cs, c - stride(d2)); p2 = getW(P, cs, c + stride(d2)); toRhoP(m2); toRhoP(p2); }
    const real off1 = (a1 & 1) ? (real)0.25 : (real)-0.25, off2 = (a2 & 1) ? (real)0.25 : (real)-0.25;
    // Towards the fine block is - (plus face) or + (minus face) along d in the coarse block.
    const real offn = (l == 0 ? (real)0.25 : (real)-0.25) * (plus ? -1 : 1);
    Prim w = q0;
    for (int v = 0; v < NV; ++v) {
        const real sc = rmax((real)1e-12, v == 0 ? q0.q[0] : (v == 4 ? q0.q[4] : vmag));
        const real lo = plus ? ac.q[v] : far.q[v], hi = plus ? far.q[v] : ac.q[v];
        w.q[v] += limitedSlope(q0.q[v] - lo, hi - q0.q[v], sc) * offn;
        if (in1) w.q[v] += limitedSlope(q0.q[v] - m1.q[v], p1.q[v] - q0.q[v], sc) * off1;
        if (in2) w.q[v] += limitedSlope(q0.q[v] - m2.q[v], p2.q[v] - q0.q[v], sc) * off2;
    }
    if (!(w.q[0] > 0) || !(w.q[4] > 0)) { setW(P, s, g, keep); return; }
    fromRhoP(w);
    setW(P, s, g, w);
}

// --- The phases of a stage, each one kernel over all blocks ---

void fillGhosts(const Pool P, const Tables T)
{
    constexpr long per = 6L * NG * NB * NB;
    overBlocks(T.n, per, [=] DEV (long i) {
        const int b = (int)(i / per), r = (int)(i % per);
        fillGhost(P, T, b, r / (NG * NB * NB), (r / (NB * NB)) % NG, r % NB, (r / NB) % NB);
    });
}

void fluxes(const Pool P, const Tables T)
{
    constexpr long per = 3L * NF;
    overBlocks(T.n, per, [=] DEV (long i) {
        const int b = (int)(i / per), r = (int)(i % per), s = T.slot[b];
        const int d = r / NF, f = r % NF, n = f % (NB + 1), a1 = (f / (NB + 1)) % NB, a2 = f / ((NB + 1) * NB);
        const int c = gidxD(d, n, a1, a2), st = stride(d);
        Prim L, R;
        for (int v = 0; v < NV; ++v) {
            interpL2R2(P.w(s, v, c - 2 * st), P.w(s, v, c - st), P.w(s, v, c), P.w(s, v, c + st), L.q[v], R.q[v]);
        }
        real F[NV];
        ausmdv(L, R, d, F);
        for (int v = 0; v < NV; ++v) P.flux(s, d, v, f) = F[v];
    });
}

/// Coarse face flux = mean of the four fine fluxes through it.
void reflux(const Pool P, const Tables T)
{
    constexpr long per = 6L * NB * NB;
    overBlocks(T.n, per, [=] DEV (long i) {
        const int b = (int)(i / per), r = (int)(i % per), f = r / (NB * NB);
        if (T.kind[6 * b + f] != FINER) return;
        const int d = f / 2, plus = f % 2, a1 = r % NB, a2 = (r / NB) % NB;
        const int fs = T.nb[4 * (6 * b + f) + (a1 >= NB / 2) + 2 * (a2 >= NB / 2)];
        const int c1 = 2 * (a1 % (NB / 2)), c2 = 2 * (a2 % (NB / 2)), fn = plus ? 0 : NB;
        for (int v = 0; v < NV; ++v) {
            real sum = P.flux(fs, d, v, fidx(fn, c1, c2)) + P.flux(fs, d, v, fidx(fn, c1 + 1, c2))
                     + P.flux(fs, d, v, fidx(fn, c1, c2 + 1)) + P.flux(fs, d, v, fidx(fn, c1 + 1, c2 + 1));
            P.flux(T.slot[b], d, v, fidx(plus ? NB : 0, a1, a2)) = (real)0.25 * sum;
        }
    });
}

/// Stage 1: U1 = U0 + dt R(W0). Stage 2: U0 = (U0 + U1 + dt R(W1)) / 2. Then W from the result.
void update(const Pool P, const Tables T, real dt, int stage)
{
    overBlocks(T.n, NC, [=] DEV (long i) {
        const int b = (int)(i / NC), c = (int)(i % NC), s = T.slot[b];
        const int ci = c % NB, cj = (c / NB) % NB, ck = c / (NB * NB);
        const int fx = fidx(ci, cj, ck), fy = fidx(cj, ci, ck), fz = fidx(ck, ci, cj);
        const real k = dt / T.dx[b];
        real U[NV];
        for (int v = 0; v < NV; ++v) {
            real dU = k * ((P.flux(s, 0, v, fx) - P.flux(s, 0, v, fx + 1)) + (P.flux(s, 1, v, fy) - P.flux(s, 1, v, fy + 1))
                         + (P.flux(s, 2, v, fz) - P.flux(s, 2, v, fz + 1)));
            if (stage == 1) { U[v] = P.u0(s, v, c) + dU; P.u1(s, v, c) = U[v]; }
            else { U[v] = (real)0.5 * (P.u0(s, v, c) + P.u1(s, v, c) + dU); P.u0(s, v, c) = U[v]; }
        }
        setW(P, s, gidx(ci, cj, ck), decode(U));
    });
}

/// Per block: the largest signal frequency (|u| + a) / dx over cells and directions (lmr's CFL rule).
void signals(const Pool P, const Tables T, double* out)
{
    launch(0, T.n, [=] DEV (long b) {
        const int s = T.slot[b];
        real m = 0;
        for (int c = 0; c < NC; ++c) {
            Prim w = getW(P, s, gidx(c % NB, (c / NB) % NB, c / (NB * NB)));
            real a = sqrt(GAM * (GAM - 1) * w.q[4]);
            real u = rmax(rabs(w.q[1]), rmax(rabs(w.q[2]), rabs(w.q[3])));
            if (!(a + u <= m)) m = a + u; // a NaN also gets through
        }
        out[b] = (double)(m / T.dx[b]);
    });
}

/// Per block: the largest relative pressure jump across a face of its cells (needs ghost cells).
void sensors(const Pool P, const Tables T, double* out)
{
    launch(0, T.n, [=] DEV (long b) {
        const int s = T.slot[b];
        real m = 0;
        for (int c = 0; c < NC; ++c) {
            const int g = gidx(c % NB, (c / NB) % NB, c / (NB * NB));
            const real p = P.w(s, 0, g) * P.w(s, 4, g);
            for (int f = 0; f < 6; ++f) {
                const int h = g + ((f % 2) ? stride(f / 2) : -stride(f / 2));
                const real q = P.w(s, 0, h) * P.w(s, 4, h);
                m = rmax(m, rabs(p - q) / rmin(p, q));
            }
        }
        out[b] = (double)m;
    });
}

// --- Regrid transfer ---

HD inline real minmod(real a, real b) { return a * b <= 0 ? 0 : (rabs(a) < rabs(b) ? a : b); }

/// New blocks that refine a parent: task = (new slot, parent slot, octant). Minmod-limited
/// linear in the conserved variables (zero slope at the parent's edge, as transfer.d), so the
/// eight children of a cell carry exactly what it held.
void refineBlocks(const Pool P, const int* task, int n)
{
    overBlocks(n, NC, [=] DEV (long i) {
        const int* t = task + 3 * (i / NC);
        const int c = (int)(i % NC), x[3] = {c % NB, (c / NB) % NB, c / (NB * NB)};
        int pc[3]; real off[3];
        for (int d = 0; d < 3; ++d) {
            pc[d] = ((t[2] >> d) & 1) * (NB / 2) + x[d] / 2;
            off[d] = (x[d] & 1) ? (real)0.25 : (real)-0.25;
        }
        const int c0 = cidx(pc[0], pc[1], pc[2]), str[3] = {1, NB, NB * NB};
        real U[NV], sl[3][NV];
        for (int v = 0; v < NV; ++v) {
            U[v] = P.u0(t[1], v, c0);
            for (int d = 0; d < 3; ++d) {
                sl[d][v] = (pc[d] == 0 || pc[d] == NB - 1) ? (real)0
                         : minmod(P.u0(t[1], v, c0 + str[d]) - U[v], U[v] - P.u0(t[1], v, c0 - str[d]));
            }
        }
        // All eight children must be physical, or the cell is injected.
        bool ok = true;
        for (int m = 0; m < 8 && ok; ++m) {
            real V[NV];
            for (int v = 0; v < NV; ++v) {
                V[v] = U[v];
                for (int d = 0; d < 3; ++d) V[v] += sl[d][v] * (((m >> d) & 1) ? (real)0.25 : (real)-0.25);
            }
            if (!(V[0] > 0)) { ok = false; break; }
            Prim w = decode(V);
            if (!(w.q[4] > 0)) ok = false;
        }
        if (ok) for (int v = 0; v < NV; ++v) for (int d = 0; d < 3; ++d) U[v] += sl[d][v] * off[d];
        for (int v = 0; v < NV; ++v) P.u0(t[0], v, c) = U[v];
        setW(P, t[0], gidx(x[0], x[1], x[2]), decode(U));
    });
}

/// New blocks that coarsen eight children: task = (new slot, eight child slots).
void coarsenBlocks(const Pool P, const int* task, int n)
{
    overBlocks(n, NC, [=] DEV (long i) {
        const int* t = task + 9 * (i / NC);
        const int c = (int)(i % NC), x[3] = {c % NB, (c / NB) % NB, c / (NB * NB)};
        int q = 0, f[3];
        for (int d = 0; d < 3; ++d) { q |= (x[d] >= NB / 2) << d; f[d] = 2 * (x[d] % (NB / 2)); }
        real U[NV];
        for (int v = 0; v < NV; ++v) {
            U[v] = 0;
            for (int m = 0; m < 8; ++m) {
                U[v] += (real)0.125 * P.u0(t[1 + q], v, cidx(f[0] + (m & 1), f[1] + ((m >> 1) & 1), f[2] + (m >> 2)));
            }
            P.u0(t[0], v, c) = U[v];
        }
        setW(P, t[0], gidx(x[0], x[1], x[2]), decode(U));
    });
}

// --- The host side ---

struct Clock {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double lap()
    {
        auto t = std::chrono::steady_clock::now();
        double s = std::chrono::duration<double>(t - t0).count();
        t0 = t;
        return s;
    }
};

struct Options {
    int n = 32, levels = 2, regrid = 10, buffer = 1;
    double tend = 0.5, cfl = 0.5, fRefine = 0.1, fCoarsen = 0.05;
    long maxSlots = 0;
    bool timers = false;
    std::string out = "rays.txt";
};

struct Sim {
    Options o;
    Pool P{};
    Tables T{};
    long cap = 0;                       // slots in the pool
    int capTables = 0;
    std::vector<int> leaves, slot, freeSlots;
    double *devD = nullptr;             // per-block results
    std::vector<double> hostD;
    int *devTask = nullptr; size_t capTask = 0;
    double t = 0, dt = 1e-7;
    long step = 0, cellSteps = 0, regrids = 0, changes = 0, peak = 0;
    double bytesUp = 0, bytesDown = 0;
    std::vector<std::pair<std::string, double>> phases;

    void add(const char* name, double s)
    {
        for (auto& p : phases) if (p.first == name) { p.second += s; return; }
        phases.push_back({name, s});
    }
    /// With --timers, wait for the device and book the time to a phase.
    void mark(const char* name, Clock& c) { if (o.timers) { sync(); add(name, c.lap()); } }

    template <class A> void grow(A*& a, long oldN, long newN)
    {
        A* b = devAlloc<A>(newN);
#ifdef __CUDACC__
        if (oldN) check(cudaMemcpy(b, a, oldN * sizeof(A), cudaMemcpyDeviceToDevice), "grow");
#else
        if (oldN) memcpy(b, a, oldN * sizeof(A));
#endif
        devFree(a);
        a = b;
    }
    void reserve(long need)
    {
        if (need <= cap) return;
        long nc = std::max(need, o.maxSlots ? std::max(o.maxSlots, need) : (cap * 3) / 2);
        grow(P.W, cap * NV * NCG, nc * NV * NCG);
        grow(P.U0, cap * NV * NC, nc * NV * NC);
        devFree(P.U1); P.U1 = devAlloc<real>(nc * NV * NC); // scratch within a step
        devFree(P.F); P.F = devAlloc<real>(nc * 3 * NV * NF);
        for (long s = nc - 1; s >= cap; --s) freeSlots.push_back((int)s);
        cap = nc;
    }
    int takeSlot() { int s = freeSlots.back(); freeSlots.pop_back(); return s; }

    /// Leaves, neighbours and geometry of the current forest to the device.
    void uploadTables()
    {
        const int n = (int)leaves.size() / 4;
        if (n > capTables) {
            capTables = n + n / 2;
            devFree(T.slot); devFree(T.kind); devFree(T.nb); devFree(T.par); devFree(T.dx); devFree(devD);
            T.slot = devAlloc<int>(capTables); T.kind = devAlloc<int>(6L * capTables); T.nb = devAlloc<int>(24L * capTables);
            T.par = devAlloc<int>(capTables); T.dx = devAlloc<real>(capTables); devD = devAlloc<double>(capTables);
        }
        std::vector<int> kind(6 * n), nb(24 * n), par(n);
        std::vector<real> dx(n);
        if (amrf_faces(kind.data(), nb.data()) < 0) exit(1);
        for (auto& x : nb) if (x >= 0) x = slot[x];
        for (int b = 0; b < n; ++b) {
            const int* L = &leaves[4 * b];
            dx[b] = (real)(1.0 / o.n / (1 << L[0]));
            par[b] = (L[1] & 1) | ((L[2] & 1) << 1) | ((L[3] & 1) << 2);
        }
        T.n = n;
        toDev(T.slot, slot.data(), n); toDev(T.kind, kind.data(), 6 * n); toDev(T.nb, nb.data(), 24 * n);
        toDev(T.par, par.data(), n); toDev(T.dx, dx.data(), n);
        bytesUp += (32.0 * sizeof(int) + sizeof(real)) * n;
        hostD.resize(n);
        peak = std::max(peak, (long)n);
    }

    void init()
    {
        int n = amrf_init(o.n, NB, o.levels, o.fRefine, o.fCoarsen, o.buffer);
        if (n < 0) exit(1);
        leaves.resize(4 * n);
        amrf_leaves(leaves.data());
        reserve(std::max<long>(n, 64));
        for (int b = 0; b < n; ++b) slot.push_back(takeSlot());
        uploadTables();
        // The blast: E/8 as pressure in the corner cube of side a.
        std::vector<real> W((size_t)NV * NCG), U((size_t)NV * NC);
        const double a = 0.0625, p0 = 1e-3, pin = 0.4 * 0.125 / (a * a * a) + p0;
        for (int b = 0; b < n; ++b) {
            const int* L = &leaves[4 * b];
            std::fill(W.begin(), W.end(), (real)1);
            for (int c = 0; c < NC; ++c) {
                const int x[3] = {c % NB, (c / NB) % NB, c / (NB * NB)};
                bool in = true;
                for (int d = 0; d < 3; ++d) in = in && (L[1 + d] * NB + x[d] + 0.5) / o.n < a;
                Prim w = {{1, 0, 0, 0, (real)((in ? pin : p0) / 0.4)}};
                real Uc[NV];
                encode(w, Uc);
                for (int v = 0; v < NV; ++v) {
                    W[(size_t)v * NCG + gidx(x[0], x[1], x[2])] = w.q[v];
                    U[(size_t)v * NC + c] = Uc[v];
                }
            }
            toDev(P.W + (long)slot[b] * NV * NCG, W.data(), W.size());
            toDev(P.U0 + (long)slot[b] * NV * NC, U.data(), U.size());
        }
    }

    /// One pass: sensor on the device, leaf choice on the host, transfer on the device.
    bool regridOnce()
    {
        Clock c;
        const int n = T.n;
        fillGhosts(P, T);
        sensors(P, T, devD);
        toHost(hostD.data(), devD, n);
        bytesDown += 8.0 * n;
        add("regrid: sensor", c.lap());
        const int m = amrf_adapt(hostD.data());
        add("regrid: leaf choice (host)", c.lap());
        if (m < 0) exit(1);
        if (m == 0) return false;
        ++changes;
        std::vector<int> kind(m), src(8 * m), newSlot(m), ref, coa, freed;
        amrf_sources(kind.data(), src.data());
        std::vector<char> gone(n, 1);
        long fresh = 0;
        for (int b = 0; b < m; ++b) {
            if (kind[b] == 0) { newSlot[b] = slot[src[8 * b]]; gone[src[8 * b]] = 0; } else ++fresh;
        }
        if ((long)freeSlots.size() < fresh) reserve(cap + std::max(fresh, cap / 2));
        std::vector<int> nl(4 * m);
        amrf_leaves(nl.data());
        for (int b = 0; b < m; ++b) {
            if (kind[b] == 0) continue;
            newSlot[b] = takeSlot();
            if (kind[b] == 1) {
                const int* L = &nl[4 * b];
                ref.insert(ref.end(), {newSlot[b], slot[src[8 * b]], (L[1] & 1) | ((L[2] & 1) << 1) | ((L[3] & 1) << 2)});
            } else {
                coa.push_back(newSlot[b]);
                for (int q = 0; q < 8; ++q) coa.push_back(slot[src[8 * b + q]]);
            }
        }
        if (capTask < ref.size() + coa.size()) {
            devFree(devTask);
            capTask = 2 * (ref.size() + coa.size());
            devTask = devAlloc<int>(capTask);
        }
        if (ref.size()) toDev(devTask, ref.data(), ref.size());
        if (coa.size()) toDev(devTask + ref.size(), coa.data(), coa.size());
        bytesUp += 4.0 * (ref.size() + coa.size());
        refineBlocks(P, devTask, (int)ref.size() / 3);
        coarsenBlocks(P, devTask + ref.size(), (int)coa.size() / 9);
        sync();
        for (int b = 0; b < n; ++b) if (gone[b]) freeSlots.push_back(slot[b]);
        slot = newSlot;
        leaves = nl;
        add("regrid: transfer", c.lap());
        uploadTables();
        add("regrid: neighbour tables", c.lap());
        return true;
    }

    void timeStep()
    {
        if (step % 10) return;
        signals(P, T, devD);
        toHost(hostD.data(), devD, T.n);
        bytesDown += 8.0 * T.n;
        double s = 0;
        for (int b = 0; b < T.n; ++b) {
            if (!std::isfinite(hostD[b])) { fprintf(stderr, "bad state in block %d at step %ld\n", b, step); exit(1); }
            s = std::max(s, hostD[b]);
        }
        double allow = o.cfl / s;
        if (step == 0) allow = std::min(allow, 1e-7);
        dt = (allow <= dt) ? allow : std::min(1.5 * dt, allow);
    }

    void run()
    {
        while (t < o.tend) {
            Clock c;
            if (o.levels > 0 && step % o.regrid == 0) {
                sync();
                c.lap();
                const int passes = step == 0 ? std::max(1, o.levels) : 1;
                for (int k = 0; k < passes; ++k) { ++regrids; if (!regridOnce()) break; }
                c.lap();
            }
            timeStep();
            mark("time step", c);
            for (int stage = 1; stage <= 2; ++stage) {
                fillGhosts(P, T); mark("ghost cells", c);
                fluxes(P, T); mark("fluxes", c);
                if (o.levels > 0) { reflux(P, T); mark("reflux", c); }
                update(P, T, (real)dt, stage); mark("update", c);
            }
            t += dt;
            ++step;
            cellSteps += (long)T.n * NC;
        }
        sync();
    }

    double energy()
    {
        std::vector<real> U((size_t)NC);
        double e = 0;
        for (int b = 0; b < T.n; ++b) {
            toHost(U.data(), P.U0 + ((long)slot[b] * NV + 4) * NC, NC);
            const double h = 1.0 / o.n / (1 << leaves[4 * b]);
            double s = 0;
            for (real x : U) s += x;
            e += s * h * h * h;
        }
        return e;
    }

    /// Sample the rays of examples/sedov/validate.py (nearest cell, as lmr extract-line).
    void writeRays()
    {
        std::unordered_map<long, int> at;
        auto key = [](long l, long i, long j, long k) { return (((l << 20 | i) << 20 | j) << 20) | k; };
        for (int b = 0; b < T.n; ++b) at[key(leaves[4 * b], leaves[4 * b + 1], leaves[4 * b + 2], leaves[4 * b + 3])] = b;
        FILE* f = fopen(o.out.c_str(), "w");
        fprintf(f, "# t %.10e\n", t);
        const double off[3] = {0.000271, 0.000193, 0.000229}, R = 0.98;
        const double dir[3][3] = {{1, 0, 0}, {std::sqrt(0.5), std::sqrt(0.5), 0}, {std::sqrt(1 / 3.0), std::sqrt(1 / 3.0), std::sqrt(1 / 3.0)}};
        const char* name[3] = {"axis", "face", "body"};
        std::vector<real> W((size_t)NV * NCG);
        for (int r = 0; r < 3; ++r) {
            int have = -1, last = -1, lastBlock = -1;
            for (int m = 0; m < 1000; ++m) {
                double x[3];
                for (int d = 0; d < 3; ++d) x[d] = off[d] + R * dir[r][d] * m / 999.0;
                for (int l = 0; l <= o.levels; ++l) {
                    const double h = 1.0 / o.n / (1 << l);
                    long c[3];
                    for (int d = 0; d < 3; ++d) c[d] = (long)(x[d] / h);
                    auto it = at.find(key(l, c[0] / NB, c[1] / NB, c[2] / NB));
                    if (it == at.end()) continue;
                    if (it->second != have) { have = it->second; toHost(W.data(), P.W + (long)slot[have] * NV * NCG, W.size()); }
                    const int g = gidx((int)(c[0] % NB), (int)(c[1] % NB), (int)(c[2] % NB));
                    if (it->second == lastBlock && g == last) break; // each cell once
                    last = g; lastBlock = it->second;
                    double q[NV], cc[3], rr = 0;
                    for (int v = 0; v < NV; ++v) q[v] = W[(size_t)v * NCG + g];
                    for (int d = 0; d < 3; ++d) { cc[d] = (c[d] + 0.5) * h; rr += cc[d] * cc[d]; }
                    fprintf(f, "%s %.8e %.8e %.8e %.8e\n", name[r], std::sqrt(rr), 0.4 * q[0] * q[4], q[0],
                            std::sqrt(q[1] * q[1] + q[2] * q[2] + q[3] * q[3]));
                    break;
                }
            }
        }
        fclose(f);
    }
};

int main(int argc, char** argv)
{
    Sim S;
    Options& o = S.o;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&] { if (i + 1 >= argc) { fprintf(stderr, "%s needs a value\n", a.c_str()); exit(1); } return argv[++i]; };
        if (a == "--n") o.n = atoi(val());
        else if (a == "--levels") o.levels = atoi(val());
        else if (a == "--tend") o.tend = atof(val());
        else if (a == "--cfl") o.cfl = atof(val());
        else if (a == "--regrid") o.regrid = atoi(val());
        else if (a == "--slots") o.maxSlots = atol(val());
        else if (a == "--out") o.out = val();
        else if (a == "--timers") o.timers = true;
        else if (a == "--per-block") perBlock = true;
        else {
            printf("usage: %s [--n base-cells] [--levels L] [--tend t] [--cfl c] [--regrid steps] [--slots n]\n"
                   "          [--out rays.txt] [--timers] [--per-block]\n", argv[0]);
            return a == "--help" ? 0 : 1;
        }
    }
#ifdef __CUDACC__
    cudaDeviceProp prop;
    check(cudaGetDeviceProperties(&prop, 0), "no device");
    const std::string where = prop.name;
#else
    const std::string where = "CPU, " + std::to_string(omp_get_max_threads()) + " threads";
#endif
    S.init();
    const double e0 = S.energy();
    nLaunches = 0;
    Clock c;
    S.run();
    const double wall = c.lap();
    const double e1 = S.energy();
    S.writeRays();
    double reg = 0;
    for (auto& p : S.phases) if (p.first.rfind("regrid", 0) == 0) reg += p.second;
    const double mem = (double)S.cap * (NV * (NCG + 2.0 * NC) + 3.0 * NV * NF) * sizeof(real) / 1048576.0;
    printf("%s; %s, %d^3 blocks%s\n", where.c_str(), sizeof(real) == 4 ? "single" : "double", NB, perBlock ? ", one launch per block" : "");
    printf("base %d + %d levels: t %.4f, %ld steps, %d blocks (peak %ld), %ld cells, %.4e cell-steps\n",
           o.n, o.levels, S.t, S.step, S.T.n, S.peak, (long)S.T.n * NC, (double)S.cellSteps);
    printf("wall %.3f s: regrid %.3f s (%ld regrids, %ld changed the mesh), stepping %.3f s = %.4f us per cell-step\n",
           wall, reg, S.regrids, S.changes, wall - reg, 1e6 * (wall - reg) / S.cellSteps);
    printf("launches %ld; host->device %.1f MB, device->host %.1f MB; pool %ld slots, %.0f MB\n",
           nLaunches, S.bytesUp / 1048576, S.bytesDown / 1048576, S.cap, mem);
    printf("energy drift %.2e of E/8\n", (e1 - e0) / 0.125);
    for (auto& p : S.phases) printf("  %-28s %9.3f s\n", p.first.c_str(), p.second);
    return 0;
}

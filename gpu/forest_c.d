/**
 * forest_c.d: the block forest of lmr-amr behind a C interface, for the GPU spike
 * (EILMER_PATCH_AMR.md §13, E2). Built as a shared library; the D code it wraps
 * (forest.d, adapt.d) is the one lmr and lmr-amr use.
 *
 * One root: the unit cube with n^3 base cells. A caller holds the block data; this
 * side holds only the leaves and their neighbour lists. All functions return a
 * negative number after an error (reported on stderr).
 */
module forest_c;

import core.runtime : Runtime;
import std.algorithm;
import std.array;
import std.stdio;

import geom;
import nm.number;

import lmr.amr.adapt;
import lmr.amr.forest;

// The collector's parallel marking threads have stacks too small for lazy symbol binding
// in a C++ host process (they crash there): mark on the calling thread.
extern(C) __gshared string[] rt_options = ["gcopt=parallel:0"];

private:

__gshared Forest F;
__gshared AmrParams P;
__gshared size_t[][] nbrs;      // per leaf: every leaf that touches it
__gshared int[] srcKind, src;   // of the last adaptation, per new leaf
__gshared long nSearchedTotal;

enum : int { boundary = 0, same = 1, coarser = 2, finer = 3 }
enum : int { kept = 0, refined = 1, coarsened = 2 }

int guarded(scope int delegate() f)
{
    try { return f(); }
    catch (Throwable e) { stderr.writeln("forest_c: ", e.msg); return -1; }
}

public extern(C):

/// Start the forest: an n^3 unit cube in leaves of bs^3 cells. Returns the leaf count.
int amrf_init(int n, int bs, int maxLevel, double fRefine, double fCoarsen, int bufferBlocks)
{
    Runtime.initialize();
    return guarded({
        auto r = new Root();
        r.id = 0;
        r.nc = [n, n, n];
        r.grid = new StructuredGrid(n + 1, n + 1, n + 1);
        foreach (k; 0 .. n + 1) foreach (j; 0 .. n + 1) foreach (i; 0 .. n + 1) {
            r.grid[i, j, k].set(cast(double) i / n, cast(double) j / n, cast(double) k / n);
        }
        P.maxLevel = maxLevel;
        P.blockSize = [bs, bs, bs];
        P.fRefine = fRefine;
        P.fCoarsen = fCoarsen;
        P.bufferBlocks = bufferBlocks;
        F = new Forest(3, maxLevel, [bs, bs, bs], [r]);
        F.setLeaves(F.levelZeroLeaves());
        nbrs = allNeighbourLists(F);
        return cast(int) F.leaves.length;
    });
}

/// Level and index (i, j, k at that level) of every leaf: 4 ints each.
void amrf_leaves(int* out_)
{
    foreach (n, L; F.leaves) {
        out_[4 * n] = L.level;
        foreach (d; 0 .. 3) out_[4 * n + 1 + d] = cast(int) L.idx[d];
    }
}

/**
 * Per leaf and face (west, east, south, north, bottom, top): the kind of neighbour, and
 * up to four neighbour leaves. Finer neighbours are ordered by their quadrant on the
 * face: (index parity in the first tangential direction) + 2 * (in the second).
 */
int amrf_faces(int* kind, int* nb)
{
    return guarded({
        foreach (a, L; F.leaves) {
            auto lo = F.leafLo(L), hi = F.leafHi(L);
            kind[6 * a .. 6 * a + 6] = boundary;
            nb[24 * a .. 24 * a + 24] = -1;
            foreach (b; nbrs[a]) {
                auto M = F.leaves[b];
                auto mlo = F.leafLo(M), mhi = F.leafHi(M);
                // Boxes that share a face touch in one direction and overlap in the other two.
                int fd = -1, side = 0, overlaps = 0;
                foreach (d; 0 .. 3) {
                    if (mlo[d] == hi[d]) { fd = d; side = 1; }
                    else if (mhi[d] == lo[d]) { fd = d; side = 0; }
                    else ++overlaps;
                }
                if (overlaps != 2) continue;
                immutable size_t f = 6 * a + 2 * fd + side;
                if (M.level == L.level) { kind[f] = same; nb[4 * f] = cast(int) b; }
                else if (M.level < L.level) { kind[f] = coarser; nb[4 * f] = cast(int) b; }
                else {
                    immutable int t1 = (fd == 0) ? 1 : 0, t2 = (fd == 2) ? 1 : 2;
                    kind[f] = finer;
                    nb[4 * f + (M.idx[t1] & 1) + 2 * (M.idx[t2] & 1)] = cast(int) b;
                }
            }
        }
        return 0;
    });
}

/**
 * Choose the leaves anew from the largest sensor value on each current leaf. Returns 0 if
 * the leaves stay as they are, else the new leaf count (the new leaves are then current,
 * and amrf_sources tells where their data comes from).
 */
int amrf_adapt(const double* smax)
{
    return guarded({
        immutable size_t n = F.leaves.length;
        auto c = chooseLeavesFromSensor(F, smax[0 .. n], P, nbrs);
        auto NF = new Forest(F);
        NF.setLeaves(c.leaves);
        immutable size_t m = NF.leaves.length;
        auto keptFrom = new long[](m);
        srcKind.length = m;
        src.length = 8 * m;
        src[] = -1;
        bool changed = (m != n);
        foreach (b, L; NF.leaves) {
            keptFrom[b] = -1;
            if (auto p = F.find(L)) {
                keptFrom[b] = *p;
                srcKind[b] = kept;
                src[8 * b] = cast(int) *p;
                continue;
            }
            changed = true;
            Leaf parent = L;
            parent.level = L.level - 1;
            foreach (d; 0 .. 3) parent.idx[d] = L.idx[d] / 2;
            auto pp = (L.level > 0) ? F.find(parent) : null;
            if (pp !is null) {
                srcKind[b] = refined;
                src[8 * b] = cast(int) *pp;
                continue;
            }
            srcKind[b] = coarsened;
            foreach (q; 0 .. 8) {
                Leaf ch = L;
                ch.level = L.level + 1;
                foreach (d; 0 .. 3) ch.idx[d] = 2 * L.idx[d] + ((q >> d) & 1);
                auto pc = F.find(ch);
                if (pc is null) throw new Exception("a new leaf has neither a parent nor eight children");
                src[8 * b + q] = cast(int) *pc;
            }
        }
        if (!changed) return 0;
        size_t nSearched;
        nbrs = carryNeighbours(F, NF, nbrs, keptFrom, nSearched);
        nSearchedTotal += nSearched;
        F = NF;
        return cast(int) m;
    });
}

/// Per current leaf after amrf_adapt: 0 kept, 1 refined (a child of src[0]), 2 coarsened
/// (from the eight children src[0..8], x fastest), with src indexing the previous leaves.
void amrf_sources(int* kind, int* source)
{
    kind[0 .. srcKind.length] = srcKind[];
    source[0 .. src.length] = src[];
}

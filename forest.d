/**
 * forest.d: the block forest for block-structured AMR (EILMER_PATCH_AMR.md §1, §4.2).
 *
 * Every structured base block is the root of a tree. A root of nc base cells
 * per direction is first tiled by level-0 leaves of block_size (bs) cells; a
 * leaf at level l is refined into 2^d children at level l+1, each again of bs
 * cells, covering half its index range per direction. Leaves tile the domain.
 *
 * Coordinates. Everything is addressed in integer "finest cell units" (fcu):
 * one cell at level maxLevel is 1 fcu wide, so a cell at level l is
 * 2^(maxLevel-l) fcu, a leaf is bs*2^(maxLevel-l) fcu, and one base cell is
 * 2^maxLevel fcu. Within a root this makes every containment and adjacency
 * question exact integer arithmetic.
 *
 * Across roots. Points on a root's boundary are matched to points on other
 * roots by physical position (a hash of (bi/tri)linearly interpolated base
 * grid positions on a lattice of spacing bs/2 fcu). This finds face, edge and
 * corner neighbours across block connections of any orientation without
 * decoding orientation codes. Every leaf corner lies on that lattice, and
 * every face of every leaf has a lattice point strictly inside it, which is
 * what makes sampling the lattice enough to find all neighbours.
 */

module lmr.amr.forest;

import std.algorithm;
import std.array;
import std.conv;
import std.format;
import std.json;
import std.math;
import std.stdio;

import geom;
import nm.number;

import lmr.amr.gridinterp;

struct LeafKey {
    int root;
    int level;
    long i, j, k;
}

struct Leaf {
    int root;
    int level;
    long[3] idx; // leaf index at its level, per direction (0 for inactive directions)
}

struct PtRef {
    int root;
    long[3] p;
}

private struct PtEntry {
    PtRef pref;
    Vector3 pos;
}

class Root {
    int id;                // base block id
    StructuredGrid grid;   // base grid
    int[3] nc;             // base cells per direction (1 for inactive directions)
    int[3] nLeaf;          // level-0 leaves per direction (1 for inactive directions)
    JSONValue blockJson;   // the base block's entry in the runtime config ("block_N")
    JSONValue gridMeta;    // the base grid's metadata (grid/grid-NNNN.metadata)
    // Optional curved-boundary data (2D): each edge (west, east, south, north)
    // sampled 2^snapLevel times finer than the base grid, from the surface
    // that built it (written at prep-grid by amr.lua). snapLevel < 0: none.
    int snapLevel = -1;
    Vector3[][4] edge;
}

class Forest {
public:
    int dim;
    int maxLevel;
    int[3] bs;        // cells per leaf, per direction (1 for inactive directions)
    Root[] roots;
    Leaf[] leaves;

    this(int dim, int maxLevel, int[3] bs, Root[] roots)
    {
        this.dim = dim;
        this.maxLevel = maxLevel;
        this.bs = bs;
        this.roots = roots;
        foreach (d; 0 .. dim) {
            if (bs[d] < 2 || bs[d] % 2 != 0) {
                throw new Exception(format("block_size[%d]=%d must be even and at least 2", d, bs[d]));
            }
        }
        foreach (r; roots) {
            foreach (d; 0 .. dim) {
                if (r.nc[d] % bs[d] != 0) {
                    throw new Exception(format("Base block %d has %d cells in direction %d, " ~
                        "which is not a whole number of leaves of block_size %d.",
                        r.id, r.nc[d], d, bs[d]));
                }
            }
            foreach (d; 0 .. 3) r.nLeaf[d] = (d < dim) ? r.nc[d] / bs[d] : 1;
        }
        buildHash();
    }

    /// A forest over the same roots and settings as `like`, sharing its point hash
    /// (which depends on the roots alone, and is never changed once built).
    this(const Forest like)
    {
        dim = like.dim;
        maxLevel = like.maxLevel;
        bs = like.bs;
        roots = cast(Root[]) like.roots;
        ptHash = cast(PtEntry[][long[3]]) like.ptHash;
        hashTol = like.hashTol;
        binSize = like.binSize;
    }

    // --- Sizes and boxes, in fcu ---

    long fcuPerBaseCell() const { return 1L << maxLevel; }
    long cellSize(int level) const { return 1L << (maxLevel - level); }
    long leafSize(int d, int level) const { return bs[d] * cellSize(level); }
    long nLeavesAtLevel(int r, int d, int level) const { return (d < dim) ? (cast(long) roots[r].nLeaf[d] << level) : 1; }

    long[3] rootExtent(int r) const
    {
        long[3] e = 0;
        foreach (d; 0 .. dim) e[d] = roots[r].nc[d] * fcuPerBaseCell();
        return e;
    }

    long[3] leafLo(const Leaf L) const
    {
        long[3] lo = 0;
        foreach (d; 0 .. dim) lo[d] = L.idx[d] * leafSize(d, L.level);
        return lo;
    }

    long[3] leafHi(const Leaf L) const
    {
        long[3] hi = 0;
        foreach (d; 0 .. dim) hi[d] = (L.idx[d] + 1) * leafSize(d, L.level);
        return hi;
    }

    size_t cellsPerLeaf() const
    {
        size_t n = 1;
        foreach (d; 0 .. dim) n *= bs[d];
        return n;
    }

    // --- The leaf set ---

    void setLeaves(Leaf[] ls)
    {
        leaves = ls;
        lookup = null;
        foreach (i, L; leaves) {
            auto key = keyOf(L);
            if (key in lookup) throw new Exception(format("Duplicate leaf %s", L));
            lookup[key] = i;
        }
    }

    /// Level-0 tiling of every root.
    Leaf[] levelZeroLeaves() const
    {
        Leaf[] ls;
        foreach (r; 0 .. cast(int) roots.length) {
            foreach (k; 0 .. nLeavesAtLevel(r, 2, 0)) {
                foreach (j; 0 .. nLeavesAtLevel(r, 1, 0)) {
                    foreach (i; 0 .. nLeavesAtLevel(r, 0, 0)) {
                        ls ~= Leaf(r, 0, [i, j, k]);
                    }
                }
            }
        }
        return ls;
    }

    /// Indices of the leaves of root r whose closed box contains point p (fcu).
    size_t[] containing(int r, const long[3] p) const
    {
        size_t[] result;
        foreach (l; 0 .. maxLevel + 1) {
            long[2][3] cand;
            int[3] ncand;
            foreach (d; 0 .. 3) {
                if (d >= dim) { cand[d][0] = 0; ncand[d] = 1; continue; }
                immutable long s = leafSize(d, l);
                immutable long nmax = nLeavesAtLevel(r, d, l);
                immutable long q = p[d] / s;
                ncand[d] = 0;
                if (q < nmax) cand[d][ncand[d]++] = q;
                if (p[d] % s == 0 && q - 1 >= 0 && q - 1 < nmax) cand[d][ncand[d]++] = q - 1;
            }
            foreach (a; 0 .. ncand[0]) {
                foreach (b; 0 .. ncand[1]) {
                    foreach (c; 0 .. ncand[2]) {
                        auto key = LeafKey(r, l, cand[0][a], cand[1][b], cand[2][c]);
                        if (auto pi = key in lookup) result ~= *pi;
                    }
                }
            }
        }
        return result;
    }

    bool onRootBoundary(int r, const long[3] p) const
    {
        auto e = rootExtent(r);
        foreach (d; 0 .. dim) if (p[d] == 0 || p[d] == e[d]) return true;
        return false;
    }

    /// Physical position of an fcu point, by (bi/tri)linear interpolation of the base grid.
    Vector3 position(int r, const long[3] p) const
    {
        double[3] f = 0.0;
        foreach (d; 0 .. dim) f[d] = cast(double) p[d] / cast(double) fcuPerBaseCell();
        return evalIndexSpace(roots[r].grid, f, 1);
    }

    /// The same physical point on other roots (or elsewhere on the same root's boundary).
    PtRef[] counterparts(int r, const long[3] p) const
    {
        PtRef[] res;
        auto pos = position(r, p);
        auto q = quantise(pos);
        foreach (dz; -1 .. 2) {
            foreach (dy; -1 .. 2) {
                foreach (dx; -1 .. 2) {
                    long[3] key = [q[0] + dx, q[1] + dy, q[2] + dz];
                    if (auto lst = key in ptHash) {
                        foreach (e; *lst) {
                            if (e.pref.root == r && e.pref.p == p) continue;
                            if (distance_between(e.pos, pos) < hashTol) res ~= e.pref;
                        }
                    }
                }
            }
        }
        return res;
    }

    /// All leaves that touch leaf li across a face, edge or corner (including across roots).
    size_t[] allNeighbours(size_t li) const
    {
        const L = leaves[li];
        auto lo = leafLo(L), hi = leafHi(L);
        bool[size_t] found;
        foreach (p; latticeOnBox(lo, hi)) {
            bool onLeafBoundary = false;
            foreach (d; 0 .. dim) if (p[d] == lo[d] || p[d] == hi[d]) onLeafBoundary = true;
            if (!onLeafBoundary) continue;
            foreach (n; containing(L.root, p)) if (n != li) found[n] = true;
            if (onRootBoundary(L.root, p)) {
                foreach (cp; counterparts(L.root, p)) {
                    foreach (n; containing(cp.root, cp.p)) if (n != li) found[n] = true;
                }
            }
        }
        auto res = found.keys;
        sort(res);
        return res;
    }

    /**
     * Leaves across face f (geom face index: west, east, south, north, bottom, top)
     * of leaf li. If the face lies on the root's boundary, only leaves on root
     * otherRoot are reported (pass -1 to accept any root).
     */
    size_t[] faceNeighbours(size_t li, int f, int otherRoot = -1) const
    {
        const L = leaves[li];
        immutable int fd = f / 2;
        immutable bool plus = (f % 2) == 1;
        auto lo = leafLo(L), hi = leafHi(L);
        immutable long plane = plus ? hi[fd] : lo[fd];
        auto ext = rootExtent(L.root);
        immutable bool onRootFace = plus ? (plane == ext[fd]) : (plane == 0);
        // Lattice points strictly inside the face.
        long[3] flo = lo, fhi = hi;
        flo[fd] = plane; fhi[fd] = plane;
        bool[size_t] found;
        foreach (p; latticeOnBox(flo, fhi)) {
            bool interior = true;
            foreach (d; 0 .. dim) {
                if (d == fd) continue;
                if (p[d] == lo[d] || p[d] == hi[d]) interior = false;
            }
            if (!interior) continue;
            if (!onRootFace) {
                foreach (n; containing(L.root, p)) {
                    if (n == li) continue;
                    auto nlo = leafLo(leaves[n]), nhi = leafHi(leaves[n]);
                    if (plus ? (nlo[fd] == plane) : (nhi[fd] == plane)) found[n] = true;
                }
            } else {
                foreach (cp; counterparts(L.root, p)) {
                    if (otherRoot >= 0 && cp.root != otherRoot) continue;
                    foreach (n; containing(cp.root, cp.p)) if (n != li) found[n] = true;
                }
            }
        }
        auto res = found.keys;
        sort(res);
        return res;
    }

    /// Is face f of leaf li on its root's boundary?
    bool faceOnRootBoundary(size_t li, int f) const
    {
        const L = leaves[li];
        immutable int fd = f / 2;
        auto ext = rootExtent(L.root);
        return (f % 2 == 1) ? (leafHi(L)[fd] == ext[fd]) : (leafLo(L)[fd] == 0);
    }

    /// Space-filling-curve key (Morton) of a leaf within its root, for block ordering.
    ulong mortonKey(const Leaf L) const
    {
        auto lo = leafLo(L);
        ulong key = 0;
        foreach_reverse (bit; 0 .. 21) {
            foreach_reverse (d; 0 .. dim) {
                key = (key << 1) | ((lo[d] >> bit) & 1);
            }
        }
        return key;
    }

    static LeafKey keyOf(const Leaf L) { return LeafKey(L.root, L.level, L.idx[0], L.idx[1], L.idx[2]); }

    size_t* find(const Leaf L) { return keyOf(L) in lookup; }

private:
    size_t[LeafKey] lookup;
    PtEntry[][long[3]] ptHash;
    double hashTol;
    double binSize;

    long[3] latticeStep() const
    {
        long[3] g = 1;
        foreach (d; 0 .. dim) g[d] = bs[d] / 2;
        return g;
    }

    /// Lattice points (spacing bs/2 fcu) in the closed box [lo, hi].
    long[3][] latticeOnBox(const long[3] lo, const long[3] hi) const
    {
        auto g = latticeStep();
        long[3][] pts;
        for (long z = lo[2]; z <= hi[2]; z += g[2]) {
            for (long y = lo[1]; y <= hi[1]; y += g[1]) {
                for (long x = lo[0]; x <= hi[0]; x += g[0]) {
                    pts ~= [x, y, z];
                }
            }
        }
        return pts;
    }

    long[3] quantise(const Vector3 pos) const
    {
        return [cast(long) floor(pos.x.re / binSize),
                cast(long) floor(pos.y.re / binSize),
                cast(long) floor(pos.z.re / binSize)];
    }

    void buildHash()
    {
        // The matching tolerance is far below the smallest lattice spacing.
        double hmin = double.infinity;
        foreach (r; roots) {
            auto g = r.grid;
            foreach (k; 0 .. g.nkv) {
                foreach (j; 0 .. g.njv) {
                    foreach (i; 0 .. g.niv) {
                        auto v = g.vertices[g.single_index(i, j, k)];
                        if (i + 1 < g.niv) hmin = min(hmin, distance_between(v, g.vertices[g.single_index(i+1, j, k)]).re);
                        if (dim >= 2 && j + 1 < g.njv) hmin = min(hmin, distance_between(v, g.vertices[g.single_index(i, j+1, k)]).re);
                        if (dim == 3 && k + 1 < g.nkv) hmin = min(hmin, distance_between(v, g.vertices[g.single_index(i, j, k+1)]).re);
                    }
                }
            }
        }
        if (!(hmin > 0.0)) throw new Exception("Base grid has a zero-length cell edge.");
        hashTol = 1.0e-6 * hmin / fcuPerBaseCell();
        binSize = 4.0 * hashTol;
        ptHash = null;
        foreach (ri; 0 .. cast(int) roots.length) {
            long[3] zero = 0;
            foreach (p; latticeOnBox(zero, rootExtent(ri))) {
                if (!onRootBoundary(ri, p)) continue;
                auto pos = position(ri, p);
                ptHash[quantise(pos)] ~= PtEntry(PtRef(ri, p), pos);
            }
        }
    }
}

// --- Adaptation of the leaf set ---

/**
 * Enforce 2:1 balance on target levels over the current leaves' neighbour
 * lists, by raising targets. The current forest must already be balanced
 * and targets at most one above the current levels.
 */
void balanceTargets(const Forest F, int[] target, const size_t[][] nbrs)
{
    bool changed = true;
    while (changed) {
        changed = false;
        foreach (i; 0 .. F.leaves.length) {
            foreach (n; nbrs[i]) {
                if (target[n] < target[i] - 1) {
                    target[n] = target[i] - 1;
                    changed = true;
                }
            }
        }
    }
}

/**
 * Lower the targets of complete sibling families that all want coarsening,
 * where doing so keeps 2:1 balance against the neighbours' targets.
 * Returns the number of families coarsened.
 */
size_t coarsenFamilies(Forest F, int[] target, const bool[] wantCoarsen, const size_t[][] nbrs)
{
    size_t[][LeafKey] families;
    foreach (i, L; F.leaves) {
        if (L.level == 0 || !wantCoarsen[i] || target[i] != L.level) continue;
        long[3] pidx = [L.idx[0] / 2, L.idx[1] / 2, L.idx[2] / 2];
        families[LeafKey(L.root, L.level - 1, pidx[0], pidx[1], pidx[2])] ~= i;
    }
    auto keys = families.keys;
    sort!((a, b) => [a.root, a.level, a.i, a.j, a.k] < [b.root, b.level, b.i, b.j, b.k])(keys);
    immutable size_t familySize = 1 << F.dim;
    size_t ncoarsened = 0;
    foreach (key; keys) {
        auto fam = families[key];
        if (fam.length != familySize) continue;
        immutable int l = F.leaves[fam[0]].level;
        bool ok = true;
        foreach (i; fam) {
            foreach (n; nbrs[i]) {
                if (fam.canFind(n)) continue;
                if (target[n] > l) { ok = false; break; }
            }
            if (!ok) break;
        }
        if (!ok) continue;
        foreach (i; fam) target[i] = l - 1;
        ++ncoarsened;
    }
    return ncoarsened;
}

/// The new leaf set implied by the targets, ordered by root then Morton key.
Leaf[] applyTargets(const Forest F, const int[] target)
{
    Leaf[] newLeaves;
    bool[LeafKey] parentsDone;
    foreach (i, L; F.leaves) {
        if (target[i] == L.level) {
            newLeaves ~= L;
        } else if (target[i] == L.level + 1) {
            foreach (c; 0 .. (F.dim == 3 ? 2 : 1)) {
                foreach (b; 0 .. 2) {
                    foreach (a; 0 .. 2) {
                        long[3] idx = [2 * L.idx[0] + a, 2 * L.idx[1] + b, (F.dim == 3) ? 2 * L.idx[2] + c : 0];
                        newLeaves ~= Leaf(L.root, L.level + 1, idx);
                    }
                }
            }
        } else if (target[i] == L.level - 1) {
            long[3] pidx = [L.idx[0] / 2, L.idx[1] / 2, L.idx[2] / 2];
            auto pkey = LeafKey(L.root, L.level - 1, pidx[0], pidx[1], pidx[2]);
            if (pkey !in parentsDone) {
                parentsDone[pkey] = true;
                newLeaves ~= Leaf(L.root, L.level - 1, pidx);
            }
        } else {
            throw new Exception(format("Leaf %d: target level %d is more than one level from %d",
                                       i, target[i], L.level));
        }
    }
    sort!((a, b) => (a.root != b.root) ? (a.root < b.root) : (F.mortonKey(a) < F.mortonKey(b)))(newLeaves);
    return newLeaves;
}

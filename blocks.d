/**
 * blocks.d: run blocks (EILMER_PATCH_AMR.md §19). Compiled into lmr-amr and, with
 * -version=amr, into lmr.
 *
 * The forest refines in leaves of block_size cells. A run block is what the solver
 * steps as one structured block: a single leaf, or an aligned box of 2^(d*k) leaves of
 * the same level and root (k = 1 .. mergeDepth), which costs less per cell-step than
 * its leaves would apart (fewer ghost cells and faces per cell). Merging changes
 * neither the leaves nor the geometry: a run block's grid is the union of its leaves'
 * grids, to the bit, because makeBlockGrid places every node from the base grid alone.
 *
 * The first version merges a group only where every face of the merged block suits the
 * joins that exist (chooseRunBlocks): a physical boundary; one same-level block with the
 * same face (a full-face copy); only coarser blocks (one, as a group's face is its
 * parent's: amr_prolong); or only finer blocks, each with its whole face inside this one
 * (amr_restrict and amr_reflux). Groups that break the rule are split into the groups
 * one size down, until none does. One block per leaf (leafLayout) always meets it.
 */

module lmr.amr.blocks;

import std.algorithm;
import std.array;
import std.conv;
import std.format;
import std.json;

import geom;
import nm.number;

import lmr.amr.forest;
import lmr.amr.adapt;
import lmr.amr.gridinterp;
import lmr.amr.simfiles : deepCopy;

/// A box of same-level leaves of one root, stepped as one structured block.
struct RunBlock {
    int root;
    int level;
    int depth;       // 2^depth leaves per direction (0: a single leaf)
    long[3] lo;      // fcu
    int[3] nc = 1;   // cells per direction (1 for inactive directions)
    size_t[] leaves; // the forest's leaves in it, in forest order

    size_t ncells() const { return cast(size_t) nc[0] * nc[1] * nc[2]; }

    long[3] hi(const Forest F) const
    {
        long[3] h = lo;
        foreach (d; 0 .. F.dim) h[d] += nc[d] * F.cellSize(level);
        return h;
    }
}

/// A run block named by its box, which stays the same from one regrid to the next.
struct BlockKey {
    int root;
    int level;
    long[3] lo;
    int[3] nc;
}

BlockKey blockKey(const RunBlock B) { return BlockKey(B.root, B.level, B.lo, B.nc); }

/// The run blocks of a forest's leaves, in forest order (that of each block's first leaf).
class Layout {
    RunBlock[] blocks;
    size_t[] blockOf; // the block of each leaf
    int depth;        // the largest merge depth allowed
    bool partialSame; // same-level faces that do not match whole are joined by amr_copy (else not allowed)

    size_t ncells() const
    {
        size_t n = 0;
        foreach (B; blocks) n += B.ncells();
        return n;
    }

    size_t nMerged() const { return blocks.count!(B => B.leaves.length > 1); }
}

/// One block per leaf: no merging.
Layout leafLayout(const Forest F)
{
    auto lay = new Layout();
    lay.blocks.length = F.leaves.length;
    lay.blockOf.length = F.leaves.length;
    foreach (i, L; F.leaves) {
        RunBlock B;
        B.root = L.root;
        B.level = L.level;
        B.lo = F.leafLo(L);
        foreach (d; 0 .. F.dim) B.nc[d] = F.bs[d];
        B.leaves = [i];
        lay.blocks[i] = B;
        lay.blockOf[i] = i;
    }
    return lay;
}

// --- Groups of leaves ---

/// An aligned box of 2^(depth*dim) same-level leaves of one root.
struct GroupKey {
    int root;
    int level;
    int depth;
    long[3] g; // leaf index >> depth, per direction
}

GroupKey groupOf(const Forest F, const Leaf L, int depth)
{
    GroupKey k;
    k.root = L.root;
    k.level = L.level;
    k.depth = depth;
    foreach (d; 0 .. F.dim) k.g[d] = L.idx[d] >> depth;
    return k;
}

/// The layout with the chosen groups merged (they must not overlap) and every other leaf alone.
Layout layoutFrom(const Forest F, const bool[GroupKey] chosen, int maxDepth, bool partialSame = false)
{
    auto lay = new Layout();
    lay.depth = maxDepth;
    lay.partialSame = partialSame;
    lay.blockOf.length = F.leaves.length;
    size_t[GroupKey] blockOfGroup;
    foreach (i, L; F.leaves) {
        int depth = 0;
        GroupKey key;
        foreach_reverse (k; 1 .. maxDepth + 1) {
            auto gk = groupOf(F, L, k);
            if (gk in chosen) { depth = k; key = gk; break; }
        }
        if (depth == 0) {
            RunBlock B;
            B.root = L.root;
            B.level = L.level;
            B.lo = F.leafLo(L);
            foreach (d; 0 .. F.dim) B.nc[d] = F.bs[d];
            B.leaves = [i];
            lay.blockOf[i] = lay.blocks.length;
            lay.blocks ~= B;
            continue;
        }
        if (auto p = key in blockOfGroup) {
            lay.blocks[*p].leaves ~= i;
            lay.blockOf[i] = *p;
            continue;
        }
        RunBlock B;
        B.root = L.root;
        B.level = L.level;
        B.depth = depth;
        foreach (d; 0 .. F.dim) {
            B.lo[d] = (key.g[d] << depth) * F.leafSize(d, L.level);
            B.nc[d] = F.bs[d] << depth;
        }
        B.leaves = [i];
        blockOfGroup[key] = lay.blocks.length;
        lay.blockOf[i] = lay.blocks.length;
        lay.blocks ~= B;
    }
    return lay;
}

// --- Faces ---

/// Index of a face name (west, east, south, north, bottom, top).
int faceIndex(string name)
{
    foreach (i, n; face_name) if (n == name) return to!int(i);
    throw new Exception("Unknown face name: " ~ name);
}

/// Leaves across face f of leaf li. A face on a physical boundary has none (physical is set);
/// otherFace is the face of the leaves across that touches this one.
size_t[] leafFaceNbrs(const Forest F, size_t li, int f, out bool physical, out int otherFace)
{
    physical = false;
    otherFace = f ^ 1;
    if (!F.faceOnRootBoundary(li, f)) return F.faceNeighbours(li, f, -1);
    const root = F.roots[F.leaves[li].root];
    auto rootBC = root.blockJson["boundary_" ~ face_name[f]];
    if (rootBC["type"].str != "exchange_over_full_face") {
        physical = true;
        return null;
    }
    auto gce = rootBC["pre_recon_action"].array[0];
    if (gce["reorient_vector_quantities"].boolean) {
        throw new Exception(format("Base block %d face %s rotates vectors (periodic?); not supported in Stage A.",
                                   root.id, face_name[f]));
    }
    otherFace = faceIndex(gce["other_face"].str);
    return F.faceNeighbours(li, f, to!int(gce["other_block"].integer));
}

/// Is face f of run block B on its root's boundary?
bool blockFaceOnRootBoundary(const Forest F, const RunBlock B, int f)
{
    immutable int fd = f / 2;
    auto ext = F.rootExtent(B.root);
    return (f % 2 == 1) ? (B.hi(F)[fd] == ext[fd]) : (B.lo[fd] == 0);
}

/// The leaves of run block B that touch its face f.
size_t[] leavesOnFace(const Forest F, const RunBlock B, int f)
{
    immutable int fd = f / 2;
    immutable bool plus = (f % 2) == 1;
    immutable long plane = plus ? B.hi(F)[fd] : B.lo[fd];
    size_t[] r;
    foreach (li; B.leaves) {
        const L = F.leaves[li];
        if ((plus ? F.leafHi(L)[fd] : F.leafLo(L)[fd]) == plane) r ~= li;
    }
    return r;
}

/// Leaves of run block B across its face f, i.e. the face's area in leaves.
long faceLeafCount(const Forest F, const RunBlock B, int f)
{
    long n = 1;
    foreach (d; 0 .. F.dim) if (d != f / 2) n *= B.nc[d] / F.bs[d];
    return n;
}

enum JoinKind { physical, same, sameMany, coarser, finer, invalid }

/// What a run block's face sees.
struct BlockFace {
    JoinKind kind;
    size_t[] partners;  // the blocks across, sorted
    size_t[] nbrLeaves; // the leaves across, sorted
    int otherFace;      // the face of the blocks across that touches this one
    bool acrossRoots;
    string why;         // for an invalid face
    bool partnersTooBig; // invalid because a finer partner reaches beyond the face (split the partner)
}

BlockFace classifyFace(const Forest F, const Layout lay, size_t b, int f)
{
    BlockFace bf;
    bf.otherFace = f ^ 1;
    const B = lay.blocks[b];
    bf.acrossRoots = blockFaceOnRootBoundary(F, B, f);
    auto onFace = leavesOnFace(F, B, f);
    bool oneEach = true;
    size_t[] nbAll;
    foreach (li; onFace) {
        bool phys;
        int of;
        auto nb = leafFaceNbrs(F, li, f, phys, of);
        if (phys) {
            bf.kind = JoinKind.physical;
            return bf;
        }
        bf.otherFace = of;
        if (nb.length != 1) oneEach = false;
        nbAll ~= nb;
    }
    sort(nbAll);
    nbAll = nbAll.uniq.array;
    bf.nbrLeaves = nbAll;
    if (nbAll.length == 0) {
        bf.kind = JoinKind.invalid;
        bf.why = "no neighbour (block connection without matching vertices?)";
        return bf;
    }
    size_t[] parts = nbAll.map!(m => cast(size_t) lay.blockOf[m]).array;
    sort(parts);
    bf.partners = parts.uniq.array;
    immutable int lev = B.level;
    if (nbAll.all!(m => F.leaves[m].level == lev)) {
        if (oneEach && bf.partners.length == 1 &&
            faceLeafCount(F, lay.blocks[bf.partners[0]], bf.otherFace) == onFace.length) {
            bf.kind = JoinKind.same;
        } else if (lay.partialSame) {
            bf.kind = JoinKind.sameMany;
        } else {
            bf.kind = JoinKind.invalid;
            bf.why = "same-level blocks with faces of other sizes";
        }
    } else if (nbAll.all!(m => F.leaves[m].level == lev - 1)) {
        bf.kind = (bf.partners.length == 1) ? JoinKind.coarser : JoinKind.invalid;
        if (bf.kind == JoinKind.invalid) bf.why = "more than one coarser block";
    } else if (nbAll.all!(m => F.leaves[m].level == lev + 1)) {
        bf.kind = JoinKind.finer;
        foreach (p; bf.partners) {
            immutable long seen = nbAll.count!(m => lay.blockOf[m] == p);
            if (seen != faceLeafCount(F, lay.blocks[p], bf.otherFace)) {
                bf.kind = JoinKind.invalid;
                bf.why = "a finer block reaches beyond the face";
                bf.partnersTooBig = true;
                break;
            }
        }
    } else {
        bf.kind = JoinKind.invalid;
        bf.why = format("an unbalanced or mixed neighbour set: levels %s", nbAll.map!(m => F.leaves[m].level).array);
    }
    return bf;
}

/**
 * Run blocks for the leaves of F, merging aligned groups of up to 2^maxDepth same-level
 * leaves per direction where the rule allows (see the module comment). With partialSame,
 * same-level faces need not match whole (amr_copy joins them); only faces that mix kinds,
 * or see more than one coarser block, or finer blocks reaching beyond them, split a group.
 */
Layout chooseRunBlocks(const Forest F, int maxDepth, bool partialSame = false)
{
    if (maxDepth <= 0) return leafLayout(F);
    immutable size_t n = F.leaves.length;
    bool[GroupKey] chosen;
    // The largest complete groups first, then complete groups of the leaves left over.
    auto covered = new bool[](n);
    foreach_reverse (k; 1 .. maxDepth + 1) {
        size_t[][GroupKey] members;
        foreach (i, L; F.leaves) if (!covered[i]) members[groupOf(F, L, k)] ~= i;
        foreach (key, mem; members) {
            if (mem.length != (cast(size_t) 1 << (F.dim * k))) continue;
            chosen[key] = true;
            foreach (i; mem) covered[i] = true;
        }
    }
    // Split groups whose faces break the rule, until none does. Faces of single leaves need no
    // check: a single leaf can only see a merged block wrongly where that block's face is wrong too.
    foreach (iter; 0 .. 1000) {
        auto lay = layoutFrom(F, chosen, maxDepth, partialSame);
        bool[size_t] bad;
        foreach (b, ref B; lay.blocks) {
            if (B.leaves.length == 1) continue;
            foreach (f; 0 .. 2 * F.dim) {
                auto bf = classifyFace(F, lay, b, f);
                if (bf.kind != JoinKind.invalid) continue;
                bad[b] = true;
                // Without amr_copy, or where a finer block reaches beyond the face, the partners split too.
                if (!partialSame || bf.partnersTooBig) {
                    foreach (p; bf.partners) if (lay.blocks[p].leaves.length > 1) bad[p] = true;
                }
            }
        }
        if (bad.length == 0) return lay;
        foreach (b; bad.keys) {
            const B = lay.blocks[b];
            auto key = groupOf(F, F.leaves[B.leaves[0]], B.depth);
            chosen.remove(key);
            if (B.depth < 2) continue;
            // Its 2^dim subgroups, one size down: complete, as the group was.
            foreach (c; 0 .. (F.dim == 3 ? 2 : 1)) {
                foreach (bb; 0 .. 2) {
                    foreach (a; 0 .. 2) {
                        GroupKey sub = key;
                        sub.depth = B.depth - 1;
                        sub.g[0] = 2 * key.g[0] + a;
                        sub.g[1] = 2 * key.g[1] + bb;
                        if (F.dim == 3) sub.g[2] = 2 * key.g[2] + c;
                        chosen[sub] = true;
                    }
                }
            }
        }
    }
    throw new Exception("chooseRunBlocks: no layout after 1000 passes.");
}

// --- Grids and block descriptions ---

/// The place of fractional base index f of a root: the base grid's interpolant, snapped to curved boundaries.
Vector3 placeOnRoot(const Root root, int dim, const double[3] f, int order)
{
    auto p = evalIndexSpace(root.grid, f, order);
    if (root.snapLevel < 0) return p;
    auto d = (dim == 2) ? snapCorrection(root.grid, root.edge, root.snapLevel, f[0], f[1], order)
                        : snapCorrection3D(root.faceOffset, root.nc, root.snapLevel, f);
    return Vector3(p.x.re + d.x.re, p.y.re + d.y.re, p.z.re + d.z.re);
}

/// The grid of run block B: every node placed from the base grid, as makeLeafGrid does for a leaf.
StructuredGrid makeBlockGrid(const Forest F, const RunBlock B, int order, string label)
{
    immutable long cs = F.cellSize(B.level);
    immutable size_t niv = B.nc[0] + 1, njv = B.nc[1] + 1, nkv = (F.dim == 3) ? B.nc[2] + 1 : 1;
    auto g = new StructuredGrid(niv, njv, nkv, label);
    auto root = F.roots[B.root];
    immutable double scale = 1.0 / F.fcuPerBaseCell();
    foreach (k; 0 .. nkv) {
        foreach (j; 0 .. njv) {
            foreach (i; 0 .. niv) {
                double[3] f = 0.0;
                f[0] = (B.lo[0] + cast(long) i * cs) * scale;
                f[1] = (B.lo[1] + cast(long) j * cs) * scale;
                if (F.dim == 3) f[2] = (B.lo[2] + cast(long) k * cs) * scale;
                g.vertices[g.single_index(i, j, k)] = placeOnRoot(root, F.dim, f, order);
            }
        }
    }
    return g;
}

// --- Hanging vertices (3D, EILMER_PATCH_AMR.md §24) ---

/// An edge of a run block's cells with a finer leaf's vertex at its middle: it runs from vertex v (the block's
/// vertex indices) to the next one in direction dir; mid is its middle, as a fractional base index of the root.
struct HangingEdge {
    int dir;
    int[3] v;
    double[3] mid;
}

/**
 * The edges on the surface of run block B that a finer leaf touches, across a face or only along the edge, in
 * this root or another. On a curved mesh the finer leaf's vertex lies off the straight edge, and every coarse
 * cell around the edge must take it into account to stay closed (regrid.d, closeCoarseFaces).
 *
 * A finer leaf next to B covers whole patches of bs/2 cells of B's faces, so all the cell edges inside one patch,
 * or along one side of it, are alike. Each such set is looked up once, at a lattice point inside it.
 */
HangingEdge[] hangingEdges(const Forest F, const RunBlock B)
{
    HangingEdge[] found;
    if (F.dim != 3 || B.level >= F.maxLevel) return found;
    immutable long cs = F.cellSize(B.level);
    immutable double scale = 1.0 / F.fcuPerBaseCell();
    bool[long[3]] known;
    bool finerAt(const long[3] p)
    {
        long[3] key = p;
        if (auto q = key in known) return *q;
        bool any = F.containing(B.root, p).any!(l => F.leaves[l].level > B.level);
        if (!any) foreach (cp; F.counterparts(B.root, p)) {
            if (F.containing(cp.root, cp.p).any!(l => F.leaves[l].level > B.level)) { any = true; break; }
        }
        known[key] = any;
        return any;
    }
    foreach (dir; 0 .. 3) {
        int[3] n = B.nc;
        n[dir] -= 1; // edges along dir: one fewer than vertices
        foreach (k; 0 .. n[2] + 1) foreach (j; 0 .. n[1] + 1) foreach (i; 0 .. n[0] + 1) {
            int[3] v = [i, j, k];
            bool surface = false;
            long[3] p;
            double[3] mid;
            foreach (d; 0 .. 3) {
                immutable int h = F.bs[d] / 2;
                if (d != dir && (v[d] == 0 || v[d] == B.nc[d])) surface = true;
                // On a side of a patch: that place exactly; inside one (or along the edge): the patch's middle.
                p[d] = B.lo[d] + ((d != dir && v[d] % h == 0) ? v[d] * cs : (v[d] / h) * h * cs + h * cs / 2);
                mid[d] = (B.lo[d] + v[d] * cs + (d == dir ? cs / 2 : 0)) * scale;
            }
            if (surface && finerAt(p)) found ~= HangingEdge(dir, v, mid);
        }
    }
    return found;
}

/// What bending side a-b of a face through mid adds to the face's vector area (a to b as the face's corners run).
Vector3 bentEdgeArea(const Vector3 a, const Vector3 mid, const Vector3 b)
{
    immutable double ux = mid.x.re - a.x.re, uy = mid.y.re - a.y.re, uz = mid.z.re - a.z.re;
    immutable double wx = b.x.re - a.x.re, wy = b.y.re - a.y.re, wz = b.z.re - a.z.re;
    return Vector3(0.5 * (uy * wz - uz * wy), 0.5 * (uz * wx - ux * wz), 0.5 * (ux * wy - uy * wx));
}

/// The boundary condition of face f of run block b (as leafFaceBC was for one leaf).
JSONValue blockFaceBC(const Forest F, const Layout lay, size_t b, int f, const BCTemplates t, bool conservative,
                      ref size_t nFullFace, ref size_t nMapped, ref size_t nPhysical, ref JSONValue[] connections)
{
    const B = lay.blocks[b];
    auto root = F.roots[B.root];
    JSONValue rootBC;
    immutable bool acrossRoots = blockFaceOnRootBoundary(F, B, f);
    if (acrossRoots) {
        rootBC = root.blockJson["boundary_" ~ face_name[f]];
        if (rootBC["type"].str != "exchange_over_full_face") {
            ++nPhysical;
            return deepCopy(rootBC);
        }
    }
    auto bf = classifyFace(F, lay, b, f);
    if (bf.kind == JoinKind.invalid) {
        throw new Exception(format("Block %d (level %d) face %s: %s", b, B.level, face_name[f], bf.why));
    }
    if (bf.kind == JoinKind.same) {
        ++nFullFace;
        immutable size_t other = bf.partners[0];
        JSONValue bc;
        string otherFace;
        int orientation = 0;
        if (acrossRoots) {
            bc = deepCopy(rootBC);
            otherFace = bc["pre_recon_action"].array[0]["other_face"].str;
            orientation = to!int(bc["pre_recon_action"].array[0]["orientation"].integer);
        } else {
            bc = deepCopy(t.fullFace);
            otherFace = face_name[f ^ 1];
            auto a = bc["pre_recon_action"].array;
            a[0]["other_face"] = otherFace;
            a[0]["orientation"] = 0;
            a[0]["reorient_vector_quantities"] = false;
            a[0]["Rmatrix"] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
            bc["pre_recon_action"] = a;
        }
        auto a = bc["pre_recon_action"].array;
        a[0]["other_block"] = cast(long) other;
        bc["pre_recon_action"] = a;
        if (b < other) {
            JSONValue c = parseJSON("{}");
            c["idA"] = cast(long) b; c["faceA"] = face_name[f]; c["idB"] = cast(long) other; c["faceB"] = otherFace;
            c["orientation"] = orientation;
            c["reorient_vector_quantities"] = false;
            c["RmatrixA"] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
            c["RmatrixB"] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
            connections ~= c;
        }
        return bc;
    }
    // Same level, faces that do not match whole, or coarse-fine.
    ++nMapped;
    auto bc = deepCopy(t.mapped);
    if (!conservative) return bc;
    immutable string otherFace = acrossRoots ? rootBC["pre_recon_action"].array[0]["other_face"].str
                                             : face_name[f ^ 1];
    JSONValue gce = parseJSON("{}");
    if (bf.kind == JoinKind.sameMany) {
        JSONValue[] ids, faces;
        foreach (p; bf.partners) { ids ~= JSONValue(cast(long) p); faces ~= JSONValue(otherFace); }
        gce["type"] = "amr_copy";
        gce["other_blocks"] = ids;
        gce["other_faces"] = faces;
    } else if (bf.kind == JoinKind.coarser) {
        gce["type"] = "amr_prolong";
        gce["other_block"] = cast(long) bf.partners[0];
        gce["other_face"] = otherFace;
    } else {
        JSONValue[] ids, faces;
        foreach (p; bf.partners) { ids ~= JSONValue(cast(long) p); faces ~= JSONValue(otherFace); }
        gce["type"] = "amr_restrict";
        gce["other_blocks"] = ids;
        gce["other_faces"] = faces;
        JSONValue bfe = deepCopy(gce);
        bfe["type"] = "amr_reflux";
        bc["post_conv_flux_action"] = [bfe];
        bc["post_diff_flux_action"] = [deepCopy(bfe)];
    }
    bc["pre_recon_action"] = [gce];
    return bc;
}

/// The runtime-config entry ("block_N") of run block b.
JSONValue blockJson(const Forest F, const Layout lay, size_t b, const BCTemplates t, bool conservative,
                    ref size_t nFullFace, ref size_t nMapped, ref size_t nPhysical, ref JSONValue[] connections)
{
    const B = lay.blocks[b];
    auto bj = deepCopy(F.roots[B.root].blockJson);
    bj["label"] = format("FluidBlock-%d", b);
    bj["nic"] = B.nc[0];
    bj["njc"] = B.nc[1];
    bj["nkc"] = (F.dim == 3) ? B.nc[2] : 1;
    foreach (f; 0 .. 2 * F.dim) {
        bj["boundary_" ~ face_name[f]] = blockFaceBC(F, lay, b, f, t, conservative, nFullFace, nMapped, nPhysical,
                                                     connections);
    }
    return bj;
}

/// The blocks across face f of run block b, as keys (to tell whether a face changed between layouts).
BlockKey[] faceKeys(const Forest F, const Layout lay, size_t b, int f)
{
    if (blockFaceOnRootBoundary(F, lay.blocks[b], f)) {
        auto rootBC = F.roots[lay.blocks[b].root].blockJson["boundary_" ~ face_name[f]];
        if (rootBC["type"].str != "exchange_over_full_face") return null;
    }
    auto keys = classifyFace(F, lay, b, f).partners.map!(p => blockKey(lay.blocks[p])).array;
    sort!((x, y) => [x.root, x.level, x.lo[0], x.lo[1], x.lo[2], x.nc[0], x.nc[1], x.nc[2]]
                    < [y.root, y.level, y.lo[0], y.lo[1], y.lo[2], y.nc[0], y.nc[1], y.nc[2]])(keys);
    return keys;
}

// --- Costs and neighbours ---

/// A run block's cost: the sum of its leaves' (its inner faces join blocks of the same level, which cost nothing extra).
double[] blockCosts(const Layout lay, const double[] leafCost)
{
    auto c = new double[](lay.blocks.length);
    foreach (b, B; lay.blocks) {
        c[b] = 0.0;
        foreach (li; B.leaves) c[b] += leafCost[li];
    }
    return c;
}

/// Every run block's neighbours (blocks that touch it across a face, edge or corner), from the leaves'.
size_t[][] blockNeighbourLists(const Layout lay, const(size_t[])[] leafNbrs)
{
    auto res = new size_t[][](lay.blocks.length);
    foreach (b, B; lay.blocks) {
        size_t[] s;
        foreach (li; B.leaves) foreach (m; leafNbrs[li]) if (lay.blockOf[m] != b) s ~= lay.blockOf[m];
        sort(s);
        res[b] = s.uniq.array;
    }
    return res;
}

/**
 * The layout that a snapshot's "blocks" list (root, level, lo[3] in fcu, nc[3] per block, in block order)
 * describes over the leaves of F. Throws if they do not match.
 */
Layout layoutFromList(const Forest F, const JSONValue[] list, bool partialSame)
{
    BlockKey[] keys;
    bool[GroupKey] chosen;
    int maxDepth = 0;
    foreach (bv; list) {
        auto a = bv.array.map!(v => v.integer).array;
        BlockKey k;
        k.root = to!int(a[0]);
        k.level = to!int(a[1]);
        k.lo = [a[2], a[3], a[4]];
        k.nc = [to!int(a[5]), to!int(a[6]), to!int(a[7])];
        keys ~= k;
        int depth = 0;
        while ((F.bs[0] << depth) < k.nc[0]) ++depth;
        if (depth == 0) continue;
        maxDepth = max(maxDepth, depth);
        GroupKey g;
        g.root = k.root;
        g.level = k.level;
        g.depth = depth;
        foreach (d; 0 .. F.dim) g.g[d] = k.lo[d] / (F.leafSize(d, k.level) << depth);
        chosen[g] = true;
    }
    auto lay = layoutFrom(F, chosen, maxDepth, partialSame);
    if (lay.blocks.map!(B => blockKey(B)).array != keys) {
        throw new Exception("The run blocks listed do not match the leaves.");
    }
    return lay;
}

/// The cells of leaf li, in leaf order (i fastest), as indices into the cells of its run block.
size_t[] leafCellsInBlock(const Forest F, const Layout lay, size_t li)
{
    const L = F.leaves[li];
    const B = lay.blocks[lay.blockOf[li]];
    immutable long cs = F.cellSize(B.level);
    auto lo = F.leafLo(L);
    int[3] off = 0;
    foreach (d; 0 .. F.dim) off[d] = to!int((lo[d] - B.lo[d]) / cs);
    size_t[] idx;
    foreach (k; 0 .. F.bs[2]) foreach (j; 0 .. F.bs[1]) foreach (i; 0 .. F.bs[0]) {
        idx ~= (off[0] + i) + B.nc[0] * ((off[1] + j) + cast(size_t) B.nc[1] * (off[2] + k));
    }
    return idx;
}


/**
 * amr_test.d: unit tests for the forest, index-space interpolation, the
 * conservative transfer correction and the JSON copy.
 * Build and run with `make test` in src/lmr/amr.
 */

module lmr.amr.amr_test;

import std.algorithm;
import std.array;
import std.conv : to;
import std.format;
import std.math;
import std.random;
import std.range : iota;
import std.stdio;

import geom;
import nm.number;

import std.json;

import lmr.amr.gridinterp;
import lmr.amr.forest;
import lmr.amr.simfiles : deepCopy, writeFluidFile;
import lmr.amr.startstate;
import lmr.amr.transfer;
import lmr.amr.blocks;
import lmr.amr.adapt : AmrParams, makeLeafGrid, lohnerTerms, lohnerValue, lohnerOnJumpScale, richardsonOnJumpScale, gateOnJumpScale, sensorNames, chooseLeavesFromSensor, allNeighbourLists, carryNeighbours, leafCost, leafCosts, partitionBlocks, partitionBlocksByGroup;

int failures = 0;

void check(bool ok, string what)
{
    writefln("  [%s] %s", ok ? "pass" : "FAIL", what);
    if (!ok) ++failures;
}

/// Two unit squares side by side. Root 0 is [0,1]^2 with i along +x.
/// Root 1 is [1,2]x[0,1] with i along +y and j along -x, so its north face
/// (j = max) is the join with root 0's east face, at a rotated orientation.
Root[] twoRotatedRoots(int n)
{
    Root[] roots;
    foreach (r; 0 .. 2) {
        auto g = new StructuredGrid(n + 1, n + 1, 1, format("root%d", r));
        foreach (j; 0 .. n + 1) {
            foreach (i; 0 .. n + 1) {
                double s = cast(double) i / n, t = cast(double) j / n;
                g.vertices[g.single_index(i, j)] = (r == 0) ? Vector3(s, t, 0.0) : Vector3(2.0 - t, s, 0.0);
            }
        }
        auto root = new Root();
        root.id = r;
        root.grid = g;
        root.nc = [n, n, 1];
        roots ~= root;
    }
    return roots;
}

void testLagrange()
{
    writeln("Lagrange interpolation in index space");
    // Cubic stencils reproduce cubics exactly, and nodes exactly.
    double[] xs = [0, 1, 2, 3, 4, 5];
    double maxErr = 0.0;
    foreach (f; [0.0, 0.25, 1.5, 2.3, 4.75, 5.0]) {
        size_t s, m; double[4] w;
        lagrangeWeights(f, xs.length, 3, s, m, w);
        double v = 0.0;
        foreach (a; 0 .. m) v += w[a] * (cast(double)(s + a)) ^^ 3;
        maxErr = max(maxErr, fabs(v - f ^^ 3));
    }
    check(maxErr < 1e-12, format("cubic reproduced (max error %.1e)", maxErr));
    bool exact = true;
    foreach (k; 0 .. 6) {
        size_t s, m; double[4] w;
        lagrangeWeights(cast(double) k, 6, 3, s, m, w);
        foreach (a; 0 .. m) exact &= (w[a] == ((s + a == k) ? 1.0 : 0.0));
    }
    check(exact, "weights are exactly 0 or 1 at nodes");
    // Straight boundaries stay straight under cubic interpolation.
    auto roots = twoRotatedRoots(4);
    double off = 0.0;
    foreach (q; 0 .. 17) {
        auto p = evalIndexSpace(roots[1].grid, [q / 4.0, 4.0, 0.0], 3);
        off = max(off, fabs(p.x.re - 1.0));
    }
    check(off < 1e-14, format("points on a straight face stay on it (max offset %.1e)", off));
}

void testForest()
{
    writeln("Forest neighbours and 2:1 balance across a rotated root join");
    auto roots = twoRotatedRoots(4);
    auto F = new Forest(2, 2, [2, 2, 1], roots);
    F.setLeaves(F.levelZeroLeaves());
    check(F.leaves.length == 8, "8 level-0 leaves");
    size_t a10 = *F.find(Leaf(0, 0, [1, 0, 0]));
    // Root 0 leaf (1,0) covers y in [0, 0.5] on x = 1; on root 1 that is i in [0,2], j = 4: leaf (0,1).
    auto nb = F.faceNeighbours(a10, Face.east, 1);
    check(nb.length == 1 && F.leaves[nb[0]] == Leaf(1, 0, [0, 1, 0]),
          format("east neighbour of root-0 leaf (1,0) is root-1 leaf (0,1): got %s", nb.map!(n => F.leaves[n]).array));
    size_t b01 = *F.find(Leaf(1, 0, [0, 1, 0]));
    auto back = F.faceNeighbours(b01, Face.north, 0);
    check(back.length == 1 && back[0] == a10, "and back again across root 1's north face");
    auto all = F.allNeighbours(a10);
    // Same root: (0,0), (0,1), (1,1); root 1: (0,1) by face and (1,1) by corner.
    check(all.length == 5, format("leaf (1,0) of root 0 touches 5 leaves: got %d", all.length));

    // Refine root-0 leaf (1,0); root-1 leaf (0,1) then sees two finer leaves.
    auto target = new int[](F.leaves.length);
    foreach (i, L; F.leaves) target[i] = L.level;
    target[a10] = 1;
    auto F1 = new Forest(2, 2, [2, 2, 1], roots);
    F1.setLeaves(applyTargets(F, target));
    check(F1.leaves.length == 11, "refining one leaf gives 11 leaves");
    size_t b01n = *F1.find(Leaf(1, 0, [0, 1, 0]));
    auto fine = F1.faceNeighbours(b01n, Face.north, 0);
    check(fine.length == 2 && fine.all!(n => F1.leaves[n].level == 1),
          format("root-1 leaf (0,1) has 2 finer neighbours across the join: got %d", fine.length));

    // Costs for the MPI partition (cell equivalents): 4 cells, plus the coarse-fine work across the join.
    AmrParams CP;
    immutable double cCoarse = leafCost(F1, b01n, CP), cFine = leafCost(F1, *F1.find(Leaf(0, 1, [3, 0, 0])), CP);
    check(fabs(cCoarse - (4 + (2 * CP.costRestrictGhost + CP.costRefluxFace) * 2)) < 1e-12,
          format("the coarse leaf across the join pays restriction and refluxing: %g", cCoarse));
    check(fabs(cFine - (4 + 2 * CP.costProlongGhost * 2)) < 1e-12,
          format("a fine leaf at the join pays prolongation: %g", cFine));
    check(leafCost(F1, *F1.find(Leaf(0, 0, [0, 1, 0])), CP) == 4, "a leaf away from the join costs its cells");

    // Now refine the level-1 child at the join, (3,0) on root 0: balance must refine root-1 leaf (0,1).
    size_t[][] nbrs; nbrs.length = F1.leaves.length;
    foreach (i; 0 .. F1.leaves.length) nbrs[i] = F1.allNeighbours(i);
    auto t1 = new int[](F1.leaves.length);
    foreach (i, L; F1.leaves) t1[i] = L.level;
    size_t c30 = *F1.find(Leaf(0, 1, [3, 0, 0]));
    t1[c30] = 2;
    balanceTargets(F1, t1, nbrs);
    check(t1[b01n] == 1, "2:1 balance refines the neighbour across the rotated join");
    auto F2 = new Forest(2, 2, [2, 2, 1], roots);
    F2.setLeaves(applyTargets(F1, t1));
    bool balanced = true;
    foreach (i; 0 .. F2.leaves.length) {
        foreach (n; F2.allNeighbours(i)) {
            if (abs(F2.leaves[n].level - F2.leaves[i].level) > 1) balanced = false;
        }
    }
    check(balanced, format("resulting %d-leaf forest is 2:1 balanced everywhere", F2.leaves.length));

    // Coarsening the family back is refused while a level-2 neighbour remains.
    size_t[][] nb2; nb2.length = F2.leaves.length;
    foreach (i; 0 .. F2.leaves.length) nb2[i] = F2.allNeighbours(i);
    auto t2 = new int[](F2.leaves.length);
    auto want = new bool[](F2.leaves.length);
    foreach (i, L; F2.leaves) { t2[i] = L.level; want[i] = (L.level == 1 && L.root == 1); }
    auto nc = coarsenFamilies(F2, t2, want, nb2);
    check(nc == 0, "coarsening root-1 children next to level-2 leaves is refused");

    // Neighbour lists carried from F1 to F2 (sharing F1's point hash) equal a fresh search,
    // across the rotated join, and leaves far from the change are not searched again.
    auto F2s = new Forest(F1);
    F2s.setLeaves(F2.leaves);
    auto kept = new long[](F2s.leaves.length);
    foreach (b, L; F2s.leaves) { auto p = F1.find(L); kept[b] = p ? cast(long) *p : -1; }
    size_t searched;
    auto carried = carryNeighbours(F1, F2s, nbrs, kept, searched);
    check(carried == allNeighbourLists(F2s), "carried neighbour lists equal a fresh search");
    check(searched < F2s.leaves.length, format("only leaves near the change searched: %d of %d",
                                              searched, F2s.leaves.length));
    auto mask = new bool[](F2s.leaves.length);
    carryNeighbours(F1, F2s, nbrs, kept, searched, mask);
    auto carriedCost = leafCosts(F2s, CP, leafCosts(F1, CP, null, null, null), kept, mask);
    check(carriedCost == leafCosts(F2s, CP, null, null, null), "carried costs equal costs worked out afresh");
}

void testConserveGroup()
{
    writeln("Conservative transfer correction");
    // Four child cells of unequal volumes, linearly reconstructed (not conservative),
    // corrected to the parent's mass, momentum and total energy.
    auto vi = VarIndex(["vol", "rho", "vel.x", "vel.y", "p", "e"]);
    double[][] data = [[0.9, 1.1, 1.05, 0.95], [1.2, 1.0, 0.8, 1.1], [100.0, 120.0, 90.0, 110.0],
                       [5.0, -3.0, 2.0, 0.0], [1e5, 1e5, 1e5, 1e5], [2.0e5, 2.5e5, 2.2e5, 1.9e5]];
    ConsGroup grp;
    grp.cells = [0, 1, 2, 3];
    grp.mass = 4.2; grp.mom = [440.0, 7.5, 0.0]; grp.energy = 4.2 * (2.1e5 + 0.5 * (440.0 / 4.2) ^^ 2);
    check(conserveGroup(data, grp, vi), "correction succeeds with positive e");
    double m = 0, px = 0, py = 0, E = 0;
    foreach (c; 0 .. 4) {
        immutable double mc = data[1][c] * data[0][c];
        m += mc; px += mc * data[2][c]; py += mc * data[3][c];
        E += mc * (data[5][c] + 0.5 * (data[2][c] ^^ 2 + data[3][c] ^^ 2));
    }
    check(fabs(m - grp.mass) < 1e-12 * grp.mass, format("mass matches (%.3e)", m - grp.mass));
    check(fabs(px - grp.mom[0]) < 1e-9 && fabs(py - grp.mom[1]) < 1e-9, "momentum matches");
    check(fabs(E - grp.energy) < 1e-12 * grp.energy, format("total energy matches (%.3e relative)", (E - grp.energy) / grp.energy));
}

void testFeatureBuffer()
{
    writeln("Buffer around a feature already at max_level");
    // Root 0 leaves (0,0) and (1,0) refined to level 1 (= max_level): two families side by side.
    auto roots = twoRotatedRoots(4);
    auto F0 = new Forest(2, 1, [2, 2, 1], roots);
    F0.setLeaves(F0.levelZeroLeaves());
    auto t0 = new int[](F0.leaves.length);
    foreach (i, L; F0.leaves) t0[i] = L.level;
    t0[*F0.find(Leaf(0, 0, [0, 0, 0]))] = 1;
    t0[*F0.find(Leaf(0, 0, [1, 0, 0]))] = 1;
    auto F = new Forest(2, 1, [2, 2, 1], roots);
    F.setLeaves(applyTargets(F0, t0));
    // A feature in the first family's child next to the second family; nothing anywhere else.
    auto smax = new double[](F.leaves.length);
    smax[] = 0.0;
    smax[*F.find(Leaf(0, 1, [1, 0, 0]))] = 0.5;
    AmrParams P;
    P.maxLevel = 1;
    auto c = chooseLeavesFromSensor(F, smax, P);
    bool secondKept = c.leaves.canFind(Leaf(0, 1, [2, 0, 0]));
    check(secondKept, format("the neighbouring family stays refined (leaves %d -> %d)", F.leaves.length, c.leaves.length));
}

void testPartition()
{
    writeln("MPI partition of blocks");
    size_t[] eq = new size_t[](10);
    eq[] = 64;
    check(partitionBlocks(eq, 4) == [0, 0, 1, 1, 1, 2, 2, 3, 3, 3], "equal blocks: contiguous, near-even runs");
    check(partitionBlocks(eq, 1).all!(r => r == 0), "one rank: all on rank 0");
    size_t[] uneven = [1000, 64, 64, 64];
    {
        // Two groups interleaved in forest order: each spread evenly by itself.
        auto g = new int[](24);
        foreach (b; 0 .. 24) g[b] = (b % 3 == 0) ? 0 : 1;
        auto c = new double[](24);
        c[] = 2.0;
        auto rg = partitionBlocksByGroup(c, g, 4);
        int[4][2] count;
        foreach (b; 0 .. 24) ++count[g[b]][rg[b]];
        check(count[0] == [2, 2, 2, 2] && count[1] == [4, 4, 4, 4], "by group: each group spread evenly");
        check(partitionBlocksByGroup(c[0 .. 4], [0, 0, 0, 1], 4).dup.sort.array == [0, 1, 2, 3],
              "by group: no rank left without blocks");
    }
    auto r = partitionBlocks(uneven, 4);
    check(r == [0, 1, 2, 3], "a big block still leaves every rank a block");
}

void testDeepCopy()
{
    writeln("JSON deep copy");
    auto a = parseJSON(`{"x": [1, 2.5, "s", true, null, {"y": -3}], "z": {"w": false}}`);
    auto b = deepCopy(a);
    check(b.toString() == a.toString(), "copy is equal");
    b["x"].array[5]["y"] = 7;
    b["z"]["w"] = true;
    check(a["x"].array[5]["y"].integer == -3 && a["z"]["w"].type == JSONType.false_, "copy shares nothing");
    check(b["x"].array[0].type == JSONType.integer, "integers stay signed");
}

/// A root from its vertex positions: n^dim cells, vertex (i, j, k) at pos(i/n, j/n, k/n).
Root rootOf(int id, int dim, int n, Vector3 delegate(double, double, double) pos)
{
    immutable int nk = (dim == 3) ? n + 1 : 1;
    auto g = new StructuredGrid(n + 1, n + 1, nk, format("root%d", id));
    foreach (k; 0 .. nk) foreach (j; 0 .. n + 1) foreach (i; 0 .. n + 1) {
        g.vertices[g.single_index(i, j, k)] = pos(cast(double) i / n, cast(double) j / n, cast(double) k / n);
    }
    auto r = new Root();
    r.id = id;
    r.grid = g;
    r.nc = [n, n, (dim == 3) ? n : 1];
    return r;
}

/**
 * Neighbours by sampling, as the first version of forest.d found them, for reference: the
 * leaves around every lattice point on the leaf's surface (f < 0), or strictly inside face f,
 * and around the points of other roots at the same position (compared with every one).
 */
size_t[] sampledNeighbours(const Forest F, size_t li, int f, int otherRoot, const PtRef[] surface, const Vector3[] at)
{
    const L = F.leaves[li];
    auto lo = F.leafLo(L), hi = F.leafHi(L);
    immutable int fd = f / 2;
    immutable bool plus = (f % 2) == 1;
    immutable bool onRootFace = f >= 0 && F.faceOnRootBoundary(li, f);
    long[3] g = 1;
    foreach (d; 0 .. F.dim) g[d] = F.bs[d] / 2;
    bool[size_t] found;
    for (long z = lo[2]; z <= hi[2]; z += g[2]) for (long y = lo[1]; y <= hi[1]; y += g[1])
    for (long x = lo[0]; x <= hi[0]; x += g[0]) {
        long[3] p = [x, y, z];
        int nOn = 0;
        foreach (d; 0 .. F.dim) if (p[d] == lo[d] || p[d] == hi[d]) ++nOn;
        if (nOn == 0) continue;
        if (f >= 0 && (nOn != 1 || p[fd] != (plus ? hi[fd] : lo[fd]))) continue;
        if (!onRootFace) foreach (n; F.containing(L.root, p)) if (n != li) found[n] = true;
        if ((f < 0 || onRootFace) && F.onRootBoundary(L.root, p)) {
            auto pos = F.position(L.root, p);
            foreach (q, s; surface) {
                if (s == PtRef(L.root, p) || distance_between(at[q], pos) > 1e-9) continue;
                if (f >= 0 && otherRoot >= 0 && s.root != otherRoot) continue;
                foreach (n; F.containing(s.root, s.p)) if (n != li) found[n] = true;
            }
        }
    }
    auto res = found.keys;
    sort(res);
    return res;
}

/// Refine random leaves n times (2:1 balanced or not).
void refineAtRandom(Forest F, int n, bool balanced, ref Random rng)
{
    foreach (_; 0 .. n) {
        auto target = new int[](F.leaves.length);
        foreach (i, L; F.leaves) {
            target[i] = L.level + ((L.level < F.maxLevel && uniform01(rng) < 0.15) ? 1 : 0);
        }
        if (balanced) balanceTargets(F, target, allNeighbourLists(F));
        F.setLeaves(applyTargets(F, target));
    }
}

void testNeighbourSearch()
{
    writeln("Neighbour search against sampling every lattice point");
    auto rng = Random(1);
    Root[][string] cases;
    cases["2D, rotated join"] = twoRotatedRoots(4);
    cases["2D, ring of one root joined to itself"] = [rootOf(0, 2, 8, (s, t, u) =>
        Vector3((1.0 + t) * cos(2 * PI * s), (1.0 + t) * sin(2 * PI * s), 0.0))];
    cases["3D, one root"] = [rootOf(0, 3, 4, (s, t, u) => Vector3(s, t, u))];
    cases["3D, rotated join"] = [rootOf(0, 3, 4, (s, t, u) => Vector3(s, t, u)),
                                 rootOf(1, 3, 4, (s, t, u) => Vector3(2.0 - t, s, u))];
    foreach (name; cases.keys.sort) {
        auto roots = cases[name];
        immutable int dim = name.startsWith("2D") ? 2 : 3;
        foreach (balanced; [true, false]) {
            auto F = new Forest(dim, 3, [2, 2, (dim == 3) ? 2 : 1], roots);
            F.setLeaves(F.levelZeroLeaves());
            refineAtRandom(F, 3, balanced, rng);
            PtRef[] surface;
            Vector3[] at;
            foreach (r; 0 .. cast(int) roots.length) {
                auto e = F.rootExtent(r);
                foreach (z; 0 .. e[2] + 1) foreach (y; 0 .. e[1] + 1) foreach (x; 0 .. e[0] + 1) {
                    long[3] p = [x, y, z];
                    if (!F.onRootBoundary(r, p)) continue;
                    surface ~= PtRef(r, p);
                    at ~= F.position(r, p);
                }
            }
            size_t wrongAll, wrongFace, nJoin, nFiner;
            // Sampling compares every surface point: on 3D meshes a random subset will do.
            foreach (i; 0 .. F.leaves.length) {
                if (F.leaves.length > 400 && uniform01(rng) > 400.0 / F.leaves.length) continue;
                foreach (m; F.allNeighbours(i)) if (F.leaves[m].level > F.leaves[i].level + 1) ++nFiner;
                if (F.allNeighbours(i) != sampledNeighbours(F, i, -1, -1, surface, at)) ++wrongAll;
                foreach (f; 0 .. 2 * dim) foreach (other; [-1, 0]) {
                    auto nb = F.faceNeighbours(i, f, other);
                    if (nb != sampledNeighbours(F, i, f, other, surface, at)) ++wrongFace;
                    if (F.faceOnRootBoundary(i, f)) nJoin += nb.length;
                }
            }
            check(wrongAll == 0 && wrongFace == 0 && (nJoin > 0) == (name != "3D, one root") && (nFiner == 0) == balanced,
                  format("%s, %s (%d leaves): %d neighbour lists and %d face lists differ", name,
                         balanced ? "2:1 balanced" : "unbalanced", F.leaves.length, wrongAll, wrongFace));
        }
    }
}

/// Boundary descriptions for test roots: slip walls, and full-face joins where given (root, face, other root, other face).
void giveBCs(Root[] roots, int dim, string[][] joins)
{
    foreach (r; roots) {
        r.blockJson = parseJSON("{}");
        foreach (f; 0 .. 2 * dim) r.blockJson["boundary_" ~ face_name[f]] = parseJSON(`{"type": "slip_wall"}`);
    }
    foreach (j; joins) {
        roots[j[0].to!int].blockJson["boundary_" ~ j[1]] = parseJSON(format(`{"type": "exchange_over_full_face",
            "pre_recon_action": [{"type": "full_face_copy", "other_block": %s, "other_face": "%s", "orientation": 0,
            "reorient_vector_quantities": false}]}`, j[2], j[3]));
    }
}

void testRunBlocks()
{
    import std.conv : to;
    writeln("Run blocks (merged groups of leaves) under the whole-face rule");
    auto rng = Random(7);
    Root[][string] cases;
    int[string] dimOf;
    cases["2D, one root"] = [rootOf(0, 2, 8, (s, t, u) => Vector3(s, t, 0.0))];
    giveBCs(cases["2D, one root"], 2, []);
    cases["2D, rotated join"] = twoRotatedRoots(8);
    giveBCs(cases["2D, rotated join"], 2, [["0", "east", "1", "north"], ["1", "north", "0", "east"]]);
    cases["3D, one root"] = [rootOf(0, 3, 4, (s, t, u) => Vector3(s, t, u))];
    giveBCs(cases["3D, one root"], 3, []);
    foreach (partial; [false, true]) foreach (name; cases.keys.sort) {
        auto roots = cases[name];
        immutable int dim = name.startsWith("2D") ? 2 : 3;
        size_t nLeaves, nMergedLeaves, nBad, nDeep;
        bool identityOk = true;
        foreach (trial; 0 .. 4) {
            auto F = new Forest(dim, 3, [2, 2, (dim == 3) ? 2 : 1], roots);
            F.setLeaves(F.levelZeroLeaves());
            refineAtRandom(F, 3, true, rng);
            auto id = chooseRunBlocks(F, 0);
            identityOk = identityOk && id.blocks.length == F.leaves.length;
            foreach (depth; [1, 2]) {
                auto lay = chooseRunBlocks(F, depth, partial);
                auto seen = new int[](F.leaves.length);
                foreach (b, B; lay.blocks) {
                    if (B.leaves.length != (cast(size_t) 1 << (dim * B.depth))) ++nBad;
                    if (B.depth > depth) ++nBad;
                    if (B.depth == 2) ++nDeep;
                    auto hi = B.hi(F);
                    foreach (d; 0 .. dim) if (B.nc[d] != F.bs[d] << B.depth) ++nBad;
                    foreach (li; B.leaves) {
                        ++seen[li];
                        const L = F.leaves[li];
                        if (lay.blockOf[li] != b || L.root != B.root || L.level != B.level) ++nBad;
                        foreach (d; 0 .. dim) if (F.leafLo(L)[d] < B.lo[d] || F.leafHi(L)[d] > hi[d]) ++nBad;
                    }
                    foreach (f; 0 .. 2 * dim) if (classifyFace(F, lay, b, f).kind == JoinKind.invalid) ++nBad;
                    if (B.leaves.length > 1 && depth == 1) nMergedLeaves += B.leaves.length;
                }
                foreach (c; seen) if (c != 1) ++nBad;
                if (depth == 1) nLeaves += F.leaves.length;
            }
        }
        // Unrefined: depth 2 merges each root's 4x4 (4x4x4 would need 8 cells a side) leaves into one block.
        if (dim == 2) {
            auto F0 = new Forest(dim, 3, [2, 2, 1], roots);
            F0.setLeaves(F0.levelZeroLeaves());
            auto lay0 = chooseRunBlocks(F0, 2, partial);
            bool ok0 = lay0.blocks.length == roots.length && lay0.blocks.all!(B => B.leaves.length == 16);
            foreach (b; 0 .. lay0.blocks.length) foreach (f; 0 .. 4) {
                auto bf = classifyFace(F0, lay0, b, f);
                if (bf.kind == JoinKind.invalid) ok0 = false;
                if (roots.length == 2 && bf.acrossRoots && bf.kind != JoinKind.physical
                    && !(bf.kind == JoinKind.same && bf.partners == [1 - b])) ok0 = false;
            }
            check(ok0, format("%s%s, unrefined: one block per root at depth 2 (%d blocks)", name,
                              partial ? ", partial same-level faces" : "", lay0.blocks.length));
        }
        check(nBad == 0 && identityOk && nMergedLeaves > 0,
              format("%s%s: every leaf in one whole box of its level, no face breaks the rule (%d problems); " ~
                     "%.0f%% of leaves merged at depth 1, %d blocks of depth 2", name,
                     partial ? ", partial same-level faces" : "", nBad,
                     100.0 * nMergedLeaves / nLeaves, nDeep));
    }
}

/// Löhner's estimator on 1D profiles (one index direction), the threshold map and the settings.
void testLohner()
{
    double one(double qL, double qC, double qR, double eps = 0.01) {
        double n2 = 0.0, d2 = 0.0;
        lohnerTerms(qL, qC, qR, fabs(qL) + 2.0 * fabs(qC) + fabs(qR), eps, n2, d2);
        return lohnerValue(n2, d2);
    }
    check(one(1.0, 2.0, 3.0) == 0.0 && one(5.0, 5.0, 5.0) == 0.0, "a linear or constant profile gives 0");
    immutable double jump = one(1.0, 1.0, 10.0);
    check(jump > 0.9 && jump <= 1.0, format("an isolated jump gives nearly 1 (%.3f)", jump));
    check(one(1.0, 1.0, 10.0, 0.0) == 1.0, "with no filter, an isolated jump gives exactly 1");
    // Never above 1, whatever the values and in any number of directions.
    auto rnd = Random(7);
    double worst = 0.0;
    foreach (t; 0 .. 20000) {
        double n2 = 0.0, d2 = 0.0;
        foreach (d; 0 .. 3) {
            immutable double a = uniform(-5.0, 5.0, rnd), b = uniform(-5.0, 5.0, rnd), c = uniform(-5.0, 5.0, rnd);
            lohnerTerms(a, b, c, fabs(a) + 2 * fabs(b) + fabs(c), 0.01, n2, d2);
        }
        worst = max(worst, lohnerValue(n2, d2));
    }
    check(worst <= 1.0, format("never above 1 (largest of 20000 random stencils %.4f)", worst));
    // A smooth profile, u = 2 + sin(x) near x = 1: the value falls as the cells shrink (it is a second
    // difference over first differences, about h |u''| / (2 |u'|)), so smooth regions stop refining.
    double[] es;
    foreach (n; [8, 16, 32, 64]) {
        immutable double h = 1.0 / n;
        es ~= one(2 + sin(1 - h), 2 + sin(1.0), 2 + sin(1 + h));
    }
    bool falls = true;
    foreach (i; 1 .. es.length) if (!(es[i] < 0.6 * es[i - 1])) falls = false;
    check(falls && es[0] < 0.2, format("on a smooth profile it falls with the cell size: %(%.4f %)", es));
    // The map onto the jump sensors' scale.
    AmrParams P;
    check(fabs(lohnerOnJumpScale(P.lohnerRefine, P) - P.fRefine) < 1e-15 &&
          fabs(lohnerOnJumpScale(P.lohnerCoarsen, P) - P.fCoarsen) < 1e-15 && lohnerOnJumpScale(0.0, P) >= 0.0,
          format("thresholds %g and %g map to f_refine %g and f_coarsen %g", P.lohnerRefine, P.lohnerCoarsen,
                 P.fRefine, P.fCoarsen));
    // Settings: a JSON round trip, and bad ones refused.
    AmrParams Q;
    Q.updateFromJSON(parseJSON(`{"sensor": "pressure_jump+lohner", "lohner": {"variables": ["rho", "tv"], "refine": 0.7}}`));
    AmrParams R;
    R.updateFromJSON(Q.toJSON());
    check(R.lohnerVariables == ["rho", "tv"] && R.lohnerRefine == 0.7 && R.lohnerCoarsen == 0.2 && R.lohnerFilter == 0.01
          && sensorNames(R.sensor) == ["pressure_jump", "lohner"], "Löhner settings survive the JSON round trip");
    bool refused(string js) {
        AmrParams X;
        try { X.updateFromJSON(parseJSON(js)); } catch (Exception) { return true; }
        return false;
    }
    check(refused(`{"lohner": {"variables": ["entropy"]}}`) && refused(`{"lohner": {"refine": 0.2, "coarsen": 0.5}}`)
          && refused(`{"lohner": {"variables": []}}`), "unknown variables and crossed thresholds are refused");
}

/// The Richardson sensor's threshold map, gate and settings.
void testRichardson()
{
    AmrParams P;
    immutable double t = P.richardsonTolerance;
    check(fabs(richardsonOnJumpScale(4.0 * t, P) - P.fRefine) < 1e-15 &&
          fabs(richardsonOnJumpScale(P.richardsonCoarsen * t, P) - P.fCoarsen) < 1e-15 && richardsonOnJumpScale(0.0, P) >= 0.0,
          format("2^order and coarsen times the tolerance map to f_refine %g and f_coarsen %g", P.fRefine, P.fCoarsen));
    // An error that falls 2^order-fold per level settles: whatever the base error, refining stops at one level,
    // and that level is neither refined nor coarsened again.
    bool settles = true;
    foreach (n; 0 .. 200) {
        double e = t * pow(10.0, -2.0 + 0.04 * n); // the base mesh's shadow estimate
        int level = 0;
        while (richardsonOnJumpScale(e, P) > P.fRefine && level < 60) { e /= 4.0; ++level; }
        if (level > 0 && richardsonOnJumpScale(e, P) < P.fCoarsen) settles = false;
    }
    check(settles, "a leaf refined until its error is below the tolerance is not coarsened again");
    // Gated: the jump of a smooth gradient halves per level. The leaf stops where either value is small enough, and
    // is not coarsened again there; without a jump above the gate no error refines it.
    P.richardsonGate = 0.02;
    double gated(double e, double g) { return fmin(richardsonOnJumpScale(e, P), gateOnJumpScale(g, P)); }
    settles = true;
    foreach (n; 0 .. 100) foreach (m; 0 .. 40) {
        double e = t * pow(10.0, -2.0 + 0.08 * n), g = P.richardsonGate * pow(10.0, -1.0 + 0.07 * m);
        int level = 0;
        while (gated(e, g) > P.fRefine && level < 60) { e /= 4.0; g /= 2.0; ++level; }
        if (level > 0 && gated(e, g) < P.fCoarsen) settles = false;
    }
    check(settles && fabs(gateOnJumpScale(P.richardsonGate, P) - P.fRefine) < 1e-15 && gated(1.0, 0.019) < P.fRefine,
          "a gated leaf settles too, and no error refines it below the gate");
    AmrParams Q, R;
    Q.updateFromJSON(parseJSON(`{"sensor": "pressure_jump+richardson", "richardson": {"tolerance": 1e-5, "order": 1, "gate": 0.03}}`));
    R.updateFromJSON(Q.toJSON());
    check(R.richardsonTolerance == 1e-5 && R.richardsonCoarsen == 0.5 && R.richardsonOrder == 1.0 && R.richardsonGate == 0.03
          && sensorNames(R.sensor) == ["pressure_jump", "richardson"], "Richardson settings survive the JSON round trip");
    bool refused(string js) {
        AmrParams X;
        try { X.updateFromJSON(parseJSON(js)); } catch (Exception) { return true; }
        return false;
    }
    check(refused(`{"richardson": {"tolerance": 0}}`) && refused(`{"richardson": {"coarsen": 4}}`) && refused(`{"richardson": {"gate": -1}}`)
          && !refused(`{"richardson": {"coarsen": 3.9}}`), "a zero tolerance and crossed thresholds are refused");
}

/// The initial state at the refined levels (startstate.d): each child takes its own part of the box that prep wrote.
void testStartStates()
{
    import std.file, std.path, std.process : thisProcessID;
    writeln("Start states:");
    auto sim = buildPath(tempDir(), format("amr-test-start-%d", thisProcessID));
    scope(exit) if (exists(sim)) rmdirRecurse(sim);
    foreach (dim; 2 .. 4) {
        if (exists(sim)) rmdirRecurse(sim);
        auto r = new Root();
        r.id = 0;
        r.nc = [8, 12, (dim == 3) ? 8 : 1];
        r.grid = new StructuredGrid(9, 13, (dim == 3) ? 9 : 1, "box");
        foreach (k; 0 .. r.grid.nkv) foreach (j; 0 .. 13) foreach (i; 0 .. 9) {
            r.grid.vertices[r.grid.single_index(i, j, k)] = Vector3(i, j, k);
        }
        int[3] bs = [4, 4, (dim == 3) ? 4 : 1];
        auto F = new Forest(dim, 2, bs, [r]);
        string[] vars = ["pos.x", "pos.y"] ~ ((dim == 3) ? ["pos.z"] : []) ~ ["vol", "rho", "p"];
        // The children of level-1 leaf (3, 4, 1): a box of 8 cells a side at level 2; rho says where each cell is.
        immutable long[3] parent = [3, 4, (dim == 3) ? 1 : 0];
        immutable int nk = (dim == 3) ? 8 : 1;
        auto box = new double[][](vars.length, 64 * nk);
        foreach (row; box) row[] = -1.0; // the geometry must come from the grid
        double mark(double x, double y, double z) { return 1.0 + x + 100.0 * y + 1.0e4 * z; }
        foreach (k; 0 .. nk) foreach (j; 0 .. 8) foreach (i; 0 .. 8) {
            box[$ - 2][i + 8 * (j + 8 * k)] = mark(3 * 2 + (i + 0.5) / 4, 4 * 2 + (j + 0.5) / 4, (dim == 3) ? 2 + (k + 0.5) / 4 : 0.0);
        }
        auto dir = buildPath(sim, "amr", "start", "root-0000");
        mkdirRecurse(dir);
        mkdirRecurse(buildPath(sim, "snapshots"));
        std.file.write(buildPath(sim, "snapshots", "fluid.metadata"), "variables:\n" ~ vars.map!(v => " - " ~ v ~ "\n").join());
        std.file.write(buildPath(dir, "boxes.json"), format(`{"block_size": %s, "boxes": [[1, %d, %d, %d]]}`, bs, parent[0], parent[1], parent[2]));
        writeFluidFile(buildPath(dir, "box-000000"), "rawbinary", box);
        auto S = new StartStates(sim, "rawbinary", vars, F);
        auto vi = VarIndex(vars);
        bool right = S.length == 1;
        foreach (c; 0 .. (dim == 3) ? 8 : 4) {
            Leaf L = Leaf(0, 2, [2 * parent[0] + c % 2, 2 * parent[1] + (c / 2) % 2, 2 * parent[2] + c / 4]);
            auto d = S.leaf(F, L, makeLeafGrid(F, L, 3, "leaf"), vi, false, false);
            if (d is null) { right = false; continue; }
            foreach (i; 0 .. F.cellsPerLeaf()) {
                immutable double z = (dim == 3) ? d[vi.pos[2]][i] : 0.0;
                if (fabs(d[vi.rho][i] - mark(d[vi.pos[0]][i], d[vi.pos[1]][i], z)) > 1e-9) right = false;
                if (fabs(d[vi.vol][i] - pow(0.25, dim)) > 1e-12) right = false;
            }
        }
        Leaf other = Leaf(0, 2, [0, 0, 0]), coarse = Leaf(0, 0, [0, 0, 0]);
        right = right && S.leaf(F, other, makeLeafGrid(F, other, 3, "leaf"), vi, false, false) is null
            && S.leaf(F, coarse, makeLeafGrid(F, coarse, 3, "leaf"), vi, false, false) is null;
        check(right, format("%dD: every child finds its own cells, and no other leaf finds any", dim));
        bool refused = false;
        bs[0] = 8; bs[1] = 4;
        try { new StartStates(sim, "rawbinary", vars, new Forest(dim, 2, bs, [r])); } catch (Exception) { refused = true; }
        check(refused, format("%dD: states for another block_size are refused", dim));
    }
}

/// The three blocks of an octant of a spherical shell, 1 <= r <= 2 (tests/curved-3d/grid.lua), with n^3 cells each
/// and their faces' offsets at 2^snapLevel points per cell, as loadSnapData3D makes them (snapLevel < 0: unsnapped).
Root[] shellRoots(int n, int snapLevel)
{
    Root[] roots;
    foreach (id; 0 .. 3) {
        Vector3 at(double r, double s, double t)
        {
            immutable double a = tan(s * PI / 4), b = tan(t * PI / 4), h = (1.0 + r) / sqrt(1.0 + a * a + b * b);
            double[3] x; x[id] = h; x[(id + 1) % 3] = h * a; x[(id + 2) % 3] = h * b;
            return Vector3(x[0], x[1], x[2]);
        }
        auto root = rootOf(id, 3, n, (s, t, u) => at(s, t, u));
        if (snapLevel >= 0) {
            immutable int m = n << snapLevel;
            foreach (f; 0 .. 6) {
                foreach (jb; 0 .. m + 1) foreach (ja; 0 .. m + 1) {
                    double[3] q;
                    immutable int d = f / 2, a = (d == 0) ? 1 : 0, b = (d == 2) ? 1 : 2;
                    q[d] = f % 2; q[a] = cast(double) ja / m; q[b] = cast(double) jb / m;
                    double[3] fi = q; fi[] *= n;
                    auto p = evalIndexSpace(root.grid, fi, 3), x = at(q[0], q[1], q[2]);
                    root.faceOffset[f] ~= Vector3(x.x.re - p.x.re, x.y.re - p.y.re, x.z.re - p.z.re);
                }
            }
            root.snapLevel = snapLevel;
        }
        roots ~= root;
    }
    giveBCs(roots, 3, [["0", "north", "1", "top"], ["1", "top", "0", "north"], ["0", "top", "2", "north"],
                       ["2", "north", "0", "top"], ["1", "north", "2", "top"], ["2", "top", "1", "north"]]);
    return roots;
}

/// 3D curved blocks: snapped walls, and coarse cells closed around the vertices of finer leaves.
void testCurved3D()
{
    writeln("3D curved blocks: snapping, hanging vertices and closed cells");
    double radius(Vector3 p) { return sqrt(p.x.re ^^ 2 + p.y.re ^^ 2 + p.z.re ^^ 2); }
    double[2] off = 0.0; // the walls' largest distance from the sphere, without and with snapping
    foreach (w, level; [-1, 2]) foreach (r; shellRoots(4, level)) {
        foreach (b; 0 .. 17) foreach (a; 0 .. 17) foreach (side; 0 .. 2) {
            auto p = placeOnRoot(r, 3, [side * 4.0, a / 4.0, b / 4.0], 3);
            off[w] = max(off[w], fabs(radius(p) - 1.0 - side));
        }
    }
    check(off[1] < 1.0e-14 && off[0] > 1.0e-6,
          format("wall vertices on the sphere to %.1e with snapping (%.1e without)", off[1], off[0]));
    auto roots = shellRoots(4, 2);
    auto inside = placeOnRoot(roots[0], 3, [2.0, 1.5, 2.25], 3);
    check(fabs(radius(inside) - 1.5) < 1.0e-4, format("a vertex inside moves smoothly (r = %.6f)", radius(inside)));

    auto rng = Random(11);
    size_t nEdges, nWrong, nJoinFaces, nAlong;
    double worstJoin = 0.0, worstCell = 0.0, worstStraight = 0.0;
    foreach (trial; 0 .. 3) {
        auto F = new Forest(3, 2, [2, 2, 2], roots);
        F.setLeaves(F.levelZeroLeaves());
        refineAtRandom(F, 2, true, rng);
        // All vertices of the leaves, by level.
        Vector3[][3] vertices;
        foreach (L; F.leaves) foreach (v; makeLeafGrid(F, L, 3, "leaf").vertices) vertices[L.level] ~= v;
        foreach (depth; [0, 1]) foreach (B; chooseRunBlocks(F, depth, true).blocks) {
            if (B.level == 2) continue;
            auto edges = hangingEdges(F, B);
            Vector3[int[4]] middle;
            foreach (e; edges) middle[[e.dir, e.v[0], e.v[1], e.v[2]]] = placeOnRoot(roots[B.root], 3, e.mid, 3);
            auto g = makeBlockGrid(F, B, 3, "block");
            Vector3 vtx(const int[3] v) { return Vector3(g.vertices[g.single_index(v[0], v[1], v[2])]); }
            // Against a search of the finer leaves' vertices by place.
            foreach (dir; 0 .. 3) foreach (k; 0 .. B.nc[2] + 1) foreach (j; 0 .. B.nc[1] + 1) foreach (i; 0 .. B.nc[0] + 1) {
                int[3] v = [i, j, k];
                if (v[dir] == B.nc[dir]) continue;
                double[3] f;
                foreach (d; 0 .. 3) f[d] = (B.lo[d] + (v[d] + (d == dir ? 0.5 : 0.0)) * F.cellSize(B.level)) / F.fcuPerBaseCell();
                auto m = placeOnRoot(roots[B.root], 3, f, 3);
                immutable bool hanging = vertices[B.level + 1].any!(p => distance_between(p, m).re < 1.0e-10);
                ++nEdges;
                if (hanging != ((cast(int[4]) [dir, i, j, k]) in middle ? true : false)) ++nWrong;
            }
            // The vector area of a face (its normal along +d), straight and bent, from its lowest vertex.
            void areas(int d, const int[3] v, out double[3] straight, out double[3] bent)
            {
                immutable int a = (d + 1) % 3, b = (d + 2) % 3;
                int[3][4] c = v;
                c[1][a] += 1; c[2][a] += 1; c[2][b] += 1; c[3][b] += 1;
                auto p = vtx(c[2]) - vtx(c[0]), q = vtx(c[3]) - vtx(c[1]);
                auto s = cross(p, q);
                straight = [0.5 * s.x.re, 0.5 * s.y.re, 0.5 * s.z.re];
                bent = straight;
                foreach (n; 0 .. 4) {
                    immutable int along = (n % 2 == 0) ? a : b;
                    auto lo = (n < 2) ? c[n] : c[(n + 1) % 4];
                    auto h = (cast(int[4]) [along, lo[0], lo[1], lo[2]]) in middle;
                    if (h is null) continue;
                    auto t = bentEdgeArea(vtx(c[n]), *h, vtx(c[(n + 1) % 4]));
                    bent[0] += t.x.re; bent[1] += t.y.re; bent[2] += t.z.re;
                }
            }
            double norm(const double[3] x) { return sqrt(x[0] ^^ 2 + x[1] ^^ 2 + x[2] ^^ 2); }
            foreach (k; 0 .. B.nc[2]) foreach (j; 0 .. B.nc[1]) foreach (i; 0 .. B.nc[0]) {
                double[3] sum = 0.0;
                bool touched = false, joined = false;
                double scale = 0.0;
                foreach (d; 0 .. 3) foreach (side; 0 .. 2) {
                    int[3] v = [i, j, k];
                    v[d] += side;
                    double[3] s, t;
                    areas(d, v, s, t);
                    scale = max(scale, norm(s));
                    if (s != t) touched = true;
                    immutable double sign = side ? 1.0 : -1.0;
                    // Under a finer leaf: the sum of the four fine faces that replace it (amr_reflux).
                    if (v[d] == 0 || v[d] == B.nc[d]) {
                        immutable int a = (d + 1) % 3, b = (d + 2) % 3;
                        size_t li = B.leaves.find!(l => iota(3).all!(q => F.leafLo(F.leaves[l])[q] <= B.lo[q] + [i, j, k][q] * F.cellSize(B.level)
                            && F.leafHi(F.leaves[l])[q] > B.lo[q] + [i, j, k][q] * F.cellSize(B.level)))[0];
                        auto nb = F.faceNeighbours(li, 2 * d + side);
                        if (nb.length > 0 && F.leaves[nb[0]].level > B.level) {
                            double[3] fine = 0.0;
                            foreach (y; 0 .. 2) foreach (x; 0 .. 2) {
                                Vector3 at(double da, double db) {
                                    double[3] f;
                                    double[3] w = [v[0], v[1], v[2]];
                                    w[a] += 0.5 * (x + da); w[b] += 0.5 * (y + db);
                                    foreach (q; 0 .. 3) f[q] = (B.lo[q] + w[q] * F.cellSize(B.level)) / F.fcuPerBaseCell();
                                    return placeOnRoot(roots[B.root], 3, f, 3);
                                }
                                auto c = cross(at(1, 1) - at(0, 0), at(0, 1) - at(1, 0));
                                fine[0] += 0.5 * c.x.re; fine[1] += 0.5 * c.y.re; fine[2] += 0.5 * c.z.re;
                            }
                            double[3] e = fine[] - t[], e0 = fine[] - s[];
                            worstJoin = max(worstJoin, norm(e) / norm(s));
                            worstStraight = max(worstStraight, norm(e0) / norm(s));
                            t = fine;
                            ++nJoinFaces;
                            joined = true;
                        }
                    }
                    foreach (q; 0 .. 3) sum[q] += sign * t[q];
                }
                if (touched && !joined) ++nAlong;
                worstCell = max(worstCell, norm(sum) / scale);
            }
        }
    }
    check(nWrong == 0 && nEdges > 10_000, format("hanging edges as found by place (%d edges, %d wrong)", nEdges, nWrong));
    check(worstJoin < 1.0e-13 && nJoinFaces > 100,
          format("bent coarse faces have the vector area of the fine ones (%d faces, off by %.1e; straight ones by %.1e)",
                 nJoinFaces, worstJoin, worstStraight));
    check(worstCell < 1.0e-13 && nAlong > 10,
          format("every coarse cell is closed (to %.1e; %d touch a finer leaf along an edge only)", worstCell, nAlong));
}

int main()
{
    testLagrange();
    testForest();
    testNeighbourSearch();
    testConserveGroup();
    testDeepCopy();
    testPartition();
    testFeatureBuffer();
    testRunBlocks();
    testLohner();
    testRichardson();
    testStartStates();
    testCurved3D();
    if (failures > 0) {
        writefln("%d test(s) failed", failures);
        return 1;
    }
    writeln("All tests passed.");
    return 0;
}

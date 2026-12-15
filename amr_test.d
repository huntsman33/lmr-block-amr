/**
 * amr_test.d: unit tests for the forest, index-space interpolation, the
 * conservative transfer correction and the JSON copy.
 * Build and run with `make test` in src/lmr/amr.
 */

module lmr.amr.amr_test;

import std.algorithm;
import std.array;
import std.format;
import std.math;
import std.stdio;

import geom;
import nm.number;

import std.json;

import lmr.amr.gridinterp;
import lmr.amr.forest;
import lmr.amr.simfiles : deepCopy;
import lmr.amr.transfer;
import lmr.amr.adapt : AmrParams, chooseLeavesFromSensor, allNeighbourLists, carryNeighbours, leafCost, leafCosts, partitionBlocks;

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

int main()
{
    testLagrange();
    testForest();
    testConserveGroup();
    testDeepCopy();
    testPartition();
    testFeatureBuffer();
    if (failures > 0) {
        writefln("%d test(s) failed", failures);
        return 1;
    }
    writeln("All tests passed.");
    return 0;
}

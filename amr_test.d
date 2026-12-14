/**
 * amr_test.d: unit tests for the forest and index-space interpolation.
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

import lmr.amr.gridinterp;
import lmr.amr.forest;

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
}

int main()
{
    testLagrange();
    testForest();
    if (failures > 0) {
        writefln("%d test(s) failed", failures);
        return 1;
    }
    writeln("All tests passed.");
    return 0;
}

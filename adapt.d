/**
 * adapt.d: the adaptation core shared by lmr-amr (offline) and the lmr runtime
 * (in-loop regrid): parameters, the choice of the new leaf set, child grids,
 * and the boundary conditions of leaf faces. Builds on geom, nm and the forest
 * and transfer modules only, so it compiles into both programs.
 */

module lmr.amr.adapt;

import std.algorithm;
import std.array;
import std.conv;
import std.format;
import std.json;
import std.math;
import std.stdio;
import std.string;

import geom;
import nm.number;

import lmr.amr.forest;
import lmr.amr.gridinterp;
import lmr.amr.simfiles;
import lmr.amr.transfer;

/// The sensors named in config.amr.sensor, e.g. "pressure_jump+velocity_jump": a cell's value is the
/// largest of theirs, against the same thresholds.
string[] sensorNames(string spec)
{
    auto names = spec.split("+").map!(s => s.strip).array;
    foreach (n; names) {
        if (n != "pressure_jump" && n != "density_jump" && n != "velocity_jump") {
            throw new Exception(format("config.amr.sensor: '%s' is not a sensor (pressure_jump, density_jump, " ~
                                       "velocity_jump, or several joined by '+').", n));
        }
    }
    return names;
}

struct AmrParams {
    int maxLevel = 2;
    int[3] blockSize = [16, 16, 16];
    string sensor = "pressure_jump"; // or several joined by "+" (sensorNames)
    double fRefine = 0.1;
    double fCoarsen = 0.05;
    int bufferBlocks = 1;
    string[] protectPatches;
    long maxBlocks = 100_000;
    int gridOrder = 3;
    string transfer = "linear";
    string joins = "conservative";
    int regridInterval = 10; // steps between in-loop regrids (transient runs); 0: none
    // Steady (Newton-Krylov) runs: adaptation cycles in the loop (0: adapt offline with lmr-amr).
    // A cycle regrids once the solution has converged on the current mesh (the stopping
    // criteria), or earlier, when the relative residual has fallen by steadyDrop since the
    // last regrid (0: only on convergence).
    int steadyCycles = 0;
    double steadyDrop = 0.0;
    // Transient runs: Berger-Oliger subcycling (hook H8). Level L steps 2^L times per
    // coarse step, with the time step of its own cells; regrid_interval then counts
    // steps of the finest level.
    bool subcycle = false;
    // Load balance under MPI: leaves are spread over the ranks by cost (balance.enabled),
    // in cell equivalents: cells, plus per prolonged ghost cell, restricted ghost cell
    // and refluxed face (measured on the forward step: 0.12, 0.22 and 0.17); else by count.
    bool balanceCost = true;
    // With subcycling, time groups step one after another: spread each over the ranks by itself.
    bool balanceGroups = true;
    double costProlongGhost = 0.12, costRestrictGhost = 0.22, costRefluxFace = 0.17;

    void updateFromJSON(JSONValue j)
    {
        if ("max_level" in j) maxLevel = to!int(j["max_level"].integer);
        if ("block_size" in j) {
            auto a = j["block_size"].array;
            foreach (d; 0 .. min(3, a.length)) blockSize[d] = to!int(a[d].integer);
        }
        if ("sensor" in j) sensor = j["sensor"].str;
        if ("f_refine" in j) fRefine = jsonDouble(j["f_refine"]);
        if ("f_coarsen" in j) fCoarsen = jsonDouble(j["f_coarsen"]);
        if ("buffer_blocks" in j) bufferBlocks = to!int(j["buffer_blocks"].integer);
        if ("protect_patches" in j) protectPatches = j["protect_patches"].array.map!(v => v.str).array;
        if ("max_blocks" in j) maxBlocks = j["max_blocks"].integer;
        if ("grid_order" in j) gridOrder = to!int(j["grid_order"].integer);
        if ("transfer" in j) transfer = j["transfer"].str;
        if ("joins" in j) joins = j["joins"].str;
        if ("regrid_interval" in j) regridInterval = to!int(j["regrid_interval"].integer);
        if ("steady_cycles" in j) steadyCycles = to!int(j["steady_cycles"].integer);
        if ("steady_drop" in j) steadyDrop = jsonDouble(j["steady_drop"]);
        if ("subcycle" in j) subcycle = j["subcycle"].type == JSONType.true_;
        if ("balance" in j && j["balance"].type == JSONType.object) {
            auto b = j["balance"];
            if ("enabled" in b) balanceCost = b["enabled"].type == JSONType.true_;
            if ("by_group" in b) balanceGroups = b["by_group"].type == JSONType.true_;
            if ("prolong_ghost" in b) costProlongGhost = jsonDouble(b["prolong_ghost"]);
            if ("restrict_ghost" in b) costRestrictGhost = jsonDouble(b["restrict_ghost"]);
            if ("reflux_face" in b) costRefluxFace = jsonDouble(b["reflux_face"]);
        }
    }

    JSONValue toJSON() const
    {
        JSONValue j = parseJSON("{}");
        j["max_level"] = maxLevel;
        j["block_size"] = blockSize.dup;
        j["sensor"] = sensor;
        j["f_refine"] = fRefine;
        j["f_coarsen"] = fCoarsen;
        j["buffer_blocks"] = bufferBlocks;
        j["protect_patches"] = protectPatches.dup;
        j["max_blocks"] = maxBlocks;
        j["grid_order"] = gridOrder;
        j["transfer"] = transfer;
        j["joins"] = joins;
        j["regrid_interval"] = regridInterval;
        j["steady_cycles"] = steadyCycles;
        j["steady_drop"] = steadyDrop;
        j["subcycle"] = subcycle;
        JSONValue b = parseJSON("{}");
        b["enabled"] = balanceCost;
        b["by_group"] = balanceGroups;
        b["prolong_ghost"] = costProlongGhost;
        b["restrict_ghost"] = costRestrictGhost;
        b["reflux_face"] = costRefluxFace;
        j["balance"] = b;
        return j;
    }
}

double jsonDouble(JSONValue v)
{
    if (v.type == JSONType.float_) return v.floating;
    if (v.type == JSONType.integer) return to!double(v.integer);
    if (v.type == JSONType.uinteger) return to!double(v.uinteger);
    throw new Exception("Expected a number in JSON, got " ~ v.toString());
}


bool bcMatchesPatch(JSONValue bc, string pattern)
{
    immutable string type = bc["type"].str;
    immutable string group = ("group" in bc) ? bc["group"].str : "";
    if (pattern == group || pattern == type) return true;
    if (pattern == "wall") {
        return type.startsWith("wall") ||
            (("is_wall_with_viscous_effects" in bc) && bc["is_wall_with_viscous_effects"].boolean);
    }
    return false;
}

bool leafIsProtected(const Forest F, size_t li, const AmrParams P)
{
    if (P.protectPatches.length == 0) return false;
    auto r = F.roots[F.leaves[li].root];
    foreach (f; 0 .. 2 * F.dim) {
        if (!F.faceOnRootBoundary(li, f)) continue;
        auto bc = r.blockJson["boundary_" ~ face_name[f]];
        foreach (pat; P.protectPatches) if (bcMatchesPatch(bc, pat)) return true;
    }
    return false;
}


void reportLevels(const Forest F)
{
    long[] perLevel; perLevel.length = F.maxLevel + 1;
    foreach (L; F.leaves) ++perLevel[L.level];
    immutable size_t cpl = F.cellsPerLeaf();
    long uniform = 0;
    foreach (r; F.roots) {
        long c = 1;
        foreach (d; 0 .. F.dim) c *= r.nc[d];
        uniform += c << (F.dim * F.maxLevel);
    }
    immutable long total = F.leaves.length * cpl;
    foreach (l, c; perLevel) {
        // Fraction of the domain's index space at this level.
        double frac = 0.0;
        long base = 0;
        foreach (r; F.roots) { long cc = 1; foreach (d; 0 .. F.dim) cc *= r.nc[d]; base += cc; }
        frac = cast(double)(c * cpl) / cast(double)(base << (F.dim * l));
        writefln("    level %d: %5d blocks, %8d cells, %5.1f%% of the domain", l, c, c * cpl, 100.0 * frac);
    }
    writefln("    total %d cells; uniform at the finest level would be %d (%.1fx)", total, uniform,
             cast(double) uniform / total);
}

StructuredGrid makeLeafGrid(const Forest F, const Leaf L, int order, string label)
{
    auto lo = F.leafLo(L);
    immutable long cs = F.cellSize(L.level);
    immutable size_t niv = F.bs[0] + 1, njv = F.bs[1] + 1, nkv = (F.dim == 3) ? F.bs[2] + 1 : 1;
    auto g = new StructuredGrid(niv, njv, nkv, label);
    auto root = F.roots[L.root];
    immutable double scale = 1.0 / F.fcuPerBaseCell();
    foreach (k; 0 .. nkv) {
        foreach (j; 0 .. njv) {
            foreach (i; 0 .. niv) {
                double[3] f = 0.0;
                f[0] = (lo[0] + cast(long) i * cs) * scale;
                f[1] = (lo[1] + cast(long) j * cs) * scale;
                if (F.dim == 3) f[2] = (lo[2] + cast(long) k * cs) * scale;
                auto p = evalIndexSpace(root.grid, f, order);
                if (root.snapLevel >= 0 && F.dim == 2) {
                    auto d = snapCorrection(root.grid, root.edge, root.snapLevel, f[0], f[1], order);
                    p = Vector3(p.x.re + d.x.re, p.y.re + d.y.re, p.z.re + d.z.re);
                }
                g.vertices[g.single_index(i, j, k)] = p;
            }
        }
    }
    return g;
}

// --- Boundary conditions for leaf faces ---

struct BCTemplates {
    JSONValue fullFace;
    JSONValue mapped;
}

/// Full-face exchange BC: an existing one from the base if there is one (so any
/// prep-specific actions are kept), else the form prep writes for 2D/3D inviscid runs.
BCTemplates findFullFaceTemplate(Root[] roots, int dim)
{
    BCTemplates t;
    bool found = false;
    foreach (r; roots) {
        foreach (f; 0 .. 2 * dim) {
            auto bc = r.blockJson["boundary_" ~ face_name[f]];
            if (bc["type"].str == "exchange_over_full_face") { t.fullFace = deepCopy(bc); found = true; break; }
        }
        if (found) break;
    }
    if (!found) {
        t.fullFace = parseJSON(`{"label": "", "type": "exchange_over_full_face", "group": "",
            "is_wall_with_viscous_effects": false, "ghost_cell_data_available": true,
            "convective_flux_computed_in_bc": false, "is_design_surface": false, "num_cntrl_pts": 0,
            "field_bc": {"name": "unspecified"},
            "pre_recon_action": [{"type": "full_face_copy", "other_block": -1, "other_face": "none",
                "orientation": 0, "reorient_vector_quantities": false,
                "Rmatrix": [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]}],
            "post_conv_flux_action": [],
            "pre_spatial_deriv_action_at_bndry_faces": [{"type": "update_thermo_trans_coeffs", "thermo_update": "global"}],
            "pre_spatial_deriv_action_at_bndry_cells": [],
            "post_diff_flux_action": []}`);
    }
    // As ExchangeBC_MappedCell:new{} writes it (bc.lua), with the mapping found by search.
    t.mapped = parseJSON(`{"label": "", "type": "exchange_using_mapped_cells", "group": "",
        "is_wall_with_viscous_effects": false, "ghost_cell_data_available": true,
        "convective_flux_computed_in_bc": false, "is_design_surface": false, "num_cntrl_pts": 0,
        "field_bc": {"name": "unspecified"},
        "pre_recon_action": [{"type": "mapped_cell_copy", "cell_mapping_from_file": false,
            "filename": "lmrsim/mapped-cells", "symmetric_mapping": false, "transform_position": false,
            "c0": [0.0, 0.0, 0.0], "n": [0.0, 0.0, 1.0], "alpha": 0.0, "delta": [0.0, 0.0, 0.0],
            "list_mapped_cells": false, "reorient_vector_quantities": false,
            "Rmatrix": [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]}],
        "post_conv_flux_action": [],
        "pre_spatial_deriv_action_at_bndry_faces": [{"type": "update_thermo_trans_coeffs", "thermo_update": "global"}],
        "pre_spatial_deriv_action_at_bndry_cells": [],
        "post_diff_flux_action": []}`);
    return t;
}

JSONValue leafFaceBC(const Forest F, size_t b, int f, const BCTemplates t, bool conservative,
                     ref size_t nFullFace, ref size_t nMapped, ref size_t nPhysical, ref JSONValue[] connections)
{
    const L = F.leaves[b];
    auto root = F.roots[L.root];
    size_t[] nb;
    JSONValue rootBC;
    bool acrossRoots = false;
    if (F.faceOnRootBoundary(b, f)) {
        rootBC = root.blockJson["boundary_" ~ face_name[f]];
        if (rootBC["type"].str != "exchange_over_full_face") {
            ++nPhysical;
            return deepCopy(rootBC);
        }
        auto gce = rootBC["pre_recon_action"].array[0];
        if (gce["reorient_vector_quantities"].boolean) {
            throw new Exception(format("Base block %d face %s rotates vectors (periodic?); not supported in Stage A.",
                                       root.id, face_name[f]));
        }
        immutable int otherRoot = to!int(gce["other_block"].integer);
        nb = F.faceNeighbours(b, f, otherRoot);
        acrossRoots = true;
    } else {
        nb = F.faceNeighbours(b, f, -1);
    }
    if (nb.length == 0) {
        throw new Exception(format("Leaf %d face %s has no neighbour (block connection without matching vertices?)",
                                   b, face_name[f]));
    }
    immutable size_t nFine = 1 << (F.dim - 1);
    if (nb.length == 1 && F.leaves[nb[0]].level == L.level) {
        ++nFullFace;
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
        a[0]["other_block"] = cast(long) nb[0];
        bc["pre_recon_action"] = a;
        if (b < nb[0]) {
            JSONValue c = parseJSON("{}");
            c["idA"] = cast(long) b; c["faceA"] = face_name[f]; c["idB"] = cast(long) nb[0]; c["faceB"] = otherFace;
            c["orientation"] = orientation;
            c["reorient_vector_quantities"] = false;
            c["RmatrixA"] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
            c["RmatrixB"] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
            connections ~= c;
        }
        return bc;
    }
    bool coarser = (nb.length == 1 && F.leaves[nb[0]].level == L.level - 1);
    bool finer = (nb.length == nFine) && nb.all!(n => F.leaves[n].level == L.level + 1);
    if (coarser || finer) {
        ++nMapped;
        auto bc = deepCopy(t.mapped);
        if (!conservative) return bc;
        // The face of each neighbour that touches this one: the opposite face within a
        // root, the base connection's other face across roots.
        immutable string otherFace = acrossRoots ? rootBC["pre_recon_action"].array[0]["other_face"].str
                                                 : face_name[f ^ 1];
        JSONValue gce = parseJSON("{}");
        if (coarser) {
            gce["type"] = "amr_prolong";
            gce["other_block"] = cast(long) nb[0];
            gce["other_face"] = otherFace;
        } else {
            JSONValue[] ids, faces;
            foreach (n; nb) { ids ~= JSONValue(cast(long) n); faces ~= JSONValue(otherFace); }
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
    throw new Exception(format("Leaf %d (level %d) face %s has an unbalanced neighbour set: %s",
                               b, L.level, face_name[f], nb.map!(n => F.leaves[n].level).array));
}


/// The new leaf set, and how it was reached.
struct LeafChoice {
    Leaf[] leaves;
    size_t nflagged, nbuffer, nbalance, nprotected, nrefined, ncoarsened;
}

/**
 * Choose the new leaf set from the sensor on the old solution: flag leaves
 * above f_refine (unless protected), grow the flags by buffer rings, enforce
 * 2:1 balance, then coarsen complete families below f_coarsen where balance
 * allows. F.leaves is the current leaf set (the level-0 tiling of the roots
 * before the first adaptation).
 */
LeafChoice chooseLeaves(Forest F, OldSolution sol, const AmrParams P)
{
    auto smax = new double[](F.leaves.length);
    foreach (i, L; F.leaves) smax[i] = leafSensorMax(F, sol, L);
    return chooseLeavesFromSensor(F, smax, P);
}

/**
 * The new leaf set from the largest sensor value on each current leaf. nbrs, if
 * given, are the current leaves' neighbour lists (F.allNeighbours), e.g. carried
 * over from the previous adaptation by carryNeighbours.
 */
LeafChoice chooseLeavesFromSensor(Forest F, const double[] smax, const AmrParams P, const(size_t[])[] nbrsIn = null)
{
    LeafChoice c;
    immutable size_t n = F.leaves.length;
    const(size_t[])[] nbrs;
    if (nbrsIn !is null) {
        if (nbrsIn.length != n) throw new Exception("chooseLeavesFromSensor: neighbour lists do not match the leaves.");
        nbrs = nbrsIn;
    } else {
        nbrs = allNeighbourLists(F);
    }
    auto prot = new bool[](n);
    foreach (i; 0 .. n) prot[i] = leafIsProtected(F, i, P);
    auto target = new int[](n);
    auto flag = new bool[](n);
    // Leaves above f_refine, at any level, are features: those below max_level are refined,
    // and every one of them is the source of the buffer rings. A feature already at
    // max_level must still keep its neighbours refined, or they are coarsened (their own
    // sensor is low), the feature reaches coarser leaves, and the mesh flip-flops.
    auto source = new bool[](n);
    foreach (i, L; F.leaves) {
        target[i] = L.level;
        if (smax[i] <= P.fRefine) continue;
        source[i] = true;
        if (L.level < P.maxLevel) {
            if (prot[i]) { ++c.nprotected; continue; }
            flag[i] = true;
            ++c.nflagged;
        }
    }
    // Buffer rings: a neighbour no finer than its source is refined (below max_level) and
    // kept from coarsening; it is a source for the next ring.
    auto keep = source.dup;
    foreach (ring; 0 .. P.bufferBlocks) {
        auto grow = flag.dup;
        auto next = source.dup;
        foreach (i; 0 .. n) {
            if (!source[i]) continue;
            foreach (nb; nbrs[i]) {
                if (F.leaves[nb].level > F.leaves[i].level) continue;
                keep[nb] = true;
                next[nb] = true;
                if (F.leaves[nb].level < P.maxLevel && !prot[nb]) grow[nb] = true;
            }
        }
        flag = grow;
        source = next;
    }
    c.nbuffer = flag.count(true) - c.nflagged;
    foreach (i; 0 .. n) if (flag[i]) target[i] = F.leaves[i].level + 1;
    auto beforeBalance = target.dup;
    balanceTargets(F, target, nbrs);
    foreach (i; 0 .. n) if (target[i] != beforeBalance[i]) ++c.nbalance;
    auto wantCoarsen = new bool[](n);
    foreach (i; 0 .. n) wantCoarsen[i] = (smax[i] < P.fCoarsen) && (target[i] == F.leaves[i].level) && !keep[i];
    c.ncoarsened = coarsenFamilies(F, target, wantCoarsen, nbrs);
    foreach (i; 0 .. n) if (target[i] > F.leaves[i].level) ++c.nrefined;
    c.leaves = applyTargets(F, target);
    return c;
}

/// Every leaf's neighbour list (F.allNeighbours).
size_t[][] allNeighbourLists(const Forest F)
{
    auto nbrs = new size_t[][](F.leaves.length);
    foreach (i; 0 .. F.leaves.length) nbrs[i] = F.allNeighbours(i);
    return nbrs;
}

/**
 * The neighbour lists of NF's leaves, from those of F's. NF leaf b that was F leaf
 * keptFrom[b] (-1 if new) keeps its neighbours if all of them are still leaves:
 * they cover the same surroundings, so no other leaf can touch it. The others are
 * searched again. Lists are sorted, as allNeighbours returns them.
 */
size_t[][] carryNeighbours(const Forest F, const Forest NF, const(size_t[])[] nbrs, const long[] keptFrom,
                           out size_t nSearched, bool[] searched = null)
{
    immutable size_t n = NF.leaves.length;
    auto newOfOld = new long[](F.leaves.length);
    newOfOld[] = -1;
    foreach (b; 0 .. n) if (keptFrom[b] >= 0) newOfOld[keptFrom[b]] = b;
    auto res = new size_t[][](n);
    nSearched = 0;
    foreach (b; 0 .. n) {
        if (keptFrom[b] >= 0) {
            bool all = true;
            foreach (m; nbrs[keptFrom[b]]) if (newOfOld[m] < 0) { all = false; break; }
            if (all) {
                res[b] = nbrs[keptFrom[b]].map!(m => cast(size_t) newOfOld[m]).array;
                sort(res[b]);
                continue;
            }
        }
        res[b] = NF.allNeighbours(b);
        ++nSearched;
        if (searched !is null) searched[b] = true;
    }
    return res;
}

/**
 * The work of leaf b of NF in a time step, in cell equivalents: its cells, plus
 * its coarse-fine effects. A face with a coarser neighbour prolongs two layers of
 * ghost cells; a face with finer neighbours restricts two layers and refluxes.
 */
double leafCost(const Forest NF, size_t b, const AmrParams P)
{
    const L = NF.leaves[b];
    double cost = NF.cellsPerLeaf();
    foreach (f; 0 .. 2 * NF.dim) {
        auto nb = NF.faceNeighbours(b, f, -1);
        if (nb.length == 0) continue;
        double faceCells = 1.0;
        foreach (d; 0 .. NF.dim) if (d != f / 2) faceCells *= NF.bs[d];
        if (NF.leaves[nb[0]].level < L.level) {
            cost += P.costProlongGhost * 2.0 * faceCells;
        } else if (NF.leaves[nb[0]].level > L.level) {
            cost += (P.costRestrictGhost * 2.0 + P.costRefluxFace) * faceCells;
        }
    }
    return cost;
}

/**
 * The costs of NF's leaves for the partition (cells alone if P.balanceCost is off).
 * A leaf whose neighbours carried over unchanged (searched[b] false) keeps its old
 * cost, oldCost[keptFrom[b]]: the same surroundings give the same joins.
 */
double[] leafCosts(const Forest NF, const AmrParams P, const double[] oldCost, const long[] keptFrom,
                   const bool[] searched)
{
    auto cost = new double[](NF.leaves.length);
    foreach (b; 0 .. NF.leaves.length) {
        if (!P.balanceCost) { cost[b] = NF.cellsPerLeaf(); continue; }
        if (oldCost !is null && keptFrom !is null && keptFrom[b] >= 0 && searched !is null && !searched[b]) {
            cost[b] = oldCost[keptFrom[b]];
        } else {
            cost[b] = leafCost(NF, b, P);
        }
    }
    return cost;
}

/// Runtime-config entries ("block_N") for every leaf of NF, in leaf order.
JSONValue[] leafBlockJsons(const Forest NF, const BCTemplates templates, bool conservative,
                           ref size_t nFullFace, ref size_t nMapped, ref size_t nPhysical,
                           ref JSONValue[] connections)
{
    JSONValue[] blockJsons;
    foreach (b; 0 .. NF.leaves.length) {
        blockJsons ~= leafBlockJson(NF, b, templates, conservative, nFullFace, nMapped, nPhysical, connections);
    }
    return blockJsons;
}

/// The runtime-config entry ("block_N") of leaf b of NF.
JSONValue leafBlockJson(const Forest NF, size_t b, const BCTemplates templates, bool conservative,
                        ref size_t nFullFace, ref size_t nMapped, ref size_t nPhysical,
                        ref JSONValue[] connections)
{
    immutable int dim = NF.dim;
    auto bj = deepCopy(NF.roots[NF.leaves[b].root].blockJson);
    bj["label"] = format("FluidBlock-%d", b);
    bj["nic"] = NF.bs[0];
    bj["njc"] = NF.bs[1];
    bj["nkc"] = (dim == 3) ? NF.bs[2] : 1;
    foreach (f; 0 .. 2 * dim) {
        bj["boundary_" ~ face_name[f]] = leafFaceBC(NF, b, f, templates, conservative,
                                                    nFullFace, nMapped, nPhysical, connections);
    }
    return bj;
}

/// Attach the curved-boundary data of amr-boundary.json (2D) to the roots it
/// describes. Returns the number of roots that got some.
size_t loadSnapData(Root[] roots, JSONValue bj)
{
    immutable int level = to!int(bj["level"].integer);
    size_t nsnap = 0;
    foreach (gj; bj["grids"].array) {
        immutable size_t id = to!size_t(gj["id"].integer);
        if (id >= roots.length) continue;
        auto r = roots[id];
        if (gj["niv"].integer != r.grid.niv || gj["njv"].integer != r.grid.njv) {
            throw new Exception(format("amr-boundary.json grid %d does not match the base grid.", id));
        }
        foreach (w, name; ["west", "east", "south", "north"]) {
            r.edge[w] = gj[name].array.map!(v => Vector3(jsonDouble(v[0]), jsonDouble(v[1]), jsonDouble(v[2]))).array;
        }
        r.snapLevel = level;
        ++nsnap;
    }
    return nsnap;
}

/**
 * MPI ranks for blocks in forest order: contiguous runs of near-equal cell
 * counts (each block goes to the rank whose share holds its middle cell), so
 * that neighbouring leaves tend to share a rank. Every rank gets a block when
 * there are at least as many blocks as ranks.
 */
int[] partitionBlocks(const size_t[] cells, int nranks)
{
    return partitionBlocks(cells.map!(c => cast(double) c).array, nranks);
}

/// The same, by any per-block cost.
int[] partitionBlocks(const double[] cells, int nranks)
{
    auto rank = new int[](cells.length);
    if (nranks <= 1 || cells.length == 0) return rank;
    if (cells.length < nranks) {
        throw new Exception(format("%d blocks cannot fill %d MPI ranks.", cells.length, nranks));
    }
    double total = 0.0;
    foreach (c; cells) total += c;
    double before = 0.0;
    foreach (b, c; cells) {
        rank[b] = min(nranks - 1, cast(int) floor((before + 0.5 * c) * nranks / total));
        before += c;
    }
    // Uneven blocks can leave a rank empty: then split by count instead.
    auto used = new bool[](nranks);
    foreach (r; rank) used[r] = true;
    if (!used.all) {
        foreach (b; 0 .. cells.length) rank[b] = cast(int) (b * nranks / cells.length);
    }
    return rank;
}

/**
 * The same for blocks in groups that step one after another (subcycling): each group is
 * spread over the ranks by itself, so that no rank waits while a group steps. Falls back to
 * one partition of all the blocks if a rank would get none.
 */
int[] partitionBlocksByGroup(const double[] cost, const int[] group, int nranks)
{
    auto rank = new int[](cost.length);
    if (nranks <= 1 || cost.length == 0) return rank;
    auto used = new bool[](nranks);
    foreach (g; 0 .. group.maxElement + 1) {
        size_t[] ids;
        foreach (b; 0 .. cost.length) if (group[b] == g) ids ~= b;
        if (ids.length == 0) continue;
        double total = 0.0, before = 0.0;
        foreach (b; ids) total += cost[b];
        foreach (b; ids) {
            rank[b] = min(nranks - 1, cast(int) floor((before + 0.5 * cost[b]) * nranks / total));
            before += cost[b];
            used[rank[b]] = true;
        }
    }
    return used.all ? rank : partitionBlocks(cost, nranks);
}

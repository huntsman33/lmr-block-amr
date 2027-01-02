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
static import std.file;
static import std.path;

import geom;
import nm.number;

import lmr.amr.forest;
import lmr.amr.gridinterp;
import lmr.amr.simfiles;
import lmr.amr.transfer;

/// The sensors named in config.amr.sensor, e.g. "pressure_jump+lohner": a cell's value is the largest of
/// theirs. The jump sensors are compared with f_refine and f_coarsen; the Löhner and Richardson estimators
/// have their own thresholds (config.amr.lohner, config.amr.richardson) and are put on the same scale first
/// (lohnerOnJumpScale, richardsonOnJumpScale).
string[] sensorNames(string spec)
{
    auto names = spec.split("+").map!(s => s.strip).array;
    foreach (n; names) {
        if (n != "pressure_jump" && n != "density_jump" && n != "velocity_jump" && n != "lohner"
            && n != "richardson") {
            throw new Exception(format("config.amr.sensor: '%s' is not a sensor (pressure_jump, density_jump, " ~
                                       "velocity_jump, lohner, richardson, or several joined by '+').", n));
        }
    }
    return names;
}

/// The variables the Löhner estimator can take: density, pressure, temperature, each velocity
/// component, and the first modal temperature of multi-temperature gases.
immutable string[] lohnerVariableNames = ["rho", "p", "T", "vel", "tv"];

/**
 * Löhner's error estimator (R. Löhner, Comput. Methods Appl. Mech. Eng. 61, 1987; the form of
 * PARAMESH and FLASH) along one index line through a cell, with neighbours qL and qR: adds the
 * squared second difference to num2, and the squared filtered sum of first differences to den2.
 * scale is the size of the variable over the three cells, |qL| + 2|qC| + |qR| for a scalar; eps
 * times it filters out ripples that are small against the variable itself.
 */
void lohnerTerms(double qL, double qC, double qR, double scale, double eps, ref double num2, ref double den2)
{
    immutable double d2 = qR - 2.0 * qC + qL;
    immutable double den = fabs(qR - qC) + fabs(qC - qL) + eps * scale;
    num2 += d2 * d2;
    den2 += den * den;
}

/// The estimator from the sums over the index directions: sqrt(num2 / den2), between 0 (linear) and 1
/// (an isolated jump). Mixed derivatives are left out, so only face neighbours are read.
double lohnerValue(double num2, double den2)
{
    return (den2 > 0.0) ? sqrt(num2 / den2) : 0.0;
}

/**
 * The Löhner value e on the scale of the jump sensors: a linear map that takes its coarsen threshold
 * to f_coarsen and its refine threshold to f_refine, so that one set of comparisons serves every
 * sensor. A cell is then refined if any sensor is above its own refine threshold, and coarsened if
 * every sensor is below its own coarsen threshold.
 */
double lohnerOnJumpScale(double e, const AmrParams P)
{
    immutable double m = P.fCoarsen + (e - P.lohnerCoarsen) * (P.fRefine - P.fCoarsen) / (P.lohnerRefine - P.lohnerCoarsen);
    return fmax(0.0, m);
}

/**
 * The Richardson estimate e on the scale of the jump sensors. On a leaf, e is the local truncation error of
 * the mesh one level coarser (richardson.d), so the leaf's own error is about e / 2^order. The leaf is
 * refined when its own error is above the tolerance, e > 2^order * tolerance, which maps to f_refine; its
 * family may be coarsened when the coarser mesh would do, with a margin: e < coarsen * tolerance, which maps
 * to f_coarsen. Between the two the leaf is at the right level.
 */
double richardsonOnJumpScale(double e, const AmrParams P)
{
    immutable double lo = P.richardsonCoarsen * P.richardsonTolerance;
    immutable double hi = pow(2.0, P.richardsonOrder) * P.richardsonTolerance;
    immutable double m = P.fCoarsen + (e - lo) * (P.fRefine - P.fCoarsen) / (hi - lo);
    return fmax(0.0, m);
}

/**
 * The gate on the Richardson estimate (config.amr.richardson.gate): the largest relative jump g of density, pressure
 * or velocity to a face neighbour, on the scale of the jump sensors. The estimate counts only where the flow
 * changes: its value in a cell is the smaller of its own and this one, so a leaf is refined on its account
 * only if a cell has g > gate as well, and may be coarsened wherever g < gate / 2 (a smooth gradient's
 * jump halves with the cell size, so refining does not close the gate again).
 */
double gateOnJumpScale(double g, const AmrParams P)
{
    immutable double lo = 0.5 * P.richardsonGate;
    return fmax(0.0, P.fCoarsen + (g - lo) * (P.fRefine - P.fCoarsen) / lo);
}

struct AmrParams {
    int maxLevel = 2;
    int[3] blockSize = [16, 16, 16];
    // Cells per run block (EILMER_PATCH_AMR.md §19): complete groups of same-level leaves run as one
    // block of up to this size, blockSize times a power of two. 0: the same as blockSize (no merging).
    int[3] runBlockSize = [0, 0, 0];
    string sensor = "pressure_jump"; // or several joined by "+" (sensorNames)
    double fRefine = 0.1;
    double fCoarsen = 0.05;
    // The Löhner estimator (sensor "lohner"): its variables, thresholds and noise filter; FLASH's defaults.
    string[] lohnerVariables = ["rho", "p"];
    double lohnerRefine = 0.8, lohnerCoarsen = 0.2, lohnerFilter = 0.01;
    // The Richardson estimator (sensor "richardson"): the error a leaf may make per step of the base mesh, as a
    // share of the local state; the margin for coarsening; and the order the error falls with.
    double richardsonTolerance = 4.0e-5, richardsonCoarsen = 0.5, richardsonOrder = 2.0;
    // and its gate: it counts only where the flow jumps by more than this between neighbours (0: everywhere).
    double richardsonGate = 0.0;
    int bufferBlocks = 1;
    string[] protectPatches;
    long maxBlocks = 100_000;
    int gridOrder = 3;
    string transfer = "linear"; // "inject", or "linear-across": with slopes across block edges (in the loop)
    // Transient runs: the first refined mesh takes its state from the initial function, evaluated by prep (startstate.d).
    bool exactStart = true;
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
        if ("run_block_size" in j && j["run_block_size"].type == JSONType.array) {
            auto a = j["run_block_size"].array;
            foreach (d; 0 .. min(3, a.length)) runBlockSize[d] = to!int(a[d].integer);
            foreach (d; a.length .. 3) if (a.length > 0) runBlockSize[d] = runBlockSize[a.length - 1];
        }
        if ("sensor" in j) sensor = j["sensor"].str;
        if ("f_refine" in j) fRefine = jsonDouble(j["f_refine"]);
        if ("f_coarsen" in j) fCoarsen = jsonDouble(j["f_coarsen"]);
        if ("lohner" in j && j["lohner"].type == JSONType.object) {
            auto l = j["lohner"];
            if ("variables" in l) lohnerVariables = l["variables"].array.map!(v => v.str).array;
            if ("refine" in l) lohnerRefine = jsonDouble(l["refine"]);
            if ("coarsen" in l) lohnerCoarsen = jsonDouble(l["coarsen"]);
            if ("filter" in l) lohnerFilter = jsonDouble(l["filter"]);
            foreach (v; lohnerVariables) {
                if (!lohnerVariableNames.canFind(v)) {
                    throw new Exception(format("config.amr.lohner.variables: '%s' is not one of %s.", v, lohnerVariableNames));
                }
            }
            if (lohnerVariables.length == 0) throw new Exception("config.amr.lohner.variables is empty.");
            if (!(0.0 <= lohnerCoarsen && lohnerCoarsen < lohnerRefine && lohnerRefine <= 1.0)) {
                throw new Exception(format("config.amr.lohner: need 0 <= coarsen < refine <= 1 (got %g, %g).",
                                           lohnerCoarsen, lohnerRefine));
            }
        }
        if ("richardson" in j && j["richardson"].type == JSONType.object) {
            auto r = j["richardson"];
            if ("tolerance" in r) richardsonTolerance = jsonDouble(r["tolerance"]);
            if ("coarsen" in r) richardsonCoarsen = jsonDouble(r["coarsen"]);
            if ("order" in r) richardsonOrder = jsonDouble(r["order"]);
            if ("gate" in r) richardsonGate = jsonDouble(r["gate"]);
            if (!(richardsonGate >= 0.0)) {
                throw new Exception(format("config.amr.richardson.gate must not be negative (got %g).", richardsonGate));
            }
            if (!(richardsonTolerance > 0.0)) {
                throw new Exception(format("config.amr.richardson.tolerance must be positive (got %g).", richardsonTolerance));
            }
            if (!(richardsonOrder >= 0.0 && 0.0 <= richardsonCoarsen && richardsonCoarsen < pow(2.0, richardsonOrder))) {
                throw new Exception(format("config.amr.richardson: need order >= 0 and 0 <= coarsen < 2^order (got %g, %g).",
                                           richardsonOrder, richardsonCoarsen));
            }
        }
        if ("buffer_blocks" in j) bufferBlocks = to!int(j["buffer_blocks"].integer);
        if ("protect_patches" in j) protectPatches = j["protect_patches"].array.map!(v => v.str).array;
        if ("max_blocks" in j) maxBlocks = j["max_blocks"].integer;
        if ("grid_order" in j) gridOrder = to!int(j["grid_order"].integer);
        if ("transfer" in j) transfer = j["transfer"].str;
        if ("exact_start" in j) exactStart = j["exact_start"].type == JSONType.true_;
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

    /**
     * How many times a run block doubles the leaf size per direction (0: no merging): runBlockSize must
     * be blockSize times 2^m, the same m in every active direction.
     */
    int mergeDepth(int dim) const
    {
        if (runBlockSize[0] <= 0) return 0;
        int m = -1;
        foreach (d; 0 .. dim) {
            int k = 0;
            while ((blockSize[d] << k) < runBlockSize[d]) ++k;
            if ((blockSize[d] << k) != runBlockSize[d] || (m >= 0 && k != m)) {
                throw new Exception(format("config.amr.run_block_size %s must be block_size %s times one power of two.",
                                           runBlockSize[0 .. dim], blockSize[0 .. dim]));
            }
            m = k;
        }
        return m;
    }

    JSONValue toJSON() const
    {
        JSONValue j = parseJSON("{}");
        j["max_level"] = maxLevel;
        j["block_size"] = blockSize.dup;
        if (runBlockSize[0] > 0) j["run_block_size"] = runBlockSize.dup;
        j["sensor"] = sensor;
        j["exact_start"] = exactStart;
        j["f_refine"] = fRefine;
        j["f_coarsen"] = fCoarsen;
        JSONValue l = parseJSON("{}");
        l["variables"] = lohnerVariables.dup;
        l["refine"] = lohnerRefine;
        l["coarsen"] = lohnerCoarsen;
        l["filter"] = lohnerFilter;
        j["lohner"] = l;
        JSONValue r = parseJSON("{}");
        r["tolerance"] = richardsonTolerance;
        r["coarsen"] = richardsonCoarsen;
        r["order"] = richardsonOrder;
        r["gate"] = richardsonGate;
        j["richardson"] = r;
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
    import lmr.amr.blocks : RunBlock, makeBlockGrid;
    RunBlock B;
    B.root = L.root;
    B.level = L.level;
    B.lo = F.leafLo(L);
    foreach (d; 0 .. F.dim) B.nc[d] = F.bs[d];
    return makeBlockGrid(F, B, order, label);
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
    import lmr.amr.blocks : leafLayout, blockFaceBC;
    return blockFaceBC(F, leafLayout(F), b, f, t, conservative, nFullFace, nMapped, nPhysical, connections);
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

/// Runtime-config entries ("block_N") for every leaf of NF, in leaf order (one block per leaf).
JSONValue[] leafBlockJsons(const Forest NF, const BCTemplates templates, bool conservative,
                           ref size_t nFullFace, ref size_t nMapped, ref size_t nPhysical,
                           ref JSONValue[] connections)
{
    import lmr.amr.blocks : leafLayout, blockJson;
    auto lay = leafLayout(NF);
    JSONValue[] blockJsons;
    foreach (b; 0 .. NF.leaves.length) {
        blockJsons ~= blockJson(NF, lay, b, templates, conservative, nFullFace, nMapped, nPhysical, connections);
    }
    return blockJsons;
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
 * Load the curved-boundary data that amr.lua wrote in dir, if any, and attach it to the roots (after their
 * blockJson is set). order is the grid interpolation order. Returns the number of roots that got some; notes
 * says what was left out, and why.
 */
size_t loadBoundaryData(Root[] roots, int dim, string dir, int order, ref string[] notes)
{
    auto fname = std.path.buildPath(dir, "amr-boundary.json");
    if (!std.file.exists(fname)) return 0;
    auto bj = readJSON(fname);
    immutable long fileDim = ("dimensions" in bj) ? bj["dimensions"].integer : 2;
    if (fileDim != dim) return 0;
    return (dim == 2) ? loadSnapData(roots, bj) : loadSnapData3D(roots, bj, dir, order, notes);
}

/// The names of the files of curved-boundary data in dir.
string[] boundaryFiles(string dir)
{
    string[] names;
    foreach (e; std.file.dirEntries(dir, "amr-boundary*", std.file.SpanMode.shallow)) names ~= std.path.baseName(e.name);
    return names;
}

/**
 * 3D curved-boundary data: for each grid, three grids of two layers, which hold its west and east, south and north,
 * and bottom and top faces, made from the grid's own volume with 2^level points per base cell. Each root keeps
 * their offsets from its interpolant (Root.faceOffset).
 *
 * A root is left unsnapped where the data cannot be right: its base vertices are not those of the volume (the grid
 * was changed after it was built), or a joined root does not place the vertices of their common face the same way
 * (it has no data, say), which would open a gap between them.
 */
size_t loadSnapData3D(Root[] roots, JSONValue bj, string dir, int order, ref string[] notes)
{
    immutable int level = to!int(bj["level"].integer);
    immutable string fmt = bj["format"].str;
    immutable string ext = (fmt == "gziptext") ? ".gz" : "";
    foreach (gj; bj["grids"].array) {
        immutable size_t id = to!size_t(gj["id"].integer);
        if (id >= roots.length) continue;
        auto r = roots[id];
        immutable int[3] n = [to!int(r.grid.niv) - 1, to!int(r.grid.njv) - 1, to!int(r.grid.nkv) - 1];
        if (gj["niv"].integer != n[0] + 1 || gj["njv"].integer != n[1] + 1 || gj["nkv"].integer != n[2] + 1) {
            throw new Exception(format("amr-boundary.json grid %d does not match the base grid.", id));
        }
        // Offsets below this are round-off; the base grid must match the volume to a small part of a cell.
        double size = 0.0;
        foreach (v; r.grid.vertices) {
            size = max(size, distance_between(v, r.grid.vertices[0]).re);
        }
        immutable double tiny = 1.0e-13 * size;
        bool good = true;
        Vector3[][6] offset;
        foreach (d; 0 .. 3) {
            auto fg = readStructuredGrid(std.path.buildPath(dir, format("amr-boundary-%04d-%s", id, "ijk"[d .. d + 1]) ~ ext), fmt);
            immutable int a = (d == 0) ? 1 : 0, b = (d == 2) ? 1 : 2;
            immutable size_t na = (cast(size_t) n[a] << level) + 1, nb = (cast(size_t) n[b] << level) + 1;
            size_t[3] want; want[d] = 2; want[a] = na; want[b] = nb;
            if (fg.niv != want[0] || fg.njv != want[1] || fg.nkv != want[2]) {
                throw new Exception(format("amr-boundary-%04d: unexpected size.", id));
            }
            foreach (side; 0 .. 2) {
                auto off = new Vector3[](na * nb);
                bool flat = true;
                foreach (jb; 0 .. nb) foreach (ja; 0 .. na) {
                    size_t[3] at; at[d] = side; at[a] = ja; at[b] = jb;
                    double[3] f; f[d] = side * n[d];
                    f[a] = cast(double) ja / (1 << level); f[b] = cast(double) jb / (1 << level);
                    const s = fg.vertices[fg.single_index(at[0], at[1], at[2])];
                    const p = evalIndexSpace(r.grid, f, order);
                    auto o = Vector3(s.x.re - p.x.re, s.y.re - p.y.re, s.z.re - p.z.re);
                    immutable double len = sqrt(o.x.re ^^ 2 + o.y.re ^^ 2 + o.z.re ^^ 2);
                    immutable bool baseVertex = ja % (1 << level) == 0 && jb % (1 << level) == 0;
                    if (baseVertex && len > 1.0e-9 * size) good = false;
                    if (baseVertex || len <= tiny) o = Vector3(0.0, 0.0, 0.0);
                    else flat = false;
                    off[ja + na * jb] = o;
                }
                if (!flat) offset[2 * d + side] = off;
            }
        }
        if (!good) {
            notes ~= format("base grid %d is not the one its volume gives: its curved boundaries are not snapped", id);
            continue;
        }
        foreach (f; 0 .. 6) r.faceOffset[f] = offset[f];
        r.snapLevel = level;
    }
    // Joined faces must be offset alike. Sums over a face do not depend on the roots' index directions.
    double[5] signature(const Root r, size_t f)
    {
        double[5] s = 0.0;
        foreach (o; r.faceOffset[f]) {
            s[0] += o.x.re; s[1] += o.y.re; s[2] += o.z.re;
            immutable double q = sqrt(o.x.re ^^ 2 + o.y.re ^^ 2 + o.z.re ^^ 2);
            s[3] += q; s[4] = max(s[4], q);
        }
        return s;
    }
    bool changed = true;
    while (changed) {
        changed = false;
        foreach (r; roots) foreach (f; 0 .. 6) {
            auto bc = r.blockJson["boundary_" ~ face_name[f]];
            if (bc["type"].str != "exchange_over_full_face") continue;
            auto a = bc["pre_recon_action"].array[0];
            auto other = roots[to!size_t(a["other_block"].integer)];
            auto s = signature(r, f), t = signature(other, face_index(a["other_face"].str));
            bool same = true;
            foreach (q; 0 .. 5) if (fabs(s[q] - t[q]) > 1.0e-6 * max(s[3], t[3])) same = false;
            if (same) continue;
            foreach (x; [r, other]) {
                if (x.snapLevel < 0) continue;
                notes ~= format("base block %d: curved boundaries not snapped, because blocks %d and %d do not place " ~
                                "their common face alike", x.id, r.id, other.id);
                x.snapLevel = -1;
                foreach (q; 0 .. 6) x.faceOffset[q] = null;
                changed = true;
            }
        }
    }
    return roots.count!(r => r.snapLevel >= 0);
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

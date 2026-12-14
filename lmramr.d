/**
 * lmr-amr: offline block-structured adaptation for Eilmer 5 (Stage A).
 *
 *   lmr-amr adapt [options]   read a converged lmrsim, refine/coarsen, write a new lmrsim
 *   lmr-amr info  [options]   summarise the forest of an lmrsim
 *
 * See EILMER_PATCH_AMR.md §3 "Zero-change first stage". The output is an
 * ordinary lmr simulation directory whose snapshot 0000 holds the transferred
 * solution, so `lmr run` restarts from it unchanged. Joins between leaves of
 * equal level use full-face copies. Coarse-fine joins use, by default, the
 * conservative effects of coarsefine.d (prolongation, restriction and
 * refluxing; lmr must be built WITH_AMR=1). With --joins=mapped they use
 * Stage A's exchange_using_mapped_cells with the cell mapping found by search
 * (cell_mapping_from_file=false), because mapping from a file is not
 * implemented for structured blocks (mapped_cell_copy.d). Both reach other
 * blocks within one process only, so every block is placed on MPI task 0.
 */

module lmr.amr.lmramr;

import std.algorithm;
import std.array;
import std.conv;
import std.datetime.stopwatch;
import std.file;
import std.format;
import std.getopt;
import std.json;
import std.math;
import std.path;
import std.stdio;
import std.string;

import geom;
import nm.number;

import lmr.amr.simfiles;
import lmr.amr.gridinterp;
import lmr.amr.forest;
import lmr.amr.transfer;

immutable string usage = `lmr-amr: offline block-structured AMR for Eilmer 5 (lmr)

Usage:
  lmr-amr adapt [options]
  lmr-amr info  [--sim-dir=lmrsim]

adapt reads a converged simulation, evaluates the refinement sensor on a
snapshot, refines and coarsens whole blocks (2:1 balanced), and writes a new
simulation directory whose snapshot 0000 is the transferred solution.

Options for adapt (each overrides config.amr from amr.lua, then the forest's saved settings):
  --sim-dir=DIR        input simulation directory (default lmrsim)
  --out=DIR            output simulation directory (default lmrsim-adapted)
  --snapshot=N         snapshot to adapt (default: the last one)
  --transfer-snapshot=M  snapshot whose solution is transferred (default: the same as --snapshot);
                       e.g. 0 restarts the adapted mesh from the initial condition
  --max-level=L        levels above the base blocks
  --block-size=I,J[,K] cells per leaf block
  --sensor=NAME        pressure_jump (default) | density_jump
  --f-refine=X         refine a block if any cell's sensor exceeds X
  --f-coarsen=X        coarsen a family if every cell's sensor is below X
  --buffer=N           rings of neighbour blocks refined with a flagged block
  --protect=a,b        BC groups or types whose blocks are never refined ("wall" = any wall)
  --max-blocks=N       refuse to write more than N blocks
  --grid-order=1|3     index-space interpolation of child grids (default 3, cubic)
  --transfer=linear|inject   reconstruction on refinement (default linear)
  --joins=conservative|mapped  coarse-fine joins: prolongation, restriction and refluxing
                       (default; needs lmr built WITH_AMR=1), or Stage A's one-cell mapped copy
  --dry-run            report what would change; write nothing
  --force              replace --out if it exists
`;

struct AmrParams {
    int maxLevel = 2;
    int[3] blockSize = [16, 16, 16];
    string sensor = "pressure_jump";
    double fRefine = 0.1;
    double fCoarsen = 0.05;
    int bufferBlocks = 1;
    string[] protectPatches;
    long maxBlocks = 100_000;
    int gridOrder = 3;
    string transfer = "linear";
    string joins = "conservative";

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

int main(string[] args)
{
    if (args.length < 2 || args[1] == "help" || args[1] == "--help" || args[1] == "-h") {
        write(usage);
        return (args.length < 2) ? 1 : 0;
    }
    try {
        switch (args[1]) {
        case "adapt": return adaptCommand(args[1 .. $]);
        case "info": return infoCommand(args[1 .. $]);
        default:
            stderr.writefln("lmr-amr: unknown command '%s'\n", args[1]);
            stderr.write(usage);
            return 1;
        }
    } catch (Exception e) {
        stderr.writefln("lmr-amr: error: %s", e.msg);
        return 1;
    }
}

// ---------------------------------------------------------------------------

/// Everything known about the input simulation.
class Simulation {
    string dir;
    JSONValue cfg;
    int dim;
    bool axisymmetric, trueCentroids;
    string gridFmt, fieldFmt;
    int nblocks;
    bool hasForest;
    JSONValue forestJson;
}

Simulation readSimulation(string simDir)
{
    auto S = new Simulation();
    S.dir = simDir;
    S.cfg = readJSON(buildPath(simDir, "config"));
    S.dim = to!int(S.cfg["dimensions"].integer);
    S.axisymmetric = S.cfg["axisymmetric"].boolean;
    S.trueCentroids = S.cfg["true_centroids"].boolean;
    S.gridFmt = S.cfg["grid_format"].str;
    S.fieldFmt = S.cfg["field_format"].str;
    S.nblocks = to!int(S.cfg["nfluidblock"].integer);
    auto forestFile = buildPath(simDir, "amr", "forest.json");
    S.hasForest = exists(forestFile);
    if (S.hasForest) S.forestJson = readJSON(forestFile);
    // Stage A scope.
    if ("nsolidblock" in S.cfg && S.cfg["nsolidblock"].integer > 0)
        throw new Exception("Solid blocks are not supported by Stage A adaptation.");
    if ("block_marching" in S.cfg && S.cfg["block_marching"].boolean)
        throw new Exception("Block marching is not supported by Stage A adaptation.");
    if ("grid_motion" in S.cfg && S.cfg["grid_motion"].str != "none")
        throw new Exception("Moving grids are not supported by Stage A adaptation.");
    if (S.cfg["solver_mode"].str != "steady")
        stderr.writeln("lmr-amr: warning: Stage A adaptation is designed for steady runs; solver_mode is " ~
                       S.cfg["solver_mode"].str);
    return S;
}

/// Roots from the base (amr/base if the simulation has a forest, else its own blocks).
Root[] readRoots(Simulation S)
{
    Root[] roots;
    if (S.hasForest) {
        auto base = readJSON(buildPath(S.dir, "amr", "base", "base-blocks.json"));
        auto blocks = base["blocks"].array;
        auto metas = base["grids"].array;
        foreach (b, bj; blocks) {
            auto r = new Root();
            r.id = to!int(b);
            r.grid = readStructuredGrid(buildPath(S.dir, "amr", "base", "grid-" ~ format(blkFmt, b) ~ gzExt(S.gridFmt)), S.gridFmt);
            r.blockJson = deepCopy(bj);
            r.gridMeta = deepCopy(metas[b]);
            roots ~= r;
        }
    } else {
        foreach (b; 0 .. S.nblocks) {
            auto bj = S.cfg["block_" ~ to!string(b)];
            if (bj["grid_type"].str != "structured_grid") {
                throw new Exception(format("Block %d is %s; Stage A adapts structured blocks only.", b, bj["grid_type"].str));
            }
            auto r = new Root();
            r.id = b;
            auto gname = gridFile(S.dir, 0, b, S.gridFmt);
            if (!exists(gname)) gname = staticGridFile(S.dir, b, S.gridFmt);
            r.grid = readStructuredGrid(gname, S.gridFmt);
            r.blockJson = deepCopy(bj);
            auto mname = gridMetadataFile(S.dir, b);
            r.gridMeta = exists(mname) ? readJSON(mname) : parseJSON("{}");
            roots ~= r;
        }
    }
    // Curved-boundary data: grid/amr-boundary.json from prep-grid (first adaptation),
    // or the copy kept in amr/base afterwards.
    auto bfile = S.hasForest ? buildPath(S.dir, "amr", "base", "amr-boundary.json")
                             : buildPath(S.dir, "grid", "amr-boundary.json");
    if (exists(bfile) && S.dim == 2) {
        auto bj = readJSON(bfile);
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
        writefln("  curved-boundary data (level %d) for %d of %d roots", level, nsnap, roots.length);
    }
    foreach (r; roots) {
        r.nc = [to!int(r.blockJson["nic"].integer), to!int(r.blockJson["njc"].integer),
                (S.dim == 3) ? to!int(r.blockJson["nkc"].integer) : 1];
        if (r.grid.niv != r.nc[0] + 1 || r.grid.njv != r.nc[1] + 1) {
            throw new Exception(format("Base grid %d does not match its block's cell counts.", r.id));
        }
        while (r.grid.bcTags.length < 2 * S.dim) r.grid.bcTags ~= "";
        foreach (bname; ["exchange_using_mapped_cells"]) {
            foreach (f; 0 .. 2 * S.dim) {
                if (r.blockJson["boundary_" ~ face_name[f]]["type"].str == bname) {
                    throw new Exception(format("Base block %d face %s uses %s, which Stage A cannot refine across.",
                                               r.id, face_name[f], bname));
                }
            }
        }
    }
    return roots;
}

AmrParams resolveParams(Simulation S, string[string] cli)
{
    AmrParams P;
    auto amrJson = buildPath(S.dir, "amr", "amr.json");
    if (S.hasForest && "params" in S.forestJson) {
        P.updateFromJSON(S.forestJson["params"]);
    } else if (exists(amrJson)) {
        P.updateFromJSON(readJSON(amrJson));
    }
    if (auto v = "max-level" in cli) P.maxLevel = to!int(*v);
    if (auto v = "block-size" in cli) {
        auto parts = (*v).split(",").map!(s => to!int(s.strip())).array;
        foreach (d; 0 .. min(3, parts.length)) P.blockSize[d] = parts[d];
        if (parts.length < 3) foreach (d; parts.length .. 3) P.blockSize[d] = parts[$ - 1];
    }
    if (auto v = "sensor" in cli) P.sensor = *v;
    if (auto v = "f-refine" in cli) P.fRefine = to!double(*v);
    if (auto v = "f-coarsen" in cli) P.fCoarsen = to!double(*v);
    if (auto v = "buffer" in cli) P.bufferBlocks = to!int(*v);
    if (auto v = "protect" in cli) P.protectPatches = (*v).split(",").map!(s => s.strip()).filter!(s => s.length > 0).array;
    if (auto v = "max-blocks" in cli) P.maxBlocks = to!long(*v);
    if (auto v = "grid-order" in cli) P.gridOrder = to!int(*v);
    if (auto v = "transfer" in cli) P.transfer = *v;
    if (auto v = "joins" in cli) P.joins = *v;
    if (P.maxLevel < 0 || P.maxLevel > 20) throw new Exception("max_level must be in 0..20");
    if (!(P.fCoarsen < P.fRefine)) throw new Exception("f_coarsen must be below f_refine");
    if (P.gridOrder != 1 && P.gridOrder != 3) throw new Exception("grid_order must be 1 or 3");
    if (P.transfer != "linear" && P.transfer != "inject") throw new Exception("transfer must be linear or inject");
    if (P.joins != "conservative" && P.joins != "mapped") throw new Exception("joins must be conservative or mapped");
    if (P.sensor != "pressure_jump" && P.sensor != "density_jump")
        throw new Exception("sensor '" ~ P.sensor ~ "' is not implemented yet (pressure_jump, density_jump)");
    return P;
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

// ---------------------------------------------------------------------------

int adaptCommand(string[] args)
{
    string simDir = "lmrsim", outDir = "lmrsim-adapted";
    int snapshot = -1, transferSnapshot = -1;
    bool dryRun = false, force = false;
    string[string] cli;
    void opt(string key, string value) { cli[key] = value; }
    auto helpInfo = getopt(args,
        "sim-dir", &simDir,
        "out", &outDir,
        "snapshot", &snapshot,
        "transfer-snapshot", &transferSnapshot,
        "max-level", &opt,
        "block-size", &opt,
        "sensor", &opt,
        "f-refine", &opt,
        "f-coarsen", &opt,
        "buffer", &opt,
        "protect", &opt,
        "max-blocks", &opt,
        "grid-order", &opt,
        "transfer", &opt,
        "joins", &opt,
        "dry-run", &dryRun,
        "force", &force);
    if (helpInfo.helpWanted) { write(usage); return 0; }

    auto sw = StopWatch(AutoStart.yes);
    auto S = readSimulation(simDir);
    auto P = resolveParams(S, cli);
    immutable int dim = S.dim;
    int[3] bs = 1;
    foreach (d; 0 .. dim) bs[d] = P.blockSize[d];
    if (P.joins == "conservative" && bs[0 .. dim].any!(n => n < 4)) {
        // Restriction fills two coarse ghost layers from four fine cell layers.
        throw new Exception("Conservative coarse-fine joins need block_size >= 4 in every direction.");
    }

    // 1. The forest as it stands, and the old solution on it.
    auto roots = readRoots(S);
    auto F = new Forest(dim, P.maxLevel, bs, roots);
    OldBlock[] oldBlocks;
    int cycle = 0;
    if (S.hasForest) {
        cycle = to!int(S.forestJson["cycle"].integer);
        auto fbs = S.forestJson["block_size"].array.map!(v => to!int(v.integer)).array;
        foreach (d; 0 .. dim) {
            if (fbs[d] != bs[d]) throw new Exception("block_size cannot change once the forest exists.");
        }
        Leaf[] leaves;
        foreach (lv; S.forestJson["leaves"].array) {
            auto a = lv.array.map!(v => v.integer).array;
            auto L = Leaf(to!int(a[0]), to!int(a[1]), [a[2], a[3], a[4]]);
            if (L.level > P.maxLevel) throw new Exception("max_level is below the forest's finest level.");
            leaves ~= L;
        }
        if (leaves.length != S.nblocks) throw new Exception("forest.json does not match the number of blocks.");
        F.setLeaves(leaves);
        foreach (b, L; F.leaves) {
            auto ob = new OldBlock();
            ob.id = to!int(b); ob.root = L.root; ob.level = L.level; ob.lo = F.leafLo(L); ob.nc = bs;
            oldBlocks ~= ob;
        }
    } else {
        F.setLeaves(F.levelZeroLeaves());
        foreach (r; roots) {
            auto ob = new OldBlock();
            ob.id = r.id; ob.root = r.id; ob.level = 0; ob.lo = 0; ob.nc = r.nc;
            oldBlocks ~= ob;
        }
    }
    auto snaps = snapshotIndices(S.dir);
    if (snaps.length == 0) throw new Exception("No snapshots in " ~ S.dir);
    if (snapshot < 0) snapshot = snaps[$ - 1];
    auto vars = readFluidVariables(S.dir);
    auto vi = VarIndex(vars);
    // Sensor: inside each old block, then across the joins between blocks.
    immutable long sensVar = (P.sensor == "density_jump") ? vi.rho : vi.p;
    StructuredGrid[] oldGrids;
    foreach (ob; oldBlocks) {
        ob.data = readFluidFile(fluidFile(S.dir, snapshot, ob.id, S.fieldFmt), S.fieldFmt, vars.length, ob.ncells());
        computePressureJumpSensor(ob, sensVar, dim);
        auto root = roots[ob.root];
        if (S.hasForest) {
            immutable size_t li = to!size_t(ob.id);
            oldGrids ~= makeLeafGrid(F, F.leaves[li], P.gridOrder, "old");
            foreach (f; 0 .. 2 * dim) {
                ob.interfaceFace[f] = !F.faceOnRootBoundary(li, f) ||
                    root.blockJson["boundary_" ~ face_name[f]]["type"].str == "exchange_over_full_face";
            }
        } else {
            oldGrids ~= root.grid;
            foreach (f; 0 .. 2 * dim) {
                ob.interfaceFace[f] = root.blockJson["boundary_" ~ face_name[f]]["type"].str == "exchange_over_full_face";
            }
        }
    }
    addCrossBlockSensor(oldBlocks, oldGrids, sensVar, dim);
    double oldMass = 0.0;
    foreach (ob; oldBlocks) {
        if (transferSnapshot >= 0 && transferSnapshot != snapshot) {
            // The sensor (and so the new mesh) comes from one snapshot, the solution from another.
            ob.data = readFluidFile(fluidFile(S.dir, transferSnapshot, ob.id, S.fieldFmt), S.fieldFmt,
                                    vars.length, ob.ncells());
        }
        oldMass += totalMass(ob.data, vi);
    }
    if (transferSnapshot >= 0 && transferSnapshot != snapshot) {
        writefln("  transferring the solution of snapshot %d", transferSnapshot);
    }
    auto sol = new OldSolution(F, oldBlocks);
    writefln("lmr-amr adapt: %s snapshot %d, cycle %d -> %d", S.dir, snapshot, cycle, cycle + 1);
    writefln("  %dD, %d roots, %d leaves, max_level %d, block_size %s, sensor %s, f_refine %g, f_coarsen %g, buffer %d",
             dim, roots.length, F.leaves.length, P.maxLevel, bs[0 .. dim], P.sensor, P.fRefine, P.fCoarsen, P.bufferBlocks);

    // 2. Flags, buffer, 2:1 balance, coarsening.
    immutable size_t n = F.leaves.length;
    auto smax = new double[](n);
    size_t[][] nbrs; nbrs.length = n;
    foreach (i; 0 .. n) {
        smax[i] = leafSensorMax(F, sol, F.leaves[i]);
        nbrs[i] = F.allNeighbours(i);
    }
    auto prot = new bool[](n);
    foreach (i; 0 .. n) prot[i] = leafIsProtected(F, i, P);
    auto target = new int[](n);
    auto flag = new bool[](n);
    size_t nflagged = 0, nprotectedSkipped = 0;
    foreach (i, L; F.leaves) {
        target[i] = L.level;
        if (smax[i] > P.fRefine && L.level < P.maxLevel) {
            if (prot[i]) { ++nprotectedSkipped; continue; }
            flag[i] = true;
            ++nflagged;
        }
    }
    foreach (ring; 0 .. P.bufferBlocks) {
        auto grow = flag.dup;
        foreach (i; 0 .. n) {
            if (!flag[i]) continue;
            foreach (nb; nbrs[i]) {
                if (F.leaves[nb].level < P.maxLevel && !prot[nb] && F.leaves[nb].level <= F.leaves[i].level) grow[nb] = true;
            }
        }
        flag = grow;
    }
    foreach (i; 0 .. n) if (flag[i]) target[i] = F.leaves[i].level + 1;
    auto beforeBalance = target.dup;
    balanceTargets(F, target, nbrs);
    size_t nbalance = 0;
    foreach (i; 0 .. n) if (target[i] != beforeBalance[i]) ++nbalance;
    auto wantCoarsen = new bool[](n);
    foreach (i; 0 .. n) wantCoarsen[i] = (smax[i] < P.fCoarsen) && (target[i] == F.leaves[i].level);
    auto ncoarsened = coarsenFamilies(F, target, wantCoarsen, nbrs);
    size_t nrefined = 0;
    foreach (i; 0 .. n) if (target[i] > F.leaves[i].level) ++nrefined;
    auto newLeaves = applyTargets(F, target);
    writefln("  sensor: %d leaves flagged, %d added by buffer, %d by 2:1 balance, %d protected leaves left alone",
             nflagged, flag.count(true) - nflagged, nbalance, nprotectedSkipped);
    writefln("  refine %d leaves, coarsen %d families: %d -> %d leaves", nrefined, ncoarsened, n, newLeaves.length);
    if (newLeaves.length > P.maxBlocks) {
        throw new Exception(format("%d blocks would exceed max_blocks=%d", newLeaves.length, P.maxBlocks));
    }

    // 3. The new forest.
    auto NF = new Forest(dim, P.maxLevel, bs, roots);
    NF.setLeaves(newLeaves);
    reportLevels(NF);
    if (dryRun) {
        writeln("  dry run: nothing written.");
        return 0;
    }
    if (exists(outDir)) {
        if (!force) throw new Exception(outDir ~ " exists; use --force to replace it.");
        if (absolutePath(outDir) == absolutePath(S.dir)) throw new Exception("--out must differ from --sim-dir.");
        rmdirRecurse(outDir);
    }

    // 4. Grids, solution and boundary conditions per new leaf.
    StructuredGrid[] grids;
    double[][][] newData;
    TransferStats tstats;
    double newMass = 0.0;
    foreach (b, L; NF.leaves) {
        auto g = makeLeafGrid(NF, L, P.gridOrder, format("leaf-%d", b));
        foreach (f; 0 .. 2 * dim) {
            g.bcTags[f] = NF.faceOnRootBoundary(b, f) ? roots[L.root].grid.bcTags[f] : "";
        }
        grids ~= g;
        auto data = transferToLeaf(NF, sol, L, g, vars, vi, P.transfer == "linear",
                                   S.axisymmetric, S.trueCentroids, tstats);
        newMass += totalMass(data, vi);
        newData ~= data;
    }
    auto templates = findFullFaceTemplate(roots, dim);
    JSONValue[] blockJsons;
    size_t nFullFace = 0, nMapped = 0, nPhysical = 0;
    JSONValue[] connections;
    foreach (b, L; NF.leaves) {
        auto bj = deepCopy(roots[L.root].blockJson);
        bj["label"] = format("FluidBlock-%d", b);
        bj["nic"] = bs[0];
        bj["njc"] = bs[1];
        bj["nkc"] = (dim == 3) ? bs[2] : 1;
        foreach (f; 0 .. 2 * dim) {
            bj["boundary_" ~ face_name[f]] = leafFaceBC(NF, b, f, templates, P.joins == "conservative",
                                                        nFullFace, nMapped, nPhysical, connections);
        }
        blockJsons ~= bj;
    }
    writefln("  joins: %d full-face, %d coarse-fine (%s), %d physical", nFullFace, nMapped, P.joins, nPhysical);
    writefln("  transfer: %d linear, %d injected, %d averaged, %d fell back to injection",
             tstats.linear, tstats.injected, tstats.averaged, tstats.fallbacks);
    writefln("  mass: %.12e -> %.12e (relative change %.2e)", oldMass, newMass, (newMass - oldMass) / oldMass);

    // 5. Write the new simulation directory.
    writeSimulation(S, outDir, NF, roots, P, cycle + 1, grids, newData, blockJsons, connections, sol, vars);
    writefln("  wrote %s in %.2f s", outDir, sw.peek.total!"msecs" / 1000.0);
    return 0;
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
        a[0]["other_block"] = nb[0];
        bc["pre_recon_action"] = a;
        if (b < nb[0]) {
            JSONValue c = parseJSON("{}");
            c["idA"] = b; c["faceA"] = face_name[f]; c["idB"] = nb[0]; c["faceB"] = otherFace;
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
            gce["other_block"] = nb[0];
            gce["other_face"] = otherFace;
        } else {
            JSONValue[] ids, faces;
            foreach (n; nb) { ids ~= JSONValue(n); faces ~= JSONValue(otherFace); }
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

// --- Output ---

JSONValue vertexJSON(Vector3 v)
{
    JSONValue j = parseJSON("{}");
    j["x"] = v.x.re; j["y"] = v.y.re; j["z"] = v.z.re;
    return j;
}

JSONValue leafGridMetadata(const Forest F, size_t b, StructuredGrid g)
{
    const L = F.leaves[b];
    auto root = F.roots[L.root];
    JSONValue m = (root.gridMeta.type == JSONType.object) ? deepCopy(root.gridMeta) : parseJSON("{}");
    m["tag"] = format("Grid-%d", b);
    m["type"] = "structured_grid";
    m["dimensions"] = F.dim;
    m["niv"] = g.niv; m["njv"] = g.njv; m["nkv"] = g.nkv;
    m["nic"] = g.niv - 1; m["njc"] = g.njv - 1; m["nkc"] = (F.dim == 3) ? g.nkv - 1 : 1;
    immutable size_t zero = 0;
    size_t[3][] corners = [[zero, zero, zero], [g.niv - 1, zero, zero], [g.niv - 1, g.njv - 1, zero], [zero, g.njv - 1, zero]];
    if (F.dim == 3) {
        foreach (c; corners[0 .. 4].dup) corners ~= [c[0], c[1], g.nkv - 1];
    }
    foreach (ci, c; corners) m[format("p%d", ci)] = vertexJSON(g.vertices[g.single_index(c[0], c[1], c[2])]);
    JSONValue tags = parseJSON("{}");
    foreach (f; 0 .. 2 * F.dim) tags[face_name[f]] = g.bcTags[f];
    tags["dummy_entry_without_trailing_comma"] = "xxxx";
    m["bcTags"] = tags;
    m["gridArrayId"] = -1;
    return m;
}

/// Find the new block and cell under an old cell's centre (for history cells).
bool locateNewCell(const Forest NF, OldBlock ob, size_t oldCell, out size_t blk, out size_t cell)
{
    int[3] ci;
    ci[0] = cast(int)(oldCell % ob.nc[0]);
    ci[1] = cast(int)((oldCell / ob.nc[0]) % ob.nc[1]);
    ci[2] = cast(int)(oldCell / (cast(size_t) ob.nc[0] * ob.nc[1]));
    auto hp = cellCentreHalf(NF, ob.lo, ob.level, ci);
    long[3] p = 0;
    foreach (d; 0 .. NF.dim) p[d] = hp[d] / 2;
    foreach (li; NF.containing(ob.root, p)) {
        auto lo = NF.leafLo(NF.leaves[li]), hi = NF.leafHi(NF.leaves[li]);
        bool inside = true;
        foreach (d; 0 .. NF.dim) if (hp[d] < 2 * lo[d] || hp[d] >= 2 * hi[d]) inside = false;
        if (!inside) continue;
        immutable long cs = NF.cellSize(NF.leaves[li].level);
        size_t[3] c = 0;
        foreach (d; 0 .. NF.dim) c[d] = cast(size_t)((hp[d] - 2 * lo[d]) / (2 * cs));
        blk = li;
        cell = c[0] + NF.bs[0] * (c[1] + NF.bs[1] * c[2]);
        return true;
    }
    return false;
}

void writeSimulation(Simulation S, string outDir, const Forest NF, Root[] roots, const AmrParams P, int cycle,
                     StructuredGrid[] grids, double[][][] newData, JSONValue[] blockJsons,
                     JSONValue[] connections, OldSolution sol, const string[] vars)
{
    immutable size_t nb = NF.leaves.length;
    mkdirRecurse(buildPath(outDir, "grid"));
    mkdirRecurse(snapshotDir(outDir, 0));
    mkdirRecurse(buildPath(outDir, "amr", "base"));

    // Top-level files that do not depend on the block layout.
    foreach (e; dirEntries(S.dir, SpanMode.shallow)) {
        if (!e.isFile) continue;
        auto name = baseName(e.name);
        if (["config", "blocks.list", "mpimap", "fluidBlockArrays"].canFind(name)) continue;
        copy(e.name, buildPath(outDir, name));
    }

    // Runtime config.
    auto cfg = deepCopy(S.cfg);
    foreach (b; 0 .. S.nblocks) cfg.object.remove("block_" ~ to!string(b));
    foreach (b, bj; blockJsons) cfg["block_" ~ to!string(b)] = bj;
    cfg["nfluidblock"] = nb;
    if ("nfluidblockarrays" in cfg && cfg["nfluidblockarrays"].integer > 0) {
        writeln("  note: fluid block arrays are dropped (not needed without shock fitting or block marching).");
        cfg["nfluidblockarrays"] = 0;
    }
    if ("nhcell" in cfg && cfg["nhcell"].integer > 0) {
        foreach (h; 0 .. cfg["nhcell"].integer) {
            auto key = format("history-cell-%d", h);
            auto a = cfg[key].array;
            auto oldBlk = to!size_t(a[0].integer), oldCell = to!size_t(a[1].integer);
            size_t blk, cell;
            if (!locateNewCell(NF, sol.blocks[oldBlk], oldCell, blk, cell)) {
                throw new Exception(format("Cannot place history cell %d in the new blocks.", h));
            }
            cfg[key] = [blk, cell];
        }
        writefln("  history cells remapped: %d", cfg["nhcell"].integer);
    }
    writeJSON(buildPath(outDir, "config"), cfg);

    string[] labels;
    size_t[] ncells;
    foreach (b; 0 .. nb) { labels ~= format("FluidBlock-%d", b); ncells ~= NF.cellsPerLeaf(); }
    writeBlocksList(buildPath(outDir, "blocks.list"), labels, ncells);
    writeMpimap(buildPath(outDir, "mpimap"), nb);

    // Grids and grid metadata.
    foreach (b, g; grids) {
        writeStructuredGrid(g, staticGridFile(outDir, to!int(b), S.gridFmt), S.gridFmt);
        writeStructuredGrid(g, gridFile(outDir, 0, to!int(b), S.gridFmt), S.gridFmt);
        writeJSON(gridMetadataFile(outDir, to!int(b)), leafGridMetadata(NF, b, g));
    }
    JSONValue gm = parseJSON("{}");
    gm["ngrids"] = nb;
    gm["ngridarrays"] = 0;
    gm["grid-connections"] = connections;
    writeJSON(buildPath(outDir, "grid", "grid.metadata"), gm);

    // Snapshot 0000: the transferred solution.
    // Variable lists for every snapshot file type (fluid, and limiter/residual/gradient if prep asked for them).
    foreach (e; dirEntries(buildPath(S.dir, "snapshots"), "*.metadata", SpanMode.shallow)) {
        copy(e.name, buildPath(outDir, "snapshots", baseName(e.name)));
    }
    foreach (b, data; newData) writeFluidFile(fluidFile(outDir, 0, to!int(b), S.fieldFmt), S.fieldFmt, data);

    // AMR state: the base (roots) and the forest.
    if (S.hasForest) {
        foreach (e; dirEntries(buildPath(S.dir, "amr", "base"), SpanMode.shallow)) {
            copy(e.name, buildPath(outDir, "amr", "base", baseName(e.name)));
        }
    } else {
        JSONValue base = parseJSON("{}");
        JSONValue[] bjs, gms;
        foreach (r; roots) {
            writeStructuredGrid(r.grid, buildPath(outDir, "amr", "base", "grid-" ~ format(blkFmt, r.id) ~ gzExt(S.gridFmt)),
                                S.gridFmt);
            bjs ~= deepCopy(r.blockJson);
            gms ~= deepCopy(r.gridMeta);
        }
        base["blocks"] = bjs;
        base["grids"] = gms;
        writeJSON(buildPath(outDir, "amr", "base", "base-blocks.json"), base);
        auto bfile = buildPath(S.dir, "grid", "amr-boundary.json");
        if (exists(bfile)) copy(bfile, buildPath(outDir, "amr", "base", "amr-boundary.json"));
    }
    if (exists(buildPath(S.dir, "amr", "amr.json"))) {
        copy(buildPath(S.dir, "amr", "amr.json"), buildPath(outDir, "amr", "amr.json"));
    }
    JSONValue fj = parseJSON("{}");
    fj["version"] = 1;
    fj["cycle"] = cycle;
    fj["dimensions"] = NF.dim;
    fj["max_level"] = NF.maxLevel;
    fj["block_size"] = NF.bs[0 .. NF.dim].dup;
    fj["params"] = P.toJSON();
    JSONValue[] rootsJ;
    foreach (r; NF.roots) {
        JSONValue rj = parseJSON("{}");
        rj["id"] = r.id;
        rj["nc"] = r.nc[0 .. NF.dim].dup;
        rootsJ ~= rj;
    }
    fj["roots"] = rootsJ;
    JSONValue[] leavesJ;
    foreach (L; NF.leaves) leavesJ ~= JSONValue([cast(long) L.root, cast(long) L.level, L.idx[0], L.idx[1], L.idx[2]]);
    fj["leaves"] = leavesJ;
    writeJSON(buildPath(outDir, "amr", "forest.json"), fj);
}

// ---------------------------------------------------------------------------

int infoCommand(string[] args)
{
    string simDir = "lmrsim";
    getopt(args, "sim-dir", &simDir);
    auto S = readSimulation(simDir);
    if (!S.hasForest) {
        writefln("%s: %d blocks, no AMR forest (not adapted yet).", simDir, S.nblocks);
        return 0;
    }
    AmrParams P;
    P.updateFromJSON(S.forestJson["params"]);
    auto roots = readRoots(S);
    int[3] bs = 1;
    foreach (d; 0 .. S.dim) bs[d] = P.blockSize[d];
    auto F = new Forest(S.dim, P.maxLevel, bs, roots);
    Leaf[] leaves;
    foreach (lv; S.forestJson["leaves"].array) {
        auto a = lv.array.map!(v => v.integer).array;
        leaves ~= Leaf(to!int(a[0]), to!int(a[1]), [a[2], a[3], a[4]]);
    }
    F.setLeaves(leaves);
    writefln("%s: cycle %d, %d roots, %d leaves of %s cells", simDir, S.forestJson["cycle"].integer,
             roots.length, leaves.length, bs[0 .. S.dim]);
    reportLevels(F);
    return 0;
}

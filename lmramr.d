/**
 * lmr-amr: the offline tool of block-structured AMR for Eilmer 5.
 *
 *   lmr-amr adapt [options]      read a converged lmrsim, refine/coarsen, write a new lmrsim
 *   lmr-amr info  [options]      summarise the forest of an lmrsim
 *   lmr-amr snapshot [options]   one snapshot of an in-loop AMR run as a standalone lmrsim
 *
 * The adaptation core is in adapt.d, shared with the in-loop runtime (regrid.d).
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
import lmr.amr.adapt;
import lmr.amr.blocks;

immutable string usage = `lmr-amr: offline block-structured AMR for Eilmer 5 (lmr)

Usage:
  lmr-amr adapt [options]
  lmr-amr info  [--sim-dir=lmrsim]
  lmr-amr snapshot --snapshot=N --out=DIR [--sim-dir=lmrsim] [--ranks=N] [--force]
  lmr-amr vtk [--sim-dir=lmrsim] [--out=lmrsim/vtk-amr] [--snapshots=all|last|N,M,...] [--force]

vtk writes the snapshots of a run with in-loop AMR as VTK files, each with its
own blocks (cell data: the fluid variables, plus each block's AMR level and id),
and one ParaView time series over them all (amr.pvd): the mesh changes from
frame to frame. lmr built WITH_AMR=1 also reads such snapshots in its own
post-processing commands (lmr snapshot2vtk -a gives the same series).

snapshot turns snapshot N of a run with in-loop AMR (each snapshot has its own
blocks) into a standalone simulation directory whose snapshot 0000 is that
solution on that block layout, for lmr snapshot2vtk, extract-line, probe-flow...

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
  --ranks=N            MPI tasks to spread the blocks over, in forest order (default 1;
                       conservative joins only)
  --dry-run            report what would change; write nothing
  --force              replace --out if it exists
`;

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
        case "snapshot": return snapshotCommand(args[1 .. $]);
        case "vtk": return vtkCommand(args[1 .. $]);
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

Simulation readSimulation(string simDir, bool warnTransient = true)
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
    if (warnTransient && S.cfg["solver_mode"].str != "steady")
        stderr.writeln("lmr-amr: warning: Stage A adaptation is designed for steady runs; solver_mode is " ~
                       S.cfg["solver_mode"].str);
    return S;
}

/// Roots from the base (amr/base if the simulation has a forest, else its own blocks).
Root[] readRoots(Simulation S, int gridOrder)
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
    string[] notes;
    immutable size_t nsnap = loadBoundaryData(roots, S.dim, S.hasForest ? buildPath(S.dir, "amr", "base")
                                                                       : buildPath(S.dir, "grid"), gridOrder, notes);
    if (nsnap > 0) writefln("  curved-boundary data for %d of %d roots", nsnap, roots.length);
    foreach (s; notes) writeln("  WARNING: ", s);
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
    if (P.transfer == "linear-across") P.transfer = "linear"; // snapshots hold no ghost cells
    if (P.transfer != "linear" && P.transfer != "inject") throw new Exception("transfer must be linear or inject");
    if (P.joins != "conservative" && P.joins != "mapped") throw new Exception("joins must be conservative or mapped");
    if (P.sensor != "pressure_jump" && P.sensor != "density_jump")
        throw new Exception("sensor '" ~ P.sensor ~ "' is not implemented offline (pressure_jump, density_jump)");
    return P;
}

// ---------------------------------------------------------------------------

int adaptCommand(string[] args)
{
    string simDir = "lmrsim", outDir = "lmrsim-adapted";
    int snapshot = -1, transferSnapshot = -1, ranks = 1;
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
        "ranks", &ranks,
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
    auto roots = readRoots(S, P.gridOrder);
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
    auto choice = chooseLeaves(F, sol, P);
    auto newLeaves = choice.leaves;
    writefln("  sensor: %d leaves flagged, %d added by buffer, %d by 2:1 balance, %d protected leaves left alone",
             choice.nflagged, choice.nbuffer, choice.nbalance, choice.nprotected);
    writefln("  refine %d leaves, coarsen %d families: %d -> %d leaves", choice.nrefined, choice.ncoarsened, n, newLeaves.length);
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
    size_t nFullFace = 0, nMapped = 0, nPhysical = 0;
    JSONValue[] connections;
    JSONValue[] blockJsons = leafBlockJsons(NF, templates, P.joins == "conservative",
                                            nFullFace, nMapped, nPhysical, connections);
    writefln("  joins: %d full-face, %d coarse-fine (%s), %d physical", nFullFace, nMapped, P.joins, nPhysical);
    writefln("  transfer: %d linear, %d injected, %d averaged, %d fell back to injection; %d groups not energy-conserving",
             tstats.linear, tstats.injected, tstats.averaged, tstats.fallbacks, tstats.unconserved);
    writefln("  mass: %.12e -> %.12e (relative change %.2e)", oldMass, newMass, (newMass - oldMass) / oldMass);

    // 5. Write the new simulation directory.
    if (ranks > 1 && P.joins != "conservative") {
        throw new Exception("--ranks needs conservative joins: the mapped-cell search sees only local blocks.");
    }
    writeSimulation(S, outDir, NF, roots, P, cycle + 1, grids, newData, blockJsons, connections, sol, vars, ranks);
    writefln("  wrote %s in %.2f s", outDir, sw.peek.total!"msecs" / 1000.0);
    return 0;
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

/**
 * Find the new block and cell under an old cell's centre (for history cells). Where that
 * centre is a corner of the new cells, take the one on its lower side in every direction:
 * the first in forest order, as regrid.d does.
 */
bool locateNewCell(const Forest NF, OldBlock ob, size_t oldCell, out size_t blk, out size_t cell)
{
    int[3] ci;
    ci[0] = cast(int)(oldCell % ob.nc[0]);
    ci[1] = cast(int)((oldCell / ob.nc[0]) % ob.nc[1]);
    ci[2] = cast(int)(oldCell / (cast(size_t) ob.nc[0] * ob.nc[1]));
    auto hp = cellCentreHalf(NF, ob.lo, ob.level, ci);
    long[3] p = 0;
    foreach (d; 0 .. NF.dim) p[d] = (hp[d] - 1) / 2;
    foreach (li; NF.containing(ob.root, p)) {
        auto lo = NF.leafLo(NF.leaves[li]), hi = NF.leafHi(NF.leaves[li]);
        bool inside = true;
        foreach (d; 0 .. NF.dim) if (hp[d] - 1 < 2 * lo[d] || hp[d] - 1 >= 2 * hi[d]) inside = false;
        if (!inside) continue;
        immutable long cs = NF.cellSize(NF.leaves[li].level);
        size_t[3] c = 0;
        foreach (d; 0 .. NF.dim) c[d] = cast(size_t)((hp[d] - 1 - 2 * lo[d]) / (2 * cs));
        blk = li;
        cell = c[0] + NF.bs[0] * (c[1] + NF.bs[1] * c[2]);
        return true;
    }
    return false;
}

/// The place asked for of history point h (amr.json, from amr.lua); empty if it was given by block and cell.
double[] historyPlace(string simDir, size_t h)
{
    auto fname = buildPath(simDir, "amr", "amr.json");
    if (!exists(fname)) return null;
    auto j = readJSON(fname);
    if ("history_points" !in j || h >= j["history_points"].array.length) return null;
    return j["history_points"].array[h].array.map!(v => jsonDouble(v)).array;
}

/// The cell whose centre is nearest to p, the first of them in block order (as regrid.d chooses).
void nearestCell(StructuredGrid[] grids, const double[] p, int dim, out size_t blk, out size_t cell)
{
    double best = double.infinity;
    foreach (b, g; grids) {
        immutable size_t ni = g.niv - 1, nj = g.njv - 1, nk = (dim == 3) ? g.nkv - 1 : 1;
        foreach (k; 0 .. nk) foreach (j; 0 .. nj) foreach (i; 0 .. ni) {
            double[3] c = 0.0;
            immutable int n = (dim == 3) ? 8 : 4;
            foreach (m; 0 .. n) {
                auto v = g[i + (m & 1), j + ((m >> 1) & 1), k + (m >> 2)];
                c[0] += v.x.re / n; c[1] += v.y.re / n; c[2] += v.z.re / n;
            }
            double d = 0.0;
            foreach (q; 0 .. dim) d += (c[q] - p[q]) * (c[q] - p[q]);
            d = sqrt(d);
            if (d < best * (1.0 - 1.0e-9)) { best = d; blk = b; cell = i + ni * (j + nj * k); }
        }
    }
}

/// A base block as an old block (level 0).
OldBlock baseBlock(Root r)
{
    auto ob = new OldBlock();
    ob.id = r.id; ob.root = r.id; ob.level = 0; ob.lo = 0; ob.nc = r.nc;
    return ob;
}

void writeSimulation(Simulation S, string outDir, const Forest NF, Root[] roots, const AmrParams P, int cycle,
                     StructuredGrid[] grids, double[][][] newData, JSONValue[] blockJsons,
                     JSONValue[] connections, OldSolution sol, const string[] vars, int ranks = 1)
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
            // A snapshot of an in-loop run: the config names base blocks and cells.
            auto ob = (sol is null) ? baseBlock(roots[oldBlk]) : sol.blocks[oldBlk];
            if (!locateNewCell(NF, ob, oldCell, blk, cell)) {
                throw new Exception(format("Cannot place history cell %d in the new blocks.", h));
            }
            auto place = historyPlace(S.dir, h);
            if (place.length == 3) nearestCell(grids, place, NF.dim, blk, cell);
            cfg[key] = [blk, cell];
        }
        writefln("  history cells remapped: %d", cfg["nhcell"].integer);
    }
    writeJSON(buildPath(outDir, "config"), cfg);

    string[] labels;
    size_t[] ncells;
    foreach (b; 0 .. nb) { labels ~= format("FluidBlock-%d", b); ncells ~= NF.cellsPerLeaf(); }
    writeBlocksList(buildPath(outDir, "blocks.list"), labels, ncells);
    writeMpimap(buildPath(outDir, "mpimap"), partitionBlocks(ncells, ranks));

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
        foreach (name; boundaryFiles(buildPath(S.dir, "grid"))) {
            copy(buildPath(S.dir, "grid", name), buildPath(outDir, "amr", "base", name));
        }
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
    auto roots = readRoots(S, P.gridOrder);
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

// ---------------------------------------------------------------------------

/// Standalone simulation directory for one snapshot of an in-loop AMR run.
int snapshotCommand(string[] args)
{
    string simDir = "lmrsim", outDir;
    int snapshot = -1, ranks = 1;
    bool force = false;
    getopt(args, "sim-dir", &simDir, "snapshot", &snapshot, "out", &outDir, "force", &force, "ranks", &ranks);
    if (snapshot < 0 || outDir.length == 0) throw new Exception("snapshot needs --snapshot=N and --out=DIR");
    if (exists(outDir)) {
        if (!force) throw new Exception(outDir ~ " exists; use --force to replace it.");
        if (absolutePath(outDir) == absolutePath(simDir)) throw new Exception("--out must differ from --sim-dir.");
        rmdirRecurse(outDir);
    }
    auto S = readSimulation(simDir, false);
    auto fjName = buildPath(snapshotDir(simDir, snapshot), "amr-forest.json");
    auto vars = readFluidVariables(S.dir);
    if (!exists(fjName) || !readJSON(fjName)["adapted"].boolean) {
        // The base layout: the run's own blocks, unchanged.
        mkdirRecurse(snapshotDir(outDir, 0));
        foreach (e; dirEntries(S.dir, SpanMode.shallow)) {
            if (e.isFile) copy(e.name, buildPath(outDir, baseName(e.name)));
        }
        foreach (sub; ["grid", "amr"]) {
            if (!exists(buildPath(S.dir, sub))) continue;
            foreach (e; dirEntries(buildPath(S.dir, sub), SpanMode.depth)) {
                if (!e.isFile || e.name.canFind("/work/")) continue;
                auto dst = buildPath(outDir, relativePath(e.name, S.dir));
                mkdirRecurse(dirName(dst));
                copy(e.name, dst);
            }
        }
        foreach (e; dirEntries(buildPath(S.dir, "snapshots"), "*.metadata", SpanMode.shallow)) {
            copy(e.name, buildPath(outDir, "snapshots", baseName(e.name)));
        }
        foreach (b; 0 .. S.nblocks) {
            copy(fluidFile(S.dir, snapshot, b, S.fieldFmt), fluidFile(outDir, 0, b, S.fieldFmt));
        }
        if (ranks > 1) {
            size_t[] nc;
            foreach (b; 0 .. S.nblocks) {
                auto bj = S.cfg["block_" ~ to!string(b)];
                nc ~= bj["nic"].integer * bj["njc"].integer * (S.dim == 3 ? bj["nkc"].integer : 1);
            }
            writeMpimap(buildPath(outDir, "mpimap"), partitionBlocks(nc, ranks));
        }
        writefln("lmr-amr snapshot: %s snapshot %d has the base layout (%d blocks); wrote %s", simDir, snapshot,
                 S.nblocks, outDir);
        return 0;
    }
    auto fj = readJSON(fjName);
    AmrParams P;
    P.updateFromJSON(fj["params"]);
    immutable int dim = S.dim;
    int[3] bs = 1;
    foreach (d; 0 .. dim) bs[d] = P.blockSize[d];
    auto roots = readRoots(S, P.gridOrder);
    auto F = new Forest(dim, P.maxLevel, bs, roots);
    Leaf[] leaves;
    foreach (lv; fj["leaves"].array) {
        auto a = lv.array.map!(v => v.integer).array;
        leaves ~= Leaf(to!int(a[0]), to!int(a[1]), [a[2], a[3], a[4]]);
    }
    F.setLeaves(leaves);
    StructuredGrid[] grids;
    double[][][] data;
    if ("blocks" in fj) {
        // Run blocks (§19): the standalone directory has one block per leaf, cut from them (the grids are
        // the leaves' to the bit, so the solution is the same).
        auto lay = layoutFromList(F, fj["blocks"].array, true);
        double[][][] blockData;
        foreach (b, B; lay.blocks) {
            blockData ~= readFluidFile(fluidFile(S.dir, snapshot, to!int(b), S.fieldFmt), S.fieldFmt, vars.length,
                                       B.ncells());
        }
        foreach (li, L; leaves) {
            auto g = makeLeafGrid(F, L, P.gridOrder, format("leaf-%d", li));
            foreach (f; 0 .. 2 * dim) g.bcTags[f] = F.faceOnRootBoundary(li, f) ? roots[L.root].grid.bcTags[f] : "";
            grids ~= g;
            auto src = blockData[lay.blockOf[li]];
            auto idx = leafCellsInBlock(F, lay, li);
            auto d = new double[][](vars.length, idx.length);
            foreach (v; 0 .. vars.length) foreach (c, i; idx) d[v][c] = src[v][i];
            data ~= d;
        }
    } else {
        foreach (b; 0 .. leaves.length) {
            auto g = readStructuredGrid(gridFile(S.dir, snapshot, to!int(b), S.gridFmt), S.gridFmt);
            while (g.bcTags.length < 2 * dim) g.bcTags ~= "";
            foreach (f; 0 .. 2 * dim) g.bcTags[f] = F.faceOnRootBoundary(b, f) ? roots[leaves[b].root].grid.bcTags[f] : "";
            grids ~= g;
            data ~= readFluidFile(fluidFile(S.dir, snapshot, to!int(b), S.fieldFmt), S.fieldFmt, vars.length,
                                  F.cellsPerLeaf());
        }
    }
    size_t nFullFace, nCoarseFine, nPhysical;
    JSONValue[] connections;
    auto blockJsons = leafBlockJsons(F, findFullFaceTemplate(roots, dim), P.joins == "conservative",
                                     nFullFace, nCoarseFine, nPhysical, connections);
    writeSimulation(S, outDir, F, roots, P, 0, grids, data, blockJsons, connections, null, vars, ranks);
    JSONValue info = parseJSON("{}");
    // It runs on this mesh as it is: these blocks, with their coarse-fine joins, cannot be
    // the base blocks of another in-loop run.
    auto amrFile = buildPath(outDir, "amr", "amr.json");
    if (exists(amrFile)) {
        auto aj = readJSON(amrFile);
        aj["regrid_interval"] = 0;
        aj["steady_cycles"] = 0;
        writeJSON(amrFile, aj);
    }
    info["source"] = absolutePath(simDir);
    info["snapshot"] = snapshot;
    info["time"] = fj["time"];
    info["step"] = fj["step"];
    writeJSON(buildPath(outDir, "amr", "snapshot.json"), info);
    writefln("lmr-amr snapshot: %s snapshot %d (t = %g, step %d): %d blocks; wrote %s", simDir, snapshot,
             jsonDouble(fj["time"]), fj["step"].integer, leaves.length, outDir);
    reportLevels(F);
    return 0;
}

// ---------------------------------------------------------------------------

/// Simulation times by snapshot, from snapshots/snapshot-times-metadata (empty if there is none).
double[int] readSnapshotTimes(string simDir)
{
    double[int] times;
    auto fname = buildPath(simDir, "snapshots", "snapshot-times-metadata");
    if (!exists(fname)) return times;
    int current = -1;
    foreach (line; readText(fname).splitLines()) {
        auto s = line.strip();
        if (s.startsWith("'") && s.endsWith("':")) {
            current = to!int(s[1 .. $ - 2]);
        } else if (current >= 0 && s.startsWith("time:")) {
            times[current] = to!double(s["time:".length .. $].strip());
        }
    }
    return times;
}

/**
 * One structured block as a VTK XML StructuredGrid file, with raw binary
 * appended data: every fluid variable as cell data, plus the block's AMR level
 * and id (constant over the block).
 */
void writeVTS(string fname, StructuredGrid g, const string[] vars, const double[][] data, int level, int blockId)
{
    immutable size_t ni = g.niv - 1, nj = g.njv - 1, nk = (g.nkv > 1) ? g.nkv - 1 : 0;
    immutable size_t ncells = max(ni, 1) * max(nj, 1) * max(nk, 1);
    immutable size_t npts = g.niv * g.njv * g.nkv;
    auto head = appender!string();
    auto blob = appender!(ubyte[])();
    void addArray(string type, string name, int ncomp, const(ubyte)[] bytes)
    {
        formattedWrite(head, `<DataArray type="%s" Name="%s" NumberOfComponents="%d" format="appended" offset="%d"/>` ~ "\n",
                       type, name, ncomp, blob.data.length);
        ulong nbytes = bytes.length;
        blob.put((cast(ubyte*) &nbytes)[0 .. 8]);
        blob.put(bytes);
    }
    string extent = format("0 %d 0 %d 0 %d", ni, nj, nk);
    head.put(`<?xml version="1.0"?>` ~ "\n");
    head.put(`<VTKFile type="StructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">` ~ "\n");
    formattedWrite(head, `<StructuredGrid WholeExtent="%s">` ~ "\n" ~ `<Piece Extent="%s">` ~ "\n", extent, extent);
    head.put("<CellData>\n");
    foreach (v, name; vars) {
        if (name == "pos.x" || name == "pos.y" || name == "pos.z") continue;
        addArray("Float64", name, 1, cast(const(ubyte)[]) data[v][0 .. ncells]);
    }
    auto lev = new int[](ncells); lev[] = level;
    auto bid = new int[](ncells); bid[] = blockId;
    addArray("Int32", "level", 1, cast(const(ubyte)[]) lev);
    addArray("Int32", "block", 1, cast(const(ubyte)[]) bid);
    head.put("</CellData>\n<Points>\n");
    auto pts = new double[](3 * npts);
    foreach (p, vtx; g.vertices) { pts[3 * p] = vtx.x.re; pts[3 * p + 1] = vtx.y.re; pts[3 * p + 2] = vtx.z.re; }
    addArray("Float64", "Points", 3, cast(const(ubyte)[]) pts);
    head.put("</Points>\n</Piece>\n</StructuredGrid>\n<AppendedData encoding=\"raw\">\n_");
    auto f = File(fname, "wb");
    f.rawWrite(head.data);
    f.rawWrite(blob.data);
    f.rawWrite("\n</AppendedData>\n</VTKFile>\n");
    f.close();
}

/**
 * lmr-amr vtk: every snapshot (or the ones asked for) as VTK files, each with
 * its own block layout, and one ParaView time series (amr.pvd) over them all.
 */
int vtkCommand(string[] args)
{
    string simDir = "lmrsim", outDir;
    string which = "all";
    bool force = false;
    getopt(args, "sim-dir", &simDir, "out", &outDir, "snapshots", &which, "force", &force);
    if (outDir.length == 0) outDir = buildPath(simDir, "vtk-amr");
    auto S = readSimulation(simDir, false);
    auto vars = readFluidVariables(S.dir);
    auto avail = snapshotIndices(S.dir);
    if (avail.length == 0) throw new Exception("no snapshots in " ~ simDir);
    int[] snaps;
    if (which == "all") snaps = avail;
    else if (which == "last") snaps = [avail[$ - 1]];
    else snaps = which.split(",").map!(t => to!int(t.strip())).array;
    if (exists(outDir)) {
        if (!force && !exists(buildPath(outDir, "amr.pvd"))) {
            throw new Exception(outDir ~ " exists and is not an lmr-amr vtk output; use --force to replace it.");
        }
        rmdirRecurse(outDir);
    }
    mkdirRecurse(outDir);
    auto times = readSnapshotTimes(S.dir);
    auto pvd = appender!string();
    pvd.put(`<?xml version="1.0"?>` ~ "\n" ~ `<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">` ~ "\n<Collection>\n");
    size_t nfiles = 0;
    foreach (n; snaps) {
        if (!avail.canFind(n)) throw new Exception(format("snapshot %d is not in %s", n, simDir));
        immutable double t = (n in times) ? times[n] : cast(double) n;
        // The snapshot's blocks: leaves (with their own grids) or the base blocks.
        auto fjName = buildPath(snapshotDir(S.dir, n), "amr-forest.json");
        StructuredGrid[] grids;
        int[] levels;
        size_t[] ncells;
        if (exists(fjName) && readJSON(fjName)["adapted"].boolean) {
            auto fj = readJSON(fjName);
            size_t cpl = 1;
            foreach (v; fj["block_size"].array) cpl *= v.integer;
            if ("blocks" in fj) {
                // Run blocks (§19): each with its own level and size.
                foreach (b, bv; fj["blocks"].array) {
                    auto a = bv.array;
                    grids ~= readStructuredGrid(gridFile(S.dir, n, to!int(b), S.gridFmt), S.gridFmt);
                    levels ~= to!int(a[1].integer);
                    ncells ~= a[5].integer * a[6].integer * a[7].integer;
                }
            } else {
                foreach (b, lv; fj["leaves"].array) {
                    grids ~= readStructuredGrid(gridFile(S.dir, n, to!int(b), S.gridFmt), S.gridFmt);
                    levels ~= to!int(lv.array[1].integer);
                    ncells ~= cpl;
                }
            }
        } else {
            foreach (b; 0 .. S.nblocks) {
                auto bj = S.cfg["block_" ~ to!string(b)];
                if (bj["grid_type"].str != "structured_grid") {
                    throw new Exception(format("block %d is unstructured; lmr-amr vtk writes structured blocks only.", b));
                }
                auto gname = gridFile(S.dir, 0, b, S.gridFmt);
                if (!exists(gname)) gname = staticGridFile(S.dir, b, S.gridFmt);
                grids ~= readStructuredGrid(gname, S.gridFmt);
                levels ~= 0;
                ncells ~= bj["nic"].integer * bj["njc"].integer * (S.dim == 3 ? bj["nkc"].integer : 1);
            }
        }
        auto sub = format("s%04d", n);
        mkdirRecurse(buildPath(outDir, sub));
        foreach (b, g; grids) {
            auto data = readFluidFile(fluidFile(S.dir, n, to!int(b), S.fieldFmt), S.fieldFmt, vars.length, ncells[b]);
            auto rel = buildPath(sub, format("b%04d.vts", b));
            writeVTS(buildPath(outDir, rel), g, vars, data, levels[b], to!int(b));
            formattedWrite(pvd, `<DataSet timestep="%.17g" group="" part="%d" file="%s"/>` ~ "\n", t, b, rel);
            ++nfiles;
        }
        writefln("  snapshot %d (t = %g): %d blocks", n, t, grids.length);
    }
    pvd.put("</Collection>\n</VTKFile>\n");
    std.file.write(buildPath(outDir, "amr.pvd"), pvd.data);
    writefln("lmr-amr vtk: %d snapshots, %d block files; open %s in ParaView", snaps.length, nfiles,
             buildPath(outDir, "amr.pvd"));
    return 0;
}

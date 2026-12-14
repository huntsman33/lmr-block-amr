/**
 * regrid.d: in-loop block AMR for transient lmr runs (Stage B, step 2).
 * Compiled into lmr with -version=amr; called from the core through hooks:
 *
 *   H3  amr_init_thread_pool(), amr_initialise()   initTimeMarchingSimulation (timemarching.d)
 *   H4  amr_regrid_at_step_start()                 top of the time-stepping loop, before the
 *                                                  time-step size is chosen (R15)
 *   H5  amr_write_snapshot()                       writeSnapshotFiles_timemarching (timemarching.d)
 *
 * Every regrid_interval steps the pressure-jump sensor is evaluated on the
 * live cells (across joins through the ghost cells, which hold the neighbours'
 * data), the leaf set is chosen as offline (adapt.d: flags, buffer rings, 2:1
 * balance, family coarsening), and the blocks are changed in place:
 *   - a leaf that survives keeps its SFluidBlock (cells, grid, Lua state), and
 *     is only renumbered;
 *   - a new leaf gets a new SFluidBlock with a child grid (gridinterp.d) and
 *     the conservatively transferred solution (transfer.d);
 *   - blocks whose leaf disappears are dropped;
 *   - then every block join is rebuilt from the forest (full-face copies at the
 *     same level, conservative coarse-fine joins otherwise), and the ghost-cell
 *     geometry, exchange mappings and stencil data are set up again.
 * Block ids stay 0..n-1 in forest order, as the core expects.
 *
 * Snapshots (H5) carry the block layout: each snapshot directory gets the
 * leaf grids and amr-forest.json, and `lmr-amr snapshot` turns any snapshot
 * into a standalone simulation directory for the usual lmr tools.
 *
 * Scope: shared memory, transient (time-marching) runs, structured fluid
 * blocks, fixed grids, no solid blocks, history cells, loads or block marching,
 * and no restart from an adapted snapshot yet.
 */

module lmr.amr.regrid;

import core.memory : GC;
import std.algorithm;
import std.array;
import std.conv;
import std.datetime.stopwatch;
import std.file;
import std.format;
import std.json;
import std.math;
import std.parallelism;
import std.path;
import std.process : environment;
import std.stdio;
import std.string;

import geom;
import nm.number;
import ntypes.complex;
import util.lua;

import lmr.amr.adapt;
import lmr.amr.forest;
import lmr.amr.gridinterp;
import lmr.amr.simfiles : deepCopy, readJSON, writeJSON, writeStructuredGrid;
import lmr.amr.transfer;

import lmr.bc;
import lmr.block;
import lmr.fluidblock;
import lmr.fluidfvcell;
import lmr.fvcell;
import lmr.fvcellio;
import lmr.fvinterface;
import lmr.globalconfig;
import lmr.globaldata;
import lmr.init : initFluidBlocksGlobalCellIDStarts, orderBlocksBySize;
import lmr.amr.coarsefine;
import util.json_helper;
import lmr.lmrconfig;
import lmr.sfluidblock;
import lmr.simcore_exchange : exchange_ghost_cell_boundary_data, exchange_ghost_cell_geometry_data;
import lmr.simcore_gasdynamic_step : local_cfl_max, local_dt_allow, local_dt_allow_parab, local_invalid_cell_count;

// --- Hooks ---

/// H3a: with in-loop AMR the block count grows, so size the thread pool for all CPUs
/// (initThreadPool sized it for the base blocks). Must run before the pool is first used.
void amr_init_thread_pool(int maxCPUs)
{
    auto s = readSettings();
    if (!s.active) return;
    version(mpi_parallel) { return; }
    else { defaultPoolThreads(max(0, maxCPUs - 1)); }
}

/// H3b: set up the runtime once the base blocks, their flow and exchanges are initialised.
void amr_initialise(JSONValue cfgData, int snapshotStart)
{
    auto s = readSettings();
    if (!s.active) return;
    rt = new AmrRuntime(s.params, cfgData, snapshotStart);
}

/// H4: regrid if due. Called at the top of each step, before the time-step size is chosen.
void amr_regrid_at_step_start()
{
    if (rt is null) return;
    rt.regridIfDue();
}

/// H5: per-snapshot block layout (leaf grids and the forest).
void amr_write_snapshot(int tindx)
{
    if (rt is null) return;
    rt.writeSnapshot(tindx);
}

// --- Settings ---

private AmrRuntime rt;

private struct Settings {
    bool active;
    AmrParams params;
}

private Settings readSettings()
{
    Settings s;
    auto fname = buildPath(lmrCfg.simDir, "amr", "amr.json");
    if (!exists(fname)) return s;
    auto j = readJSON(fname);
    if (!("enabled" in j) || j["enabled"].type != JSONType.true_) return s;
    if ("mode" in j && j["mode"].str != "block") return s;
    if (GlobalConfig.solverMode != SolverMode.transient) return s; // steady runs adapt offline (lmr-amr)
    s.params.updateFromJSON(j);
    s.active = s.params.regridInterval > 0;
    return s;
}

// --- The runtime ---

class AmrRuntime {
public:
    AmrParams P;
    int dim;
    int[3] bs = 1;
    Root[] roots;
    Forest F;                // roots and the current leaves (F.leaves[i] is block i once haveLeaves)
    bool haveLeaves;         // false until the first regrid: the blocks are then the base blocks
    OldBlock[] boxes;        // per current block: root, level, lo, nc
    StructuredGrid[] grids;  // per current block
    BCTemplates templates;
    FVCellIO cio;
    string[] vars;
    VarIndex vi;
    string workDir;
    size_t nRegrids, nChanges, nCreated, nDropped;
    double secondsInRegrid = 0.0;
    bool verbose;            // LMR_AMR_VERBOSE=1: one line per regrid
    // Time per regrid phase (ms), for the verbose report.
    double[string] phaseMs;
    string[] phaseOrder;
    StopWatch lap;
    void mark(string name)
    {
        immutable double ms = lap.peek.total!"usecs" / 1.0e3;
        lap.reset();
        if (name !in phaseMs) { phaseMs[name] = 0.0; phaseOrder ~= name; }
        phaseMs[name] += ms;
    }

    this(AmrParams P, JSONValue cfgData, int snapshotStart)
    {
        alias cfg = GlobalConfig;
        this.P = P;
        dim = cfg.dimensions;
        foreach (d; 0 .. dim) bs[d] = P.blockSize[d];
        checkScope(snapshotStart);
        foreach (b; 0 .. cfg.nFluidBlocks) {
            auto sb = cast(SFluidBlock) globalBlocks[b];
            auto r = new Root();
            r.id = b;
            r.grid = sb.grid;
            r.blockJson = deepCopy(cfgData["block_" ~ to!string(b)]);
            r.gridMeta = parseJSON("{}");
            r.nc = [to!int(sb.nic), to!int(sb.njc), (dim == 3) ? to!int(sb.nkc) : 1];
            while (r.grid.bcTags.length < 2 * dim) r.grid.bcTags ~= "";
            roots ~= r;
        }
        auto bfile = buildPath(lmrCfg.gridDirectory, "amr-boundary.json");
        if (dim == 2 && exists(bfile)) loadSnapData(roots, readJSON(bfile));
        F = new Forest(dim, P.maxLevel, bs, roots);
        F.setLeaves(F.levelZeroLeaves());
        foreach (r; roots) {
            auto ob = new OldBlock();
            ob.id = r.id; ob.root = r.id; ob.level = 0; ob.lo = 0; ob.nc = r.nc;
            boxes ~= ob;
            grids ~= r.grid;
        }
        templates = findFullFaceTemplate(roots, dim);
        vars = buildFluidVariables();
        cio = createFVCellIO(FieldVarsType.fluid, vars);
        vi = VarIndex(vars);
        verbose = environment.get("LMR_AMR_VERBOSE", "0") == "1";
        workDir = buildPath(lmrCfg.simDir, "amr", "work");
        if (exists(workDir)) rmdirRecurse(workDir);
        mkdirRecurse(workDir);
        writeBase();
        std.file.write(buildPath(lmrCfg.simDir, "amr", "regrid.log"),
                       format("# step time blocks seconds-in-regrid (cells per block: %d)\n", F.cellsPerLeaf()));
        if (cfg.is_master_task) {
            writefln("AMR: in-loop block refinement, %d base blocks, block_size %s, max_level %d, " ~
                     "regrid every %d steps, sensor %s (refine > %g, coarsen < %g), buffer %d",
                     roots.length, bs[0 .. dim], P.maxLevel, P.regridInterval, P.sensor,
                     P.fRefine, P.fCoarsen, P.bufferBlocks);
        }
    }

    void regridIfDue()
    {
        if (SimState.step % P.regridInterval != 0) return;
        auto sw = StopWatch(AutoStart.yes);
        // At the start, repeat so that features in the initial state reach the finest level.
        immutable int passes = (SimState.step == 0) ? max(1, P.maxLevel) : 1;
        foreach (pass; 0 .. passes) {
            ++nRegrids;
            if (!regridOnce()) break;
        }
        secondsInRegrid += sw.peek.total!"usecs" / 1.0e6;
        // The block count over the run (for cell-step costs): one line per regrid.
        std.file.append(buildPath(lmrCfg.simDir, "amr", "regrid.log"),
                        format("%d %.10e %d %.4f\n", SimState.step, SimState.time, localFluidBlocks.length,
                               secondsInRegrid));
        if (SimState.step % (P.regridInterval * 100) == 0 && GlobalConfig.is_master_task) {
            writefln("AMR: step %d, %d blocks (%d cells); %d regrids, %d changed the mesh " ~
                     "(+%d / -%d blocks), %.1f s in regrid", SimState.step, localFluidBlocks.length,
                     localFluidBlocks.length * F.cellsPerLeaf(), nRegrids, nChanges, nCreated, nDropped,
                     secondsInRegrid);
        }
    }

    /// One adaptation of the block set. Returns true if the blocks changed.
    bool regridOnce()
    {
        alias cfg = GlobalConfig;
        immutable size_t nOld = localFluidBlocks.length;
        lap.reset(); lap.start();
        foreach (k; phaseOrder) phaseMs[k] = 0.0;
        // 1. Sensor on the live blocks. Fill the ghost cells first, so that the jumps
        // across joins compare current states (blocks made by a previous pass at the
        // same step have never been exchanged).
        exchange_ghost_cell_boundary_data(SimState.time, 0, 0);
        foreach (blk; parallel(localFluidBlocks, 1)) blk.applyPreReconAction(SimState.time, 0, 0);
        foreach (i, blk; localFluidBlocks) {
            boxes[i].sensor.length = blk.cells.length;
            boxes[i].data = null;
        }
        foreach (i, blk; parallel(localFluidBlocks, 1)) liveSensor(blk, boxes[i].sensor);
        auto sol = new OldSolution(F, boxes);
        // 2. The new leaf set.
        auto sw = StopWatch(AutoStart.yes);
        auto choice = chooseLeaves(F, sol, P);
        Leaf[] newLeaves = choice.leaves;
        immutable double tChoose = sw.peek.total!"usecs" / 1.0e3;
        mark("sensor+choose");
        scope(exit) {
            if (verbose && cfg.is_master_task) {
                string phases;
                foreach (k; phaseOrder) if (phaseMs[k] > 0.05) phases ~= format(" %s %.1f", k, phaseMs[k]);
                writefln("AMR regrid step %d: %d -> %d blocks; flagged %d, buffer %d, balance %d, " ~
                         "refined %d, coarsened %d families; total %.1f ms:%s",
                         SimState.step, nOld, newLeaves.length, choice.nflagged, choice.nbuffer, choice.nbalance,
                         choice.nrefined, choice.ncoarsened, sw.peek.total!"usecs" / 1.0e3, phases);
            }
        }
        if (haveLeaves && newLeaves == F.leaves) return false;
        if (newLeaves.length > P.maxBlocks) {
            throw new Exception(format("AMR: %d blocks would exceed max_blocks=%d", newLeaves.length, P.maxBlocks));
        }
        auto NF = new Forest(dim, P.maxLevel, bs, roots);
        NF.setLeaves(newLeaves);
        // 3. Which current blocks survive as new leaves.
        size_t[LeafKey] currentOfLeaf;
        foreach (i, b; boxes) {
            if (b.nc[0 .. dim] != bs[0 .. dim]) continue;
            long[3] idx = 0;
            foreach (d; 0 .. dim) idx[d] = b.lo[d] / NF.leafSize(d, b.level);
            currentOfLeaf[LeafKey(b.root, b.level, idx[0], idx[1], idx[2])] = i;
        }
        auto keptFrom = new long[](newLeaves.length);
        auto oldKept = new bool[](nOld);
        foreach (n, L; newLeaves) {
            keptFrom[n] = -1;
            if (auto p = Forest.keyOf(L) in currentOfLeaf) {
                keptFrom[n] = *p;
                oldKept[*p] = true;
            }
        }
        mark("forest");
        // 4. Grids and solutions for the new leaves, from the blocks that go.
        foreach (i, blk; localFluidBlocks) {
            if (!oldKept[i]) boxes[i].data = extractData(blk);
        }
        StructuredGrid[] newGrids; newGrids.length = newLeaves.length;
        double[][][] newData; newData.length = newLeaves.length;
        TransferStats tstats;
        foreach (n, L; parallel(newLeaves, 1)) {
            if (keptFrom[n] >= 0) continue;
            TransferStats ts;
            auto g = makeLeafGrid(NF, L, P.gridOrder, format("leaf-%d", n));
            foreach (f; 0 .. 2 * dim) g.bcTags[f] = NF.faceOnRootBoundary(n, f) ? roots[L.root].grid.bcTags[f] : "";
            newGrids[n] = g;
            newData[n] = transferToLeaf(NF, sol, L, g, vars, vi, P.transfer == "linear",
                                        cfg.axisymmetric, cfg.true_centroids, ts);
        }
        mark("transfer");
        // 5-6. Rebuild the core's block set (boundary conditions are made per face, as needed).
        auto oldBlocks = localFluidBlocks.dup;
        rebuildBlocks(NF, keptFrom, oldBlocks, newGrids, newData);
        // 7. The runtime's own view of the new blocks.
        OldBlock[] newBoxes;
        StructuredGrid[] grids2;
        foreach (n, L; newLeaves) {
            auto ob = new OldBlock();
            ob.id = to!int(n); ob.root = L.root; ob.level = L.level; ob.lo = NF.leafLo(L); ob.nc = bs;
            newBoxes ~= ob;
            grids2 ~= (keptFrom[n] >= 0) ? grids[keptFrom[n]] : newGrids[n];
        }
        size_t created = newLeaves.length - oldKept.count(true);
        nCreated += created;
        nDropped += nOld - oldKept.count(true);
        boxes = newBoxes;
        grids = grids2;
        F = NF;
        haveLeaves = true;
        ++nChanges;
        return true;
    }

    /// The sensor of every interior cell of blk: the largest relative jump to a face
    /// neighbour, including the ghost cells of block joins (they hold the neighbours' data).
    void liveSensor(FluidBlock blk, double[] sensor)
    {
        sensor[] = 0.0;
        immutable bool useRho = (P.sensor == "density_jump");
        foreach (f; blk.faces) {
            auto L = f.left_cell, R = f.right_cell;
            if (L is null || R is null) continue;
            if (f.is_on_boundary && !startsWith(blk.bc[f.bc_id].type, "exchange_")) continue;
            immutable double qL = useRho ? L.fs.gas.rho.re : L.fs.gas.p.re;
            immutable double qR = useRho ? R.fs.gas.rho.re : R.fs.gas.p.re;
            immutable double s = fabs(qL - qR) / fmin(qL, qR);
            if (!L.is_ghost) sensor[L.id] = fmax(sensor[L.id], s);
            if (!R.is_ghost) sensor[R.id] = fmax(sensor[R.id], s);
        }
    }

    /// All fluid variables of a block's cells, data[var][cell], as in a snapshot file.
    double[][] extractData(FluidBlock blk)
    {
        auto data = new double[][](vars.length, blk.cells.length);
        foreach (v, name; vars) {
            foreach (c, cell; blk.cells) data[v][c] = cio[cast(FVCell) cell, name];
        }
        return data;
    }

    /// Retired leaf blocks, reused for new leaves (every leaf has the same cell count).
    SFluidBlock[] pool;
    enum size_t maxPool = 512;

    /**
     * Make the core's block set match NF. Leaves kept from the current set keep
     * their blocks (renumbered); the others reuse retired blocks from the pool,
     * or are built new. Boundary conditions are made afresh, from the forest,
     * for every face of a reused or new block and for every face of a kept block
     * whose neighbours changed; a kept face with the same neighbours keeps its
     * effects, which refer to blocks and cells, not ids.
     */
    void rebuildBlocks(Forest NF, long[] keptFrom, FluidBlock[] oldBlocks, StructuredGrid[] newGrids,
                       double[][][] newData)
    {
        alias cfg = GlobalConfig;
        immutable size_t n = NF.leaves.length;
        // Retire the blocks that go: leaves to the pool, base blocks of another size for good.
        auto keptOld = new bool[](oldBlocks.length);
        foreach (k; keptFrom) if (k >= 0) keptOld[k] = true;
        foreach (i, blk; oldBlocks) {
            if (keptOld[i]) continue;
            auto sb = cast(SFluidBlock) blk;
            if (boxes[i].nc[0 .. dim] == bs[0 .. dim] && pool.length < maxPool) {
                pool ~= sb;
            } else {
                foreach (bc; blk.bc) bc.finalize();
                blk.finalize();
            }
        }
        // Blocks for the new leaves: kept, reused or new.
        auto newConfig = new LocalConfig[](n);
        auto newGlobal = new Block[](n);
        SFluidBlock[] fresh, reused;
        auto dirty = new bool[](n);   // geometry, ghost cells or joins changed
        foreach (b; 0 .. n) {
            SFluidBlock blk;
            if (keptFrom[b] >= 0) {
                blk = cast(SFluidBlock) oldBlocks[keptFrom[b]];
            } else if (pool.length > 0) {
                blk = pool[$ - 1];
                pool.length -= 1;
                reused ~= blk;
                dirty[b] = true;
            } else {
                newConfig[b] = new LocalConfig(to!int(b));
                dirty[b] = true;
                continue; // built below, once dedicatedConfig is in place
            }
            blk.id = to!int(b);
            blk.myConfig.universe_blk_id = to!int(b);
            if (blk.myL) { lua_pushinteger(blk.myL, b); lua_setglobal(blk.myL, "blkId"); }
            newConfig[b] = blk.myConfig;
            newGlobal[b] = blk;
        }
        dedicatedConfig = newConfig;
        JSONValue[size_t] freshJson;
        foreach (b; 0 .. n) {
            if (newGlobal[b] !is null) continue;
            freshJson[b] = leafJson(NF, b);
            auto blk = new SFluidBlock(to!int(b), freshJson[b]);
            newGlobal[b] = blk;
            fresh ~= blk;
        }
        globalBlocks = newGlobal;
        cfg.nFluidBlocks = to!int(n);
        cfg.nBlocks = to!int(n);
        int[] ranks; ranks.length = n;
        int[] ids;
        foreach (b; 0 .. n) ids ~= to!int(b);
        cfg.mpi_rank_for_block = cast(shared) ranks;
        cfg.localFluidBlockIds = cast(shared) ids;
        localFluidBlocks.length = 0;
        foreach (b; 0 .. n) localFluidBlocks ~= cast(FluidBlock) globalBlocks[b];
        mark("retire+ids");
        // New blocks: as initFluidBlocksBasic and initFluidBlocksMemoryAllocation do at start-up.
        foreach (blk; fresh) {
            blk.myConfig.init_gas_model_bits();
            blk.init_workspace();
            blk.init_lua_globals();
            blk.init_boundary_conditions(freshJson[blk.id]);
            foreach (bc; blk.bc) bc.post_bc_construction();
        }
        foreach (blk; fresh) {
            auto gname = buildPath(workDir, format("grid-%06d", blk.id) ~ (cfg.grid_format == "gziptext" ? ".gz" : ""));
            writeStructuredGrid(newGrids[blk.id], gname, cfg.grid_format);
            blk.init_grid_and_flow_arrays(gname);
            remove(gname);
        }
        mark("new-blocks");
        // Reused blocks: the new leaf's grid, block settings and boundaries.
        BoundaryCondition[] newBCs;
        foreach (blk; reused) {
            immutable size_t b = blk.id;
            auto rj = roots[NF.leaves[b].root].blockJson;
            blk.label = format("FluidBlock-%d", b);
            blk.active = getJSONbool(rj, "active", true);
            blk.omegaz = getJSONdouble(rj, "omegaz", 0.0);
            blk.may_be_turbulent = getJSONbool(rj, "may_be_turbulent", true);
            auto g = newGrids[b];
            foreach (v; 0 .. g.vertices.length) blk.grid.vertices[v] = g.vertices[v];
            foreach (f; 0 .. 2 * dim) blk.grid.bcTags[f] = g.bcTags[f];
            blk.sync_vertices_from_underlying_grid(0);
            foreach (f; 0 .. 2 * dim) newBCs ~= replaceBC(blk, f, faceBC(NF, b, f));
        }
        // Kept blocks: new boundary conditions where the neighbours changed.
        foreach (b; 0 .. n) {
            if (keptFrom[b] < 0) continue;
            auto blk = cast(SFluidBlock) globalBlocks[b];
            foreach (f; 0 .. 2 * dim) {
                if (!faceChanged(to!size_t(keptFrom[b]), b, NF, f)) continue;
                newBCs ~= replaceBC(blk, f, faceBC(NF, b, f));
                dirty[b] = true;
            }
        }
        foreach (blk; fresh) foreach (bc; blk.bc) newBCs ~= bc;
        mark("boundaries");
        // Geometry (ghost cells extrapolated again; joins overwrite them below), zones and flow.
        SFluidBlock[] dirtyBlocks;
        foreach (b; 0 .. n) if (dirty[b]) dirtyBlocks ~= cast(SFluidBlock) globalBlocks[b];
        foreach (blk; parallel(dirtyBlocks, 1)) blk.compute_primary_cell_geometric_data(0);
        foreach (blk; dirtyBlocks) {
            if (keptFrom[blk.id] >= 0) continue;
            blk.identify_reaction_zones(0);
            blk.identify_turbulent_zones(0);
            blk.identify_suppress_reconstruction_zones();
            blk.identify_suppress_viscous_stresses_zones();
        }
        foreach (blk; parallel(dirtyBlocks, 1)) {
            if (keptFrom[blk.id] < 0) setFlow(blk, newData[blk.id]);
        }
        mark("geometry+flow");
        setUpFullFaceCopies(newBCs);
        mark("exchange-setup");
        exchange_ghost_cell_geometry_data();
        mark("ghost-geometry");
        foreach (blk; parallel(dirtyBlocks, 1)) {
            blk.compute_least_squares_setup(0);
            blk.precompute_stencil_data(0);
        }
        // Coarse-fine effects find their partners now, while the ids in their descriptions are current.
        foreach (bc; newBCs) {
            foreach (gce; bc.preReconAction) {
                if (auto p = cast(GhostCellAmrProlong) gce) p.prepare();
                if (auto r = cast(GhostCellAmrRestrict) gce) r.prepare();
            }
            foreach (bfe; bc.postConvFluxAction ~ bc.postDiffFluxAction) {
                if (auto x = cast(BFE_AmrReflux) bfe) x.prepare();
            }
        }
        mark("stencils");
        initFluidBlocksGlobalCellIDStarts();
        localFluidBlocksBySize.length = 0;
        orderBlocksBySize();
        local_dt_allow.length = localFluidBlocks.length + localSolidBlocks.length;
        local_cfl_max.length = localFluidBlocks.length;
        local_dt_allow_parab.length = localFluidBlocks.length;
        local_invalid_cell_count.length = localFluidBlocks.length;
    }

    /// The runtime-config entry of leaf b of NF ("block_N"), for building a new block.
    JSONValue leafJson(Forest NF, size_t b)
    {
        size_t nf, nm, np;
        JSONValue[] conn;
        return leafBlockJson(NF, b, templates, true, nf, nm, np, conn);
    }

    /// The boundary condition of face f of leaf b of NF.
    JSONValue faceBC(Forest NF, size_t b, int f)
    {
        size_t nf, nm, np;
        JSONValue[] conn;
        return leafFaceBC(NF, b, f, templates, true, nf, nm, np, conn);
    }

    /// Did the leaves across face f change between the current forest (leaf iOld) and NF (leaf bNew)?
    bool faceChanged(size_t iOld, size_t bNew, Forest NF, int f)
    {
        if (!haveLeaves) return true;
        auto a = F.faceNeighbours(iOld, f, -1).map!(m => Forest.keyOf(F.leaves[m])).array;
        auto c = NF.faceNeighbours(bNew, f, -1).map!(m => Forest.keyOf(NF.leaves[m])).array;
        sort!((x, y) => [x.root, x.level, x.i, x.j, x.k] < [y.root, y.level, y.i, y.j, y.k])(a);
        sort!((x, y) => [x.root, x.level, x.i, x.j, x.k] < [y.root, y.level, y.i, y.j, y.k])(c);
        return a != c;
    }

    /**
     * Give face f of blk a new boundary condition from its description, as the core
     * builds them, keeping the face lists that the block's arrays filled in.
     */
    BoundaryCondition replaceBC(SFluidBlock blk, int f, JSONValue j)
    {
        auto old = blk.bc[f];
        auto bc = make_BC_from_json(j, blk.id, f);
        if (bc.ghost_cell_data_available) {
            auto f0 = old.faces[0];
            auto ghosts = (old.outsigns[0] == 1) ? f0.right_cells : f0.left_cells;
            if (ghosts.length < 2) {
                throw new Exception(format("AMR: block %d face %s has no ghost cells for its new boundary %s",
                                           blk.id, face_name[f], bc.type));
            }
        }
        bc.faces = old.faces;
        bc.outsigns = old.outsigns;
        old.finalize();
        blk.bc[f] = bc;
        bc.post_bc_construction();
        // Faces on physical boundaries reconstruct from the interior only.
        immutable bool interiorOnly = !startsWith(bc.type, "exchange_");
        foreach (face; bc.faces) {
            if (f % 2 == 1) blk.facedata.left_interior_only[face.id] = interiorOnly;
            else blk.facedata.right_interior_only[face.id] = interiorOnly;
        }
        return bc;
    }

    /// Set up the cell mappings of the new full-face copies (as initMappedCellDataExchange does for all).
    void setUpFullFaceCopies(BoundaryCondition[] bcs)
    {
        GhostCellFullFaceCopy[] ffc;
        foreach (bc; bcs) {
            foreach (gce; bc.preReconAction) {
                if (auto p = cast(GhostCellFullFaceCopy) gce) ffc ~= p;
            }
        }
        foreach (p; ffc) {
            if (p.check_cell_mapping() != 0) throw new Exception("AMR: a full-face join does not match its neighbour.");
        }
        foreach (p; ffc) p.set_up_cell_mapping_phase0();
        foreach (p; ffc) p.set_up_cell_mapping_phase1();
        foreach (p; ffc) p.set_up_cell_mapping_phase2();
    }

    /// Fill a new block's cells from transferred data, as initFluidBlocksFlowField does from a file.
    void setFlow(FluidBlock blk, double[][] data)
    {
        foreach (v, name; vars) {
            if (name == "pos.x" || name == "pos.y" || name == "pos.z") continue;
            foreach (c, cell; blk.cells) cio[cast(FVCell) cell, name] = data[v][c];
        }
        foreach (iface; blk.faces) iface.gvel.clear();
        foreach (cell; blk.cells) {
            version(multi_species_gas) {
                foreach (i; 0 .. cell.fs.gas.massf.length) cell.fs.gas.rho_s[i] = cell.fs.gas.massf[i] * cell.fs.gas.rho;
            }
            cell.encode_conserved(0, 0, blk.omegaz);
            if (0 != cell.decode_conserved(0, 0, blk.omegaz)) {
                throw new Exception(format("AMR: bad decode_conserved in new block %d cell %d", blk.id, cell.id));
            }
        }
        blk.set_cell_dt_chem(-1.0);
    }

    void checkScope(int snapshotStart)
    {
        alias cfg = GlobalConfig;
        void no(bool bad, string what) {
            if (bad) throw new Exception("In-loop AMR does not support " ~ what ~ " yet.");
        }
        version(mpi_parallel) { no(true, "MPI runs (use lmr run, shared memory)"); }
        no(cfg.nSolidBlocks > 0, "solid blocks");
        no(cfg.grid_motion != GridMotion.none, "moving grids");
        no(cfg.block_marching, "block marching");
        no(cfg.hcells.length > 0, "history cells");
        no(cfg.write_loads || cfg.compute_run_time_loads, "loads");
        no(cfg.udf_source_terms, "user-defined source terms");
        no(cfg.solve_electric_field, "the electric field solver");
        no(cfg.n_ghost_cell_layers != 2, "n_ghost_cell_layers other than 2");
        foreach (b; 0 .. cfg.nFluidBlocks) {
            no(cast(SFluidBlock) globalBlocks[b] is null, "unstructured blocks");
        }
        if (snapshotStart > 0) {
            no(exists(buildPath(snapshotDirectory(snapshotStart), "amr-forest.json")),
               "restarting from an adapted snapshot");
        }
        if (P.regridInterval % cfg.cfl_count != 0) {
            throw new Exception(format("config.amr.regrid_interval (%d) must be a multiple of cfl_count (%d), " ~
                                       "so that the time step is recomputed right after each regrid.",
                                       P.regridInterval, cfg.cfl_count));
        }
        if (P.joins != "conservative") throw new Exception("In-loop AMR needs config.amr.joins = \"conservative\".");
        foreach (d; 0 .. dim) {
            if (bs[d] < 4) throw new Exception("In-loop AMR needs block_size >= 4 in every direction.");
        }
    }

    /// The base blocks, once, so that lmr-amr can rebuild any snapshot's layout.
    void writeBase()
    {
        auto dir = buildPath(lmrCfg.simDir, "amr", "base");
        mkdirRecurse(dir);
        JSONValue base = parseJSON("{}");
        JSONValue[] bjs, gms;
        foreach (r; roots) {
            writeStructuredGrid(r.grid, buildPath(dir, format("grid-%04d", r.id) ~
                                                  (GlobalConfig.grid_format == "gziptext" ? ".gz" : "")),
                                GlobalConfig.grid_format);
            bjs ~= deepCopy(r.blockJson);
            gms ~= parseJSON("{}");
        }
        base["blocks"] = bjs;
        base["grids"] = gms;
        writeJSON(buildPath(dir, "base-blocks.json"), base);
        auto bfile = buildPath(lmrCfg.gridDirectory, "amr-boundary.json");
        if (exists(bfile)) copy(bfile, buildPath(dir, "amr-boundary.json"));
    }

    void writeSnapshot(int tindx)
    {
        foreach (blk; localFluidBlocks) {
            auto sb = cast(SFluidBlock) blk;
            sb.write_underlying_grid(gridFilename(tindx, blk.id));
        }
        JSONValue fj = parseJSON("{}");
        fj["version"] = 1;
        fj["dimensions"] = dim;
        fj["max_level"] = P.maxLevel;
        fj["block_size"] = bs[0 .. dim].dup;
        fj["params"] = P.toJSON();
        fj["time"] = SimState.time;
        fj["step"] = SimState.step;
        fj["nblocks"] = cast(long) localFluidBlocks.length;
        fj["adapted"] = haveLeaves;
        JSONValue[] leavesJ;
        if (haveLeaves) {
            foreach (L; F.leaves) leavesJ ~= JSONValue([cast(long) L.root, cast(long) L.level, L.idx[0], L.idx[1], L.idx[2]]);
        }
        fj["leaves"] = leavesJ;
        writeJSON(buildPath(snapshotDirectory(tindx), "amr-forest.json"), fj);
    }
}

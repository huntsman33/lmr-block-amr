/**
 * regrid.d: in-loop block AMR for transient lmr runs (Stage B, step 2).
 * Compiled into lmr with -version=amr; called from the core through hooks:
 *
 *   H3  amr_init_thread_pool(), amr_initialise()   initTimeMarchingSimulation (timemarching.d)
 *       amr_base_flow_snapshot()                   the snapshot the base blocks' flow is read from
 *   H4  amr_regrid_at_step_start()                 top of the time-stepping loop, before the
 *                                                  time-step size is chosen (R15)
 *   H5  amr_write_snapshot()                       writeSnapshotFiles_timemarching (timemarching.d)
 *   H12 amr_base_mpimap()                          initLocalBlocks (init.d): the base blocks' MPI map
 *   H13 amr_history_filename()                     history.d: one file per history point, whatever its cell
 *   H14 amr_in_loop()                              history and loads output (timemarching.d): no forced collection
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
 * leaf grids and amr-forest.json. lmr's post-processing reads them through
 * hook H6 (post.d); `lmr-amr vtk` writes them all as a ParaView time series,
 * and `lmr-amr snapshot` turns any snapshot into a standalone directory.
 *
 * Restart (`lmr run --snapshot-start=N`) from an adapted snapshot: the core
 * builds the base blocks as usual, from the initial snapshot's grids and (H3c)
 * flow, and amr_initialise() then replaces them with snapshot N's leaves: the
 * forest from its amr-forest.json, and each leaf's grid and flow from its files,
 * read exactly as written. The run then continues as if it had not stopped.
 *
 * Under MPI (Stage C) every rank holds the whole forest and makes the same
 * choices: the sensor maxima of the current leaves are shared, the new leaves
 * are spread over the ranks in forest order (partitionBlocks), and each rank
 * receives the old blocks its new leaves need (a leaf that only changes rank
 * moves with its conserved quantities, exactly). Other ranks' blocks are
 * shells, as the core keeps them, and stay with their leaf; a join is made
 * afresh only where the leaves across it or their ranks changed, and
 * coarse-fine joins reach other ranks through proxies (halo.d).
 *
 * History cells: a history point is a fixed place. After every change of the mesh
 * it moves to the cell whose centre is nearest (the core's own rule at prep), on
 * whichever rank holds it, and keeps writing to the file named after its base
 * cell; the pos and vol columns tell which cell each line came from.
 *
 * Loads: the leaves carry the boundary groups of their base blocks, so the core
 * writes one file per leaf face on a group's boundary, under the block ids of that
 * moment. The faces summed for run-time loads are listed again after each change.
 *
 * Scope: transient (time-marching) runs, structured fluid blocks, fixed grids,
 * no solid blocks or block marching; under MPI, an explicit update scheme.
 */

module lmr.amr.regrid;

import core.memory : GC;
import core.time : MonoTime;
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
import std.range : iota;
import std.stdio;
import std.string;
import std.typecons : tuple;

import geom;
import nm.number;
import ntypes.complex;
import util.lua;

import lmr.amr.adapt;
import lmr.amr.blocks;
import lmr.amr.forest;
import lmr.amr.gridinterp;
import lmr.amr.halo;
import lmr.amr.richardson;
import lmr.amr.simfiles : deepCopy, readFluidFile, readFluidVariables, readJSON, readStructuredGrid, writeJSON,
                          writeStructuredGrid;
import lmr.amr.startstate;
import lmr.amr.transfer;

import lmr.bc;
import lmr.block;
import lmr.fluidblock;
import lmr.flowstate : FlowState;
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

/**
 * H3c: the snapshot whose flow files the core reads into the base blocks.
 * An adapted snapshot holds leaf blocks, which do not match the base blocks, so
 * the base blocks then start from the initial snapshot (whose grids they are
 * built from, for fixed grids) and amr_initialise() restores the leaves.
 */
int amr_base_flow_snapshot(int snapshotStart)
{
    if (snapshotStart <= 0 || !snapshotIsAdapted(snapshotStart)) return snapshotStart;
    if (!readSettings().active) {
        throw new Exception(format("Snapshot %d holds AMR leaf blocks. Restart it with in-loop AMR enabled " ~
                                   "(config.amr with regrid_interval > 0, transient), or make a standalone " ~
                                   "directory from it with `lmr-amr snapshot --snapshot=%d --out=DIR/lmrsim`.",
                                   snapshotStart, snapshotStart));
    }
    return lmrCfg.initialFieldDir;
}

/**
 * H12: the MPI map of the base blocks (lmrsim/mpimap, as its lines) for a run on
 * nranks ranks. With in-loop AMR the leaves are spread over the ranks at every
 * regrid, and on restart, so the base blocks only have to give every rank a start:
 * a map that does not fit the number of ranks (from prep, or written for a run on
 * another count) is replaced by a spread of the base blocks over the ranks
 * (partitionBlocks, by cells). A map that fits, and any map without in-loop AMR,
 * is returned as it is.
 */
string[] amr_base_mpimap(string[] lines, int nranks)
{
    if (!readSettings().active || GlobalConfig.nSolidBlocks > 0) return lines;
    auto used = new bool[](nranks);
    bool fits = true;
    foreach (line; lines) {
        auto content = line.strip();
        if (content.length == 0 || content.startsWith("#")) continue;
        auto tokens = content.split();
        immutable int task = to!int(tokens[1]);
        if (task < 0 || task >= nranks) { fits = false; break; }
        used[task] = true;
    }
    if (fits && used.all) return lines;
    size_t[] cells;
    foreach (b; 0 .. GlobalConfig.nFluidBlocks) cells ~= (cast(FluidBlock) globalBlocks[b]).ncells_expected;
    if (cells.length < nranks) {
        throw new Exception(format("In-loop AMR on %d MPI ranks needs at least as many base blocks; there are %d. " ~
                                   "Split the base grid into more blocks.", nranks, cells.length));
    }
    auto rank = partitionBlocks(cells, nranks);
    if (GlobalConfig.is_master_task) {
        writefln("AMR: lmrsim/mpimap does not fit %d MPI ranks; the %d base blocks are spread over them instead " ~
                 "(the leaves are spread at every regrid and on restart).", nranks, cells.length);
    }
    string[] mapped = [format("# indx mpiTask (in-loop AMR, %d ranks)", nranks)];
    foreach (b, r; rank) mapped ~= format("%4d %4d", b, r);
    return mapped;
}

/// H3b: set up the runtime once the base blocks, their flow and exchanges are initialised.
void amr_initialise(JSONValue cfgData, int snapshotStart)
{
    // Under MPI, proxies of the remote partners of the joins in the configuration.
    amrSetUpStaticHalos(cfgData);
    auto s = readSettings();
    if (!s.active) return;
    if (s.params.subcycle) {
        import lmr.amr.subcycle : checkSubcycleScope;
        checkSubcycleScope();
    }
    rt = new AmrRuntime(s.params, cfgData, snapshotStart);
}

/// Subcycling (subcycle.d) is on for this run.
bool amr_subcycle_enabled() { return rt !is null && !rt.steady && rt.P.subcycle; }

/// The finest level allowed (config.amr.max_level).
int amr_subcycle_max_level() { return (rt is null) ? 0 : rt.P.maxLevel; }

/// The AMR level of block id (0 before the first regrid, when the blocks are the base blocks).
int amr_block_level(int id)
{
    if (rt is null || !rt.haveLeaves) return 0;
    return rt.boxes[id].level;
}

/// How many times the mesh has changed so far (the time step is then checked at once).
long amr_mesh_changes() { return (rt is null) ? 0 : rt.nChanges; }

/// The cells at each level, over all ranks.
size_t[] amr_level_cells()
{
    auto n = new size_t[](amr_subcycle_max_level() + 1);
    if (rt is null) return n;
    foreach (b; rt.boxes) n[rt.haveLeaves ? b.level : 0] += b.ncells();
    return n;
}

/// H4: regrid if due. Called at the top of each step, before the time-step size is chosen.
void amr_regrid_at_step_start()
{
    if (rt is null) return;
    rt.regridIfDue();
}

// --- Steady (Newton-Krylov) runs: hooks H7, and H5 for their snapshots ---

/**
 * H7a, at the top of a Newton-Krylov step: regrid if an adaptation cycle is due
 * (the last step converged on this mesh, or the relative residual has fallen by
 * steady_drop since the last regrid). Returns true if the blocks changed; the
 * solver then sets up its workspace, preconditioner and residual again.
 */
bool amr_nk_regrid_if_due(int step, double relativeResidual)
{
    if (rt is null || !rt.steady) return false;
    return rt.steadyRegridIfDue(step, relativeResidual);
}

/**
 * H7b, at the stopping checks: the solution has converged on this mesh. Returns
 * true (do not stop) while adaptation cycles remain: the next step regrids.
 */
bool amr_nk_converged(int step)
{
    if (rt is null || !rt.steady) return false;
    return rt.steadyConverged(step);
}

/// H5 for Newton-Krylov snapshots: the block layout of snapshot iSnap, written at step `step`.
void amr_nk_write_snapshot(int iSnap, int step)
{
    if (rt is null) return;
    SimState.step = step;
    rt.writeSnapshot(iSnap);
}

/**
 * Newton-Krylov keeps its last total_snapshots snapshots, moving each down one
 * place before writing a new last one. It renames the files of the current
 * blocks, but with in-loop AMR each snapshot has its own blocks: move whole
 * snapshot directories instead (grids and amr-forest.json go with them), and
 * leave the last one empty for the new snapshot. Returns false (the solver's own
 * shuffle) without in-loop AMR.
 */
bool amr_nk_shuffle_snapshots(int totalSnapshots)
{
    if (rt is null) return false;
    if (GlobalConfig.is_master_task) {
        foreach (i; 2 .. totalSnapshots + 1) {
            auto to = snapshotDirectory(i - 1), from = snapshotDirectory(i);
            if (exists(to)) rmdirRecurse(to);
            if (exists(from)) rename(from, to);
        }
        mkdirRecurse(snapshotDirectory(totalSnapshots));
    }
    amrBarrier();
    return true;
}

/// H5: per-snapshot block layout (leaf grids and the forest).
void amr_write_snapshot(int tindx)
{
    if (rt is null) return;
    rt.writeSnapshot(tindx);
}

/**
 * H13: the file of history point ih. The core names it after the block and cell the
 * point is in, which change with the mesh; it stays named after the base cell instead.
 */
string amr_history_filename(size_t ih, string fileName)
{
    if (rt is null || ih >= rt.histBase.length) return fileName;
    return historyFilename(ih, rt.histBase[ih][0], rt.histBase[ih][1]);
}

/// H14: is in-loop AMR on? The core then skips its full garbage collection after each history or loads write.
bool amr_in_loop() { return rt !is null; }

// --- Settings ---

// Shared by all threads: worker threads of parallel loops look up block levels through it.
private __gshared AmrRuntime rt;

private string forestFile(int tindx) { return buildPath(snapshotDirectory(tindx), "amr-forest.json"); }

/// Does snapshot tindx hold leaf blocks (rather than the base blocks)?
private bool snapshotIsAdapted(int tindx)
{
    auto fname = forestFile(tindx);
    if (!exists(fname)) return false;
    auto j = readJSON(fname);
    return ("adapted" in j) && j["adapted"].type == JSONType.true_;
}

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
    s.params.updateFromJSON(j);
    if (GlobalConfig.solverMode == SolverMode.transient) {
        s.active = s.params.regridInterval > 0;
    } else if (GlobalConfig.solverMode == SolverMode.steady) {
        // Steady runs adapt in the loop only when asked to; otherwise offline (lmr-amr adapt).
        s.active = s.params.steadyCycles > 0;
    }
    return s;
}

// --- The runtime ---

class AmrRuntime {
public:
    AmrParams P;
    int dim;
    int[3] bs = 1;
    Root[] roots;
    Forest F;                // roots and the current leaves
    Layout lay;              // their run blocks (lay.blocks[i] is block i once haveLeaves; §19)
    int mergeDepth;          // run blocks of up to 2^mergeDepth leaves per direction (0: one per leaf)
    bool leafEdgeTransfer;   // LMR_AMR_LEAF_EDGE_SLOPES: transfer from old run blocks as from their leaves
    const(size_t[])[] blockNbrs; // neighbour lists of the current blocks (null until known)
    bool haveLeaves;         // false until the first regrid: the blocks are then the base blocks
    // Steady (Newton-Krylov) runs: adaptation cycles, triggered by convergence or a residual drop.
    bool steady;
    int cyclesDone;
    bool pendingRegrid;
    double relAtLastRegrid = 1.0; // relative residual just after the last regrid (NaN: not yet known)
    OldBlock[] boxes;        // per current block: root, level, lo, nc
    int me, nranks = 1;      // this MPI rank and the number of ranks (0 and 1 in shared memory)
    int[] rankOf;            // MPI rank of each current block
    const(size_t[])[] nbrs;  // neighbour lists of the current leaves (null until needed)
    double[] costs;          // costs of the current leaves, for the partition under MPI (null if unknown)
    size_t nbrsSearched;     // leaves whose neighbours the last regrid searched again
    size_t geomJoins, geomJoinsAll; // full-face joins of this rank whose ghost geometry the last regrid copied, of all
    bool geomAll;            // LMR_AMR_GEOM_ALL=1: copy the ghost geometry of every join (for comparison)
    RichardsonSensor richardson; // the "richardson" sensor (null: not in use)
    AmrRuntime fineRun;          // in its shadow runtime: the runtime of the run itself (else null)
    BCTemplates templates;
    FVCellIO cio;
    string[] vars;
    VarIndex vi;
    StartStates start;       // the initial state at the refined levels (null: not in use; §23)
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
        steady = (cfg.solverMode == SolverMode.steady);
        dim = cfg.dimensions;
        foreach (d; 0 .. dim) bs[d] = P.blockSize[d];
        mergeDepth = P.mergeDepth(dim);
        // LMR_AMR_LEAF_EDGE_SLOPES=1 (for tests): prolong and transfer as if leaf edges inside a run block were
        // block edges, which makes merged runs give exactly the solution of unmerged ones.
        if (environment.get("LMR_AMR_LEAF_EDGE_SLOPES", "0") == "1") {
            foreach (d; 0 .. dim) amrLeafEdgeCells[d] = bs[d];
            leafEdgeTransfer = true; // from the first regrid on (old base blocks are read whole, as without merging)
        }
        checkScope(snapshotStart);
        version(mpi_parallel) {
            me = cfg.mpi_rank_for_local_task;
            nranks = cfg.mpi_size;
            foreach (r; cfg.mpi_rank_for_block) rankOf ~= r;
        } else {
            rankOf = new int[](cfg.nFluidBlocks);
        }
        foreach (b; 0 .. cfg.nFluidBlocks) {
            auto sb = cast(SFluidBlock) globalBlocks[b];
            auto r = new Root();
            r.id = b;
            // Every rank needs every base grid (for the forest); remote ones come from their files.
            // A copy, not the block's own grid: a leaf-sized base block is later reused for another
            // leaf, which overwrites its grid.
            r.grid = (rankOf[b] == me) ? new StructuredGrid(sb.grid)
                : readStructuredGrid(gridFilename(lmrCfg.initialFieldDir, b), cfg.grid_format);
            r.blockJson = deepCopy(cfgData["block_" ~ to!string(b)]);
            r.gridMeta = parseJSON("{}");
            r.nc = [to!int(sb.nic), to!int(sb.njc), (dim == 3) ? to!int(sb.nkc) : 1];
            while (r.grid.bcTags.length < 2 * dim) r.grid.bcTags ~= "";
            roots ~= r;
        }
        string[] notes;
        loadBoundaryData(roots, dim, lmrCfg.gridDirectory, P.gridOrder, notes);
        if (cfg.is_master_task) foreach (s; notes) writeln("AMR WARNING: ", s);
        F = new Forest(dim, P.maxLevel, bs, roots);
        F.setLeaves(F.levelZeroLeaves());
        foreach (r; roots) {
            auto ob = new OldBlock();
            ob.id = r.id; ob.root = r.id; ob.level = 0; ob.lo = 0; ob.nc = r.nc;
            boxes ~= ob;
        }
        templates = findFullFaceTemplate(roots, dim);
        vars = buildFluidVariables();
        cio = createFVCellIO(FieldVarsType.fluid, vars);
        vi = VarIndex(vars);
        verbose = environment.get("LMR_AMR_VERBOSE", "0") == "1";
        geomAll = environment.get("LMR_AMR_GEOM_ALL", "0") == "1";
        amrTimeEffects = verbose;
        // A work directory per rank (grids of new blocks pass through files).
        auto workTop = buildPath(lmrCfg.simDir, "amr", "work");
        if (cfg.is_master_task) {
            if (exists(workTop)) rmdirRecurse(workTop);
            mkdirRecurse(workTop);
            writeBase();
        }
        amrBarrier();
        workDir = buildPath(workTop, format("rank-%d", me));
        mkdirRecurse(workDir);
        if (sensorNames(P.sensor).canFind("richardson")) richardson = new RichardsonSensor(this);
        initHistoryPoints();
        if (snapshotStart == 0 && !steady && P.exactStart) {
            start = new StartStates(lmrCfg.simDir, cfg.field_format, vars, F);
            if (start.length == 0) start = null;
        }
        if (snapshotStart > 0 && snapshotIsAdapted(snapshotStart)) restore(snapshotStart);
        if (cfg.is_master_task) startRegridLog(snapshotStart);
        if (cfg.is_master_task) {
            string when = steady
                ? format("%d steady cycles (on convergence%s)", P.steadyCycles,
                         P.steadyDrop > 0 ? format(" or a residual drop of %g", P.steadyDrop) : "")
                : format("regrid every %d steps", P.regridInterval);
            writefln("AMR: in-loop block refinement, %d base blocks, block_size %s%s, max_level %d, " ~
                     "%s, sensor %s (refine > %g, coarsen < %g), buffer %d",
                     roots.length, bs[0 .. dim],
                     mergeDepth > 0 ? format(" (run blocks up to %s)", P.runBlockSize[0 .. dim]) : "",
                     P.maxLevel, when, P.sensor, P.fRefine, P.fCoarsen, P.bufferBlocks);
        }
    }

    /**
     * The runtime of main's shadow, the block set that the Richardson sensor compares it with (richardson.d):
     * the same base blocks on every second grid line, and leaves of half the cells, so that leaf (root, level,
     * idx) is the same place in both. It starts without blocks; rebuildBlocks and adopt make them.
     */
    this(AmrRuntime main)
    {
        fineRun = main;
        P = main.P;
        dim = main.dim;
        foreach (d; 0 .. dim) {
            bs[d] = main.bs[d] / 2;
            P.blockSize[d] /= 2;
            P.runBlockSize[d] /= 2;
        }
        mergeDepth = main.mergeDepth;
        me = main.me;
        nranks = main.nranks;
        foreach (m; main.roots) {
            auto r = new Root();
            r.id = m.id;
            r.nc = m.nc;
            foreach (d; 0 .. dim) r.nc[d] /= 2;
            r.grid = new StructuredGrid(r.nc[0] + 1, r.nc[1] + 1, (dim == 3) ? r.nc[2] + 1 : 1, m.grid.label);
            foreach (k; 0 .. r.grid.nkv) foreach (j; 0 .. r.grid.njv) foreach (i; 0 .. r.grid.niv) {
                r.grid.vertices[r.grid.single_index(i, j, k)] = m.grid.vertices[m.grid.single_index(2 * i, 2 * j, 2 * k)];
            }
            r.grid.bcTags = m.grid.bcTags.dup;
            r.blockJson = deepCopy(m.blockJson);
            r.gridMeta = parseJSON("{}");
            roots ~= r;
        }
        F = new Forest(dim, P.maxLevel, bs, roots);
        templates = main.templates;
        vars = main.vars;
        cio = main.cio;
        vi = main.vi;
        workDir = buildPath(main.workDir, "shadow");
        mkdirRecurse(workDir);
    }

    MonoTime loopStart;
    bool loopStarted;
    long finestSinceRegrid;  // subcycling: substeps of the finest level since the last regrid

    void regridIfDue()
    {
        if (!loopStarted) { loopStart = MonoTime.currTime; loopStarted = true; }
        if (P.subcycle) {
            // With subcycling the interval counts substeps of the finest level (those of the
            // step just taken), so that features move as far between regrids as without it.
            import lmr.amr.subcycle : amr_subcycle_finest_substeps;
            if (SimState.step > 0) finestSinceRegrid += amr_subcycle_finest_substeps();
            if (SimState.step > 0 && finestSinceRegrid < P.regridInterval) return;
            finestSinceRegrid = 0;
        } else if (SimState.step % P.regridInterval != 0) {
            return;
        }
        auto sw = StopWatch(AutoStart.yes);
        // At the start, repeat so that features in the initial state reach the finest level.
        immutable int passes = (SimState.step == 0) ? max(1, P.maxLevel) : 1;
        foreach (pass; 0 .. passes) {
            ++nRegrids;
            if (!regridOnce()) break;
        }
        secondsInRegrid += sw.peek.total!"usecs" / 1.0e6;
        // The block count over the run (for cell-step costs): one line per regrid.
        if (GlobalConfig.is_master_task) {
            std.file.append(buildPath(lmrCfg.simDir, "amr", "regrid.log"),
                            format("%d %.10e %d %.4f %d\n", SimState.step, SimState.time, boxes.length,
                                   secondsInRegrid, totalCells()));
        }
        if (nRegrids % 100 == 0 && GlobalConfig.is_master_task) {
            writefln("AMR: step %d, %d blocks (%d cells); %d regrids, %d changed the mesh " ~
                     "(+%d / -%d blocks), %.1f s in regrid", SimState.step, boxes.length,
                     totalCells(), nRegrids, nChanges, nCreated, nDropped,
                     secondsInRegrid);
        }
    }

    /// H7a: one adaptation cycle of a steady run, if due. Returns true if the blocks changed.
    bool steadyRegridIfDue(int step, double rel)
    {
        if (isNaN(relAtLastRegrid)) relAtLastRegrid = rel; // the first step after a regrid sets the baseline
        bool due = pendingRegrid;
        if (!due && P.steadyDrop > 0.0 && cyclesDone < P.steadyCycles && rel <= P.steadyDrop * relAtLastRegrid) {
            due = true;
        }
        if (!due) return false;
        pendingRegrid = false;
        ++cyclesDone;
        SimState.step = step;
        auto sw = StopWatch(AutoStart.yes);
        immutable size_t before = boxes.length;
        ++nRegrids;
        immutable bool changed = regridOnce();
        if (changed) resetJacobianStencils();
        secondsInRegrid += sw.peek.total!"usecs" / 1.0e6;
        if (GlobalConfig.is_master_task) {
            std.file.append(buildPath(lmrCfg.simDir, "amr", "regrid.log"),
                            format("%d %.10e %d %.4f %d\n", step, rel, boxes.length, secondsInRegrid, totalCells()));
            writefln("AMR: steady cycle %d of %d at step %d (relative residual %.3e): %d -> %d blocks (%d cells), %.2f s",
                     cyclesDone, P.steadyCycles, step, rel, before, boxes.length, totalCells(),
                     sw.peek.total!"usecs" / 1.0e6);
        }
        relAtLastRegrid = double.nan;
        return changed;
    }

    /**
     * The solver gathers each cell's Jacobian stencil by appending to its cell_list
     * and face_list (FluidBlock.initialize_jacobian), and sets up the preconditioner
     * again after a regrid: kept and reused blocks must start from empty lists, or
     * their stencils come out doubled. Ghost cells gather lists too.
     */
    void resetJacobianStencils()
    {
        foreach (blk; localFluidBlocks) {
            foreach (c; blk.cells) { c.cell_list.length = 0; c.face_list.length = 0; }
            foreach (f; blk.faces) {
                foreach (c; f.left_cells) { c.cell_list.length = 0; c.face_list.length = 0; }
                foreach (c; f.right_cells) { c.cell_list.length = 0; c.face_list.length = 0; }
            }
        }
    }

    /// H7b: converged on this mesh. While cycles remain, regrid at the next step instead of stopping.
    bool steadyConverged(int step)
    {
        if (cyclesDone >= P.steadyCycles) return false;
        pendingRegrid = true;
        if (GlobalConfig.is_master_task) {
            writefln("AMR: converged on this mesh at step %d; adaptation cycle %d of %d follows.",
                     step, cyclesDone + 1, P.steadyCycles);
        }
        return true;
    }

    /// One adaptation of the block set. Returns true if the blocks changed.
    bool regridOnce()
    {
        alias cfg = GlobalConfig;
        immutable size_t nOld = boxes.length;
        nbrsSearched = 0;
        lap.reset(); lap.start();
        foreach (k; phaseOrder) phaseMs[k] = 0.0;
        // 1. Sensor on the live blocks. Fill the ghost cells first, so that the jumps
        // across joins compare current states (blocks made by a previous pass at the
        // same step have never been exchanged).
        exchange_ghost_cell_boundary_data(SimState.time, 0, 0);
        foreach (blk; parallel(localFluidBlocks, 1)) blk.applyPreReconAction(SimState.time, 0, 0);
        mark("ghosts");
        immutable bool withGhosts = (P.transfer == "linear-across");
        foreach (b; boxes) { b.sensor = null; b.data = null; b.ghosts = withGhosts; }
        foreach (blk; localFluidBlocks) boxes[blk.id].sensor.length = blk.cells.length;
        foreach (blk; parallel(localFluidBlocks, 1)) liveSensor(blk, boxes[blk.id].sensor);
        if (richardson !is null) {
            mark("sensor");
            auto e = richardson.evaluate();
            foreach (blk; localFluidBlocks) {
                auto s = boxes[blk.id].sensor;
                double[] g;
                if (P.richardsonGate > 0.0) {
                    g = new double[](s.length);
                    faceJumps(blk, g, true, true, true);
                }
                foreach (c; 0 .. s.length) {
                    double r = richardsonOnJumpScale(e[blk.id][c], P);
                    if (g !is null) r = fmin(r, gateOnJumpScale(g[c], P));
                    s[c] = fmax(s[c], r);
                }
            }
            mark("richardson");
        }
        auto sol = new OldSolution(F, boxes);
        // 2. The new leaf set. Each rank evaluates the leaves on its own blocks; with the
        // maxima shared, every rank makes the same choice.
        auto sw = StopWatch(AutoStart.yes);
        auto smax = new double[](F.leaves.length);
        foreach (i, L; F.leaves) smax[i] = (ownerOfLeaf(i) == me) ? leafSensorMax(F, sol, L) : 0.0;
        mark("sensor");
        amrAllreduceMax(smax);
        mark("share");
        if (nbrs is null) {
            nbrs = allNeighbourLists(F);
            mark("neighbours");
        }
        auto choice = chooseLeavesFromSensor(F, smax, P, nbrs);
        Leaf[] newLeaves = choice.leaves;
        mark("choose");
        scope(exit) {
            if (verbose && cfg.is_master_task) {
                string phases;
                foreach (k; phaseOrder) if (phaseMs[k] > 0.05) phases ~= format(" %s %.1f", k, phaseMs[k]);
                writefln("AMR regrid step %d: %d -> %d leaves; flagged %d, buffer %d, balance %d, " ~
                         "refined %d, coarsened %d families; %s neighbours searched %d; ghost geometry %d of %d joins; " ~
                         "total %.1f ms:%s",
                         SimState.step, F.leaves.length, newLeaves.length, choice.nflagged, choice.nbuffer, choice.nbalance,
                         choice.nrefined, choice.ncoarsened,
                         mergeDepth > 0 && haveLeaves ? format("%d run blocks (%d merged);", lay.blocks.length, lay.nMerged()) : "",
                         nbrsSearched, geomJoins, geomJoinsAll,
                         sw.peek.total!"usecs" / 1.0e3, phases);
            }
        }
        if (haveLeaves && newLeaves == F.leaves) return false;
        if (newLeaves.length > P.maxBlocks) {
            throw new Exception(format("AMR: %d blocks would exceed max_blocks=%d", newLeaves.length, P.maxBlocks));
        }
        auto NF = new Forest(F); // same roots: shares the point hash
        NF.setLeaves(newLeaves);
        auto NL = chooseRunBlocks(NF, mergeDepth, true);
        immutable size_t n = NL.blocks.length;
        mark("run-blocks");
        // 3. Which current blocks survive as new blocks (the same box), and which current leaves as new leaves.
        // Before the first regrid the blocks are the base blocks: only leaf-sized ones can survive, as without
        // merging, so that a run gives the same solution with run blocks and without (§19).
        size_t[BlockKey] currentOfBox;
        foreach (i, b; boxes) {
            if (!haveLeaves && b.nc[0 .. dim] != bs[0 .. dim]) continue;
            currentOfBox[BlockKey(b.root, b.level, b.lo, b.nc)] = i;
        }
        auto keptFrom = new long[](n);
        size_t nKept = 0;
        foreach (b; 0 .. n) {
            keptFrom[b] = -1;
            if (auto p = blockKey(NL.blocks[b]) in currentOfBox) { keptFrom[b] = *p; ++nKept; }
        }
        auto leafKeptFrom = new long[](NF.leaves.length);
        foreach (li, L; NF.leaves) {
            leafKeptFrom[li] = -1;
            if (haveLeaves) if (auto p = F.find(L)) leafKeptFrom[li] = *p;
        }
        mark("forest");
        // The new leaves' neighbour lists, carried over where nothing changed around them,
        // their costs, and the blocks' ranks (by cost under MPI, in forest order).
        auto searched = new bool[](NF.leaves.length);
        size_t[][] newNbrs;
        if (haveLeaves && nbrs !is null) {
            newNbrs = carryNeighbours(F, NF, nbrs, leafKeptFrom, nbrsSearched, searched);
        } else {
            // Until the first regrid the blocks are not F's leaves, so nothing carries over.
            newNbrs = allNeighbourLists(NF);
            nbrsSearched = NF.leaves.length;
            searched[] = true;
        }
        mark("neighbours");
        double[] newCosts;
        int[] newRank;
        if (nranks > 1) {
            newCosts = leafCosts(NF, P, haveLeaves ? costs : null, leafKeptFrom, searched);
            newRank = partitionRun(NL, blockCosts(NL, newCosts));
        } else {
            newRank = new int[](n);
        }
        mark("partition");
        // 4. The old blocks each new block of this rank needs: a block that only changes rank
        // takes its old block whole; any other, the old blocks it overlaps.
        bool[size_t][int] sendSet, recvSet;
        bool[size_t] localSet;
        auto need = new size_t[][](n);
        foreach (b; 0 .. n) {
            if (keptFrom[b] >= 0) {
                if (rankOf[keptFrom[b]] == newRank[b]) continue;
                need[b] = [cast(size_t) keptFrom[b]];
            } else {
                need[b] = overlapping(NF, NL.blocks[b]);
            }
            foreach (ob; need[b]) {
                immutable int src = rankOf[ob], dst = newRank[b];
                if (src == me && dst == me) localSet[ob] = true;
                else if (src == me) sendSet[dst][ob] = true;
                else if (dst == me) recvSet[src][ob] = true;
            }
        }
        // Old blocks of this rank, as data[var][cell] and their conserved quantities U[0].
        double[][][size_t] u0Of;
        bool[size_t] extract = localSet.dup;
        foreach (r, set; sendSet) foreach (ob; set.keys) extract[ob] = true;
        auto extractIds = extract.keys;
        auto exData = new double[][][](extractIds.length);
        auto exU0 = new double[][][](extractIds.length);
        foreach (k, ob; parallel(extractIds, 1)) {
            auto blk = globalBlocks[ob];
            exData[k] = extractData(cast(FluidBlock) blk);
            if (withGhosts) addGhosts(cast(SFluidBlock) blk, boxes[ob], exData[k]);
            exU0[k] = extractU0(cast(FluidBlock) blk);
        }
        foreach (k, ob; extractIds) { boxes[ob].data = exData[k]; u0Of[ob] = exU0[k]; }
        // Send them where they are needed; receive the ones from other ranks.
        if (nranks > 1) {
            double[][int] sbuf, rbuf;
            foreach (r, set; sendSet) {
                auto ids = set.keys; sort(ids);
                double[] buf;
                foreach (ob; ids) { foreach (row; boxes[ob].data) buf ~= row; foreach (row; u0Of[ob]) buf ~= row; }
                sbuf[r] = buf;
            }
            foreach (r, set; recvSet) {
                size_t len = 0;
                foreach (ob; set.keys) {
                    len += (vars.length + u0Width()) * boxes[ob].ncells();
                    if (withGhosts) len += vars.length * boxes[ob].nghosts(dim);
                }
                rbuf[r] = new double[](len);
            }
            amrSendRecv(sbuf, rbuf, 3);
            foreach (r, set; recvSet) {
                auto ids = set.keys; sort(ids);
                size_t i = 0;
                foreach (ob; ids) {
                    immutable size_t nc = boxes[ob].ncells();
                    immutable size_t nd = nc + (withGhosts ? boxes[ob].nghosts(dim) : 0);
                    auto data = new double[][](vars.length);
                    foreach (v; 0 .. vars.length) { data[v] = rbuf[r][i .. i + nd].dup; i += nd; }
                    auto u0 = new double[][](u0Width());
                    foreach (q; 0 .. u0Width()) { u0[q] = rbuf[r][i .. i + nc].dup; i += nc; }
                    boxes[ob].data = data;
                    u0Of[ob] = u0;
                }
            }
        }
        mark("exchange");
        // 5. Grids and solutions for this rank's new blocks.
        StructuredGrid[] newGrids; newGrids.length = n;
        double[][][] newData; newData.length = n;
        double[][][] newU0; newU0.length = n;
        size_t[] mine;
        foreach (b; 0 .. n) {
            if (newRank[b] != me) continue;
            if (keptFrom[b] >= 0 && rankOf[keptFrom[b]] == me) continue;
            mine ~= b;
        }
        foreach (b; parallel(mine, 1)) {
            const B = NL.blocks[b];
            newGrids[b] = blockGrid(NF, B, format("leaf-%d", b));
            if (keptFrom[b] >= 0) {
                // The same block, moved from another rank: its state exactly.
                newData[b] = boxes[keptFrom[b]].data;
                newU0[b] = u0Of[keptFrom[b]];
            } else {
                fillBlock(NF, NL, b, sol, leafKeptFrom, u0Of, newData[b], newU0[b]);
            }
        }
        mark("transfer");
        // 6. Rebuild the core's block set (boundary conditions are made per face, as needed).
        rebuildBlocks(NF, NL, keptFrom, newRank, globalBlocks.dup, newGrids, newData, newU0);
        // 7. The runtime's own view of the new blocks.
        adopt(NF, NL, newRank, newNbrs, newCosts);
        followHistoryPoints();
        listRunTimeLoadFaces();
        mark("history+loads");
        nCreated += n - nKept;
        nDropped += nOld - nKept;
        ++nChanges;
        return true;
    }

    /// The rank that holds the old cells under current leaf i.
    int ownerOfLeaf(size_t i)
    {
        // Until the first regrid the blocks are the base blocks, one per root.
        return haveLeaves ? rankOf[lay.blockOf[i]] : rankOf[F.leaves[i].root];
    }

    /// Cells in all the current blocks.
    size_t totalCells()
    {
        size_t n = 0;
        foreach (b; boxes) n += b.ncells();
        return n;
    }

    /// The current blocks that new block B of NF overlaps.
    size_t[] overlapping(Forest NF, const RunBlock B)
    {
        auto lo = B.lo, hi = B.hi(NF);
        size_t[] ids;
        foreach (i, ob; boxes) {
            if (ob.root != B.root) continue;
            immutable long cs = F.cellSize(ob.level);
            bool hit = true;
            foreach (d; 0 .. dim) {
                if (ob.lo[d] >= hi[d] || ob.lo[d] + ob.nc[d] * cs <= lo[d]) { hit = false; break; }
            }
            if (hit) ids ~= i;
        }
        return ids;
    }

    /**
     * The current block that leaf li of NF takes its cells from exactly (-1: none): the block that held it
     * when it was a leaf before; before the first regrid, a base block of exactly its box. The rule is the
     * same with run blocks and without, so that both give the same solution.
     */
    long exactSource(Forest NF, size_t li, const long[] leafKeptFrom)
    {
        if (haveLeaves) return (leafKeptFrom[li] >= 0) ? cast(long) lay.blockOf[leafKeptFrom[li]] : -1;
        const L = NF.leaves[li];
        auto lo = NF.leafLo(L);
        foreach (i, b; boxes) {
            if (b.root == L.root && b.level == L.level && b.lo == lo && b.nc[0 .. dim] == bs[0 .. dim]) return i;
        }
        return -1;
    }

    /**
     * Data and U[0] of new block b of layout NL that is not a whole current block: a leaf that has a
     * current block to come from (exactSource) takes its cells exactly, U[0] included; any other leaf is
     * transferred (its U[0] is then made from its primitives: NaN here). u0 is null if no leaf came whole.
     */
    void fillBlock(Forest NF, const Layout NL, size_t b, OldSolution sol, const long[] leafKeptFrom,
                   double[][][size_t] u0Of, out double[][] data, out double[][] u0)
    {
        const B = NL.blocks[b];
        immutable size_t nc = B.ncells(), uw = u0Width();
        data = new double[][](vars.length, nc);
        u0 = null;
        immutable long cs = NF.cellSize(B.level);
        foreach (li; B.leaves) {
            const L = NF.leaves[li];
            auto llo = NF.leafLo(L);
            int[3] off = 0;
            foreach (d; 0 .. dim) off[d] = to!int((llo[d] - B.lo[d]) / cs);
            size_t at(int i, int j, int k) {
                return (off[0] + i) + B.nc[0] * ((off[1] + j) + cast(size_t) B.nc[1] * (off[2] + k));
            }
            immutable long ob = exactSource(NF, li, leafKeptFrom);
            if (ob >= 0) {
                auto o = boxes[ob];
                auto ou = u0Of[ob];
                if (u0 is null) {
                    u0 = new double[][](uw, nc);
                    foreach (row; u0) row[] = double.nan;
                }
                int[3] oo = 0;
                foreach (d; 0 .. dim) oo[d] = to!int((llo[d] - o.lo[d]) / cs);
                foreach (k; 0 .. bs[2]) foreach (j; 0 .. bs[1]) foreach (i; 0 .. bs[0]) {
                    int[3] c = [oo[0] + i, oo[1] + j, oo[2] + k];
                    immutable size_t src = o.cellIndex(c), dst = at(i, j, k);
                    foreach (v; 0 .. vars.length) data[v][dst] = o.data[v][src];
                    foreach (q; 0 .. uw) u0[q][dst] = ou[q][src];
                }
            } else {
                TransferStats ts;
                auto lg = makeLeafGrid(NF, L, P.gridOrder, "leaf");
                double[][] ld = null;
                if (start !is null && SimState.step == 0) {
                    ld = start.leaf(NF, L, lg, vi, GlobalConfig.axisymmetric, GlobalConfig.true_centroids);
                }
                if (ld is null) {
                    ld = transferToLeaf(NF, sol, L, lg, vars, vi, P.transfer != "inject",
                                        GlobalConfig.axisymmetric, GlobalConfig.true_centroids, ts);
                }
                foreach (k; 0 .. bs[2]) foreach (j; 0 .. bs[1]) foreach (i; 0 .. bs[0]) {
                    immutable size_t src = i + bs[0] * (j + cast(size_t) bs[1] * k), dst = at(i, j, k);
                    foreach (v; 0 .. vars.length) data[v][dst] = ld[v][src];
                }
            }
        }
    }

    /// Doubles per cell for U[0] (twice the count for complex numbers).
    size_t u0Width()
    {
        size_t w = localFluidBlocks[0].myConfig.cqi.n;
        version(complex_numbers) { w *= 2; }
        return w;
    }

    /// The conserved quantities U[0] of a block's cells, u0[q][cell].
    double[][] extractU0(FluidBlock blk)
    {
        immutable size_t ncq = blk.myConfig.cqi.n;
        auto u0 = new double[][](u0Width(), blk.cells.length);
        foreach (c, cell; blk.cells) {
            foreach (q; 0 .. ncq) {
                version(complex_numbers) {
                    u0[2 * q][c] = cell.U[0][q].re;
                    u0[2 * q + 1][c] = cell.U[0][q].im;
                } else {
                    u0[q][c] = cell.U[0][q];
                }
            }
        }
        return u0;
    }

    /// Make NF and its run blocks NL current, once the core's blocks match them, with the leaves'
    /// neighbour lists and costs (either may be null: worked out when needed).
    void adopt(Forest NF, Layout NL, int[] newRank, const(size_t[])[] newNbrs, double[] newCosts)
    {
        nbrs = newNbrs;
        costs = newCosts;
        OldBlock[] newBoxes;
        foreach (b, B; NL.blocks) {
            auto ob = new OldBlock();
            ob.id = to!int(b); ob.root = B.root; ob.level = B.level; ob.lo = B.lo; ob.nc = B.nc;
            newBoxes ~= ob;
        }
        boxes = newBoxes;
        rankOf = newRank;
        F = NF;
        lay = NL;
        blockNbrs = (newNbrs is null) ? null : blockNeighbourLists(NL, newNbrs);
        haveLeaves = true;
        if (leafEdgeTransfer) foreach (d; 0 .. dim) transferLeafEdgeCells[d] = bs[d];
    }

    // --- History cells and run-time loads ---

    size_t[2][] histBase;   // the base block and cell of each history point, as prep chose them
    double[3][] histPos;    // where it is: the place asked for, or the centre of that base cell

    /// The places of the history points, while the blocks are still the base blocks.
    void initHistoryPoints()
    {
        alias cfg = GlobalConfig;
        immutable size_t nh = cfg.hcells.length;
        if (nh == 0) return;
        auto xyz = new double[](3 * nh);
        xyz[] = 0.0;
        foreach (ih; 0 .. nh) {
            immutable size_t b = cfg.hcells[ih][0], c = cfg.hcells[ih][1];
            histBase ~= [b, c];
            if (rankOf[b] != me) continue;
            auto cells = (cast(FluidBlock) globalBlocks[b]).cells;
            if (c >= cells.length) {
                throw new Exception(format("AMR: history cell %d is not in block %d (%d cells).", c, b, cells.length));
            }
            xyz[3 * ih] = cells[c].pos[0].x.re;
            xyz[3 * ih + 1] = cells[c].pos[0].y.re;
            xyz[3 * ih + 2] = cells[c].pos[0].z.re;
        }
        amrAllreduceSum(xyz);
        foreach (ih; 0 .. nh) histPos ~= [xyz[3 * ih], xyz[3 * ih + 1], xyz[3 * ih + 2]];
        // Points given by place (setHistoryPoint{x=,y=,z=}): amr.lua keeps it, so that the point
        // closes in on it as the mesh is refined.
        auto j = readJSON(buildPath(lmrCfg.simDir, "amr", "amr.json"));
        if ("history_points" !in j) return;
        auto given = j["history_points"].array;
        if (given.length != nh) {
            throw new Exception(format("AMR: amr.json has %d history points, but the run has %d. Run lmr prep-sim again.",
                                       given.length, nh));
        }
        foreach (ih, p; given) {
            if (p.array.length == 3) foreach (d; 0 .. 3) histPos[ih][d] = jsonDouble(p.array[d]);
        }
    }

    /**
     * Move each history point to the cell of the current mesh whose centre is nearest.
     * A point often lies as near to several cells (a base cell's centre is a corner of
     * its children): the first of them in forest order is taken, so that the choice does
     * not depend on round-off or on the number of ranks.
     */
    void followHistoryPoints()
    {
        alias cfg = GlobalConfig;
        immutable size_t nh = histPos.length;
        if (nh == 0) return;
        immutable size_t nlb = localFluidBlocks.length;
        double dist2(FluidFVCell cell, size_t ih) {
            immutable double dx = cell.pos[0].x.re - histPos[ih][0], dy = cell.pos[0].y.re - histPos[ih][1];
            immutable double dz = (dim == 3) ? cell.pos[0].z.re - histPos[ih][2] : 0.0;
            return dx * dx + dy * dy + dz * dz;
        }
        // The smallest distance (squared) over all ranks, kept negative for the reduction.
        auto near = new double[][](nlb, nh);
        foreach (i, blk; parallel(localFluidBlocks, 1)) {
            near[i][] = double.infinity;
            foreach (cell; blk.cells) foreach (ih; 0 .. nh) near[i][ih] = fmin(near[i][ih], dist2(cell, ih));
        }
        auto best = new double[](nh);
        best[] = -double.infinity;
        foreach (row; near) foreach (ih; 0 .. nh) best[ih] = fmax(best[ih], -row[ih]);
        amrAllreduceMax(best);
        // The first block and cell at that distance, allowing for round-off in the positions.
        auto pick = new double[](2 * nh);
        pick[] = -double.infinity;
        bool close(double d2, size_t ih, double cellSize) {
            return sqrt(d2) <= sqrt(-best[ih]) + 1.0e-6 * cellSize;
        }
        double sizeOf(FluidFVCell cell) { return cell.L_min.re; }
        foreach (ih; 0 .. nh) {
            foreach (i, blk; localFluidBlocks) {
                if (!close(near[i][ih], ih, sizeOf(blk.cells[0]))) continue;
                pick[2 * ih] = fmax(pick[2 * ih], -to!double(blk.id));
            }
        }
        amrAllreduceMax(pick);
        foreach (ih; 0 .. nh) {
            immutable int b = to!int(-pick[2 * ih]);
            if (rankOf[b] != me) continue;
            foreach (c, cell; (cast(FluidBlock) globalBlocks[b]).cells) {
                if (!close(dist2(cell, ih), ih, sizeOf(cell))) continue;
                pick[2 * ih + 1] = to!double(c);
                break;
            }
        }
        amrAllreduceMax(pick);
        foreach (ih; 0 .. nh) {
            cfg.hcells[ih][0] = to!size_t(-pick[2 * ih]);
            cfg.hcells[ih][1] = to!size_t(pick[2 * ih + 1]);
        }
    }

    /// The faces summed for run-time loads, as the core's initRunTimeLoads lists them.
    void listRunTimeLoadFaces()
    {
        foreach (name, grp; runTimeLoadsByName) {
            runTimeLoads[grp].surfaces.length = 0;
            foreach (iblk, blk; localFluidBlocks) {
                foreach (ibndry, bndry; blk.bc) {
                    if (bndry.group == name) runTimeLoads[grp].surfaces ~= tuple(iblk, ibndry);
                }
            }
        }
    }

    /**
     * Restart: replace the base blocks with the leaves of adapted snapshot tindx.
     * The forest comes from its amr-forest.json; each leaf's grid and flow from its
     * files, which hold the values the run had (grids and fields are written with
     * 18 digits). The settings that define the leaves must not have changed.
     */
    void restore(int tindx)
    {
        alias cfg = GlobalConfig;
        auto sw = StopWatch(AutoStart.yes);
        auto fj = readJSON(forestFile(tindx));
        string where = format("restart from snapshot %d", tindx);
        if (fj["dimensions"].integer != dim) throw new Exception(where ~ ": the snapshot has other dimensions.");
        if (steady && "steady_cycles_done" in fj) {
            cyclesDone = to!int(fj["steady_cycles_done"].integer);
            relAtLastRegrid = double.nan;
        }
        auto sbs = fj["block_size"].array;
        foreach (d; 0 .. dim) {
            if (sbs[d].integer != bs[d]) {
                throw new Exception(format("%s: config.amr.block_size is %s, but the snapshot's leaves have %s.",
                                           where, bs[0 .. dim], sbs.map!(v => v.integer).array));
            }
        }
        Leaf[] leaves;
        foreach (lv; fj["leaves"].array) {
            auto a = lv.array.map!(v => v.integer).array;
            leaves ~= Leaf(to!int(a[0]), to!int(a[1]), [a[2], a[3], a[4]]);
        }
        foreach (L; leaves) {
            if (L.root < 0 || L.root >= roots.length) {
                throw new Exception(format("%s: a leaf of base block %d, but the run has %d base blocks.",
                                           where, L.root, roots.length));
            }
            if (L.level > P.maxLevel) {
                throw new Exception(format("%s: the snapshot has level-%d blocks; config.amr.max_level is %d.",
                                           where, L.level, P.maxLevel));
            }
        }
        auto NF = new Forest(F); // same roots: shares the point hash
        NF.setLeaves(leaves);
        auto NL = snapshotLayout(NF, fj, where);
        if (NL.blocks.length != fj["nblocks"].integer) throw new Exception(where ~ ": amr-forest.json is inconsistent.");
        auto fileVars = readFluidVariables(lmrCfg.simDir);
        if (fileVars != vars) {
            throw new Exception(format("%s: the snapshot's fluid variables %s differ from this run's %s.",
                                       where, fileVars, vars));
        }
        // Grids and flow of every block of this rank, as written.
        immutable size_t n = NL.blocks.length;
        auto rNbrs = allNeighbourLists(NF);
        double[] rCosts;
        int[] newRank = new int[](n);
        if (nranks > 1) {
            rCosts = leafCosts(NF, P, null, null, null);
            newRank = partitionRun(NL, blockCosts(NL, rCosts));
        }
        auto newGrids = new StructuredGrid[](n);
        auto newData = new double[][][](n);
        foreach (b; parallel(iota(n), 1)) {
            if (newRank[b] != me) continue;
            const B = NL.blocks[b];
            auto g = readStructuredGrid(gridFilename(tindx, to!int(b)), cfg.grid_format);
            if (g.niv != B.nc[0] + 1 || g.njv != B.nc[1] + 1 || (dim == 3 && g.nkv != B.nc[2] + 1)) {
                throw new Exception(format("%s: the grid of block %d does not have %s cells.", where, b, B.nc[0 .. dim]));
            }
            while (g.bcTags.length < 2 * dim) g.bcTags ~= "";
            foreach (f; 0 .. 2 * dim) g.bcTags[f] = blockFaceOnRootBoundary(NF, B, f) ? roots[B.root].grid.bcTags[f] : "";
            newGrids[b] = g;
            newData[b] = readFluidFile(fluidFilename(tindx, to!int(b)), cfg.field_format, vars.length, B.ncells());
        }
        auto keptFrom = new long[](n);
        keptFrom[] = -1;
        rebuildBlocks(NF, NL, keptFrom, newRank, globalBlocks.dup, newGrids, newData, new double[][][](n));
        adopt(NF, NL, newRank, rNbrs, rCosts);
        followHistoryPoints(); // the core lists the faces for run-time loads after this
        if (cfg.is_master_task) {
            writefln("AMR: restored the %d blocks (%d leaves, %d cells, up to level %d) of snapshot %d in %.2f s",
                     n, leaves.length, NL.ncells(), leaves.map!(L => L.level).maxElement, tindx,
                     sw.peek.total!"usecs" / 1.0e6);
        }
    }

    /**
     * The run blocks of snapshot leaves NF, from its amr-forest.json: its "blocks" (root, level, lo, nc of each
     * block, in order), or one block per leaf if it has none (snapshots written before run blocks).
     */
    Layout snapshotLayout(Forest NF, JSONValue fj, string where)
    {
        if ("blocks" !in fj) return leafLayout(NF);
        try {
            return layoutFromList(NF, fj["blocks"].array, true);
        } catch (Exception e) {
            throw new Exception(where ~ ": " ~ e.msg);
        }
    }

    /// The blocks' ranks by cost, in forest order; group by group if time groups step apart.
    int[] partitionRun(const Layout NL, const double[] cost)
    {
        import lmr.amr.subcycle : amr_subcycle_groups;
        auto groupOf = amr_subcycle_groups();
        if (groupOf is null || !P.balanceGroups) return partitionBlocks(cost, nranks);
        return partitionBlocksByGroup(cost, NL.blocks.map!(B => groupOf[B.level]).array, nranks);
    }

    /**
     * The regrid log. A restart keeps the lines of the steps before the restart
     * snapshot (the regrid at the snapshot's step came after it was written) and
     * carries on from there, so the log describes the run that reached this point.
     */
    void startRegridLog(int snapshotStart)
    {
        auto logName = buildPath(lmrCfg.simDir, "amr", "regrid.log");
        string text = format("# step %s blocks seconds-in-regrid cells (cells per leaf: %d)\n",
                             steady ? "relative-residual" : "time", F.cellsPerLeaf());
        if (snapshotStart > 0 && exists(forestFile(snapshotStart)) && exists(logName)) {
            immutable long restartStep = readJSON(forestFile(snapshotStart))["step"].integer;
            foreach (line; readText(logName).splitLines()) {
                auto w = line.split();
                if (w.length < 4 || line.startsWith("#")) {
                    if (line.startsWith("# restart")) text ~= line ~ "\n";
                    continue;
                }
                if (to!long(w[0]) >= restartStep) break;
                text ~= line ~ "\n";
                secondsInRegrid = to!double(w[3]);
            }
            text ~= format("# restart from snapshot %d at step %d\n", snapshotStart, restartStep);
        }
        std.file.write(logName, text);
    }

    /// The sensor of every interior cell of blk: the largest relative jump to a face
    /// neighbour, including the ghost cells of block joins (they hold the neighbours' data).
    /// Jumps: |dp| and |drho| relative to the smaller value; |dV| relative to the mean of
    /// speed plus sound speed (for shear layers, where pressure hardly changes).
    void liveSensor(FluidBlock blk, double[] sensor)
    {
        bool useP, useRho, useV, useLohner;
        foreach (s; sensorNames(P.sensor)) {
            if (s == "pressure_jump") useP = true;
            if (s == "density_jump") useRho = true;
            if (s == "velocity_jump") useV = true;
            if (s == "lohner") useLohner = true;
        }
        faceJumps(blk, sensor, useP, useRho, useV);
        if (useLohner) lohnerSensor(blk, sensor);
    }

    /// The largest jump of the chosen variables between each cell and its face neighbours.
    void faceJumps(FluidBlock blk, double[] sensor, bool useP, bool useRho, bool useV)
    {
        sensor[] = 0.0;
        if (!(useP || useRho || useV)) return;
        foreach (f; blk.faces) {
            auto L = f.left_cell, R = f.right_cell;
            if (L is null || R is null) continue;
            if (f.is_on_boundary && !startsWith(blk.bc[f.bc_id].type, "exchange_")) continue;
            double s = 0.0;
            void jump(double qL, double qR) { s = fmax(s, fabs(qL - qR) / fmin(qL, qR)); }
            if (useP) jump(L.fs.gas.p.re, R.fs.gas.p.re);
            if (useRho) jump(L.fs.gas.rho.re, R.fs.gas.rho.re);
            if (useV) {
                immutable double du = L.fs.vel.x.re - R.fs.vel.x.re, dv = L.fs.vel.y.re - R.fs.vel.y.re,
                    dw = L.fs.vel.z.re - R.fs.vel.z.re;
                double speed(FlowState* fs) {
                    return sqrt(fs.vel.x.re * fs.vel.x.re + fs.vel.y.re * fs.vel.y.re + fs.vel.z.re * fs.vel.z.re)
                        + fs.gas.a.re;
                }
                s = fmax(s, sqrt(du * du + dv * dv + dw * dw) / (0.5 * (speed(L.fs) + speed(R.fs))));
            }
            if (!L.is_ghost) sensor[L.id] = fmax(sensor[L.id], s);
            if (!R.is_ghost) sensor[R.id] = fmax(sensor[R.id], s);
        }
    }

    /**
     * Löhner's error estimator (adapt.d, lohnerTerms) in every interior cell of a structured block, put on
     * the scale of the jump sensors and kept where it is larger. The neighbours along each index line come
     * from the faces' stencils, so they include the ghost cells of block joins (coarse-fine ones hold the
     * prolonged or restricted values). A direction whose neighbour lies beyond a physical boundary is left
     * out, as the jump sensors leave out those faces. The value is the largest over the variables in
     * config.amr.lohner.variables; velocity counts each component, filtered by speed plus sound speed.
     */
    void lohnerSensor(FluidBlock blk, double[] sensor)
    {
        auto sb = cast(SFluidBlock) blk;
        if (sb is null) throw new Exception("AMR: the Löhner sensor needs structured blocks.");
        immutable int nd = (GlobalConfig.dimensions == 3) ? 3 : 2;
        immutable double eps = P.lohnerFilter;
        bool inside(FVInterface f, bool left) {
            if (f.is_on_boundary && !startsWith(blk.bc[f.bc_id].type, "exchange_")) return false;
            return left ? f.left_cells.length > 0 : f.right_cells.length > 0;
        }
        double speed(FluidFVCell c) {
            auto fs = c.fs;
            return sqrt(fs.vel.x.re * fs.vel.x.re + fs.vel.y.re * fs.vel.y.re + fs.vel.z.re * fs.vel.z.re) + fs.gas.a.re;
        }
        double scalar(FluidFVCell c, string v) {
            switch (v) {
            case "rho": return c.fs.gas.rho.re;
            case "p": return c.fs.gas.p.re;
            case "T": return c.fs.gas.T.re;
            case "tv":
                if (c.fs.gas.T_modes.length == 0) throw new Exception("AMR: Löhner variable 'tv' needs a multi-temperature gas.");
                return c.fs.gas.T_modes[0].re;
            default: throw new Exception("AMR: unknown Löhner variable " ~ v);
            }
        }
        double component(FluidFVCell c, int d) { return (d == 0) ? c.fs.vel.x.re : (d == 1) ? c.fs.vel.y.re : c.fs.vel.z.re; }
        foreach (k; 0 .. sb.nkc) foreach (j; 0 .. sb.njc) foreach (i; 0 .. sb.nic) {
            auto C = sb.get_cell(i, j, k);
            FluidFVCell[2][3] nb;
            bool[3] use;
            foreach (d; 0 .. nd) {
                FVInterface fLo, fHi;
                if (d == 0) { fLo = sb.faces[sb.ifi_index(i, j, k)]; fHi = sb.faces[sb.ifi_index(i + 1, j, k)]; }
                else if (d == 1) { fLo = sb.faces[sb.ifj_index(i, j, k)]; fHi = sb.faces[sb.ifj_index(i, j + 1, k)]; }
                else { fLo = sb.faces[sb.ifk_index(i, j, k)]; fHi = sb.faces[sb.ifk_index(i, j, k + 1)]; }
                use[d] = inside(fLo, true) && inside(fHi, false);
                if (use[d]) nb[d] = [fLo.left_cells[0], fHi.right_cells[0]];
            }
            double e = 0.0;
            foreach (v; P.lohnerVariables) {
                if (v == "vel") {
                    foreach (comp; 0 .. nd) {
                        double num2 = 0.0, den2 = 0.0;
                        foreach (d; 0 .. nd) {
                            if (!use[d]) continue;
                            lohnerTerms(component(nb[d][0], comp), component(C, comp), component(nb[d][1], comp),
                                        speed(nb[d][0]) + 2.0 * speed(C) + speed(nb[d][1]), eps, num2, den2);
                        }
                        e = fmax(e, lohnerValue(num2, den2));
                    }
                } else {
                    double num2 = 0.0, den2 = 0.0;
                    foreach (d; 0 .. nd) {
                        if (!use[d]) continue;
                        immutable double qL = scalar(nb[d][0], v), qC = scalar(C, v), qR = scalar(nb[d][1], v);
                        lohnerTerms(qL, qC, qR, fabs(qL) + 2.0 * fabs(qC) + fabs(qR), eps, num2, den2);
                    }
                    e = fmax(e, lohnerValue(num2, den2));
                }
            }
            sensor[C.id] = fmax(sensor[C.id], lohnerOnJumpScale(e, P));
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

    /**
     * Append the nearest ghost cell behind every boundary face to a block's data (OldBlock.ghostIndex): the
     * regrid has just filled them, so that the transfer can take slopes across the block's edges. Without them
     * every cell at an edge (half the cells of a 4-cell leaf, in each direction) is refined by injection, and the
     * steps that leaves in smooth subsonic flow ring for longer than the time between regrids.
     */
    void addGhosts(SFluidBlock sb, const OldBlock box, double[][] data)
    {
        immutable size_t nc = sb.cells.length;
        foreach (ref row; data) { row.length = nc + box.nghosts(dim); row[nc .. $] = double.nan; }
        foreach (f; 0 .. 2 * dim) {
            if (!sb.bc[f].ghost_cell_data_available) continue;
            foreach (face; sb.bc[f].faces) {
                auto lst = (outwardSign(f) == 1) ? face.right_cells : face.left_cells;
                if (lst.length == 0 || lst[0] is null) continue;
                auto ijk = sb.to_ijk_indices_for_cell(cellBehind(sb, f, face, 0).id);
                immutable size_t at = box.ghostIndex(f, [to!int(ijk[0]), to!int(ijk[1]), to!int(ijk[2])]);
                foreach (v, name; vars) data[v][at] = cio[cast(FVCell) lst[0], name];
            }
        }
    }

    /// Retired blocks, by size, reused for new blocks of that size.
    SFluidBlock[][string] pool;
    enum size_t maxPool = 512;
    /// Shells of other ranks' blocks (just their sizes and ids, as the core keeps
    /// for remote blocks), by size, reused from one regrid to the next.
    SFluidBlock[][string] shellPool;

    static string sizeKey(const int[3] nc) { return format("%d,%d,%d", nc[0], nc[1], nc[2]); }

    /// Is nc the size of a run block (a leaf, or 2^k leaves per direction for k up to mergeDepth)?
    bool isRunSize(const int[3] nc)
    {
        foreach (k; 0 .. mergeDepth + 1) {
            bool ok = true;
            foreach (d; 0 .. dim) if (nc[d] != (bs[d] << k)) ok = false;
            if (ok) return true;
        }
        return false;
    }
    LocalConfig shellConfig;

    /**
     * Make the core's block set match NF, with block b on rank newRank[b].
     * Leaves kept on this rank keep their blocks (renumbered); this rank's other
     * leaves reuse retired blocks from the pool, or are built new; other ranks'
     * leaves are shells. Boundary conditions are made afresh, from the forest,
     * for every face of a reused or new block and for every face of a kept block
     * whose neighbouring leaves, or their ranks, changed. A kept face keeps its
     * effects, which refer to blocks and cells (other ranks' blocks through shells
     * and proxies that stay with their leaf); only the partner ids of its
     * coarse-fine effects are renumbered. The rule is symmetric, so under MPI both
     * sides of a join make the same choice and set up their messages together.
     */
    void rebuildBlocks(Forest NF, Layout NL, long[] keptFrom, int[] newRank, Block[] oldGlobal,
                       StructuredGrid[] newGrids, double[][][] newData, double[][][] newU0)
    {
        alias cfg = GlobalConfig;
        immutable size_t n = NL.blocks.length;
        immutable bool mpi = nranks > 1;
        bool keepsHere(size_t b) { return keptFrom[b] >= 0 && rankOf[keptFrom[b]] == me && newRank[b] == me; }
        // Retire the blocks that go: leaves to the pool, base blocks of another size for good;
        // other ranks' leaf shells to the shell pool.
        auto keptOld = new bool[](oldGlobal.length);
        foreach (b; 0 .. n) if (keepsHere(b)) keptOld[keptFrom[b]] = true;
        // A leaf that stays on another rank keeps its shell, so kept joins to it stay valid.
        SFluidBlock[size_t] shellKept; // by new id
        bool[size_t] oldShellKept;
        foreach (b; 0 .. n) {
            if (newRank[b] == me || keptFrom[b] < 0) continue;
            immutable size_t i = keptFrom[b];
            if (rankOf[i] == me) continue;
            shellKept[b] = cast(SFluidBlock) oldGlobal[i];
            oldShellKept[i] = true;
        }
        foreach (i, blk; oldGlobal) {
            if (keptOld[i]) continue;
            auto sb = cast(SFluidBlock) blk;
            immutable bool runSized = isRunSize(boxes[i].nc);
            immutable string size = sizeKey(boxes[i].nc);
            if (rankOf[i] != me) {
                if (runSized && i !in oldShellKept) shellPool[size] ~= sb;
                continue;
            }
            if (runSized && (size !in pool || pool[size].length < maxPool)) {
                pool[size] ~= sb;
            } else {
                foreach (bc; sb.bc) bc.finalize();
                sb.finalize();
            }
        }
        // Blocks for the new leaves: kept, reused, new or (other ranks') shells.
        auto newConfig = new LocalConfig[](n);
        auto newGlobal = new Block[](n);
        SFluidBlock[] fresh, reused, shells;
        auto dirty = new bool[](n);   // geometry, ghost cells or joins changed
        if (shellConfig is null) shellConfig = new LocalConfig(0);
        foreach (b; 0 .. n) {
            SFluidBlock blk;
            immutable string size = sizeKey(NL.blocks[b].nc);
            if (newRank[b] != me) {
                newConfig[b] = shellConfig;
                if (auto p = b in shellKept) {
                    blk = *p;
                    blk.id = to!int(b);
                    newGlobal[b] = blk;
                } else if (size in shellPool && shellPool[size].length > 0) {
                    blk = shellPool[size][$ - 1];
                    shellPool[size].length -= 1;
                    blk.id = to!int(b);
                    newGlobal[b] = blk;
                }
                continue; // otherwise built below
            }
            if (keepsHere(b)) {
                blk = cast(SFluidBlock) oldGlobal[keptFrom[b]];
            } else if (size in pool && pool[size].length > 0) {
                blk = pool[size][$ - 1];
                pool[size].length -= 1;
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
            if (newRank[b] != me) {
                newGlobal[b] = new SFluidBlock(to!int(b), shellJson(NL.blocks[b].nc));
                continue;
            }
            freshJson[b] = runBlockJson(NF, NL, b);
            auto blk = new SFluidBlock(to!int(b), freshJson[b]);
            newGlobal[b] = blk;
            fresh ~= blk;
        }
        globalBlocks = newGlobal;
        cfg.nFluidBlocks = to!int(n);
        cfg.nBlocks = to!int(n);
        int[] ids;
        foreach (b; 0 .. n) if (newRank[b] == me) ids ~= to!int(b);
        cfg.mpi_rank_for_block = cast(shared) newRank.dup;
        cfg.localFluidBlockIds = cast(shared) ids;
        // Cached "is this block local?" answers in the full-face copies (patch 0012) go stale here.
        static if (__traits(hasMember, GlobalConfig, "localFluidBlockIdsVersion")) {
            cfg.localFluidBlockIdsVersion = cfg.localFluidBlockIdsVersion + 1;
        }
        localFluidBlocks.length = 0;
        foreach (b; ids) localFluidBlocks ~= cast(FluidBlock) globalBlocks[b];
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
            auto rj = roots[NL.blocks[b].root].blockJson;
            blk.label = format("FluidBlock-%d", b);
            blk.active = getJSONbool(rj, "active", true);
            blk.omegaz = getJSONdouble(rj, "omegaz", 0.0);
            blk.may_be_turbulent = getJSONbool(rj, "may_be_turbulent", true);
            auto g = newGrids[b];
            foreach (v; 0 .. g.vertices.length) blk.grid.vertices[v] = g.vertices[v];
            foreach (f; 0 .. 2 * dim) blk.grid.bcTags[f] = g.bcTags[f];
            blk.sync_vertices_from_underlying_grid(0);
            foreach (f; 0 .. 2 * dim) newBCs ~= replaceBC(blk, f, faceBC(NF, NL, b, f));
        }
        // Kept blocks: new boundary conditions where the neighbouring leaves or their ranks
        // changed; elsewhere the coarse-fine effects only learn their partners' new ids.
        auto newIdOfOld = new long[](oldGlobal.length);
        newIdOfOld[] = -1;
        foreach (b; 0 .. n) if (keptFrom[b] >= 0) newIdOfOld[keptFrom[b]] = b;
        // A kept block whose old neighbours all survive, on the same ranks, has the same
        // surroundings: no face changed, and the per-face searches are not needed.
        // Any rank can tell whether any leaf is quiet: it holds the forest, the ranks and the
        // neighbour lists. (A leaf kept on its rank only; a moved or new leaf is never quiet.)
        bool quiet(size_t b)
        {
            if (!haveLeaves || blockNbrs is null) return false;
            if (keptFrom[b] < 0 || rankOf[keptFrom[b]] != newRank[b]) return false;
            foreach (m; blockNbrs[keptFrom[b]]) {
                if (newIdOfOld[m] < 0 || rankOf[m] != newRank[newIdOfOld[m]]) return false;
            }
            return true;
        }
        foreach (b; 0 .. n) {
            if (!keepsHere(b)) continue;
            auto blk = cast(SFluidBlock) globalBlocks[b];
            if (quiet(b)) {
                foreach (f; 0 .. 2 * dim) renumberPartners(blk.bc[f], newIdOfOld);
                continue;
            }
            foreach (f; 0 .. 2 * dim) {
                if (faceChanged(to!size_t(keptFrom[b]), b, NF, NL, f) || neighbourMoved(b, f, NF, NL, keptFrom, newRank)) {
                    newBCs ~= replaceBC(blk, f, faceBC(NF, NL, b, f));
                    dirty[b] = true;
                } else {
                    renumberPartners(blk.bc[f], newIdOfOld);
                }
            }
        }
        foreach (blk; fresh) foreach (bc; blk.bc) newBCs ~= bc;
        mark("boundaries");
        // Geometry (ghost cells extrapolated again; joins overwrite them below), zones and flow.
        SFluidBlock[] dirtyBlocks;
        foreach (b; 0 .. n) if (dirty[b]) dirtyBlocks ~= cast(SFluidBlock) globalBlocks[b];
        foreach (blk; parallel(dirtyBlocks, 1)) blk.compute_primary_cell_geometric_data(0);
        foreach (blk; dirtyBlocks) {
            if (keepsHere(blk.id)) continue;
            blk.identify_reaction_zones(0);
            blk.identify_turbulent_zones(0);
            blk.identify_suppress_reconstruction_zones();
            blk.identify_suppress_viscous_stresses_zones();
        }
        foreach (blk; parallel(dirtyBlocks, 1)) {
            if (keepsHere(blk.id)) continue;
            setFlow(blk, newData[blk.id]);
            if (newU0[blk.id] !is null) setU0(blk, newU0[blk.id]);
        }
        if (dim == 3) closeCoarseFaces(NF, NL, dirty, &quiet);
        mark("geometry+flow");
        setUpFullFaceCopies(newBCs);
        mark("exchange-setup");
        exchangeGhostGeometry(&quiet);
        mark("ghost-geometry");
        // Under MPI: proxies of the joins' partners on other ranks, and the halo exchange plan.
        if (mpi) setUpProxies(NF, NL);
        // AMR effects find their partners now, while the ids in their descriptions are current; same-level
        // copies also give their ghost cells the partners' geometry, which the stencils below need.
        foreach (bc; newBCs) {
            foreach (gce; bc.preReconAction) {
                if (auto p = cast(GhostCellAmrProlong) gce) p.prepare();
                if (auto r = cast(GhostCellAmrRestrict) gce) r.prepare();
                if (auto c = cast(GhostCellAmrCopy) gce) c.prepare();
            }
            foreach (bfe; bc.postConvFluxAction ~ bc.postDiffFluxAction) {
                if (auto x = cast(BFE_AmrReflux) bfe) x.prepare();
            }
        }
        // A dirty block's geometry was computed afresh, which extrapolated the ghost cells of its kept
        // same-level copies too: copy their partners' geometry again.
        foreach (blk; dirtyBlocks) {
            foreach (bc; blk.bc) foreach (gce; bc.preReconAction) {
                if (auto c = cast(GhostCellAmrCopy) gce) c.refreshGeometry();
            }
        }
        foreach (blk; parallel(dirtyBlocks, 1)) {
            blk.compute_least_squares_setup(0);
            blk.precompute_stencil_data(0);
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

    /// The hanging edges each block's face geometry allows for, as a hash (0: none).
    ulong[SFluidBlock] bentEdges;

    /**
     * 3D: make the coarse cells around finer leaves closed on a curved mesh (EILMER_PATCH_AMR.md §24). A finer
     * leaf's vertex at the middle of a coarse cell's edge lies off the straight edge, so the fine faces that
     * replace a coarse face at a join (amr_reflux) do not have its vector area, and the cell would not hold a
     * uniform stream. Each such edge is bent through that vertex in every face of every coarse cell around it:
     * the faces at the join then have exactly the vector area of the fine faces over them, every cell is closed
     * again, and the cells on both sides of a face still share it, so the scheme stays conservative. Blocks that
     * meet at the edge all find it bent, from the forest alone, whether or not they join the finer leaf themselves.
     *
     * The faces of a dirty block have just been computed afresh. A kept block needs this again only if the
     * finer leaves around it changed (one along an edge changes none of its joins).
     */
    void closeCoarseFaces(Forest NF, Layout NL, const bool[] dirty, scope bool delegate(size_t) quiet)
    {
        SFluidBlock[] blks;
        foreach (blk; localFluidBlocks) if (dirty[blk.id] || !quiet(blk.id)) blks ~= cast(SFluidBlock) blk;
        auto hashes = new ulong[](blks.length);
        auto before = new ulong[](blks.length);
        foreach (i, blk; blks) before[i] = dirty[blk.id] ? 0 : bentEdges.get(blk, 0);
        foreach (i, blk; parallel(blks, 1)) {
            const B = NL.blocks[blk.id];
            auto edges = hangingEdges(NF, B);
            ulong h = 0;
            foreach (e; edges) {
                if (h == 0) h = 14695981039346656037UL;
                foreach (x; [e.dir, e.v[0], e.v[1], e.v[2]]) h = (h ^ cast(ulong) x) * 1099511628211UL;
            }
            hashes[i] = h;
            if (h == before[i]) continue; // nothing to bend, or bent already
            if (!dirty[blk.id]) foreach (f; blk.faces) f.update_3D_geometric_data(0);
            Vector3[size_t[2]] middle; // by the ids of the edge's ends, the lower one first
            foreach (e; edges) {
                size_t[3] v = [e.v[0], e.v[1], e.v[2]], w = v;
                w[e.dir] += 1;
                size_t[2] key = [blk.vertex_index(v[0], v[1], v[2]), blk.vertex_index(w[0], w[1], w[2])];
                if (key[0] > key[1]) swap(key[0], key[1]);
                middle[key] = placeInRoot(B.root, e.mid);
            }
            if (edges.length > 0) foreach (f; blk.faces) bendFace(f, middle);
        }
        foreach (i, blk; blks) bentEdges[blk] = hashes[i];
    }

    /// The place of fractional base index f of a root (a shadow's base grid has every second line of the run's).
    Vector3 placeInRoot(int r, double[3] f)
    {
        if (fineRun is null) return placeOnRoot(roots[r], dim, f, P.gridOrder);
        foreach (ref x; f) x *= 2.0;
        return placeOnRoot(fineRun.roots[r], dim, f, P.gridOrder);
    }

    /// Give face f the vector area it has with the given edges bent through their middle points.
    static void bendFace(FVInterface f, const Vector3[size_t[2]] middle)
    {
        double[3] add = 0.0;
        bool bent = false;
        foreach (q; 0 .. 4) {
            auto a = f.vtx[q], b = f.vtx[(q + 1) % 4];
            size_t[2] key = [min(a.id, b.id), max(a.id, b.id)];
            auto m = key in middle;
            if (m is null) continue;
            // Straight edges (any Cartesian mesh) stay as they are, to the bit.
            immutable double dx = m.x.re - 0.5 * (a.pos[0].x.re + b.pos[0].x.re),
                dy = m.y.re - 0.5 * (a.pos[0].y.re + b.pos[0].y.re), dz = m.z.re - 0.5 * (a.pos[0].z.re + b.pos[0].z.re);
            if (sqrt(dx * dx + dy * dy + dz * dz) <= 1.0e-12 * distance_between(a.pos[0], b.pos[0]).re) continue;
            auto s = bentEdgeArea(a.pos[0], *m, b.pos[0]);
            add[0] += s.x.re; add[1] += s.y.re; add[2] += s.z.re;
            bent = true;
        }
        if (!bent) return;
        immutable double area = f.area[0].re;
        immutable double x = f.n.x.re * area + add[0], y = f.n.y.re * area + add[1], z = f.n.z.re * area + add[2];
        immutable double len = sqrt(x * x + y * y + z * z);
        f.area[0] = len;
        f.n.set(to!number(x / len), to!number(y / len), to!number(z / len));
        // The tangents follow the normal: t1 loses its part along it, t2 completes the set.
        immutable double along = f.t1.x.re * x / len + f.t1.y.re * y / len + f.t1.z.re * z / len;
        f.t1.set(f.t1.x - to!number(along * x / len), f.t1.y - to!number(along * y / len), f.t1.z - to!number(along * z / len));
        f.t1.normalize();
        cross(f.t2, f.n, f.t1);
        f.t2.normalize();
        f.fvid.normals[f.id] = f.n;
        f.fvid.tangents1[f.id] = f.t1;
        f.fvid.tangents2[f.id] = f.t2;
    }

    /**
     * Copy cell geometry into the ghost cells of the full-face joins that need it:
     * those where either block is not quiet (a new join, or a block whose geometry,
     * ghost cells included, was just computed again). Both blocks of a join make the
     * same choice, so the messages between ranks pair up. Joins between two quiet
     * blocks keep their ghost geometry, which has not changed. Falls back to the
     * core's exchange of every join when any join is a mapped-cell copy.
     */
    void exchangeGhostGeometry(scope bool delegate(size_t) quiet)
    {
        GhostCellFullFaceCopy[] sel;
        geomJoinsAll = 0;
        foreach (blk; localFluidBlocks) {
            foreach (bc; blk.bc) {
                foreach (gce; bc.preReconAction) {
                    if (cast(GhostCellMappedCellCopy) gce) { exchange_ghost_cell_geometry_data(); return; }
                    auto p = cast(GhostCellFullFaceCopy) gce;
                    if (p is null) continue;
                    ++geomJoinsAll;
                    if (geomAll || !quiet(blk.id) || !quiet(p.neighbourBlock.id)) sel ~= p;
                }
            }
        }
        geomJoins = sel.length;
        foreach (p; sel) p.exchange_geometry_phase0();
        foreach (p; sel) p.exchange_geometry_phase1();
        foreach (p; sel) p.exchange_geometry_phase2();
    }

    /// The grid of run block B of NF, with its boundary tags. A shadow's is every second line of the grid of the
    /// run's own block there (not one interpolated from the coarser base), as its owner has it.
    StructuredGrid blockGrid(Forest NF, const RunBlock B, string label)
    {
        StructuredGrid g;
        if (fineRun is null) {
            g = makeBlockGrid(NF, B, P.gridOrder, label);
        } else {
            RunBlock FB;
            FB.root = B.root;
            FB.level = B.level;
            foreach (d; 0 .. dim) { FB.lo[d] = 2 * B.lo[d]; FB.nc[d] = 2 * B.nc[d]; }
            auto fg = makeBlockGrid(fineRun.F, FB, P.gridOrder, label);
            g = new StructuredGrid(B.nc[0] + 1, B.nc[1] + 1, (dim == 3) ? B.nc[2] + 1 : 1, label);
            foreach (k; 0 .. g.nkv) foreach (j; 0 .. g.njv) foreach (i; 0 .. g.niv) {
                g.vertices[g.single_index(i, j, k)] = fg.vertices[fg.single_index(2 * i, 2 * j, 2 * k)];
            }
        }
        foreach (f; 0 .. 2 * dim) g.bcTags[f] = blockFaceOnRootBoundary(NF, B, f) ? roots[B.root].grid.bcTags[f] : "";
        return g;
    }

    /// The description of another rank's block: only its size (all the core keeps of it).
    JSONValue shellJson(const int[3] nc)
    {
        JSONValue j = parseJSON("{}");
        j["nic"] = nc[0]; j["njc"] = nc[1]; j["nkc"] = (dim == 3) ? nc[2] : 1;
        j["label"] = "";
        return j;
    }

    /**
     * Proxies of the remote partners of this rank's coarse-fine joins, reusing
     * the ones that still stand for the same block, then the halo exchange plan.
     */
    void setUpProxies(Forest NF, Layout NL)
    {
        SFluidBlock[BlockKey] old;
        if (haveLeaves) {
            foreach (id, p; amrCurrentProxies()) {
                if (id < boxes.length) old[BlockKey(boxes[id].root, boxes[id].level, boxes[id].lo, boxes[id].nc)] = p;
            }
        }
        SFluidBlock[int] next;
        foreach (id; amrRemotePartners()) {
            const B = NL.blocks[id];
            if (auto p = blockKey(B) in old) {
                (*p).id = id;
                next[id] = *p;
                continue;
            }
            auto g = blockGrid(NF, B, format("leaf-%d", id));
            auto gname = buildPath(workDir, format("proxy-%06d", id) ~ (GlobalConfig.grid_format == "gziptext" ? ".gz" : ""));
            writeStructuredGrid(g, gname, GlobalConfig.grid_format);
            next[id] = buildProxy(id, shellJson(B.nc), gname);
            remove(gname);
        }
        amrReplaceProxies(next);
        amrBuildHaloPlan((int id) => NL.blocks[id].level);
    }

    /// Set the cells' conserved quantities exactly (a block moved from another rank, or the leaves of a run
    /// block that came whole), and decode them. Cells whose values are NaN keep theirs.
    void setU0(FluidBlock blk, double[][] u0)
    {
        immutable size_t ncq = blk.myConfig.cqi.n;
        foreach (c, cell; blk.cells) {
            if (isNaN(u0[0][c])) continue;
            foreach (q; 0 .. ncq) {
                version(complex_numbers) {
                    cell.U[0][q] = Complex!double(u0[2 * q][c], u0[2 * q + 1][c]);
                } else {
                    cell.U[0][q] = u0[q][c];
                }
            }
            if (0 != cell.decode_conserved(0, 0, blk.omegaz)) {
                throw new Exception(format("AMR: bad decode_conserved in moved block %d cell %d", blk.id, cell.id));
            }
        }
    }

    /// The runtime-config entry of block b of NL ("block_N"), for building a new block.
    JSONValue runBlockJson(Forest NF, Layout NL, size_t b)
    {
        size_t nf, nm, np;
        JSONValue[] conn;
        return blockJson(NF, NL, b, templates, true, nf, nm, np, conn);
    }

    /// The boundary condition of face f of block b of NL.
    JSONValue faceBC(Forest NF, Layout NL, size_t b, int f)
    {
        size_t nf, nm, np;
        JSONValue[] conn;
        return blockFaceBC(NF, NL, b, f, templates, true, nf, nm, np, conn);
    }

    /// Is a block across face f of new block b new, or did it change rank?
    bool neighbourMoved(size_t b, int f, Forest NF, Layout NL, const long[] keptFrom, const int[] newRank)
    {
        foreach (m; classifyFace(NF, NL, b, f).partners) {
            if (keptFrom[m] < 0 || rankOf[keptFrom[m]] != newRank[m]) return true;
        }
        return false;
    }

    /// Give the coarse-fine effects of a kept face their partners' new ids.
    void renumberPartners(BoundaryCondition bc, const long[] newIdOfOld)
    {
        int renum(int old) {
            immutable long id = newIdOfOld[old];
            if (id < 0) throw new Error(format("AMR: kept join to block %d, which did not survive.", old));
            return to!int(id);
        }
        foreach (gce; bc.preReconAction) {
            if (auto p = cast(GhostCellAmrProlong) gce) p.coarseId = renum(p.coarseId);
            if (auto r = cast(GhostCellAmrRestrict) gce) foreach (ref k; r.fineIds) k = renum(k);
            if (auto c = cast(GhostCellAmrCopy) gce) foreach (ref k; c.otherIds) k = renum(k);
        }
        foreach (bfe; bc.postConvFluxAction ~ bc.postDiffFluxAction) {
            if (auto x = cast(BFE_AmrReflux) bfe) foreach (ref k; x.fineIds) k = renum(k);
        }
    }

    /// Did the blocks across face f change between the current layout (block iOld) and NL (block bNew)?
    bool faceChanged(size_t iOld, size_t bNew, Forest NF, Layout NL, int f)
    {
        if (!haveLeaves) return true;
        return faceKeys(F, lay, iOld, f) != faceKeys(NF, NL, bNew, f);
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
        // A full-face copy marks its ghost cells as interior to the domain (when it is set up), which lets
        // viscous fluxes average gradients across the face. Behind a wall or a coarse-fine join they are not:
        // clear the old boundary's marks, or a wall on a reused block loses its shear and heat flux.
        foreach (i, face; bc.faces) {
            auto gc = (bc.outsigns[i] == 1) ? face.right_cells : face.left_cells;
            foreach (c; gc) if (c !is null && c.is_ghost) c.is_interior_to_domain = false;
        }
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
            if (name == "vol" && isNaN(data[v][0])) continue; // keep the volumes worked out from the grid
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
        version(mpi_parallel) { checkMpiScope(true); }
        no(cfg.nSolidBlocks > 0, "solid blocks");
        no(cfg.grid_motion != GridMotion.none, "moving grids");
        no(cfg.block_marching, "block marching");
        no(cfg.udf_source_terms, "user-defined source terms");
        no(cfg.solve_electric_field, "the electric field solver");
        no(cfg.n_ghost_cell_layers != 2, "n_ghost_cell_layers other than 2");
        foreach (b; 0 .. cfg.nFluidBlocks) {
            no(cast(SFluidBlock) globalBlocks[b] is null, "unstructured blocks");
        }
        if (P.joins != "conservative") throw new Exception("In-loop AMR needs config.amr.joins = \"conservative\".");
        if (sensorNames(P.sensor).canFind("richardson")) {
            no(steady, "the richardson sensor in steady runs");
            no(P.subcycle, "the richardson sensor with subcycling");
            foreach (d; 0 .. dim) no(bs[d] < 8, "the richardson sensor with block_size below 8");
        }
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
        foreach (name; boundaryFiles(lmrCfg.gridDirectory)) {
            copy(buildPath(lmrCfg.gridDirectory, name), buildPath(dir, name));
        }
    }

    void writeSnapshot(int tindx)
    {
        {
            // Subcycled runs: the true cell-steps per level so far (regrid.log alone would
            // count every block at every coarse step).
            import lmr.amr.subcycle : subcycleSubsteps, subcycleCellSteps;
            if (subcycleSubsteps.length && GlobalConfig.is_master_task) {
                auto f = File(buildPath(lmrCfg.simDir, "amr", "cellsteps.txt"), "w");
                f.writefln("# subcycled run at step %d: level substeps cell-steps", SimState.step);
                foreach (L; 0 .. subcycleSubsteps.length) f.writefln("%d %d %d", L, subcycleSubsteps[L], subcycleCellSteps[L]);
            }
        }
        if (verbose && loopStarted) {
            // Per rank: time in the loop, in regrids, and in each kind of coarse-fine effect.
            immutable double loop = (MonoTime.currTime - loopStart).total!"usecs" / 1.0e6;
            writefln("AMR rank %d at step %d: %d blocks; loop %.2f s, regrid %.2f s; prolong %.3f s (%d ghosts), " ~
                     "restrict %.3f s (%d ghosts), reflux %.3f s (%d faces)", me, SimState.step,
                     localFluidBlocks.length, loop, secondsInRegrid,
                     amrEffectNs[0] / 1.0e9, amrEffectItems[0], amrEffectNs[1] / 1.0e9, amrEffectItems[1],
                     amrEffectNs[2] / 1.0e9, amrEffectItems[2]);
            import lmr.amr.subcycle : subcycleSeconds, subcycleSubsteps, subcycleCellSteps,
                subcycleSetUpSeconds, subcycleStepSeconds, subcycleCorrectSeconds, plainSteps,
                subcycledSteps;
            if (subcycleSeconds.length) {
                writefln("AMR subcycling: %d steps subcycled and %d plain; %.2f s in the subcycled ones " ~
                         "(set-up %.2f s, corrections %.2f s)", subcycledSteps, plainSteps, subcycleStepSeconds,
                         subcycleSetUpSeconds, subcycleCorrectSeconds);
            }
            foreach (L; 0 .. subcycleSeconds.length) {
                writefln("AMR subcycling, level %d: %d substeps, %d cell-steps, %.2f s", L,
                         subcycleSubsteps[L], subcycleCellSteps[L], subcycleSeconds[L]);
            }
        }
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
        fj["nblocks"] = cast(long) boxes.length;
        fj["adapted"] = haveLeaves;
        if (steady) fj["steady_cycles_done"] = cyclesDone;
        JSONValue[] leavesJ;
        if (haveLeaves) {
            foreach (L; F.leaves) leavesJ ~= JSONValue([cast(long) L.root, cast(long) L.level, L.idx[0], L.idx[1], L.idx[2]]);
        }
        fj["leaves"] = leavesJ;
        // The run blocks, in block order (root, level, lo in fcu, cells per direction), when any holds more than one leaf.
        if (haveLeaves && lay.nMerged() > 0) {
            JSONValue[] blocksJ;
            foreach (B; lay.blocks) {
                blocksJ ~= JSONValue([cast(long) B.root, cast(long) B.level, B.lo[0], B.lo[1], B.lo[2],
                                      cast(long) B.nc[0], cast(long) B.nc[1], cast(long) B.nc[2]]);
            }
            fj["blocks"] = blocksJ;
            fj["run_block_size"] = P.runBlockSize[0 .. dim].dup;
        }
        if (GlobalConfig.is_master_task) writeJSON(buildPath(snapshotDirectory(tindx), "amr-forest.json"), fj);
    }
}

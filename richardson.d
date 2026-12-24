/**
 * richardson.d: the Richardson sensor of in-loop runs (EILMER_PATCH_AMR.md §22).
 * Compiled into lmr with -version=amr.
 *
 * It estimates the local truncation error by comparing two meshes. Let R(U) be the rate
 * of change of the cells' conserved quantities that the solver's own spatial operator gives
 * (one stage: fluxes, boundary conditions, joins, geometric sources; chemistry is updated
 * separately and left out), and I the volume-weighted average onto cells twice as large. Then
 *
 *     tau = R_2h(I U_h) - I R_h(U_h)
 *
 * is, in smooth flow, the truncation error of the mesh one level coarser: it falls 2^p-fold
 * per level (p = 2) and vanishes where the flow is resolved, steady or not. At a shock it does
 * not fall, so shocks stay flagged. Unlike the jump sensors and Löhner's estimator it sees what the
 * equations see, viscous terms included, and needs no choice of variable.
 *
 * R_2h is evaluated on a shadow of the block set: the same leaves in the same run blocks, on
 * the same grid lines, with every second one left out (so half the cells per direction). The
 * shadow is a second AmrRuntime, whose blocks are kept, reused and joined as the run's own are;
 * for each evaluation the core's global block lists are pointed at it, and then back. Every
 * join and boundary condition therefore works on it as it does in the run.
 *
 * A cell's value is the largest over the equations of |tau| dt / scale, with
 *   dt     one time step for all cells: the CFL-1 step of the base mesh with the current flow, so
 *          that a value means the same at every level and does not change as finer levels come;
 *   scale  rho for mass and species, rho s for momentum and rho s^2 for energies, s = |u| + a.
 *
 * Under MPI each shadow block is on the rank of the run's block it covers, so the averages and the
 * comparison are local; the shadow has its own proxies and messages (halo.d), swapped with the rest.
 *
 * Scope: transient runs, block_size of 8 or more, without subcycling.
 */

module lmr.amr.richardson;

import std.algorithm;
import std.conv;
import std.file;
import std.format;
import std.math;
import std.parallelism;
import std.path;
import std.process : environment;
import std.range : iota;
import std.stdio;

import geom;
import nm.number;
import ntypes.complex;

import lmr.amr.blocks;
import lmr.amr.coarsefine : amrLeafEdgeCells;
import lmr.amr.forest;
import lmr.amr.halo : AmrHaloState, amrAllreduceMax, amrHaloState, amrSetHaloState, amr_exchange_fluxes;
import lmr.amr.regrid : AmrRuntime;
import lmr.block;
import lmr.fluidblock;
import lmr.fluidfvcell;
import lmr.fvcell;
import lmr.globalconfig;
import lmr.globaldata;
import lmr.lmrconfig;
import lmr.sfluidblock;
import lmr.simcore_exchange;
import lmr.simcore_gasdynamic_step : detect_shocks, do_face_averages_now, local_cfl_max, local_dt_allow,
    local_dt_allow_parab, local_invalid_cell_count;

/// The core's view of its block set: what must change for its routines to work on another one.
private struct CoreBlocks {
    Block[] global;
    FluidBlock[] local, bySize;
    LocalConfig[] configs;
    int[] ranks, ids;
    int[3] leafEdge;
    AmrHaloState halo; // proxies and messages of joins across ranks

    static CoreBlocks current()
    {
        alias cfg = GlobalConfig;
        CoreBlocks c;
        c.global = globalBlocks;
        c.local = localFluidBlocks;
        c.bySize = localFluidBlocksBySize;
        c.configs = dedicatedConfig;
        c.ranks = cast(int[]) cfg.mpi_rank_for_block;
        c.ids = cast(int[]) cfg.localFluidBlockIds;
        c.leafEdge = amrLeafEdgeCells;
        c.halo = amrHaloState();
        return c;
    }

    void install()
    {
        alias cfg = GlobalConfig;
        globalBlocks = global;
        localFluidBlocks = local;
        localFluidBlocksBySize = bySize;
        dedicatedConfig = configs;
        cfg.nFluidBlocks = to!int(global.length);
        cfg.nBlocks = to!int(global.length);
        cfg.mpi_rank_for_block = cast(shared) ranks;
        cfg.localFluidBlockIds = cast(shared) ids;
        // Cached "is this block local?" answers in the full-face copies (patch 0012) go stale here.
        static if (__traits(hasMember, GlobalConfig, "localFluidBlockIdsVersion")) {
            cfg.localFluidBlockIdsVersion = cfg.localFluidBlockIdsVersion + 1;
        }
        amrLeafEdgeCells = leafEdge;
        amrSetHaloState(halo);
        // The step's per-block arrays follow the block count (rebuildBlocks resizes them).
        local_dt_allow.length = local.length + localSolidBlocks.length;
        local_cfl_max.length = local.length;
        local_dt_allow_parab.length = local.length;
        local_invalid_cell_count.length = local.length;
    }
}

/**
 * The rate of change dUdt[0] of the current block set's cells, from their flow states: the
 * spatial part of the first stage of the core's explicit step on a fixed grid
 * (gasdynamic_explicit_increment_with_fixed_grid), phase by phase in the same order.
 */
void evaluateRates()
{
    alias cfg = GlobalConfig;
    enum int gtl = 0, ftl = 0;
    immutable double t = SimState.time;
    immutable bool highOrder = (SimState.time >= cfg.interpolation_delay);
    void each(void delegate(FluidBlock) f)
    {
        foreach (blk; parallel(localFluidBlocksBySize, 1)) if (blk.active) f(blk);
    }
    void eachBC(void delegate(FluidBlock) f)
    {
        if (cfg.apply_bcs_in_parallel) each(f);
        else foreach (blk; localFluidBlocksBySize) if (blk.active) f(blk);
    }
    each((blk) {
        blk.clear_fluxes_of_conserved_quantities();
        foreach (cell; blk.cells) cell.clear_source_vector();
    });
    exchange_ghost_cell_boundary_data(t, gtl, ftl);
    eachBC((blk) { blk.applyPreReconAction(t, gtl, ftl); });
    immutable bool shocks = cfg.do_shock_detect &&
        (!cfg.frozen_shock_detector || cfg.shock_detector_freeze_step > SimState.step);
    each((blk) { if (do_face_averages_now(blk, shocks)) blk.set_face_flowstates_to_averages_from_cells(); });
    if (shocks) detect_shocks(gtl, ftl);
    immutable bool gradients = highOrder && cfg.interpolation_order > 1;
    each((blk) { blk.convective_flux_phase0(highOrder, gtl); });
    if (gradients) exchange_ghost_cell_boundary_convective_gradient_data(t, gtl, ftl);
    each((blk) { blk.convective_flux_phase1(highOrder, gtl); });
    if (gradients) exchange_ghost_cell_boundary_convective_gradient_data(t, gtl, ftl);
    each((blk) { blk.convective_flux_phase2(highOrder, gtl); });
    eachBC((blk) { blk.applyPostConvFluxAction(t, gtl, ftl); });
    if (cfg.viscous) {
        eachBC((blk) {
            blk.applyPreSpatialDerivActionAtBndryFaces(t, gtl, ftl);
            blk.applyPreSpatialDerivActionAtBndryCells(t, gtl, ftl);
        });
        each((blk) { blk.flow_property_spatial_derivatives(gtl); });
        exchange_ghost_cell_boundary_viscous_gradient_data(t, gtl, ftl);
        each((blk) {
            if (blk.myConfig.spatial_deriv_locn == SpatialDerivLocn.cells) {
                foreach (f; blk.faces) f.average_cell_deriv_values(0);
            }
        });
        each((blk) { blk.estimate_turbulence_viscosity(); });
        exchange_ghost_cell_turbulent_viscosity();
        each((blk) {
            blk.average_turbulent_transprops_to_faces();
            blk.viscous_flux();
        });
        eachBC((blk) { blk.applyPostDiffFluxAction(t, gtl, ftl); });
    }
    amr_exchange_fluxes(gtl); // hook H11: under MPI the joins reflux here
    each((blk) {
        foreach (cell; blk.cells) {
            cell.add_inviscid_source_vector(gtl, blk.omegaz);
            if (blk.myConfig.viscous) cell.add_viscous_source_vector();
        }
        blk.time_derivatives(gtl, ftl);
    });
}

class RichardsonSensor {
public:
    double largest;       // the largest value at the last evaluation, over all ranks
    double dtRef;         // the time step it was made with

    this(AmrRuntime main)
    {
        this.main = main;
        shadow = new AmrRuntime(main);
        nf = 1 << main.dim;
        dump = environment.get("LMR_AMR_RICHARDSON_DUMP", "0") == "1";
    }

    /**
     * The estimate in every cell of this rank's blocks: value[block id][cell id]. The ghost cells
     * and face data of the run's blocks are left as after a first stage with the current flow;
     * the next step sets them again. The cells themselves are left exactly as they were.
     */
    double[][] evaluate()
    {
        auto mine = CoreBlocks.current();
        if (syncedTo != main.nChanges) followMesh(mine);
        // The core's reconstruction turns the cells' velocities into each face's frame and back in place, which
        // changes them by round-off: put them back, so that a run with the sensor steps as one without it.
        saveVelocities();
        evaluateRates();
        restoreVelocities();
        dtRef = baseTimeStep();
        auto value = new double[][](main.boxes.length);
        foreach (blk; mine.local) { value[blk.id] = new double[](blk.cells.length); value[blk.id][] = 0.0; }
        {
            shadowBlocks.install();
            scope(exit) mine.install();
            foreach (blk; parallel(localFluidBlocks, 1)) averageOnto(blk);
            evaluateRates();
        }
        foreach (blk; parallel(shadowBlocks.local, 1)) compare(blk, value);
        largest = 0.0;
        foreach (v; value) foreach (x; v) largest = fmax(largest, x);
        auto most = [largest];
        amrAllreduceMax(most);
        largest = most[0];
        if (dump) write(value);
        return value;
    }

private:
    AmrRuntime main, shadow;
    CoreBlocks shadowBlocks;
    size_t syncedTo = size_t.max; // main.nChanges at the last followMesh
    int nf;                       // cells of the run under each shadow cell
    // Per shadow block: the run's cells under cell c, fine[b][c*nf .. (c+1)*nf], and their block.
    FluidFVCell[][] fine;
    int[][] fineBlk;              // per shadow cell (all its cells are in one leaf, so in one block)
    double[][][] avgRate;         // I R_h(U_h): [b][q][c]
    bool dump;
    Vector3[][] savedVel, savedB; // the cells' velocities (and magnetic fields) during an evaluation, per local block

    void saveVelocities()
    {
        savedVel.length = localFluidBlocks.length;
        savedB.length = localFluidBlocks.length;
        foreach (i, blk; parallel(localFluidBlocks, 1)) {
            savedVel[i].length = blk.cells.length;
            foreach (c, cell; blk.cells) savedVel[i][c] = cell.fs.vel;
            version(MHD) {
                savedB[i].length = blk.cells.length;
                foreach (c, cell; blk.cells) savedB[i][c] = cell.fs.B;
            }
        }
    }

    void restoreVelocities()
    {
        foreach (i, blk; parallel(localFluidBlocks, 1)) {
            foreach (c, cell; blk.cells) cell.fs.vel = savedVel[i][c];
            version(MHD) { foreach (c, cell; blk.cells) cell.fs.B = savedB[i][c]; }
        }
    }

    /// Give the shadow the run's current leaves, and find the cells under each of its cells.
    void followMesh(CoreBlocks mine)
    {
        immutable int dim = main.dim;
        auto NF = new Forest(shadow.F);
        NF.setLeaves(main.F.leaves.dup);
        // The run's own blocks at half the cells, so that block b covers block b on the same rank. Before the first
        // regrid the run's blocks are the base blocks: then blocks of the level-0 leaves, on their base block's rank.
        auto NL = main.haveLeaves ? halved(main.lay) : chooseRunBlocks(NF, shadow.mergeDepth, true);
        immutable size_t n = NL.blocks.length;
        auto newRank = new int[](n);
        foreach (b, B; NL.blocks) newRank[b] = main.rankOf[main.haveLeaves ? b : cast(size_t) B.root];
        auto keptFrom = new long[](n);
        size_t[BlockKey] currentOfBox;
        if (shadow.haveLeaves) foreach (i, b; shadow.boxes) currentOfBox[BlockKey(b.root, b.level, b.lo, b.nc)] = i;
        foreach (b; 0 .. n) {
            auto p = blockKey(NL.blocks[b]) in currentOfBox;
            keptFrom[b] = (p is null) ? -1 : cast(long) *p;
        }
        // The run's block that holds each leaf, and the leaf's first cell in it.
        auto mainOf = new int[](NF.leaves.length);
        auto first = new int[3][](NF.leaves.length);
        foreach (li, L; main.F.leaves) {
            mainOf[li] = main.haveLeaves ? to!int(main.lay.blockOf[li]) : L.root;
            auto lo = main.F.leafLo(L);
            immutable long cs = main.F.cellSize(L.level);
            foreach (d; 0 .. dim) first[li][d] = to!int((lo[d] - main.boxes[mainOf[li]].lo[d]) / cs);
        }
        fine = new FluidFVCell[][](n);
        fineBlk = new int[][](n);
        avgRate = new double[][][](n);
        immutable size_t ncq = mine.local[0].myConfig.cqi.n;
        auto newGrids = new StructuredGrid[](n);
        auto newData = new double[][][](n);
        foreach (b; parallel(iota(n), 1)) {
            if (newRank[b] != main.me) continue;
            const B = NL.blocks[b];
            immutable size_t nc = B.ncells();
            // New here: it was no block before, or was on another rank.
            immutable bool isNew = keptFrom[b] < 0 || shadow.rankOf[keptFrom[b]] != main.me;
            fine[b] = new FluidFVCell[](nc * nf);
            fineBlk[b] = new int[](nc);
            avgRate[b] = new double[][](ncq, nc);
            StructuredGrid g;
            if (isNew) {
                g = new StructuredGrid(B.nc[0] + 1, B.nc[1] + 1, (dim == 3) ? B.nc[2] + 1 : 1, format("shadow-%d", b));
                foreach (f; 0 .. 2 * dim) {
                    g.bcTags[f] = blockFaceOnRootBoundary(NF, B, f) ? main.roots[B.root].grid.bcTags[f] : "";
                }
            }
            immutable long cs = NF.cellSize(B.level);
            foreach (li; B.leaves) {
                auto mb = cast(SFluidBlock) mine.global[mainOf[li]];
                auto lo = NF.leafLo(NF.leaves[li]);
                int[3] off = 0; // the leaf's first cell in the shadow block
                foreach (d; 0 .. dim) off[d] = to!int((lo[d] - B.lo[d]) / cs);
                foreach (k; 0 .. shadow.bs[2]) foreach (j; 0 .. shadow.bs[1]) foreach (i; 0 .. shadow.bs[0]) {
                    immutable size_t c = (off[0] + i) + B.nc[0] * ((off[1] + j) + cast(size_t) B.nc[1] * (off[2] + k));
                    fineBlk[b][c] = mainOf[li];
                    foreach (m; 0 .. nf) {
                        fine[b][c * nf + m] = mb.get_cell(first[li][0] + 2 * i + (m & 1),
                                                          first[li][1] + 2 * j + ((m >> 1) & 1),
                                                          first[li][2] + ((dim == 3) ? 2 * k + ((m >> 2) & 1) : 0));
                    }
                }
                if (!isNew) continue;
                foreach (k; 0 .. (dim == 3) ? shadow.bs[2] + 1 : 1) {
                    foreach (j; 0 .. shadow.bs[1] + 1) foreach (i; 0 .. shadow.bs[0] + 1) {
                        g.vertices[g.single_index(off[0] + i, off[1] + j, off[2] + k)] =
                            mb.grid.vertices[mb.grid.single_index(first[li][0] + 2 * i, first[li][1] + 2 * j,
                                                                  first[li][2] + 2 * k)];
                    }
                }
            }
            if (!isNew) continue;
            newGrids[b] = g;
            // A whole flow state to start from (that of one cell under each): averageOnto then sets the
            // conserved quantities, and decoding them iterates from this state.
            newData[b] = new double[][](main.vars.length, nc);
            foreach (v, name; main.vars) {
                if (name == "vol") { newData[b][v][] = double.nan; continue; } // that of its own grid
                foreach (c; 0 .. nc) newData[b][v][c] = main.cio[cast(FVCell) fine[b][c * nf], name];
            }
        }
        if (shadowBlocks.global.length) shadowBlocks.install();
        else amrSetHaloState(AmrHaloState.init);
        amrLeafEdgeCells = 0;
        scope(exit) mine.install();
        shadow.rebuildBlocks(NF, NL, keptFrom, newRank, shadowBlocks.global.dup, newGrids, newData,
                             new double[][][](n));
        shadow.adopt(NF, NL, newRank, main.nbrs, null);
        shadowBlocks = CoreBlocks.current();
        if (mine.leafEdge[0] > 0) foreach (d; 0 .. dim) shadowBlocks.leafEdge[d] = shadow.bs[d];
        syncedTo = main.nChanges;
    }

    /// The layout of the same leaves in blocks of half the cells.
    static Layout halved(const Layout lay)
    {
        auto h = new Layout();
        h.depth = lay.depth;
        h.partialSame = lay.partialSame;
        h.blockOf = lay.blockOf.dup;
        foreach (B; lay.blocks) {
            RunBlock H;
            H.root = B.root;
            H.level = B.level;
            H.depth = B.depth;
            H.leaves = B.leaves.dup;
            foreach (d; 0 .. 3) {
                H.lo[d] = B.lo[d] / 2;
                H.nc[d] = max(1, B.nc[d] / 2); // 1 in inactive directions
            }
            h.blocks ~= H;
        }
        return h;
    }

    /// Shadow block blk: the averages of the run's conserved quantities (decoded) and rates of change.
    void averageOnto(FluidBlock blk)
    {
        immutable size_t ncq = blk.myConfig.cqi.n;
        auto rate = avgRate[blk.id];
        foreach (c, cell; blk.cells) {
            auto under = fine[blk.id][c * nf .. (c + 1) * nf];
            double vol = 0.0;
            foreach (f; under) vol += f.volume[0].re;
            foreach (q; 0 .. ncq) {
                double u = 0.0, r = 0.0;
                foreach (f; under) {
                    immutable double w = f.volume[0].re / vol;
                    u += w * f.U[0][q].re;
                    r += w * f.dUdt[0][q].re;
                }
                cell.U[0][q] = to!number(u);
                rate[q][c] = r;
            }
            if (0 != cell.decode_conserved(0, 0, blk.omegaz)) {
                throw new Exception(format("AMR: bad decode_conserved in the Richardson shadow of block %d, cell %d",
                                           blk.id, cell.id));
            }
        }
    }

    /// The estimate in shadow block blk, given to the run's cells under each of its cells.
    void compare(FluidBlock blk, double[][] value)
    {
        auto cqi = blk.myConfig.cqi;
        // The power of s = |u| + a in each quantity's scale, rho s^power (-1: no estimate).
        auto power = new int[](cqi.n);
        foreach (q; 0 .. cqi.n) {
            power[q] = 0; // mass and species
            if (q == cqi.xMom || q == cqi.yMom || (cqi.threeD && q == cqi.zMom)) power[q] = 1;
            else if (q == cqi.totEnergy || (cqi.n_modes > 0 && q >= cqi.modes && q < cqi.modes + cqi.n_modes)) power[q] = 2;
            else if (cqi.turb && q >= cqi.rhoturb && q < cqi.rhoturb + cqi.n_turb) power[q] = -1;
            else if (cqi.MHD && (q == cqi.xB || q == cqi.yB || q == cqi.zB || q == cqi.psi || q == cqi.divB)) power[q] = -1;
        }
        foreach (c, cell; blk.cells) {
            immutable double s = speed(cell);
            double x = 0.0;
            foreach (q; 0 .. cqi.n) {
                if (power[q] < 0) continue;
                x = fmax(x, fabs(cell.dUdt[0][q].re - avgRate[blk.id][q][c]) / pow(s, power[q]));
            }
            x *= dtRef / cell.fs.gas.rho.re;
            foreach (f; fine[blk.id][c * nf .. (c + 1) * nf]) value[fineBlk[blk.id][c]][f.id] = x;
        }
    }

    static double speed(FluidFVCell c)
    {
        auto v = &(c.fs.vel);
        return sqrt(v.x.re * v.x.re + v.y.re * v.y.re + v.z.re * v.z.re) + c.fs.gas.a.re;
    }

    /// The CFL-1 time step of the base mesh, from the current cells: a cell of level L counts as 2^L wide.
    double baseTimeStep()
    {
        double dt = double.infinity;
        foreach (blk; localFluidBlocks) {
            immutable int level = main.haveLeaves ? main.boxes[blk.id].level : 0;
            foreach (cell; blk.cells) dt = fmin(dt, cell.L_min.re * (1 << level) / speed(cell));
        }
        auto most = [-dt];
        amrAllreduceMax(most); // the smallest over all ranks
        return -most[0];
    }

    /// LMR_AMR_RICHARDSON_DUMP=1: the last estimate as text (x y z level value), one file per rank, for checks.
    void write(double[][] value)
    {
        auto name = (main.nranks > 1) ? format("richardson-%d.txt", main.me) : "richardson.txt";
        auto f = File(buildPath(lmrCfg.simDir, "amr", name), "w");
        f.writefln("# step %d time %.8e dt_ref %.8e: x y z level value", SimState.step, SimState.time, dtRef);
        foreach (blk; localFluidBlocks) {
            immutable int level = main.haveLeaves ? main.boxes[blk.id].level : 0;
            foreach (cell; blk.cells) {
                f.writefln("%.8e %.8e %.8e %d %.6e", cell.pos[0].x.re, cell.pos[0].y.re, cell.pos[0].z.re, level,
                           value[blk.id][cell.id]);
            }
        }
    }
}

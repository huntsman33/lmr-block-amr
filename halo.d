/**
 * halo.d: coarse-fine joins across MPI ranks (Stage C). Compiled into lmr
 * with -version=amr.
 *
 * The coarse-fine effects (coarsefine.d) read the interior cells and faces of
 * their partner blocks. Under MPI a partner may live on another rank. This
 * rank then holds a proxy of it: an SFluidBlock built from the partner's grid
 * (so its geometry is the partner's, to the bit), with no boundary conditions
 * of its own, whose cells and faces next to the join are refreshed by
 * messages:
 *
 *   H10  amr_exchange_flow()    end of exchange_ghost_cell_boundary_data:
 *                               the flow states of the cells behind each
 *                               joined face, four layers of a fine block (the
 *                               coarse ghosts average them) and two of a coarse
 *                               block (the fine ghosts are prolonged from them);
 *   H11  amr_exchange_fluxes()  before the time derivatives (explicit step, and the
 *                               Newton-Krylov residual): the fluxes of each
 *                               fine block's joined faces. Every coarse block
 *                               then refluxes; under MPI the reflux effect
 *                               waits for this instead of acting among the
 *                               post-flux actions.
 *
 * Messages go on a communicator of their own (so they never match the core's),
 * one per peer rank and kind, with the items in an order that both sides
 * derive from the joins alone. In a shared-memory build every partner is local
 * and nothing here runs.
 */

module lmr.amr.halo;

import std.algorithm;
import std.array;
import std.conv;
import std.format;
import std.json;
import std.math;
import std.stdio;

import geom;
import nm.number;
import ntypes.complex;

import lmr.bc;
import lmr.flowstate;
import lmr.fluidblock;
import lmr.fluidfvcell;
import lmr.fvinterface;
import lmr.globalconfig;
import lmr.globaldata;
import lmr.lmrconfig;
import lmr.sfluidblock;

import lmr.amr.coarsefine;
import lmr.amr.simfiles : deepCopy;

version(mpi_parallel) { import mpi; }

// --- Partners: local blocks or proxies ---

private __gshared SFluidBlock[int] proxies; // read by worker threads (boundary effects)

/// Is block id on this rank?
bool amrBlockIsLocal(int id)
{
    version(mpi_parallel) {
        return GlobalConfig.mpi_rank_for_block[id] == GlobalConfig.mpi_rank_for_local_task;
    } else {
        return true;
    }
}

/// The block with this id as this rank sees it: the block itself if it is local,
/// else this rank's proxy of it; null if neither.
SFluidBlock amrPartnerBlock(int id)
{
    if (id >= 0 && id < globalBlocks.length && amrBlockIsLocal(id)) return cast(SFluidBlock) globalBlocks[id];
    if (auto p = id in proxies) return *p;
    return null;
}

/// The partners (block, face) of every AMR coarse-fine effect on face f of blk.
private struct Partner { int blk, face; bool fineSide; bool reflux; bool copy; }

private Partner[] partnersOf(FluidBlock blk, int f)
{
    Partner[] ps;
    foreach (gce; blk.bc[f].preReconAction) {
        if (auto p = cast(GhostCellAmrProlong) gce) ps ~= Partner(p.coarseId, p.coarseFace, true, false);
        if (auto r = cast(GhostCellAmrRestrict) gce) {
            foreach (k; 0 .. r.fineIds.length) ps ~= Partner(r.fineIds[k], r.fineFaces[k], false, false);
        }
        if (auto c = cast(GhostCellAmrCopy) gce) {
            foreach (k; 0 .. c.otherIds.length) ps ~= Partner(c.otherIds[k], c.otherFaces[k], false, false, true);
        }
    }
    foreach (bfe; blk.bc[f].postConvFluxAction ~ blk.bc[f].postDiffFluxAction) {
        if (auto x = cast(BFE_AmrReflux) bfe) {
            foreach (k; 0 .. x.fineIds.length) ps ~= Partner(x.fineIds[k], x.fineFaces[k], false, true);
        }
    }
    return ps;
}

/// The ids of the remote blocks that the local blocks' coarse-fine joins reach.
int[] amrRemotePartners()
{
    bool[int] seen;
    foreach (blk; localFluidBlocks) {
        foreach (f; 0 .. blk.bc.length) {
            foreach (p; partnersOf(blk, to!int(f))) {
                if (!amrBlockIsLocal(p.blk)) seen[p.blk] = true;
            }
        }
    }
    auto ids = seen.keys;
    sort(ids);
    return ids;
}

/**
 * A proxy of block id: its cells, faces and geometry, from its block description
 * and grid file, with inert boundaries (no effects) so that it refers to no other
 * block. Its flow is filled, near the joins, by the exchanges.
 */
SFluidBlock buildProxy(int id, JSONValue blockJson, string gridFile)
{
    auto j = deepCopy(blockJson);
    immutable int nf = 2 * GlobalConfig.dimensions;
    foreach (f; 0 .. nf) j["boundary_" ~ face_name[f]] = parseJSON(
        `{"label": "", "type": "amr_proxy", "group": "", "is_wall_with_viscous_effects": false,` ~
        ` "ghost_cell_data_available": true, "convective_flux_computed_in_bc": false,` ~
        ` "is_design_surface": false, "num_cntrl_pts": 0, "field_bc": {"name": "unspecified"},` ~
        ` "pre_recon_action": [], "post_conv_flux_action": [],` ~
        ` "pre_spatial_deriv_action_at_bndry_faces": [], "pre_spatial_deriv_action_at_bndry_cells": [],` ~
        ` "post_diff_flux_action": []}`);
    if (proxyConfig is null) {
        proxyConfig = new LocalConfig(0);
        proxyConfig.init_gas_model_bits();
    }
    // The block takes its configuration from dedicatedConfig[id]: lend it the proxies' one.
    auto saved = dedicatedConfig[id];
    dedicatedConfig[id] = proxyConfig;
    scope(exit) dedicatedConfig[id] = saved;
    auto blk = new SFluidBlock(id, j);
    blk.init_workspace();
    blk.init_boundary_conditions(j);
    blk.init_grid_and_flow_arrays(gridFile);
    blk.compute_primary_cell_geometric_data(0);
    return blk;
}

/// Replace the proxies: one per id in ids, from make(id); proxies no longer needed go.
void amrSetProxies(int[] ids, SFluidBlock delegate(int) make)
{
    SFluidBlock[int] next;
    foreach (id; ids) next[id] = make(id);
    amrReplaceProxies(next);
}

/// Make next the proxies (by block id). Old proxies that next does not reuse are freed.
void amrReplaceProxies(SFluidBlock[int] next)
{
    bool[SFluidBlock] kept;
    foreach (p; next.values) kept[p] = true;
    foreach (p; proxies.values) {
        if (p !in kept) { foreach (bc; p.bc) bc.finalize(); p.finalize(); }
    }
    proxies = next;
}

// --- The exchange plan ---

/// The cells of block blk behind its face `face`, `layers` deep (flow), or its faces there (flux).
private struct Item {
    int blk, face, layers;
    bool copy; // a same-level copy (amr_copy): its gradients, shock values and mu_t, k_t cross later too
    // When subcycling, the AMR level whose steps need this item: for flow the level of the
    // block whose ghost cells are filled from it, for fluxes that of the fine block they belong to.
    int level;
    size_t count; // doubles in the message
}

/// Does the step in progress need this item? When subcycling only one time group steps at a time.
private bool wanted(const Item it)
{
    import lmr.amr.coarsefine : amrSubcycleActive;
    import lmr.amr.subcycle : amr_subcycle_steps_level;
    return !amrSubcycleActive || amr_subcycle_steps_level(it.level);
}

/// Doubles in the message of the wanted items.
private size_t wantedCount(const Item[] items)
{
    size_t n = 0;
    foreach (it; items) if (wanted(it)) n += it.count;
    return n;
}

private struct Peer {
    int rank;
    Item[] sendFlow, recvFlow, sendFlux, recvFlux;
    double[] sbuf, rbuf, sfbuf, rfbuf;
}

private Peer[] peers;
private bool haloReady;
private size_t fsSize, fluxSize;
version(mpi_parallel) { private MPI_Comm amrComm; private bool haveComm; }

/// The halo of one block set: its proxies and messages. The Richardson sensor's shadow blocks (richardson.d)
/// have their own, and swap it with the run's whenever the core's block lists are pointed at them.
struct AmrHaloState {
    private SFluidBlock[int] proxies;
    private Peer[] peers;
    private bool ready;
    private size_t fsSize, fluxSize;
}

AmrHaloState amrHaloState() { return AmrHaloState(proxies, peers, haloReady, fsSize, fluxSize); }

void amrSetHaloState(AmrHaloState h)
{
    proxies = h.proxies;
    peers = h.peers;
    haloReady = h.ready;
    fsSize = h.fsSize;
    fluxSize = h.fluxSize;
}

enum int fineLayers = 4;   // a coarse ghost layer n averages fine depths 2n and 2n+1
enum int coarseLayers = 2; // a fine ghost is prolonged from a coarse cell and its inner neighbour
enum int sameLayers = 2;   // a same-level copy fills two ghost layers

/**
 * Work out the messages for the current joins (after start-up and after every
 * regrid). For each coarse-fine join with the partner on another rank, each side
 * sends the cells behind its own joined face (fine: four layers and, for the
 * reflux, its face fluxes; coarse: two layers). Both ranks list the same items
 * because every join is described on both of its sides.
 *
 * levelOf gives each block's AMR level (for the time groups of subcycling): during a
 * regrid the new leaves' levels. Without it every block is at level 0.
 */
void amrBuildHaloPlan(scope int delegate(int) levelOf = null)
{
    peers = null;
    haloReady = false;
    version(mpi_parallel) {
        if (!GlobalConfig.in_mpi_context) return;
        ensureComm();
        Item[][int] sf, rf, sx, rx;
        bool[string] seen;
        void add(ref Item[][int] m, int rank, Item it, string kind)
        {
            auto key = format("%s %d %d %d", kind, rank, it.blk, it.face);
            if (key in seen) return;
            seen[key] = true;
            m[rank] ~= it;
        }
        foreach (blk; localFluidBlocks) {
            foreach (f; 0 .. blk.bc.length) {
                foreach (p; partnersOf(blk, to!int(f))) {
                    if (amrBlockIsLocal(p.blk)) continue;
                    immutable int r = GlobalConfig.mpi_rank_for_block[p.blk];
                    immutable int L = levelOf ? levelOf(blk.id) : 0, Lp = levelOf ? levelOf(p.blk) : 0;
                    if (p.copy) {
                        // Same level: each side sends the two layers behind its own face.
                        add(sf, r, Item(blk.id, to!int(f), sameLayers, true, Lp), "sf");
                        add(rf, r, Item(p.blk, p.face, sameLayers, true, L), "rf");
                    } else if (p.fineSide) {
                        // This block is fine; the partner is coarse.
                        add(sf, r, Item(blk.id, to!int(f), fineLayers, false, Lp), "sf");
                        add(sx, r, Item(blk.id, to!int(f), 0, false, L), "sx");
                        add(rf, r, Item(p.blk, p.face, coarseLayers, false, L), "rf");
                    } else if (p.reflux) {
                        add(rx, r, Item(p.blk, p.face, 0, false, Lp), "rx");
                    } else {
                        // This block is coarse; the partner is fine.
                        add(sf, r, Item(blk.id, to!int(f), coarseLayers, false, Lp), "sf");
                        add(rf, r, Item(p.blk, p.face, fineLayers, false, L), "rf");
                    }
                }
            }
        }
        bool[int] ranks;
        foreach (m; [sf, rf, sx, rx]) foreach (r; m.keys) ranks[r] = true;
        auto rlist = ranks.keys;
        sort(rlist);
        auto byId = (Item a, Item b) => (a.blk < b.blk) || (a.blk == b.blk && a.face < b.face);
        foreach (r; rlist) {
            Peer p;
            p.rank = r;
            p.sendFlow = sort!byId(sf.get(r, null).dup).array;
            p.recvFlow = sort!byId(rf.get(r, null).dup).array;
            p.sendFlux = sort!byId(sx.get(r, null).dup).array;
            p.recvFlux = sort!byId(rx.get(r, null).dup).array;
            peers ~= p;
        }
        fsSize = flowStateSize(localFluidBlocks[0].cells[0].fs);
        fluxSize = localFluidBlocks[0].faces[0].F.length;
        version(complex_numbers) { fluxSize *= 2; }
        foreach (ref p; peers) {
            p.sbuf.length = countItems(p.sendFlow);
            p.rbuf.length = countItems(p.recvFlow);
            p.sfbuf.length = countItems(p.sendFlux);
            p.rfbuf.length = countItems(p.recvFlux);
        }
        haloReady = true;
    }
}

private SFluidBlock itemBlock(Item it)
{
    auto b = amrPartnerBlock(it.blk);
    if (b is null) throw new Error(format("AMR halo: block %d is neither local nor proxied on rank %d.",
                                          it.blk, GlobalConfig.mpi_rank_for_local_task));
    return b;
}

/// Set the size of each item (flow: layers > 0; fluxes: layers = 0); returns the total, in doubles.
private size_t countItems(Item[] items)
{
    size_t n = 0;
    foreach (ref it; items) {
        immutable size_t nf = itemBlock(it).bc[it.face].faces.length;
        it.count = (it.layers > 0) ? nf * it.layers * fsSize : nf * fluxSize;
        n += it.count;
    }
    return n;
}

/// The cells of an item, in the order both sides use.
private void eachCell(Item it, scope void delegate(FluidFVCell) dg)
{
    auto b = itemBlock(it);
    foreach (f; b.bc[it.face].faces) {
        foreach (d; 0 .. it.layers) dg(cellBehind(b, it.face, f, d));
    }
}

// --- Packing ---

private void put(double[] buf, ref size_t i, number x)
{
    buf[i++] = x.re;
    version(complex_numbers) { buf[i++] = x.im; }
}

private number take(const double[] buf, ref size_t i)
{
    version(complex_numbers) {
        immutable double r = buf[i++];
        immutable double m = buf[i++];
        return Complex!double(r, m);
    } else {
        return buf[i++];
    }
}

/// Doubles per flow state (every field copy_values_from copies).
private size_t flowStateSize(FlowState* fs)
{
    auto g = &(fs.gas);
    size_t n = 6 + g.u_modes.length + g.T_modes.length + 2 + g.k_modes.length + 1
        + g.massf.length + g.rho_s.length + 1 + 3;
    version(MHD) { n += 5; }
    version(turbulence) { n += fs.turb.length; }
    n += 3;
    version(complex_numbers) { n *= 2; }
    return n;
}

private void packFlowState(FlowState* fs, double[] buf, ref size_t i)
{
    auto g = &(fs.gas);
    put(buf, i, g.rho); put(buf, i, g.p); put(buf, i, g.T); put(buf, i, g.u); put(buf, i, g.p_e); put(buf, i, g.a);
    foreach (x; g.u_modes) put(buf, i, x);
    foreach (x; g.T_modes) put(buf, i, x);
    put(buf, i, g.mu); put(buf, i, g.k);
    foreach (x; g.k_modes) put(buf, i, x);
    put(buf, i, g.sigma);
    foreach (x; g.massf) put(buf, i, x);
    foreach (x; g.rho_s) put(buf, i, x);
    put(buf, i, g.quality);
    put(buf, i, fs.vel.x); put(buf, i, fs.vel.y); put(buf, i, fs.vel.z);
    version(MHD) { put(buf, i, fs.B.x); put(buf, i, fs.B.y); put(buf, i, fs.B.z); put(buf, i, fs.psi); put(buf, i, fs.divB); }
    version(turbulence) { foreach (x; fs.turb) put(buf, i, x); }
    put(buf, i, fs.mu_t); put(buf, i, fs.k_t); put(buf, i, fs.S);
}

private void unpackFlowState(FlowState* fs, const double[] buf, ref size_t i)
{
    auto g = &(fs.gas);
    g.rho = take(buf, i); g.p = take(buf, i); g.T = take(buf, i); g.u = take(buf, i); g.p_e = take(buf, i);
    g.a = take(buf, i);
    foreach (ref x; g.u_modes) x = take(buf, i);
    foreach (ref x; g.T_modes) x = take(buf, i);
    g.mu = take(buf, i); g.k = take(buf, i);
    foreach (ref x; g.k_modes) x = take(buf, i);
    g.sigma = take(buf, i);
    foreach (ref x; g.massf) x = take(buf, i);
    foreach (ref x; g.rho_s) x = take(buf, i);
    g.quality = take(buf, i);
    fs.vel.x = take(buf, i); fs.vel.y = take(buf, i); fs.vel.z = take(buf, i);
    version(MHD) {
        fs.B.x = take(buf, i); fs.B.y = take(buf, i); fs.B.z = take(buf, i);
        fs.psi = take(buf, i); fs.divB = take(buf, i);
    }
    version(turbulence) { foreach (ref x; fs.turb) x = take(buf, i); }
    fs.mu_t = take(buf, i); fs.k_t = take(buf, i); fs.S = take(buf, i);
}

// --- Hooks ---

/// H10: refresh the proxies' cells next to the joins (end of exchange_ghost_cell_boundary_data).
void amr_exchange_flow()
{
    import lmr.amr.coarsefine : amrSubcycleActive;
    if (amrSubcycleActive) {
        // Subcycling (H8): coarser partners hold their state interpolated to this stage's time.
        import lmr.amr.subcycle : amr_subcycle_interpolate;
        amr_subcycle_interpolate();
    }
    version(mpi_parallel) {
        if (!haloReady || peers.length == 0) return;
        auto rq = new MPI_Request[](2 * peers.length);
        size_t nr = 0;
        foreach (ref p; peers) {
            immutable size_t n = wantedCount(p.recvFlow);
            if (n) MPI_Irecv(p.rbuf.ptr, to!int(n), MPI_DOUBLE, p.rank, 1, amrComm, &rq[nr++]);
        }
        foreach (ref p; peers) {
            size_t i = 0;
            foreach (it; p.sendFlow) {
                if (wanted(it)) eachCell(it, (FluidFVCell c) { packFlowState(c.fs, p.sbuf, i); });
            }
            if (i) MPI_Isend(p.sbuf.ptr, to!int(i), MPI_DOUBLE, p.rank, 1, amrComm, &rq[nr++]);
        }
        MPI_Waitall(to!int(nr), rq.ptr, MPI_STATUSES_IGNORE);
        foreach (ref p; peers) {
            size_t i = 0;
            foreach (it; p.recvFlow) {
                if (wanted(it)) eachCell(it, (FluidFVCell c) { unpackFlowState(c.fs, p.rbuf, i); });
            }
        }
    }
}

/// H11: bring the fine fluxes of remote joins to the coarse side, then reflux every
/// local coarse face (under MPI the reflux effects wait for this). Called once the
/// convective and viscous fluxes and their boundary actions are done.
///
/// Subcycling (H8): only the stepping time group's fluxes cross. Joins inside the group are
/// refluxed at once; at joins between groups the stage's fluxes are recorded, and the coarse
/// cells are corrected once the finer group has caught up.
void amr_exchange_fluxes(int gtl)
{
    if (checkCopyFlux()) reportCopyFluxMismatch();
    import lmr.amr.coarsefine : amrSubcycleActive;
    version(mpi_parallel) {
        if (GlobalConfig.in_mpi_context) {
            if (haloReady && peers.length > 0) exchangeFluxes();
            // (While subcycling, localFluidBlocks holds only the stepping group's blocks.)
            foreach (blk; localFluidBlocks) {
                foreach (bc; blk.bc) {
                    foreach (bfe; bc.postConvFluxAction) {
                        auto x = cast(BFE_AmrReflux) bfe;
                        if (x && !(amrSubcycleActive && x.deferred)) x.reflux(gtl);
                    }
                }
            }
        }
    }
    if (amrSubcycleActive) {
        import lmr.amr.subcycle : amr_subcycle_record;
        amr_subcycle_record(gtl);
    }
}

version(mpi_parallel) {
    /// The fluxes of fine faces at joins with coarse blocks on other ranks, to those ranks' proxies.
    private void exchangeFluxes()
    {
        auto rq = new MPI_Request[](2 * peers.length);
        size_t nr = 0;
        foreach (ref p; peers) {
            immutable size_t n = wantedCount(p.recvFlux);
            if (n) MPI_Irecv(p.rfbuf.ptr, to!int(n), MPI_DOUBLE, p.rank, 2, amrComm, &rq[nr++]);
        }
        foreach (ref p; peers) {
            size_t i = 0;
            foreach (it; p.sendFlux) {
                if (!wanted(it)) continue;
                foreach (f; itemBlock(it).bc[it.face].faces) foreach (q; 0 .. f.F.length) put(p.sfbuf, i, f.F[q]);
            }
            if (i) MPI_Isend(p.sfbuf.ptr, to!int(i), MPI_DOUBLE, p.rank, 2, amrComm, &rq[nr++]);
        }
        MPI_Waitall(to!int(nr), rq.ptr, MPI_STATUSES_IGNORE);
        foreach (ref p; peers) {
            size_t i = 0;
            foreach (it; p.recvFlux) {
                if (!wanted(it)) continue;
                foreach (f; itemBlock(it).bc[it.face].faces) foreach (q; 0 .. f.F.length) f.F[q] = take(p.rfbuf, i);
            }
        }
    }
}

// --- MPI helpers for the regrid ---

version(mpi_parallel) {
    private void ensureComm()
    {
        if (!haveComm) { MPI_Comm_dup(MPI_COMM_WORLD, &amrComm); haveComm = true; }
    }
}

/// Element-wise maximum of x over all ranks (in place). Nothing without MPI.
void amrAllreduceMax(double[] x)
{
    version(mpi_parallel) {
        if (!GlobalConfig.in_mpi_context || x.length == 0) return;
        ensureComm();
        MPI_Allreduce(MPI_IN_PLACE, x.ptr, to!int(x.length), MPI_DOUBLE, MPI_MAX, amrComm);
    }
}

/// Element-wise sum of x over all ranks (in place). Nothing without MPI.
void amrAllreduceSum(double[] x)
{
    version(mpi_parallel) {
        if (!GlobalConfig.in_mpi_context || x.length == 0) return;
        ensureComm();
        MPI_Allreduce(MPI_IN_PLACE, x.ptr, to!int(x.length), MPI_DOUBLE, MPI_SUM, amrComm);
    }
}

/// Wait for every rank (the regrid's checkpoints). Nothing without MPI.
void amrBarrier()
{
    version(mpi_parallel) {
        if (!GlobalConfig.in_mpi_context) return;
        ensureComm();
        MPI_Barrier(amrComm);
    }
}

/**
 * Point-to-point exchange of whole buffers whose sizes both sides know:
 * send[r] goes to rank r, recv[r] (already sized) is filled from rank r.
 */
void amrSendRecv(double[][int] send, double[][int] recv, int tag)
{
    version(mpi_parallel) {
        if (!GlobalConfig.in_mpi_context) return;
        ensureComm();
        auto rq = new MPI_Request[](send.length + recv.length);
        size_t nr = 0;
        foreach (r, buf; recv) {
            if (buf.length) MPI_Irecv(buf.ptr, to!int(buf.length), MPI_DOUBLE, r, tag, amrComm, &rq[nr++]);
        }
        foreach (r, buf; send) {
            if (buf.length) MPI_Isend(buf.ptr, to!int(buf.length), MPI_DOUBLE, r, tag, amrComm, &rq[nr++]);
        }
        MPI_Waitall(to!int(nr), rq.ptr, MPI_STATUSES_IGNORE);
    }
}

/// A gas model for proxies (shared, set up once): they hold flow states but run no physics.
private LocalConfig proxyConfig;

/**
 * Set up the halos at start-up, for joins written into the configuration (by
 * lmr-amr, or the base blocks): proxies from the blocks' descriptions and their
 * grids in the initial snapshot. A no-op without MPI or without remote joins.
 */
void amrSetUpStaticHalos(JSONValue cfgData)
{
    version(mpi_parallel) {
        if (!GlobalConfig.in_mpi_context) return;
        auto ids = amrRemotePartners();
        checkMpiScope(amrHaveJoins());
        amrSetProxies(ids, (int id) => buildProxy(id, cfgData["block_" ~ to!string(id)],
                                                  gridFilename(lmrCfg.initialFieldDir, id)));
        amrBuildHaloPlan();
    }
}

/// Do any local blocks have coarse-fine joins?
bool amrHaveJoins()
{
    foreach (blk; localFluidBlocks) {
        foreach (f; 0 .. blk.bc.length) if (partnersOf(blk, to!int(f)).length) return true;
    }
    return false;
}

/**
 * Under MPI the reflux happens at hook H11, which sits in the explicit fixed-grid
 * time step and in the Newton-Krylov residual: with coarse-fine joins anywhere,
 * other solvers and update schemes are refused.
 */
void checkMpiScope(bool haveJoins)
{
    version(mpi_parallel) {
        int flag = haveJoins ? 1 : 0;
        MPI_Allreduce(MPI_IN_PLACE, &flag, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (flag == 0) return;
        alias cfg = GlobalConfig;
        if (cfg.solverMode == SolverMode.steady) return; // Newton-Krylov: H11 is in its residual
        if (cfg.solverMode != SolverMode.transient) {
            throw new Exception("AMR coarse-fine joins under MPI need a transient (time-marching) or steady " ~
                                "(Newton-Krylov) run.");
        }
        if (cfg.grid_motion != GridMotion.none) {
            throw new Exception("AMR coarse-fine joins under MPI need a fixed grid.");
        }
        switch (cfg.gasdynamic_update_scheme) {
        case GasdynamicUpdate.rkl1:
        case GasdynamicUpdate.rkl2:
        case GasdynamicUpdate.backward_euler:
        case GasdynamicUpdate.implicit_rk1:
            throw new Exception(format("AMR coarse-fine joins under MPI need an explicit update scheme, " ~
                                       "not %s.", cfg.gasdynamic_update_scheme));
        default:
            break;
        }
    }
}

/// The current proxies, by block id (for reuse across a regrid).
SFluidBlock[int] amrCurrentProxies() { return proxies; }

// --- Same-level copies: the core's later exchanges (H15-H17) ---

/// Test switch LMR_AMR_CHECK_COPY_FLUX=1: check that both sides of each same-level copy on this rank
/// carry the same fluxes, and print the worst mismatch whenever it grows (tests/run-blocks).
private __gshared int copyFluxSwitch = -1; // not read yet
private __gshared double worstCopyFlux = 0.0;
private bool checkCopyFlux()
{
    if (copyFluxSwitch < 0) {
        import std.process : environment;
        copyFluxSwitch = environment.get("LMR_AMR_CHECK_COPY_FLUX", "0") == "1" ? 1 : 0;
    }
    return copyFluxSwitch == 1;
}

private void reportCopyFluxMismatch()
{
    double w = 0.0;
    foreach (blk; localFluidBlocks) foreach (bc; blk.bc) foreach (gce; bc.preReconAction) {
        if (auto c = cast(GhostCellAmrCopy) gce) w = fmax(w, c.fluxMismatch());
    }
    if (w > worstCopyFlux) {
        worstCopyFlux = w;
        writefln("AMR copy-flux check: step %d, worst mismatch so far %.3e", SimState.step, w);
    }
}

/// Doubles per cell of a viscous gradient (every field FlowGradients.copy_values_from copies).
private size_t gradSize(const FluidFVCell c)
{
    size_t n = 9 + 3;
    version(multi_species_gas) { n += 3 * c.grad.massf.length; }
    version(multi_T_gas) { n += 3 * c.grad.T_modes.length; }
    version(turbulence) { n += 6; }
    version(complex_numbers) { n *= 2; }
    return n;
}

private void packGrad(const FluidFVCell c, double[] buf, ref size_t i)
{
    auto g = c.grad;
    foreach (r; 0 .. 3) foreach (k; 0 .. 3) put(buf, i, g.vel[r][k]);
    version(multi_species_gas) { foreach (ref m; g.massf) foreach (k; 0 .. 3) put(buf, i, m[k]); }
    foreach (k; 0 .. 3) put(buf, i, g.T[k]);
    version(multi_T_gas) { foreach (ref m; g.T_modes) foreach (k; 0 .. 3) put(buf, i, m[k]); }
    version(turbulence) { foreach (t; 0 .. 2) foreach (k; 0 .. 3) put(buf, i, g.turb[t][k]); }
}

private void unpackGrad(FluidFVCell c, const double[] buf, ref size_t i)
{
    auto g = c.grad;
    foreach (r; 0 .. 3) foreach (k; 0 .. 3) g.vel[r][k] = take(buf, i);
    version(multi_species_gas) { foreach (ref m; g.massf) foreach (k; 0 .. 3) m[k] = take(buf, i); }
    foreach (k; 0 .. 3) g.T[k] = take(buf, i);
    version(multi_T_gas) { foreach (ref m; g.T_modes) foreach (k; 0 .. 3) m[k] = take(buf, i); }
    version(turbulence) { foreach (t; 0 .. 2) foreach (k; 0 .. 3) g.turb[t][k] = take(buf, i); }
}

enum CopyExtra { gradients, shock, turbulence }

/**
 * Under MPI, refresh the proxies' cells behind same-level copies with one more quantity of their
 * partners' (each side sends the cells behind its own joined face, as for the flow), then let every
 * local same-level copy take it into its ghost cells.
 */
private void exchangeCopyExtra(CopyExtra what)
{
    version(mpi_parallel) {
        if (GlobalConfig.in_mpi_context && haloReady && peers.length > 0) {
            size_t perCell(const FluidFVCell c) {
                final switch (what) {
                case CopyExtra.gradients: return gradSize(c);
                case CopyExtra.shock: { size_t n = 1; version(complex_numbers) { n = 2; } return n; }
                case CopyExtra.turbulence: { size_t n = 2; version(complex_numbers) { n = 4; } return n; }
                }
            }
            void pack(FluidFVCell c, double[] buf, ref size_t i) {
                final switch (what) {
                case CopyExtra.gradients: packGrad(c, buf, i); break;
                case CopyExtra.shock: put(buf, i, c.fs.S); break;
                case CopyExtra.turbulence: put(buf, i, c.fs.mu_t); put(buf, i, c.fs.k_t); break;
                }
            }
            void unpack(FluidFVCell c, const double[] buf, ref size_t i) {
                final switch (what) {
                case CopyExtra.gradients: unpackGrad(c, buf, i); break;
                case CopyExtra.shock: c.fs.S = take(buf, i); break;
                case CopyExtra.turbulence: c.fs.mu_t = take(buf, i); c.fs.k_t = take(buf, i); break;
                }
            }
            bool isCopy(const Item it) { return it.copy && wanted(it); }
            size_t count(const Item[] items) {
                size_t n = 0;
                foreach (it; items) if (isCopy(it)) eachCell(it, (FluidFVCell c) { n += perCell(c); });
                return n;
            }
            immutable int tag = 4 + cast(int) what;
            auto rq = new MPI_Request[](2 * peers.length);
            auto rbufs = new double[][](peers.length), sbufs = new double[][](peers.length);
            size_t nr = 0;
            foreach (k, ref p; peers) {
                immutable size_t n = count(p.recvFlow);
                if (n == 0) continue;
                rbufs[k] = new double[](n);
                MPI_Irecv(rbufs[k].ptr, to!int(n), MPI_DOUBLE, p.rank, tag, amrComm, &rq[nr++]);
            }
            foreach (k, ref p; peers) {
                immutable size_t n = count(p.sendFlow);
                if (n == 0) continue;
                sbufs[k] = new double[](n);
                size_t i = 0;
                foreach (it; p.sendFlow) if (isCopy(it)) eachCell(it, (FluidFVCell c) { pack(c, sbufs[k], i); });
                MPI_Isend(sbufs[k].ptr, to!int(i), MPI_DOUBLE, p.rank, tag, amrComm, &rq[nr++]);
            }
            MPI_Waitall(to!int(nr), rq.ptr, MPI_STATUSES_IGNORE);
            foreach (k, ref p; peers) {
                if (rbufs[k] is null) continue;
                size_t i = 0;
                foreach (it; p.recvFlow) if (isCopy(it)) eachCell(it, (FluidFVCell c) { unpack(c, rbufs[k], i); });
            }
        }
    }
    foreach (blk; localFluidBlocks) {
        foreach (bc; blk.bc) {
            foreach (gce; bc.preReconAction) {
                auto c = cast(GhostCellAmrCopy) gce;
                if (c is null) continue;
                final switch (what) {
                case CopyExtra.gradients: c.copyGradients(); break;
                case CopyExtra.shock: c.copyShock(); break;
                case CopyExtra.turbulence: c.copyTurbulentTransprops(); break;
                }
            }
        }
    }
}

/// H15: viscous gradients into the ghost cells of same-level copies (end of exchange_ghost_cell_boundary_viscous_gradient_data).
void amr_exchange_viscous_gradients() { exchangeCopyExtra(CopyExtra.gradients); }

/// H16: shock detector values (end of exchange_ghost_cell_shock_data).
void amr_exchange_shock_data() { exchangeCopyExtra(CopyExtra.shock); }

/// H17: mu_t and k_t (end of exchange_ghost_cell_turbulent_viscosity).
void amr_exchange_turbulent_transprops() { exchangeCopyExtra(CopyExtra.turbulence); }

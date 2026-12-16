/**
 * subcycle.d: Berger-Oliger subcycling for transient runs with in-loop block AMR
 * (EILMER_PATCH_AMR.md §4.3, v2; hook H8). Compiled into lmr with -version=amr.
 *
 * Without subcycling every cell takes the time step of the most restricted cells.
 * With it, each level L takes r_L = 1 or 2 substeps per substep of level L-1. The
 * ratios and the coarse step are chosen together, every cfl_count steps, to do the
 * least work per unit of simulated time within every level's CFL limit. Often that
 * is no subcycling at all: when the finest level holds most of the cells, or when a
 * coarse level is the restricted one (the hot core of a blast is smooth, so it stays
 * coarse). Levels with r = 1 join the level above in a time group, stepped
 * together in one increment with the instantaneous coarse-fine joins. Groups are
 * stepped recursively, coarse first:
 *
 *   advance(g, t, dt):  step the blocks of group g from t to t + dt (the core's own
 *                       explicit increment, with only those blocks active), then
 *                       advance(g+1, ...) r times with dt/r, then correct the
 *                       group-g cells at joins with group g+1.
 *
 * While a finer group steps, its ghost cells at joins with the coarser group are
 * prolonged from the coarse state interpolated in time (conserved quantities,
 * linear between the coarse group's old and new states) at each stage's time
 * (hook H10). A coarse group's ghost cells at joins with a finer group are
 * restricted from the fine state at the start of the coarse step, when both are
 * at the same time.
 *
 * Conservation: during every stage the fluxes through each join between groups are
 * recorded (hook H11) on both sides, weighted by the stage's weight in the update
 * scheme and the group's time step, in the flux registers of the coarse block's
 * amr_reflux effect. Once the finer group has caught up, each coarse cell gets the
 * difference, so whatever left the fine cells entered the coarse ones.
 *
 * The coarse step follows the core's rules (first step, growth by at most 1.5
 * times, dt_max).
 *
 * Under MPI every rank steps every group, with whatever blocks it has there (the core's
 * increment reduces over all ranks in each stage). The messages of halo.d then carry only
 * what the stepping group needs: the interpolated states of coarser partners, and the
 * fluxes of its faces at joins with coarser blocks, which the coarse block's rank records.
 * The leaves are spread over the ranks group by group, because groups step one after
 * another (amr_subcycle_groups, used by regrid.d).
 *
 * Explicit update schemes of the form
 * U_new = U_old + dt * sum(b_s * dUdt_s) (euler, pc, midpoint, classic_rk3, tvd_rk3,
 * classic_rk4).
 */

module lmr.amr.subcycle;

import std.algorithm;
import std.conv;
import std.format;
import std.math;
import std.parallelism;
import std.stdio;

import nm.number;
import ntypes.complex;

import lmr.bc;
import lmr.fluidblock;
import lmr.fluidfvcell;
import lmr.globalconfig;
import lmr.globaldata;
import lmr.sfluidblock;
import lmr.simcore_gasdynamic_step : determine_time_step_size, local_cfl_max, local_dt_allow, local_dt_allow_parab;
import lmr.amr.coarsefine : BFE_AmrReflux, amrSubcycleActive;
import lmr.amr.halo : amrAllreduceMax, amrAllreduceSum;
import lmr.amr.regrid : amr_block_level, amr_level_cells, amr_mesh_changes, amr_subcycle_enabled, amr_subcycle_max_level;

// --- Checks, at the start of the run ---

/// Throw if subcycling is asked for in a run it cannot serve.
void checkSubcycleScope()
{
    string why;
    if (GlobalConfig.solverMode != SolverMode.transient) why = "it is for transient runs";
    else if (GlobalConfig.grid_motion != GridMotion.none) why = "the grid must not move";
    else if (GlobalConfig.with_super_time_stepping) why = "super time stepping is not supported";
    else if (GlobalConfig.with_local_time_stepping) why = "local time stepping is not supported";
    else if (GlobalConfig.nSolidBlocks > 0)
        why = "solid domains are not supported";
    else if (stageWeights(GlobalConfig.gasdynamic_update_scheme).length == 0)
        why = format("the update scheme %s is not supported (use euler, pc, midpoint, classic_rk3, " ~
                     "tvd_rk3 or classic_rk4)", GlobalConfig.gasdynamic_update_scheme);
    if (why.length) throw new Error("config.amr.subcycle: " ~ why ~ ".");
}

/// The weights b_s of the stages in U_new = U_old + dt * sum(b_s * dUdt_s); empty if the
/// scheme is not of that form.
double[] stageWeights(GasdynamicUpdate scheme)
{
    switch (scheme) {
    case GasdynamicUpdate.euler: return [1.0];
    case GasdynamicUpdate.pc: return [0.5, 0.5];
    case GasdynamicUpdate.midpoint: return [0.0, 1.0];
    case GasdynamicUpdate.classic_rk3: return [1.0/6.0, 4.0/6.0, 1.0/6.0];
    case GasdynamicUpdate.tvd_rk3: return [1.0/6.0, 1.0/6.0, 4.0/6.0];
    case GasdynamicUpdate.classic_rk4: return [1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0];
    default: return [];
    }
}

// --- Hook H8a: the coarse time step and the time ratios ---

/**
 * Set SimState.dt_global to the coarse step, and choose each level's time ratio, if
 * subcycling; returns false otherwise (the core then chooses the step itself).
 */
bool amr_subcycle_time_step()
{
    // A regrid can bring in a level finer than any before: check the time step at once, not at
    // the next multiple of cfl_count, or that level steps at up to twice its limit until then.
    immutable bool newMesh = amr_mesh_changes() != meshChecked;
    meshChecked = amr_mesh_changes();
    if (!amr_subcycle_enabled()) {
        if (!newMesh || GlobalConfig.cfl_count == 1) return false;
        immutable int saved = GlobalConfig.cfl_count;
        GlobalConfig.cfl_count = 1;
        scope(exit) GlobalConfig.cfl_count = saved;
        determine_time_step_size();
        return true;
    }
    immutable int maxL = amr_subcycle_max_level();
    if (ratio.length != maxL + 1) { ratio.length = maxL + 1; ratio[] = 1; }
    bool checkNow = newMesh || ((SimState.step % GlobalConfig.cfl_count) == 0) || (SimState.dt_override > 0.0);
    if (!checkNow) return true;
    double cfl = GlobalConfig.cfl_schedule.interpolate_value(SimState.time) * GlobalConfig.cfl_scale_factor;
    // Each block's allowed step and CFL at its level's current step.
    auto dtOfLevel = new double[](maxL + 1);
    {
        double d = SimState.dt_global;
        foreach (L; 0 .. maxL + 1) { d /= ratio[L]; dtOfLevel[L] = d; }
    }
    auto dtOfBlock = new double[](localFluidBlocksBySize.length);
    foreach (i, blk; localFluidBlocksBySize) dtOfBlock[i] = dtOfLevel[amr_block_level(blk.id)];
    foreach (i, blk; parallel(localFluidBlocksBySize, 1)) {
        if (!blk.active) continue;
        double[3] r = blk.determine_time_step_size(dtOfBlock[i], cfl, (SimState.step > 0));
        local_dt_allow[i] = r[0];
        local_cfl_max[i] = r[1];
        local_dt_allow_parab[i] = r[2];
    }
    auto allow = new double[](maxL + 1);
    allow[] = double.max;
    SimState.cfl_max = 0.0;
    SimState.dt_allow_parab = double.max;
    foreach (i, blk; localFluidBlocksBySize) {
        if (!blk.active) continue;
        immutable int L = amr_block_level(blk.id);
        allow[L] = min(allow[L], local_dt_allow[i]);
        SimState.dt_allow_parab = min(SimState.dt_allow_parab, local_dt_allow_parab[i]);
        SimState.cfl_max = max(SimState.cfl_max, local_cfl_max[i]);
    }
    // Work per step of each level: its cells, plus a fixed cost per increment.
    auto work = new double[](maxL + 1);
    work[] = 0.0;
    foreach (blk; localFluidBlocks) {
        if (blk.active) work[amr_block_level(blk.id)] += blk.cells.length;
    }
    // Over all ranks: the smallest limits, the largest CFL, the total work.
    {
        auto x = new double[](maxL + 3);
        foreach (L; 0 .. maxL + 1) x[L] = -allow[L];
        x[maxL + 1] = -SimState.dt_allow_parab;
        x[maxL + 2] = SimState.cfl_max;
        amrAllreduceMax(x);
        foreach (L; 0 .. maxL + 1) allow[L] = -x[L];
        SimState.dt_allow_parab = -x[maxL + 1];
        SimState.cfl_max = x[maxL + 2];
        amrAllreduceSum(work);
    }
    // Try every set of ratios (1 or 2 per level; 1 for empty levels). For each, the coarse
    // step is the largest every level's own limit allows, with the core's rules on top; keep
    // the set with the least work per unit of simulated time. The set of all ones (no
    // subcycling) is among them, so subcycling is used only where it pays.
    int[] best = new int[](maxL + 1);
    best[] = 1;
    double bestCost = double.max, bestAllow = 0.0, bestDt = 0.0;
    foreach (combo; 0 .. (1 << maxL)) {
        int[] r = new int[](maxL + 1);
        r[] = 1;
        bool valid = true;
        foreach (L; 1 .. maxL + 1) {
            if (combo & (1 << (L - 1))) {
                if (allow[L] == double.max) { valid = false; break; }
                r[L] = 2;
            }
        }
        if (!valid) continue;
        double prod = 1.0, dtAllow = double.max;
        foreach (L; 0 .. maxL + 1) {
            prod *= r[L];
            if (allow[L] < double.max) dtAllow = fmin(dtAllow, allow[L] * prod);
        }
        if (SimState.step == 0) dtAllow = fmin(GlobalConfig.dt_init, dtAllow);
        if (SimState.dt_override > 0.0) dtAllow = fmin(SimState.dt_override, dtAllow);
        double dt0 = (dtAllow <= SimState.dt_global) ? dtAllow
                   : min(min(SimState.dt_global * 1.5, dtAllow), GlobalConfig.dt_max);
        // Cost per unit time: each level's work, plus a fixed cost per group (its coarsest
        // level's increments), times its substeps per coarse step.
        double cost = 0.0;
        prod = 1.0;
        foreach (L; 0 .. maxL + 1) {
            prod *= r[L];
            if (L == 0 || r[L] > 1) cost += prod * incrementCost;
            cost += prod * work[L];
        }
        cost /= dt0;
        // For tests: take the most subcycling possible, whatever it costs.
        if (forceSubcycling) cost = -(prod + combo);
        if (cost < bestCost) { bestCost = cost; best[] = r[]; bestAllow = dtAllow; bestDt = dt0; }
    }
    ratio[] = best[];
    double dtAllow = bestAllow, dt0 = bestDt;
    SimState.dt_allow = dtAllow;
    SimState.dt_global = dt0;
    return true;
}

/// Substeps of the finest level per coarse step (the regrid interval counts these).
int amr_subcycle_finest_substeps()
{
    int p = 1;
    foreach (r; ratio) p *= r;
    return p;
}

/// The time group of each level if the last ratios chosen subcycle, else null (every level
/// steps together). The same on every rank.
int[] amr_subcycle_groups()
{
    if (!amr_subcycle_enabled() || amr_subcycle_finest_substeps() == 1) return null;
    return groupsOf(ratio);
}

/// Are the blocks of this level the ones stepping now?
bool amr_subcycle_steps_level(int level)
{
    return stepping >= 0 && level < groupOf.length && groupOf[level] == stepping;
}

// --- Hook H8b: the subcycled step ---

/// Seconds (this rank), substeps and cell-steps (all ranks) per level, over the run (LMR_AMR_VERBOSE reports them).
__gshared double[] subcycleSeconds;
__gshared long[] subcycleSubsteps;
__gshared long[] subcycleCellSteps;

/**
 * Take one coarse step with subcycling, using the core's explicit increment for each
 * time group; returns false if subcycling is off (the core then takes its usual step).
 */
__gshared long plainSteps, subcycledSteps; // coarse steps the core took itself, and subcycled ones
__gshared double subcycleSetUpSeconds = 0.0, subcycleStepSeconds = 0.0, subcycleCorrectSeconds = 0.0;

bool amr_subcycled_step(void function() increment)
{
    if (!amr_subcycle_enabled()) return false;
    bool subcycled = false;
    foreach (r; ratio) if (r > 1) { subcycled = true; break; }
    if (!subcycled) {
        // Every level takes the same step: the core's usual step, at its usual cost.
        countPlainStep();
        return false;
    }
    import core.time : MonoTime;
    ++subcycledSteps;
    immutable MonoTime tStart = MonoTime.currTime;
    scope(exit) subcycleStepSeconds += (MonoTime.currTime - tStart).total!"usecs" / 1.0e6;
    setUpGroups();
    subcycleSetUpSeconds += (MonoTime.currTime - tStart).total!"usecs" / 1.0e6;
    immutable double t0 = SimState.time, dt0 = SimState.dt_global;
    auto wasActive = new bool[](localFluidBlocks.length);
    foreach (i, blk; localFluidBlocks) wasActive[i] = blk.active;
    amrSubcycleActive = true;
    scope(exit) {
        foreach (i, blk; localFluidBlocks) blk.active = wasActive[i];
        amrSubcycleActive = false;
        stepping = -1;
    }
    advance(0, t0, dt0, increment);
    SimState.time = t0 + dt0;
    SimState.dt_global = dt0;
    return true;
}

// --- Hooks inside the increment ---

/// H10: before the ghost cells of the stepping group are filled, set the
/// coarser group's partners on this rank to their state interpolated to this stage's time
/// (halo.d then sends it on to the fine blocks of other ranks).
void amr_subcycle_interpolate()
{
    if (stepping <= 0) return;
    auto gp = &groups[stepping - 1];
    if (gp.partners.length == 0) return;
    immutable double theta = clamp((SimState.time - gp.tOld) / gp.dt, 0.0, 1.0);
    if (theta == gp.theta) return;
    gp.theta = theta;
    foreach (p; parallel(gp.partners, 1)) {
        auto blk = p.blk;
        immutable size_t n = blk.myConfig.cqi.n;
        foreach (ci, c; blk.cells) {
            if (theta == 1.0) {
                c.decode_conserved(0, 0, blk.omegaz);
                continue;
            }
            auto Uold = p.Uold[ci * n .. (ci + 1) * n];
            auto Unew = c.U[0];
            auto Ut = c.U[1];
            foreach (q; 0 .. n) Ut[q] = (1.0 - theta) * Uold[q] + theta * Unew[q];
            c.decode_conserved(0, 1, blk.omegaz);
        }
    }
}

/// H11: record this stage's fluxes through the joins between the stepping
/// group and its neighbours in time: on the coarse side (joins with the next finer group)
/// and on the fine side (joins with the next coarser group).
void amr_subcycle_record(int gtl)
{
    if (stepping < 0) return;
    immutable int s = stageNo++;
    if (s >= weights.length) throw new Error("AMR subcycling: more stages than the update scheme has.");
    immutable double w = weights[s] * groups[stepping].dt;
    if (w == 0.0) return;
    foreach (p; parallel(groups[stepping].partners, 1)) {
        foreach (e; p.effects) e.recordCoarse(gtl, w);
    }
    if (stepping > 0) {
        foreach (p; parallel(groups[stepping - 1].partners, 1)) {
            foreach (e; p.effects) e.recordFine(gtl, w);
        }
    }
}

// --- The time groups ---

private:

/// A block with joins to the next finer group: its deferred reflux effects (flux
/// registers), and its state at the start of its step, for the finer group's ghost cells.
struct Partner {
    FluidBlock blk;
    BFE_AmrReflux[] effects;
    number[] Uold;
}

struct Group {
    int ratio = 1;       // substeps per substep of the next coarser group (1 for the first)
    FluidBlock[] blocks;
    Partner[] partners;  // blocks with joins to the next finer group
    double tOld = 0.0, dt = 0.0;
    double theta = double.nan; // the time fraction the partners' flow states now hold
}

/// The fixed cost of one increment, in cell-equivalents (dispatch, exchanges, partner states):
/// about 3 ms against 0.8 us per cell-step on the forward step (20 threads).
enum double incrementCost = 4000.0;

/// LMR_AMR_SUBCYCLE_FORCE=1: subcycle every level that can be, for tests.
__gshared bool forceSubcycling;
shared static this()
{
    import std.process : environment;
    forceSubcycling = environment.get("LMR_AMR_SUBCYCLE_FORCE", "0") == "1";
}

__gshared long meshChecked; // mesh changes at the last time-step check
__gshared int[] ratio;       // per level: substeps per substep of the level above
__gshared int[] groupOf;     // per level: its time group
__gshared size_t[] levelCells; // per level: its cells, over all ranks
__gshared Group[] groups;
__gshared double[] weights;
__gshared int stepping = -1; // the group being stepped (-1: none)
__gshared int stageNo;

/// The time group of each level for these ratios: a level with ratio 1 steps with the level above.
int[] groupsOf(const int[] r)
{
    auto g = new int[](r.length);
    int ng = 0;
    foreach (L; 0 .. r.length) {
        if (L == 0 || r[L] > 1) ++ng;
        g[L] = ng - 1;
    }
    return g;
}

void setUpGroups()
{
    immutable int maxL = amr_subcycle_max_level();
    weights = stageWeights(GlobalConfig.gasdynamic_update_scheme);
    if (ratio.length != maxL + 1) { ratio.length = maxL + 1; ratio[] = 1; }
    if (subcycleSeconds.length != maxL + 1) {
        subcycleSeconds.length = maxL + 1; subcycleSeconds[] = 0.0;
        subcycleSubsteps.length = maxL + 1; subcycleSubsteps[] = 0;
        subcycleCellSteps.length = maxL + 1; subcycleCellSteps[] = 0;
    }
    groupOf = groupsOf(ratio);
    levelCells = amr_level_cells();
    int[] gratio;
    foreach (L; 0 .. maxL + 1) if (L == 0 || ratio[L] > 1) gratio ~= ratio[L];
    immutable int ng = to!int(gratio.length);
    // Keep each partner's Uold buffer across steps while the block is still a partner.
    number[][FluidBlock] oldBuf;
    foreach (ref gp; groups) foreach (ref p; gp.partners) oldBuf[p.blk] = p.Uold;
    groups.length = ng;
    foreach (g, ref gp; groups) {
        gp.ratio = gratio[g];
        gp.blocks.length = 0;
        gp.partners.length = 0;
        gp.theta = double.nan;
    }
    foreach (blk; localFluidBlocks) {
        if (!blk.active) continue;
        immutable int L = amr_block_level(blk.id);
        if (L > maxL) throw new Error(format("AMR subcycling: block %d is at level %d, above max_level %d.",
                                             blk.id, L, maxL));
        immutable int g = groupOf[L];
        groups[g].blocks ~= blk;
        Partner p;
        foreach (bc; blk.bc) {
            foreach (bfe; bc.postConvFluxAction) {
                auto e = cast(BFE_AmrReflux) bfe;
                if (e is null) continue;
                // Its fine partners are one level finer: deferred if that level is in another group.
                e.deferred = (L + 1 <= maxL) && (groupOf[L + 1] != g);
                if (e.deferred) p.effects ~= e;
            }
        }
        if (p.effects.length == 0) continue;
        p.blk = blk;
        if (auto b = blk in oldBuf) p.Uold = *b;
        p.Uold.length = blk.cells.length * blk.myConfig.cqi.n;
        groups[g].partners ~= p;
    }
}

void advance(int g, double t, double dt, void function() increment)
{
    if (g >= groups.length) return;
    auto gp = &groups[g];
    immutable bool finer = (g + 1 < groups.length) && anyBlocksFrom(g + 1);
    // Every rank steps every group that has blocks anywhere: the increment is collective.
    if (groupCells(g) > 0) {
        import core.time : MonoTime;
        immutable MonoTime t0 = MonoTime.currTime;
        if (finer) {
            foreach (p; parallel(gp.partners, 1)) {
                foreach (e; p.effects) e.clearRegisters();
                immutable size_t n = p.blk.myConfig.cqi.n;
                foreach (ci, c; p.blk.cells) p.Uold[ci * n .. (ci + 1) * n] = c.U[0][0 .. n];
            }
        }
        foreach (blk; localFluidBlocks) blk.active = false;
        foreach (blk; gp.blocks) blk.active = true;
        // The core's increment visits every local block in each of its phases (and in the
        // ghost-cell exchange); show it only this group's blocks. Partners in other groups
        // are reached through globalBlocks.
        auto allBlocks = localFluidBlocks, allBySize = localFluidBlocksBySize;
        localFluidBlocks = gp.blocks;
        localFluidBlocksBySize = gp.blocks;
        scope(exit) { localFluidBlocks = allBlocks; localFluidBlocksBySize = allBySize; }
        gp.tOld = t;
        gp.dt = dt;
        gp.theta = 1.0; // after the increment the flow states hold the new state
        stepping = g;
        stageNo = 0;
        SimState.time = t;
        SimState.dt_global = dt;
        increment();
        stepping = -1;
        if (SimState.dt_global != dt) {
            throw new Error(format("AMR subcycling: a step of time group %d failed and was retried with a " ~
                                   "smaller time step, which subcycling cannot do; lower the CFL.", g));
        }
        immutable double sec = (MonoTime.currTime - t0).total!"usecs" / 1.0e6;
        // Book the time to the group's coarsest level, the cell-steps to each block's level.
        foreach (L; 0 .. groupOf.length) if (groupOf[L] == g) { subcycleSeconds[L] += sec; break; }
        foreach (L; 0 .. groupOf.length) {
            if (groupOf[L] != g || levelCells[L] == 0) continue;
            subcycleCellSteps[L] += levelCells[L];
            ++subcycleSubsteps[L];
        }
    }
    if (finer) {
        immutable int r = groups[g + 1].ratio;
        foreach (k; 0 .. r) advance(g + 1, t + k * dt / r, dt / r, increment);
        // Correct the coarse cells at the joins, then return the partners' flow states to
        // their (corrected) new state.
        import core.time : MonoTime;
        immutable MonoTime tc = MonoTime.currTime;
        scope(exit) subcycleCorrectSeconds += (MonoTime.currTime - tc).total!"usecs" / 1.0e6;
        foreach (p; parallel(gp.partners, 1)) {
            foreach (e; p.effects) e.correct(0);
            foreach (c; p.blk.cells) c.decode_conserved(0, 0, p.blk.omegaz);
        }
        gp.theta = 1.0;
    }
}

/// A step the core takes itself (no subcycling chosen): every level steps once.
void countPlainStep()
{
    immutable int maxL = amr_subcycle_max_level();
    if (subcycleSubsteps.length != maxL + 1) {
        subcycleSeconds.length = maxL + 1; subcycleSeconds[] = 0.0;
        subcycleSubsteps.length = maxL + 1; subcycleSubsteps[] = 0;
        subcycleCellSteps.length = maxL + 1; subcycleCellSteps[] = 0;
    }
    ++plainSteps;
    foreach (L, n; amr_level_cells()) { subcycleCellSteps[L] += n; ++subcycleSubsteps[L]; }
}

bool anyBlocksFrom(int g)
{
    foreach (k; g .. groups.length) if (groupCells(to!int(k)) > 0) return true;
    return false;
}

/// The cells of group g, over all ranks.
size_t groupCells(int g)
{
    size_t n = 0;
    foreach (L; 0 .. groupOf.length) if (groupOf[L] == g) n += levelCells[L];
    return n;
}

# Patch-based (block-structured) AMR for Eilmer 5: research and design

Companion to `EILMER_AMR_PLAN.md`, which designs cell-based (OpenFOAM hexRef8-style) AMR on `UFluidBlock`. This note looks at patch-based AMR instead. It is aimed at Eilmer's `FluidBlock` architecture and its structured-grid users, kept separate from the core code, with GPU acceleration possible later. It is grounded in a read of `~/gdtk` (commit e8d014b5, `src/lmr`) and in the OpenFOAM study in this repo (PLAN.md Phases 0–5).

**Reading this document.** §1–§8 are the design, written before the code; §9–§23 record what was built and measured, stage by stage, with the
settings and timings of their dates. For using the package, start with the [README](README.md) and [docs/usage.md](docs/usage.md).

| Stages | Sections |
|---|---|
| A: offline steady adaptation | §9 |
| B: conservative joins, in-loop transient AMR | §10 |
| C: MPI | §11 |
| D: in-loop steady AMR, 3D | §12 |
| E: subcycling, GPU experiment | §13 |
| F: stress cases | §14 |
| After F: history and loads, many ranks, speed, run blocks, gdtk update | §15–§20 |
| Sensors: Löhner, Richardson | §21–§22 |
| The initial state on the refined mesh | §23 |
| Curved blocks in 3D | §24 |

Two sets of files it refers to are not in this repository: `study/` (the raw output of the runs; `examples/` and `tests/` have the scripts
for most of them) and the OpenFOAM AMR study (`cases/`, `templates/`, `PLAN.md`).

## 1. Which "patch-based"?

Block-structured AMR comes in two families (Dubey et al. 2014 survey):

| | Clustered patches (Berger–Colella) | Tree of fixed-size blocks (block-based) |
|---|---|---|
| Codes | AMReX/BoxLib, Chombo, SAMRAI, AMROC | PARAMESH/FLASH, Athena++/Parthenon, ForestClaw (p4est), BATS-R-US |
| Patches | Rectangles of any size, made by clustering flagged cells (Berger–Rigoutsos), **overlaid** on the coarser level | Every block has the same cell count; a block is replaced by 2^d children, and the **leaves tile the domain** without overlap |
| Coarse cells under a fine patch | Kept, and overwritten by restriction (covered-cell bookkeeping) | Do not exist |
| Metadata | Box lists per level, often replicated on every rank | A forest of quad/octrees, one tree per base block |
| Load balancing | Knapsack over boxes of different sizes | A space-filling curve over equal blocks |
| GPU | Possible (AMReX), but patch sizes vary | Natural: equal blocks give equal kernels, and blocks can be packed (Parthenon) |
| Refinement granularity | Fine: close to the flagged cells | Coarse: a whole block, so more cells are refined than needed |

**Recommendation: a tree of fixed-size blocks**, i.e. the ForestClaw/Parthenon form.
- Every leaf is an ordinary `SFluidBlock`, so the existing flux, reconstruction, gradient, boundary-condition and I/O code is reused unchanged.
- Leaves don't overlap, so there are no covered cells. A structured `SFluidBlock` cannot have holes, which rules out overlaid patches without core changes.
- It works on Eilmer's **curvilinear multiblock** grids. Each user block is the root of a tree, and refinement happens in that block's index space. ForestClaw does the same on mapped multiblock domains (each block is a reference cube with its own mapping, with orientation transforms at block joins).
- Equal blocks make load balancing (a Morton/Hilbert order over leaves) and GPU batching straightforward.

The cost is refinement granularity, plus ghost-cell overhead, which grows as blocks shrink. With Eilmer's default 2 ghost layers, a 16³ block carries (20³ − 16³)/16³ = 95% extra cells as ghosts and an 8³ block 240%. Suggested leaf size: **16³ in 3D, 32² in 2D**, configurable.

## 2. Structured, unstructured, or both?

**Build one method: block-based AMR on structured blocks.** Keep the config schema open to a second mode, but don't build it.
1. **Users:** Eilmer's structured-grid users prefer block-structured meshes, and Eilmer's best validated cases (wedges, cones, forward step, spheres, nozzles) are built that way.
2. **The "no core changes" goal:** cell-based AMR on `UFluidBlock` (the `EILMER_AMR_PLAN.md` design) needs changes inside the block: split faces, cells with extra faces, rebuilt connectivity, and geometry code that dispatches on vertex count. Block-based AMR only adds and removes whole blocks. It never changes a block's internals.
3. **Two methods means two code paths** for ghost exchange, conservation, I/O, MPI migration and post-processing. The shared parts (sensors, config, regrid scheduling, load balancing, snapshot metadata) can be written mode-agnostic, so `mode = "cell"` can be added later if unstructured users need it.
4. **Mixed simulations still work.** Grid type is set per block (`globalconfig.d`), so a simulation can mix structured and unstructured blocks. Unstructured blocks would stay at base resolution, protected from refinement, and their interfaces with refined structured blocks would use the coarse-fine exchange (§4.3).
5. **The OpenFOAM study** showed what drives the payoff: the refined fraction, the dimension, and the overheads. It did not depend on cell- versus block-based refinement. Eilmer's 2D is truly planar, so block-based refinement has no depth penalty (unlike OpenFOAM's hexRef8 in 2D, R5).

## 3. Keeping it out of the core

**Completely untouched core code is not achievable** for in-loop transient AMR. The time loop, the block registries and the output writer must know that blocks come and go. Eilmer already has a pattern for this, though: **FSI**. FSI lives in `src/eilmer/fsi` (Lua prep modules plus D) and is wired into the core through `version(FSI)` blocks in `globaldata.d`, `globalconfig.d`, `simcore.d`, `timemarching.d` and `simcore_gasdynamic_step.d`. AMR can follow it.

- **Package:** `src/lmr/amr/` (D) and `src/lmr/lua-modules/amr.lua` (prep). Build with `make WITH_AMR=1` (`-version=amr`; `AMR_DIR=...` for a package outside the tree). Without it, the core compiles exactly as today.
- **Hooks in the core:** about eight call sites of a few lines each, all `version(amr) { if (amr.enabled) ... }`:

| # | Where (`src/lmr`) | What |
|---|---|---|
| H1 | `lua-modules/globalconfig.lua` | Nothing needed. `configOptionsHidden` is a global, so `amr.lua` can register `configOptionsHidden.amr = {enabled=false}` when loaded. Without that, `config.amr = ...` is rejected ("cannot be set in 'config' table"). |
| H2 | `prepsim.lua` | One line: `if config.amr.enabled then amr.prep(...) end`. It writes `config/amr.json`, checks the block sizes, and writes the base-forest file. **Not needed so far:** `amr.lua` wraps `buildRuntimeConfigFiles` instead. |
| H3 | `init.d` (after the blocks are built) | `amr.initialize()`: read `amr.json` and build the forest over the base blocks. **Built in Stage B** in `timemarching.d` (`initTimeMarchingSimulation`), as two calls: `amr_init_thread_pool` right after `initThreadPool`, because the pool must be sized for the refined block count before it is first used, and `amr_initialise` after `orderBlocksBySize`. A third call, `amr_base_flow_snapshot`, wraps `initFluidBlocksFlowField`: on restart from an adapted snapshot the base blocks read the initial snapshot's flow, and `amr_initialise` then replaces them with the snapshot's leaves. |
| H4 | `timemarching.d` (top of the loop, **before** `determine_time_step_size()`) | `amr.regrid()` every N steps (**built in Stage B**, `amr_regrid_at_step_start`). It creates and destroys `SFluidBlock`s; updates `globalBlocks`, `localFluidBlocks` and `localFluidBlocksBySize`; and resizes `local_dt_allow`, `local_cfl_max` and the like, which are sized once at loop entry. Doing it before the time-step calculation avoids the Courant jump seen in OpenFOAM (R15). |
| H5 | `timemarching.d`, snapshot write | `amr.writeForest(tindx)`: the leaf list (ids, levels, parents, ranks) per snapshot. Grids are written per snapshot, as for moving grids. **Built in Stage B** (`amr_write_snapshot`). |
| H6 | `flowsolution.d` (`FlowSolution`; built in Stage C, `patches/0006`) | `amr_snapshot_layout` (`post.d`): an adapted snapshot is read with its own leaves (their number, their grids in the snapshot, each a structured block of `block_size` cells with its base block's settings). `FlowSolution` serves `snapshot2vtk`, `extract-line`, `probe-flow`, `slice-flow`, `compute-norms` and Lua, so all of them work on in-loop runs. The first plan was a command-table entry in `main.d`; until this hook, `lmr-amr snapshot` stood in. |
| H7 | `newtonkrylovsolver.d` (built in Stage D, `patches/0008`) | Steady in-loop AMR. At the top of a step, `amr_nk_regrid_if_due` regrids when a cycle is due; the solver then gives new blocks their GMRES workspace, sets up the preconditioner again and starts the new mesh as a fresh run would (residual, reference residuals, CFL). At the stopping checks, `amr_nk_converged` turns convergence into a regrid while cycles remain. The same patch puts H3/H3c in the NK start-up, H5 and a whole-directory snapshot rotation in its snapshot writer, and H11 in its residual. |
| H8 | `timemarching.d`, the time step and the call of the gasdynamic step (built in Stage E, `patches/0009`) | Subcycling. `amr_subcycle_time_step` chooses the coarse step and each level's time ratio in place of `determine_time_step_size`; `amr_subcycled_step` then steps the levels itself, through the core's own explicit increment with only one time group's blocks active. Both return false when subcycling is off (or does not pay), and the core then steps as usual. The coarse partners' states interpolated in time and the flux registers hang on H10 and H11. |
| H9 | `bc/ghost_cell_effect/ghost_cell.d`, `bc/boundary_flux_effect.d` (built in Stage B) | In the `default:` branch of `make_GCE_from_json` and `make_BFE_from_json`: ask the package for an AMR effect before reporting an unknown type. |
| H10 | `simcore_exchange.d`, end of `exchange_ghost_cell_boundary_data` (built in Stage C) | `amr_exchange_flow`: under MPI, refresh this rank's proxies of the coarse-fine partners on other ranks. |
| H11 | `simcore_gasdynamic_step.d`, explicit fixed-grid step, before the time derivatives (built in Stage C); and the Newton–Krylov residual (Stage D) | `amr_exchange_fluxes`: under MPI, bring the fine fluxes of remote joins over, then reflux every coarse face. |
| H12 | `init.d`, `initLocalBlocks` (built in Stage C, `patches/0007`) | `amr_base_mpimap`: with in-loop AMR, a base-block `mpimap` that does not fit the number of MPI ranks is replaced by the package's own spread of the base blocks, so runs start and restart on any number of ranks. |
| H13 | `history.d`, `writeHistoryCellsToFiles` (`patches/0010`) | `amr_history_filename`: a history point's file keeps the name of its base cell while the point moves from cell to cell. |
| H14 | `timemarching.d`, after a history or loads write (`patches/0010`) | `amr_in_loop`: skip the core's full garbage collection there in in-loop runs. |
| H15–H17 | `simcore_exchange.d`, ends of `exchange_ghost_cell_boundary_viscous_gradient_data`, `exchange_ghost_cell_shock_data` and `exchange_ghost_cell_turbulent_viscosity` (`patches/0013`) | `amr_exchange_viscous_gradients`, `amr_exchange_shock_data`, `amr_exchange_turbulent_transprops`: the same-level copies of run blocks (`amr_copy`) take their partners' viscous gradients, shock detector values and mu_t, k_t, as full-face copies do (through the halo under MPI). |
| — | `makefile` (built in Stage B) | `WITH_AMR=1` adds `-version=amr` and the sources listed in `$(AMR_DIR)/amr_files.mk`. |

- **Coarse-fine ghost cells and fluxes need H9.** The first plan was to append the package's own `GhostCellEffect` and `BoundaryFluxEffect` objects to the plain action lists of `BoundaryCondition`, with no hook. But the boundary conditions of a block are built from the runtime config as the block is constructed, and the effects a join needs are best named in that config (`lmr-amr` writes them, and later the regrid will). So the factories must know them. H9 is two five-line `version(amr)` blocks.
- **Lua UDF supervisor hooks** (`atTimestepStart`, `atTimestepEnd`) exist, but run in Lua. They cannot create blocks and would be far too slow.

### Zero-change first stage (steady problems)

For steady Newton–Krylov runs, the main use of `lmr`, adaptation can happen **between runs with no core changes at all**:
1. Converge on the base mesh.
2. Run `lmr-amr adapt` (a separate program):
   - read the snapshot;
   - evaluate the sensor;
   - refine flagged blocks into child grids;
   - write the new grids, the block connections, and a `mapped-cells` file for the non-conforming coarse-fine joins;
   - interpolate the solution onto the new blocks.
3. Restart and converge.
4. Repeat.

The coarse-fine joins use the existing `GhostCellMappedCellCopy`: each ghost cell copies one source cell. That is first-order and not conservative across the join, but it is fine for a prototype. This stage tests geometry refinement, sensors and I/O before any core hook exists.

## 4. Numerics on Eilmer's grids

### 4.1 Refining a curvilinear block
- **Children:** each child is a block of the same cell count covering half the parent's index range in each direction.
- **Interior vertices:** interpolated from the parent grid in index space (cubic, so that refinement doesn't add kinks).
- **Curved walls:** interpolated vertices lie off the true surface, a second-order geometric error. Options:
  - (a) accept it, and protect wall-adjacent blocks;
  - (b) at prep, store the wall faces' vertices at the finest level (surface only, which is cheap) and snap child boundary vertices to them;
  - (c) keep the block's Lua `ParametricVolume`/`CoonsPatch` definition and re-evaluate it at runtime (exact, but it ties AMR to prep internals).

  Start with (b). Built in 2D in Stage A and in 3D in §24.
- **Child metrics** are computed by the existing geometry code, because a child is an ordinary structured block.

### 4.2 Forest rules
- **2:1 balance:** neighbouring leaves differ by at most one level, across faces, edges and corners, and **across base-block joins**. Those joins need the block-connection orientation codes, which `FullFaceCopy` already handles.
- **Refinement:** a block is refined if any of its cells is flagged, plus `buffer` neighbour blocks around it. A family of 2^d siblings is coarsened only if all of them want it.
- **Ids and ranks:** the package owns the block-id allocator and the rank map, replacing the static `job.mpimap` → `mpi_rank_for_block`.

### 4.3 Coarse-fine interfaces (the main new numerics)
- **Fine block ghost cells:** conservative, limited linear prolongation from the coarse neighbour.
- **Coarse block ghost cells:** volume-weighted restriction (the average of the 2^d fine cells). Use true volume weights. OpenFOAM's equal-weight merge is acceptable only for uniform children, and a curvilinear parent's children are not uniform.
- **Conservation ("refluxing"):** the coarse face flux is replaced by the area-weighted sum of the fine face fluxes it covers, as a `BoundaryFluxEffect` in `postConvFluxAction` (and in `postDiffFluxAction` for viscous runs).
- **Ghost layers:** keep `n_ghost_cell_layers = 2`. Prolongation needs a one-cell stencil on the coarse side.

### 4.4 Time stepping
- **v1: one global time step** (all levels at the finest step), as in OpenFOAM. Simple, and still a large win in 3D. The Sedov study (Phase 5) measured that coarse regions also raise the global step: a hot core left coarse gave 1,873 steps against 3,274 when refined.
- **v2: Berger–Oliger subcycling** (built in Stage E, §13). Each level steps at its own Δt, with ghost data interpolated in time and fluxes accumulated over the fine substeps. Coarse levels do up to 2^L fewer updates, but the gain is at most 1/f, where f is the finest level's share of the work (0.73–0.83 on our cases).

### 4.5 Indicators
- **Default:** the pressure-jump sensor |∇p|Δx/p with the local Δx (R14).
- **Also offer** Eilmer's `shockdetectors.d` (NNG, KAD) and a Lua UDF sensor.
- **Thresholds:** refine above `f_refine`, coarsen below `f_coarsen` (with hysteresis).

### 4.6 Viscous flows
Block refinement is isotropic. Boundary layers need anisotropic resolution, which the base grid already supplies. So: protect wall-adjacent blocks by default (`protect_patches`), or allow directional refinement (i-only, j-only) later.

## 5. Lessons carried over from the OpenFOAM study

The numbering follows `EILMER_AMR_PLAN.md` §1.
- **R14:** default to a pressure-jump sensor. On the Sedov case, the density sensor refined the whole low-density core: 2.8× the cells and 3.7× the wall time.
- **R15:** regrid at the top of the step, before choosing Δt. OpenFOAM refines after the step is chosen, so new fine cells see 2× the Courant number for one step. That made the temperature negative when a strong shock was refined late (Sedov `amr2-rho` at 0.1/0.05).
- **R16:** migration must move the complete cell and boundary state. Never rebuild boundary conditions from text dictionaries on the new rank: the OpenFOAM `gradientEnergy` condition divided by zero in blastAMR's rebalancing (Sedov `amr3`, t = 0.37).
- **R17:** load balancing matters in 3D: 171 s against 223 s on the Sedov case at 4 ranks. Balance by block count along a space-filling curve. Reconstruction and post-processing must also handle a different block set at every time (OpenFOAM's `redistributePar -newTimes` failed after balancing).
- **The 3D payoff is real:** base 32³ + 2 levels ran 25× faster than uniform 128³, with 9.9× fewer cells and 43× fewer cell-steps, and was at least as accurate.

## 6. Hardware acceleration

Block-based AMR is the route most GPU AMR codes take. Parthenon keeps all block data on the device and packs blocks into large kernels; it reached 92% weak-scaling efficiency on 9,216 Frontier nodes. gdtk already has `src/chicken`, a CUDA structured-block solver written to mirror Eilmer's structure.

To keep that option open:
- the AMR layer manipulates **blocks** and never individual cells;
- block data can be packed into flat arrays for transfer;
- the regrid logic runs on the host;
- kernels see only fixed-size blocks.

The real barrier to GPUs in Eilmer is the core's per-cell class objects (`FluidFVCell`), not the AMR. The AMR layer should not add to them.

## 7. Proposed configuration

`config.amr = {true, mode=patch, ...}` is legal Lua, but `true` lands at index 1, and bare `patch` is an (undefined) variable, i.e. nil. Use named, quoted fields:

```lua
config.amr = {
   enabled = true,
   mode = "block",            -- "block" (tree of structured blocks); "cell" reserved for unstructured
   max_level = 3,             -- L: levels above the base blocks
   block_size = {16, 16, 16}, -- cells per leaf; every base block must be a whole number of leaves
   sensor = "pressure_jump",  -- "density_jump" | "nng" | "kad" | "udf"
   f_refine = 0.1,            -- refine blocks with any cell above this
   f_coarsen = 0.05,          -- coarsen families with every cell below this
   regrid_interval = 10,      -- transient: steps between regrids
   steady_cycles = 0,         -- steady (NK): adaptation cycles in the loop (0: offline, lmr-amr adapt)
   steady_drop = 0.0,         -- steady: also regrid once the relative residual has fallen this much
   buffer_blocks = 1,
   protect_patches = {"wall"},
   max_blocks = 100000,
   exact_start = true,        -- transient: new leaves at step 0 take the initial state itself, not the base cells' (§23)
   subcycle = false,          -- transient: levels step with their own time step where it pays (§13)
   balance = {enabled = true, by_group = true},  -- MPI: spread leaves by cost (§11; false: by count), and with
                              -- subcycling evenly within each group of levels that steps together (§13)
}
```

## 8. Staged plan (rough)

| Stage | Scope | Core changes | Effort |
|---|---|---|---|
| A | Offline steady adaptation (`lmr-amr adapt`): forest over the base blocks, curvilinear child grids, sensors, mapped-cell joins, solution transfer. Validate on a wedge and a cone with NK. | none | 4–6 weeks |
| B | In-loop transient AMR with one global Δt: hooks H1–H6, runtime block creation and destruction, coarse-fine prolongation/restriction, refluxing. Shared memory first. | about 8 hooks, `version(amr)` | 6–8 weeks |
| C | MPI: rank map, block migration (serialised block state), Morton balancing | none beyond B was the estimate; two hooks in the end (H10, H11) | 4–6 weeks |
| D | Steady NK regrid in the loop (H7), Sedov and forward-step validation against the OpenFOAM results in this repo | 1 hook | 2–3 weeks |
| E | Subcycling (H8), and a GPU spike with chicken-style fixed blocks | 1 hook | open |

Validation reuses this repo's cases:
- `cases/wedgeMach5AMR` (oblique-shock theory);
- `cases/forwardStepMach3AMR` (uniform references at 80/160/320 per unit);
- `cases/sedovBlast3DAMR` (the exact solution, uniform 32³/64³/128³ references).

## 23. The initial state on the refined mesh (2027-01-02)

**The problem.** Measured against a uniform 768 mesh, the double Mach runs of v0.2.0 had a larger error than the uniform mesh of their
finest cells: 0.63% against 0.50% with 3 levels. Thresholds were not the cause (density jumps from 10% down to 1.25% all
gave 0.62–0.64%), nor were the coarse-fine joins. At step 0 the base mesh is refined around the shock, and the new leaves took their
state from the *base* cells, so the slanted shock started as a staircase of 1/48 steps, whose ripples stay in the flow. Two
runs showed it:
- uniform 384 started from that staircase: the error rises from 0.50% to 0.69%;
- base 96 + 2 levels (a staircase half as coarse): it falls to 0.53%.

**The fix** (`config.amr.exact_start`, on by default, transient runs; no change to gdtk):
1. **Prep** (`lua/amr.lua`) takes each block whose initial state is a function of position and looks at its leaves, level by level. Where the
   state changes by more than 1% within a cell (between its vertices and centre), it evaluates the function on the cells of the leaf's
   children, with the core's own writer, and looks at those in turn. Files: `lmrsim/amr/start/root-NNNN/`.
2. **The run** (`startstate.d`, called from `regrid.d`) gives a new leaf those cells at step 0 if they exist, and the usual transfer if not:
   away from jumps the state is smooth.

Constant states store nothing. Double Mach stores 268 leaves in 0.4 s.

**Double Mach** (base 48; difference from uniform 768 at t = 0.2, `docs/figures/double_mach_pareto.py`):

| AMR | Error before | Error now | Uniform mesh of its finest cells | Cell-steps now | Saving at equal error, before | Now |
|---|---|---|---|---|---|---|
| 1 level | 1.71% | 1.67% | 1.67% | 1.28e7 | 1.9× | 2.1× |
| 2 levels | 1.05% | 0.99% | 0.98% | 5.25e7 | 2.9× | 3.7× |
| 3 levels | 0.63% | 0.52% | 0.50% | 2.34e8 | 3.3× | 6.0× |

Without the wall jet, which does not converge, the 3-level error falls from 0.31% to 0.21% (uniform 384: 0.20%) and the saving rises from
2.3× to 5.6×. Against uniform 384 itself, the difference falls from 0.45% to 0.26%, and the triple point moves from 9.79° to 9.85°,
uniform 384's value.

**Wall time** (v0.2.1, 4 ranks, Azure D8as_v4 on an EPYC 7763, one run each): 151 s against 712 s for uniform 384 (4.7× less) and 34 s against 96 s for
uniform 192 (2.8×). At v0.1.0 it was 4.5× and 2.5×, on an older gdtk and a processor that was not recorded, so not all of the gain
is the start's: its share is the 3% and 1% fewer cell-steps.

**Sedov is unchanged**, as it should be: its blast is a cube of whole base cells, so the base mesh already holds it exactly. With 2 levels
the runs are byte-identical; with 1 level they differ by at most 4e-14 of the range.

**The other examples start from constant states**, block by block, so the fix does not touch them.

### Checks

- `tests/exact-start`: every double Mach cell starts on its own side of the shock (without the fix, 860 do not); 4 ranks are bit-identical to shared
  memory; on a quarter annulus with snapped walls, prep's places are within 1.1e-4 of a cell of the cells' centres; a uniform state stores nothing.
- Unit tests: reading the stored leaves back, in 2D and 3D.
- Against the build before (300 steps or a whole steady run, every variable of every cell): the forward step, the shock tunnel with 3 levels, double Mach
  with `exact_start = false` and the steady wedge with 2 cycles in the loop are byte-identical.

### Open

- **Steady runs and `lmr-amr adapt`** keep the transfer: their start does not stay in the answer.
- **Initial states with a feature inside a cell** that neither its vertices nor its centre sees are missed, as they are by the base mesh.

## 24. Curved blocks in 3D (2027-01-02)

Until now the only 3D case was Sedov's blast in a box. On curved 3D blocks the regrid ran, but it was wrong in four ways, each
measured on an octant of a spherical shell or on the sphere below:

| Fault | Measured | Fix |
|---|---|---|
| Refined vertices on a curved wall were interpolated, not on the wall | off by 5.8e-4 of the radius on the test shell | prep stores the faces of grids built from volumes at the finest level; child vertices are snapped to them, and the vertices inside follow smoothly (`gridinterp.d`) |
| **Cells at coarse-fine joins were not closed.** The fine faces' hanging vertices lie off the coarse face's straight edges, so the fine faces that replace a coarse one do not have its vector area | a uniform Mach 2 stream changed by 4.5e-3 in p; face areas off by 5.0e-3 | each such coarse edge is bent through the fine vertex, in every face of every coarse cell around it (`closeCoarseFaces`, `regrid.d`) |
| Regrids changed uniform states, as parent and children differ in volume | not measured apart from the joins | the transfer is scaled to the new volumes (`scaleToNewVolume`, `transfer.d`) |
| Transfer had no slopes across a block's edges; in a 4³ leaf half of the cells along each direction lie on one | the stagnation pressure on the sphere rang by −1.6 to +3.7% | `transfer = "linear-across"`, with slopes from the ghost cells: the default in 3D. With `f_coarsen` at a quarter of `f_refine` the ringing is gone |

In 2D a cell's edge vectors telescope whatever the hanging vertex does, so the second fault cannot arise there. No change to gdtk was needed.

**How faces are closed.** A face with bent edges takes the vector area of the polygon through the bent points, which is exactly the
sum over the fine faces above it. Both cells at a face see the same area, so the scheme stays conservative, and the forest alone
says which edges are bent, so blocks and ranks that only touch the finer leaf along an edge agree without a message.

**What is given up.** On curved meshes a regrid in 3D conserves mass, momentum and energy per unit volume: the totals move by as much as the
volumes of parent and children differ. Keeping both the totals and a uniform state is impossible when the volumes differ. Where they agree
(straight-sided meshes, such as Sedov's) totals are conserved to round-off as before.

### Validation: Mach 6 argon over a sphere

[examples/sphere-3d](examples/sphere-3d/README.md): an octant of three blocks that meet with rotated index directions, without the pole
singularity of a polar mesh. No exact solution of the whole field exists for a blunt body in supersonic flow. What is exact is checked:
the stagnation pressure (Rayleigh), the entropy along the whole wall, the total enthalpy everywhere, and the symmetry about the axis.
The pressure along the wall and the standoff are compared with the converged axisymmetric solution.

| Mesh | Cells | Cell-steps | p₀ | Wall entropy, mean (worst) | Total enthalpy | Around the axis | p(θ) | Standoff |
|---|---|---|---|---|---|---|---|---|
| Uniform 8 | 3,072 | 5.1e6 | −0.05% | 1.98% (+8.6%) | 0.200% | 0.33% | 0.70% | 0.2158 |
| Uniform 16 | 24,576 | 7.8e7 | −0.03% | 1.41% (+5.8%) | 0.109% | 0.25% | 0.51% | 0.2171 |
| Uniform 32 | 196,608 | 1.22e9 | −0.03% | 0.87% (+3.5%) | 0.059% | 0.22% | 0.34% | 0.2171 |
| AMR 8 + 1 level | 19,200 | 5.8e7 | −0.03% | 1.41% (+5.8%) | 0.110% | 0.25% | 0.51% | 0.2171 |
| AMR 8 + 2 levels | 134,336 | 7.8e8 | −0.12% | 0.84% (+3.4%) | 0.056% | 0.23% | 0.37% | 0.2170 |
| AMR 8 + 2 levels, refine at 20% | 111,936 | 6.5e8 | −0.11% | 0.76% (+3.1%) | 0.056% | 0.28% | 0.39% | 0.2169 |
| **AMR 8 + 2 levels, refine at 30%** | **83,264** | **4.9e8** | −0.28% | 0.73% (+2.9%) | 0.058% | 0.25% | 0.36% | 0.2170 |

One level matches uniform 16 in every column. Two levels match uniform 32 in all but p₀, whose error depends on where the coarse-fine joins lie:
−0.03% with cells of one size around the nose, −0.12% with a join between levels 1 and 2 about 20° from it, −0.28% with one between levels 0 and 1. It is
steady. The saving is 1.35× to 2.5× in cell-steps: the domain is fitted to the shock layer, and most of it needs refining at a 10% threshold.

### Checks

- `tests/curved-3d`: a uniform stream through a mesh that refines and coarsens around a moving ball (35 changes of the cell count, levels 0–2)
  stays uniform to 3e-14; 2 and 3 ranks are byte-identical to shared memory; refined wall vertices are on the spheres to 4e-16, from the
  in-loop regrid and from `lmr-amr adapt`. The build before fails the first check (5e-3).
- Unit tests: snapped vertices; the hanging edges against a brute-force search (34,692 edges); bent faces against the fine faces over them
  (4e-16); every coarse cell closed.
- The sphere with one level on 3 and 4 ranks is byte-identical to shared memory (29 regrids).
- Sedov, 1 and 2 levels: `linear-across` and `linear` agree to 1e-10 of the range, as its leaves are refined ahead of the shock, in gas
  at rest; the results are those of [its README](examples/sedov/README.md).
- Unchanged, byte for byte, against the build before: the forward step, double Mach, the steady sphere and wedge with two cycles in the
  loop, and Sedov with `transfer = "linear"`.
- Restart in 3D: the uniform stream's run, resumed halfway from a 2-rank run on 3 ranks, ends on the same cells to 3e-15 (`tests/curved-3d`).
- Steady runs in the loop: the sphere on base 8 with one cycle converges to 1e-8 in 81 steps, adapts, and converges again in 24.
- The older run tests (snap-arc, exact-start, leaf-sized-base, lohner, history-loads, run-blocks, richardson) pass.

### Open

- **`lmr-amr adapt`** snaps walls in 3D but leaves the coarse faces at joins straight, so an adapted fixed mesh does not hold a uniform
  stream exactly. Adapt in the loop where that matters.
- **Imported grids and grid arrays** are not snapped, in 2D or 3D.
- **Viscous flow on curved 3D blocks** has not been run.

## Sources

- Dubey et al., *A survey of high level frameworks in block-structured adaptive mesh refinement packages*, JPDC 74 (2014), https://arxiv.org/abs/1610.08833
- Burstedde, Calhoun et al., *ForestClaw: hybrid forest-of-octrees AMR for hyperbolic conservation laws* (2013), https://arxiv.org/abs/1308.1472, and Calhoun & Burstedde, *ForestClaw: a parallel algorithm for patch-based AMR on a forest of quadtrees* (2017), https://arxiv.org/abs/1703.03116
- Grete et al., *Parthenon: a performance portable block-structured AMR framework*, IJHPCA (2023), https://arxiv.org/abs/2202.12309
- Deiterding, *Block-structured AMR: theory, implementation and application*, ESAIM Proc. (2011), https://eprints.soton.ac.uk/380732/
- Schornbaum & Rüde, *Extreme-scale block-structured AMR* (2018), https://arxiv.org/abs/1704.06829
- Berger & Colella, *Local adaptive mesh refinement for shock hydrodynamics*, JCP 82 (1989); Berger & Rigoutsos, IEEE SMC 21 (1991)
- gdtk source: `src/lmr` at e8d014b5 (files named above), `src/eilmer/fsi`, `src/chicken`

## 9. Stage A status (2026-12-15)

### Built
- **`lmr-amr`** (`src/lmr/amr/`, standalone makefile, builds on `geom`/`nm`/`gzip` only):
  - `lmr-amr adapt` reads a converged `lmrsim` and evaluates the sensor. It refines or coarsens whole blocks with 2:1 balance across faces, edges, corners and base-block joins. It writes a new `lmrsim` whose snapshot 0000 is the transferred solution.
  - `lmr-amr info` summarises the forest.
- **Forest** (`forest.d`): integer finest-cell coordinates within each root. Neighbours across roots are found by hashing the physical positions of boundary lattice points, which works for any block-connection orientation without decoding orientation codes.
- **Child grids** (`gridinterp.d`): cubic index-space interpolation, exact at base vertices. **Curved-boundary snapping** (§4.1 (b)), 2D:
  - `amr.lua`, required in the grid script, records each grid's parametric surface and writes its four edges 2⁴× finer (`grid/amr-boundary.json`);
  - `lmr-amr` snaps refined boundary vertices onto those edges and blends the correction into the interior (Coons);
  - test `tests/snap-arc`: arc-wall vertices on the circle to 2e-16, against 2e-7 from cubic interpolation alone.
- **Sensor:** pressure jump (or density jump) per face, inside blocks and across block joins (by point location), with buffer rings.
- **Transfer** (`transfer.d`):
  - refinement: limited linear reconstruction, with an injection fallback when a cell would be unphysical;
  - coarsening: volume-weighted ρ, mass-weighted velocity and other variables, energy-conserving e;
  - `pos` and `vol` recomputed with the same `geom` routines as `FluidFVCell`, because lmr reads `vol` back on restart.
- **Joins:**
  - same level: `full_face_copy`, using the base connection's orientation across roots;
  - coarse-fine: `exchange_using_mapped_cells` with `cell_mapping_from_file=false`.
- **Prep:** `amr.lua` makes `config.amr` settable (H1) and writes `lmrsim/amr/amr.json` by wrapping the global `buildRuntimeConfigFiles` (a stand-in for H2), so `prepsim.lua` is unchanged.
- **Examples with validation scripts:** `examples/wedge` and `examples/cone`; unit tests `make test`.

### Departures from the plan
- **No `mapped-cells` file.** Cell mapping from a file is not implemented for structured blocks (`mapped_cell_copy.d:184`); the search path is. The search only sees local blocks, so every block is put on MPI task 0. **Stage A runs are shared-memory.**
- **One core edit, approved:** `mapped_cell_copy.d`, `exchange_convective_gradient_phase2` (shared-memory branch). It skips copying least-squares gradients when the cells have none (structured blocks never allocate them); before this, second-order runs with coarse-fine joins segfaulted. The MPI branch is unguarded.
- Coarse-fine joins are first order and not conservative (each ghost cell copies one cell), as §3 anticipated.

### Validation
- **Wedge, M3 15°** (oblique-shock theory). Base 32 + 2 levels with 8×8 leaves:
  - reproduces uniform 128 to every printed digit (β −0.044°, plateaus ≤ 0.04%);
  - 2.7× fewer cells, 7.2× fewer cell-steps, 3.0× less wall time;
  - all cycles converge to 1e-10 from warm starts;
  - 16×16 leaves refine too coarsely (47% of the domain at the finest level against 26%).
- **Cone, M1.5 20°** (Taylor–Maccoll): every mesh passes (shock ≤ 0.14°, cone p ≤ 0.5%). But neither uniform M=16 nor AMR converges below ~2e-3 relative residual; see the open issues.

### Findings that affect AMR generally
- **Limiter stall:** with the default `epsilon_van_albada = 1e-12`, the structured van Albada limiter (`onedinterp.d`) is a hard switch in flat regions. Steady NK then freezes in a two-step cycle on fine meshes of many small blocks; prep-built meshes do it too. `epsilon_van_albada = 1e-6` fixes it without changing accuracy.
  - The limiter's ε is scaled as q·ε/Δx but compared with (Δq/Δx)², so its effect depends on each variable's magnitude and on mesh spacing; worth raising upstream.
  - `frozen_limiter_for_residual` does nothing for structured blocks.
- **Warm starts:** the residual-ratio auto-CFL law keeps CFL low when a run restarts from a good solution that still has to move. The wedge settings (`threshold_relative_residual_for_cfl_growth = 1`, exponent 1) cope; the sg-minimal cone settings do not.
- **`lmr extract-line -l "SPEC"`** drops a leading minus sign in SPEC; use `--line-list=SPEC`.

### Sphere (Mach 6 argon), added after Stage A
- With 8 + 2 levels, AMR is **less accurate than the base mesh**: stagnation pressure −0.40% (−1.00% shock-only), against −0.02% to +0.07% for uniform 8, 16 and 32.
- A level-1 forest with no coarse-fine joins matches uniform 16 exactly, while one with 15 joins is off by 1%. So the first-order, non-conservative mapped-cell joins degrade the solution when they cross the **subsonic** stagnation region; on the supersonic wedge they were harmless.
- Conservative coarse-fine treatment (§4.3) is therefore required for blunt bodies. It is the first priority for Stage B.
- Steady starts on blunt bodies need a partial free-stream fill (20% of the free-stream speed). A full fill or still gas fails on the first Newton step.

### Open issues carried into Stage B
- **Cone:** NK does not converge at M=16 with or without AMR. The residual is spread along the shock. The Hänel flux, stronger limiter smoothing and extrema clipping did not fix it.
- **No snapping in 3D**, or for grids that are imported, built from volumes, or split into grid arrays.
- **Coarse-fine joins (first priority, see the sphere):**
  - prolongation and restriction (§4.3);
  - refluxing;
  - a mapping that works under MPI;
  
  These all need the Stage B hooks.
- **Unstructured base blocks are rejected,** not carried through unrefined.

## 10. Stage B status

### Step 1: conservative coarse-fine joins (done, 2026-12-15)

**Built** (`coarsefine.d`, compiled into lmr with `WITH_AMR=1`):
- **`amr_prolong`** (fine side): each fine ghost cell lies inside one coarse cell. It gets that cell's ρ, velocity and p plus a limited linear correction in the coarse block's index space, a quarter cell along each direction. The slopes use the core's van Albada form and `epsilon_van_albada`. In the normal direction, the neighbour across the face is the volume average of the fine cells there. At the coarse block's edges the tangential slope is zero. If ρ or p comes out non-positive, the coarse state is injected.
- **`amr_restrict`** (coarse side): each coarse ghost cell gets the conservative average of the 2^d fine cells it covers (ρ over true volumes; velocity, mass fractions, mode energies and turbulence over mass; e from the total energy). Its two ghost layers cover fine depths 0–1 and 2–3, so leaves need at least 4 cells per direction.
- **`amr_reflux`** (coarse side, in `post_conv_flux_action` and `post_diff_flux_action`): the coarse face flux becomes the area-weighted sum of the fine face fluxes, with the sign of each fine face's normal. The core applies these actions only after every block's fluxes are done, for both the convective and the viscous fluxes.
- **Matching:** coarse faces are matched to fine faces by nearest midpoint on first use, because geometry is not yet computed when boundary conditions are built. Each effect reads only the other blocks' interior cells and faces, so the result does not depend on the order in which blocks apply boundary conditions.
- **Boundary type:** the join keeps the type `exchange_using_mapped_cells`. The core then treats it as an exchange: reconstruction goes across it, the mass balance leaves it out, and the NK preconditioner freezes it (the effects' per-face Jacobian calls do nothing).
- **`lmr-amr adapt --joins=conservative`** (the default) writes these effects; `--joins=mapped` keeps Stage A's copy for lmr builds without AMR.
- **Core:** hook H9 and the `WITH_AMR` makefile switch (`patches/0002`, `patches/0003`).

**Sphere acceptance test** (Mach 6 argon; `examples/sphere`):

| Mesh | Joins | Stagnation p | Standoff | Mass balance at convergence |
|---|---|---|---|---|
| Uniform N=32 | — | −0.02% | 0.2171 R | 6e-14 |
| AMR 8 + 2 levels, Stage A | mapped | −0.40% | 0.2185 R | 1.1e-5 |
| AMR 8 + 2 levels, Stage B | conservative | **−0.00%** | **0.2172 R** | 1.9e-13 |
| AMR shock-only, cycle 1 (15 joins), Stage A | mapped | −1.08% | 0.2193 R | — |
| AMR shock-only, cycle 1, Stage B | conservative | **−0.02%** | **0.2177 R** | — |
| AMR shock-only, cycle 2, Stage A | mapped | −1.00% | 0.2217 R | 1.3e-4 |
| AMR shock-only, cycle 2, Stage B | conservative | **−0.05%** | **0.2178 R** | 1.4e-13 |

Mass balance is lmr's net mass flux through the physical boundaries. The conservative joins bring it down to round-off, as on a uniform mesh, and the AMR runs now match uniform N=32. They also converge faster: the default AMR run's last cycle took 55 NK steps against 100.

**Wedge regression** (Mach 3, 15°; base 32 + 2 levels, 8×8 leaves, 81 coarse-fine joins): the same result as Stage A to every printed digit (β −0.044°, plateaus within 0.04%), at the same cost (79 + 53 + 75 NK steps against 79 + 54 + 74). The mass balance falls from 1.3e-2 to 4.8e-11, against 1e-11 to 1e-9 on the uniform meshes. In supersonic flow the leak did not reach the probed plateau; in the sphere's subsonic layer it did.

Step counts are not comparable across lmr builds. The base sphere mesh, which has no joins, takes 130 NK steps with the Stage B build and took 104 with the Stage A one, to the same solution; each build repeats its own count exactly.

**Open in step 1:**
- Shared memory only, as before: the effects reach other blocks through `globalBlocks`. MPI needs an exchange of the fine and coarse data (Stage C).
- Free-stream preservation across curved joins is untested. It is not expected to be exact, because the fine faces' normals differ slightly from the coarse face's; conservation does not depend on it.
- Tangential slopes at the coarse block's edges are zero. Using the neighbour block's cells there would make them second order.

### Step 2: in-loop AMR for transient runs (done, 2026-12-15)

**Built** (`regrid.d`, `adapt.d`, with `forest.d`, `gridinterp.d`, `transfer.d` and `simfiles.d` now compiled into lmr as well):
- **Hooks** (`patches/0004`, `timemarching.d`):
  - H3: `amr_init_thread_pool` sizes the thread pool for every CPU, because the block count grows, and `amr_initialise` builds the runtime over the base blocks;
  - H4: `amr_regrid_at_step_start`, at the top of the step before the time-step size;
  - H5: `amr_write_snapshot` writes each snapshot's leaf grids and `amr-forest.json`.
- **Regrid** every `regrid_interval` steps (the time step is recomputed at once if the mesh changed: R15):
  1. Refresh the ghost cells. Then evaluate the sensor on the live cells, across joins through the ghost cells (comparing each boundary cell with its ghost is cheap; Stage A's search across blocks would be quadratic in the block count).
  2. Choose the leaves as offline (`chooseLeaves` in `adapt.d`).
  3. Kept leaves keep their blocks, renumbered. New leaves reuse retired blocks from a pool (every leaf has the same cell count), or get new ones. Grids come from `makeLeafGrid`, solutions from `transferToLeaf`.
  4. New boundary conditions, built by the core's own `make_BC_from_json`, go on every face of a reused or new block and on every kept face whose neighbouring leaves changed. A kept face with the same neighbours keeps its effects, which refer to blocks and cells, not ids.
  5. Redo the geometry, ghost geometry, full-face mappings and stencils for the changed blocks. The new coarse-fine effects find their partners at once, while their ids are current.
  - At step 0 it repeats up to `max_level` times, so features in the initial state reach the finest level.
- **Conservative transfer:** each group of new cells (a parent's children, or one coarsened cell) now carries exactly the old mass, momentum and total energy. Density is scaled, then velocity and internal energy are shifted. This matters once regrids repeat every few steps; before it, one refinement of the sphere changed its mass by 8.5e-5.
- **Post-processing:** `lmr-amr snapshot --snapshot=N --out=DIR` writes a standalone simulation directory for one snapshot. `lmrsim/amr/regrid.log` records the block count per regrid; `LMR_AMR_VERBOSE=1` prints a line per regrid with the time per phase.

**Forward step, Mach 3** (`examples/forward-step`; density along the OpenFOAM study's three lines at t = 1–4, against Eilmer's uniform 320):

| Mesh | Cells at end | Cell-steps | Wall | ρ diff |
|---|---|---|---|---|
| Uniform 80 | 16,128 | 4.3e7 | 46 s | 3.09% |
| Uniform 160 | 64,512 | 3.5e8 | 234 s | 1.55% |
| AMR 40 + 2 levels (finest 160) | 25,920 | 1.4e8 | 162 s | 1.77% |

AMR is nearly as accurate as uniform 160, with 2.4× fewer cell-steps and 1.45× less wall time (measured again on 2026-12-16 with the machine kept awake, and the buffers of Stage D2: 153 s against 183 s, 1.2×; see `examples/forward-step`). Regridding takes 10% of the run. OpenFOAM's cell-based AMR lost to its uniform meshes on this flow (1.4× the cell-steps of uniform 160, 2.8× slower); block AMR refines in the plane only, and no cells repeat through the depth.

**Regression** (step 3 of the plan): the sphere (−0.00%, 0.2172 R) and the wedge (every printed digit) are unchanged on the final build.

**Bugs found on the way:**
- Block ids written into JSON as `size_t` are unsigned in `std.json`, and the core's `getJSONint` silently returns its default (−1) for them. All ids are now written as `long`.
- `OldSolution.find` cached its last hit in a shared field and read it three times. Under the parallel transfer, a cell could then take data from another root's block at the same index coordinates, which seeded spurious refinement across the free stream. It now reads the cache once.

**Cost of a regrid** (about 350 blocks): about 30 ms on average (15.5 s over the forward step's 529 regrids). A typical one:
- sensor and leaf choice 5 ms;
- transfer 4 ms;
- boundary conditions 7 ms;
- geometry, exchange set-up and stencils 4 ms.

Building new blocks costs about 3 ms each (allocation), which is why retired blocks are reused.

**Open:**
- Not supported in the loop (history cells and loads since then, §15): solid blocks, moving grids, user-defined source terms.
- MPI (Stage C). Steady NK runs still adapt offline (H7, Stage D).
- The base blocks are tiled into leaves at step 0. The snapshot 0000 written by prep keeps the base layout.
- Away from the regrids, the 8×8 leaves cost about 1.5× more per cell-step than 32×32 blocks (1.02 against 0.68 µs), mostly in their ghost cells.

### Restart from an adapted snapshot (done, 2026-12-15)

`lmr run -s N` continues an in-loop run from any snapshot.
- **Core:** one more call in H3 (`patches/0004`). An adapted snapshot's files are leaf blocks, which do not fit the base blocks the core builds, so `amr_base_flow_snapshot` points `initFluidBlocksFlowField` at the initial snapshot (whose grids the base blocks already come from).
- **Restore:** `amr_initialise` then reads the forest from the snapshot's `amr-forest.json` and each leaf's grid and flow from its files, and builds the leaves with the regrid's own `rebuildBlocks`. Grids and fields are written exactly (18 digits, or raw binary), so the blocks are the ones the run had.
- **Checks:** `block_size` and the base-block count must match the snapshot, and `max_level` must cover its deepest leaf; the thresholds may change between legs. Without in-loop AMR, `lmr run` refuses an adapted snapshot and names `lmr-amr snapshot`.
- **Regrid log:** keeps the lines before the snapshot's step, marks the restart, and continues, so cost accounting covers the whole run.

**Check** (forward step, t = 1, about 1360 steps): a continuous run against one stopped at step 600 and restarted.
- Same leaves at every later snapshot (504 blocks at the end), the same times to every digit, and the same regrid log (steps, times, block counts).
- Flow fields agree to 1e-14 of each variable's range just after the restart, growing to 1e-11 by the end.
- The core's own restart, on a uniform mesh without AMR, differs by the same 1e-14: it saves primitive variables and re-encodes the conserved ones. The AMR restart adds nothing to that.
- A restart from a snapshot between regrid steps (step 656) also works; the next regrid comes at step 660, as in the continuous run.

## 11. Stage C status: MPI

### C1: coarse-fine joins across ranks (done, 2026-12-15)

**Built** (`halo.d`, hooks H10 and H11 in `patches/0005`):
- **Proxies:** a rank holds a proxy of each remote partner of its coarse-fine joins: an `SFluidBlock` built from the partner's grid, so its geometry is the partner's to the bit, with inert boundaries. The effects in `coarsefine.d` are unchanged: they look their partners up through `amrPartnerBlock`, which returns the block or its proxy.
- **Flow exchange (H10),** at the end of `exchange_ghost_cell_boundary_data`: the cells behind each joined face, four layers of a fine block (the coarse ghosts average them) and two of a coarse block (the fine ghosts are prolonged from them).
- **Flux exchange (H11),** before the time derivatives of the explicit fixed-grid step: the fluxes of each fine block's joined faces. Every coarse block then refluxes. Under MPI the reflux effect waits for this instead of acting among the post-flux actions; the result is the same, because nothing reads a coarse join face's flux in between.
- **Messages** go on a duplicated communicator, so they never match the core's. There is one message per peer rank and kind, with the items in an order both sides derive from the joins alone (every join is described on both of its sides).
- **Scope:** with coarse-fine joins under MPI the run must be transient, on a fixed grid, with an explicit update scheme (H11 sits only there); other cases are refused.
- **`lmr-amr adapt|snapshot --ranks=N`** writes an `mpimap` that spreads the blocks over N ranks in forest order (`partitionBlocks`: contiguous runs of near-equal cell counts).

**Check:** a fixed adapted forward-step mesh (342 blocks, 17 coarse-fine and 74 full-face joins across ranks on 4 ranks), 200 steps. Shared memory and 1, 2 and 4 MPI ranks give **bit-identical** fields.

### C2: in-loop AMR under MPI (done, 2026-12-15)

- **Same choice everywhere:** every rank holds the whole forest. Each evaluates the sensor maxima of the leaves on its own blocks; an `Allreduce(MAX)` shares them, and every rank then makes the same leaf choice.
- **Partition:** at every regrid the new leaves are spread over the ranks in forest order (`partitionBlocks`), which keeps neighbours together and needs no communication.
- **Data:** a new leaf's transfer reads only the old blocks it overlaps (slopes stop at old block edges), so each rank knows exactly which old blocks it needs and which of its own blocks others need. They go point to point. A leaf that only changes rank moves with its conserved quantities `U[0]`, so a move costs no round-off.
- **Blocks:**
  - Other ranks' blocks are shells (their size and id, as the core keeps remote blocks). A leaf that stays on another rank keeps its shell; other shells are reused.
  - A block kept on its rank gets a new boundary condition only on faces where the leaves across, or their ranks, changed. The rule is symmetric, so both ranks of a join make the same choice and set up their full-face mappings (which exchange messages) together. A kept face keeps its effects, which refer to blocks, shells and proxies that stay with their leaves; its coarse-fine effects only get their partners' new ids, which the halo plan reads.
  - Proxies are made for the new joins, reusing those that stand for the same leaf, and the halo plan is redone.
- **Snapshots and restart:** each rank writes its own blocks; the master writes `amr-forest.json`. A restart spreads the snapshot's leaves over the ranks and each rank reads its own.
- **Base:** the core gives every rank its base blocks from `mpimap`, so the base needs at least as many blocks as ranks. From the first regrid the leaves are spread over all ranks.

**Check** (forward step, base 40 split into 5 blocks, t = 1, 1358 steps, about 100 regrids that change the mesh): shared memory and 1, 2 and 4 ranks give the **same leaves and bit-identical fields at every snapshot**. A 4-rank run stopped at step 600 and restarted on 4 ranks has the same leaves at every later snapshot, and fields within round-off (2.5e-14 of the range after the restart, 1.8e-10 at the end), as for the core's restart.

### C3: timing (first results, 2026-12-15)

Forward step to t = 1 (base 40 in 15 blocks; 504 blocks, 32k cells at the end; 1358 steps), threads (`lmr run --max-cpus=N`) against MPI ranks (`lmr-mpi-run`, one thread each), one run at a time:

| Workers | Threads | MPI ranks |
|---|---|---|
| 1 | 63 s | 64 s |
| 2 | 38 s | 39 s |
| 4 | 28 s | 26 s |
| 8 | 25 s | 26 s |

Base 80 to t = 0.5 (900 blocks, 58k cells at the end; 1374 steps): 1 rank 122 s, 4 ranks 48 s, 8 ranks 49 s, 8 threads 47 s. All runs of a set give bit-identical results.
- **MPI costs the same as threads** at every count.
- **Both stop gaining beyond 4 workers on this machine,** with or without AMR: uniform 160 without AMR runs 36 s on 1 thread, 16 s on 4 and 13 s on 8.
- **Regridding does not get faster with more ranks:** about 3.3 s (24 ms per regrid) at base 40 and 7.5 s (52 ms per regrid) at base 80, 13–15% of the run, when every face of every block was rebuilt under MPI. Every rank makes the global choice.
- **Rebuilding only the changed faces** (as in shared memory) cuts the regrid under MPI by about a fifth: base 40, 3.4 → 2.6 s on 4 ranks (rank 0: 20 → 16 ms per regrid; boundaries 4.7 → 2.5 ms, geometry 1.6 → 0.6 ms); base 80, 7.6 → 6.2 s on 4 ranks and 7.3 → 6.1 s on 8. Wall times are unchanged within noise. The results stay bit-identical to shared memory, and the 4-rank restart is unchanged.
- **A cheaper leaf choice.** Every rank chose over the whole forest, and almost all of that time went into finding each leaf's neighbours (`allNeighbours`: lattice points on the leaf's boundary, hash lookups at every level, and point matching across roots): 3.3 ms for 504 leaves, 9.8 ms for 900. Now:
  - the neighbour lists carry over from one regrid to the next (`carryNeighbours`): a kept leaf whose old neighbours all survive has the same neighbours, since they cover the same surroundings, so only leaves near a change are searched (for one refined leaf, 7 of 903, in 0.2 ms instead of 10 ms). The lists are re-sorted after renumbering, so they equal a fresh search exactly (a unit test checks this across a rotated root join);
  - the same test, with ranks unchanged, tells the rebuild that none of a kept block's faces changed, which skips its per-face neighbour searches;
  - a new forest shares the point hash of the old one (it depends on the roots alone): 0.1 ms instead of 1.4 ms.

  The choice (neighbours and choice) now takes 1.4 ms per regrid at base 40 instead of about 4.5 ms; rank 0 spends 11.5 ms per regrid instead of 16. Regrid time over the run: base 40 on 4 ranks 2.6 → 1.8 s (wall 25.5 → 24.2 s); base 80 on 4 ranks 6.2 → 3.8 s (wall 48.4 → 45.3 s) and on 8 ranks 6.1 → 3.1 s (wall 48.7 → 44.0 s). Results stay bit-identical to shared memory and to Stage B.
- **Ghost geometry for the changed joins only.** The core's exchange copies cell geometry into the ghost cells of every full-face join. Now only joins where either block is not quiet take part: a quiet block is kept on its rank with all its old neighbours surviving on their ranks, so its geometry and its joins are unchanged. Any rank can tell whether any block is quiet (it holds the forest, the ranks and the neighbour lists), so both blocks of a join decide alike and the messages between ranks pair up. Every new join, and every block whose geometry (ghost cells included) is computed again, is not quiet, so it is always covered. On the forward step (base 40, 4 ranks) this copies 34% of rank 0's joins (about 15% at quiet regrids, 70% at busy ones), with results still bit-identical. **It saves no measurable time:** rank 0's ghost-geometry phase falls from 2.0 to 1.7 ms per regrid, and in interleaved runs against `LMR_AMR_GEOM_ALL=1` (every join, as before) the regrid time over the run is the same within noise (base 40: 1.82, 1.82 s against 1.86, 1.81 s; base 80: 3.85, 3.93 s against 3.86, 3.82 s). The copying was never the cost: this is the first message exchange after the rank-local rebuild, so its time is mostly waiting for the slowest rank.
- **Partition by cost** (`balance.enabled`, the default). Leaves all have the same cells, so the cost of a leaf differs only through its coarse-fine joins. Timing the effects on one rank (forward step, base 40, t = 1) gives, per item and apply, prolongation 0.14 µs per ghost cell, restriction 0.26 µs per ghost cell and refluxing 0.20 µs per face, against 1.18 µs per cell: 0.12, 0.22 and 0.17 cell equivalents (`balance.prolong_ghost`, `restrict_ghost`, `reflux_face`). The effects are 3.4% of the stepping time. A leaf's cost is its cells plus, for each face with a coarser neighbour, two prolonged ghost layers, and for each face with finer neighbours, two restricted layers and the refluxed faces (`leafCost`; unit-tested). Costs carry over with the neighbour lists (a leaf with the same surroundings has the same joins), and the partition splits the forest order by cost instead of count. Results stay bit-identical (the partition never changes the numbers).

  **It makes no measurable difference here.** On the run's own forests the count partition already puts the most loaded rank within 0.4–3.8% of the mean, and the cost partition within 0.1–2.1% (for example, base 80 at the end: 1.008 → 1.001 on 4 ranks, 1.014 → 1.005 on 8): the coarse-fine work is small and spread evenly along the forest order. In interleaved runs, cost against count, the wall times differ by less than the run-to-run noise (up to 12% between identical runs at the time). It should matter more where blocks differ more in cost, which this model does not see yet: chemistry, or cells near walls.
- **Effect timing:** `LMR_AMR_VERBOSE=1` also prints, per rank at each snapshot, the time in the loop, in regrids and in each kind of coarse-fine effect.
- **What is left per regrid** (base 40, 4 ranks, rank 0, 11.5 ms): full-face set-up 2.2 ms and ghost geometry 2.0 ms (both exchange messages, so they include waiting for other ranks); the ghost-cell exchange before the sensor 1.7 ms; stencils 1.4 ms; neighbour carry-over 1.2 ms; boundaries 1.1 ms; new blocks 1.0 ms; sensor 0.8 ms.

**Open:**
- Regrid cost under MPI: what remains is spread over many phases, and the message exchanges mostly wait for the slowest rank; balancing the rank-local rebuild work would help more than trimming any one phase.
- The partition counts blocks only; it ignores join costs and how much moves.
- Coarse-fine joins under MPI with steady NK (Stage D, with H7 and the reflux in the NK residual) or with STS and implicit updates.
- A larger 3D case (Sedov, Stage D) and a machine with more memory bandwidth for scaling.

### Post-processing of in-loop runs (done, 2026-12-15)

- **Hook H6** (`patches/0006`, `post.d`): `FlowSolution` asks the package for the layout of the snapshot it reads. For an adapted snapshot it reads every leaf, with the leaf's grid from the snapshot directory, as a structured block of `block_size` cells, taking the per-block settings (such as `omegaz`) of its base block; the base layout is read as before. `snapshot2vtk`, `extract-line`, `probe-flow`, `slice-flow`, `compute-norms` and Lua's `FlowSolution` all go through it.
  - Check: on an in-loop forward-step run, `snapshot2vtk -a` writes a time series whose cell counts (4,032 to 32,256) and data ranges match `lmr-amr vtk` at every snapshot; `extract-line` on adapted snapshot 4 gives a file identical to the one through `lmr-amr snapshot`; runs without AMR are unchanged.
- **`lmr-amr vtk`**, for a `lmr` without the hook: every snapshot (or `--snapshots=last|N,M,...`) as VTK XML structured grids (raw binary, 64-bit), with the fluid variables plus each block's AMR `level` and id, and one `amr.pvd` over all the snapshots. Four forward-step snapshots (1,011 block files) take 0.2 s and 13 MB.

### Restart on a different number of ranks (done, 2026-12-15)

- **The obstacle** was the core's start-up, not the restart: `initLocalBlocks` gives every rank its base blocks from `lmrsim/mpimap`, and aborts if the map names a rank beyond `-np` or leaves a rank without blocks. The restore itself already spreads the snapshot's leaves over however many ranks run.
- **Hook H12** (`patches/0007`, `amr_base_mpimap` in `regrid.d`): with in-loop AMR, the map's lines pass through the package; one that does not fit the number of ranks is replaced, in memory, by a spread of the base blocks (`partitionBlocks`, by cells). A map that fits is kept, and runs without in-loop AMR are untouched. The base blocks only matter until the first regrid or the restore. With more ranks than base blocks, the run stops with a message asking for a finer split.
- **Check** (forward step, base 40 in 15 blocks, t = 1): a 4-rank run stopped at step 600 and restarted on 2, 3, 4 and 8 ranks and with `lmr run` (threads). All five restarts are bit-identical to each other at every snapshot, and match the continuous run to the core's restart round-off (5.8e-11 of the range at the end), with the same leaves. Fresh starts on 3 and 6 ranks with a 4-rank `mpimap` are bit-identical to the 1-thread run; 16 ranks stop with the message; a fixed adapted mesh on 4 ranks keeps its own map and stays bit-identical to shared memory.

## 12. Stage D status

### D1: steady in-loop AMR with Newton–Krylov (done, 2026-12-15)

**Built** (hooks in `patches/0008`; `regrid.d`):
- **Cycles:** `config.amr.steady_cycles = N` adapts N times in one NK run. A cycle regrids once the solution has converged on its mesh: at the stopping checks, convergence with cycles left becomes a regrid at the next step (H7b). With `steady_drop`, a cycle also regrids once the relative residual has fallen by that factor since the last regrid. Each regrid is one pass of the leaf choice, as an offline `lmr-amr adapt` cycle is.
- **A fresh start on each mesh** (H7a): new blocks get their GMRES workspace; the preconditioner is set up again for every block; the residual is evaluated on the new mesh and becomes the new reference (as a fresh run's would be); the CFL returns to the phase's start CFL, and the preconditioner is updated on that step.
  - Without new reference residuals, the relative residual after a regrid came out above 1 (finer cells at the shock), and the auto-CFL law (growth only below `threshold_relative_residual_for_cfl_growth`) held the CFL at 1 for 17 steps: the last wedge cycle took 116 steps against 77.
- **Preconditioner stencils:** `initialize_jacobian` gathers each cell's stencil by appending to its `cell_list` and `face_list`, so setting it up again on a kept or reused block doubled the stencils and the first Newton step after the second regrid blew up (global residual 1.8e11, then negative mass). The regrid now empties those lists (interior and ghost cells) before the solver sets up the preconditioner. The first regrid had escaped because every leaf was a new block.
- **Snapshots:** NK keeps its last `total_snapshots` and rotates them by renaming the current blocks' files; with in-loop AMR it moves whole snapshot directories instead (grids and `amr-forest.json` go with them). Snapshots record the cycles done, so a restart carries on with the cycles that remain.
- **MPI:** H11 also sits in the NK residual, before the source terms, so coarse-fine joins reflux under MPI in steady runs too.

**Checks** (offline Stage B results from `study/stage-b`; step counts per mesh):

| Case | Offline (three `lmr run`s) | In the loop (one run) |
|---|---|---|
| Wedge, base 32 + 2 levels | 79 + 52 + 79 steps, 12,032 cells, 82 s | 79 + 53 + 77 steps, 12,032 cells, 85 s |
| Sphere, base 8 + 2 levels | 130 + 28 + 55 steps, 9,984 cells, 55 s | 130 + 28 + 54 steps, 9,984 cells, 61 s |

Both give the offline results to every printed digit: the wedge β 32.196° (−0.044°) with plateaus within 0.04%; the sphere −0.00% of the Rayleigh pitot pressure and a standoff of 0.2172 R. Wall times are within run-to-run noise.
- **Restart:** a wedge run stopped mid-way through the last cycle (step 150) restarts and converges at step 207 (continuous: 209); one stopped before the second cycle (step 100) restarts, converges, adapts at step 133 as the continuous run did, and finishes. Both give the same result.
- **Early regrids:** `steady_drop` = 1e-3 or 1e-5 regrids before full convergence, with the same meshes and result in 202 steps instead of 209: Newton–Krylov converges quadratically, so little is saved.
- **MPI** (wedge split into 8 base blocks, `WEDGE_SPLIT=2`): shared memory, 2 and 4 ranks give the same meshes and the same result to every printed digit, in 212, 209 and 211 steps (GMRES sums its dot products across ranks, so the runs are not bit-identical), in 84, 44 and 28 s: Newton–Krylov runs on one thread in shared memory, so MPI is its only parallelism. The boundary mass balance stays at round-off (4e-11, 3e-10, 9e-12).

### D2: the 3D Sedov blast (done, 2026-12-15)

**Built:** `examples/sedov` (one octant, the OpenFOAM study's case, thresholds and base); see its README for the tables. No new hooks: the transient in-loop path of Stage B runs in 3D unchanged.

**Fix: feature buffers at the finest level** (`chooseLeavesFromSensor` in `adapt.d`, unit test `testFeatureBuffer`). The buffer rings grew only from leaves flagged for refinement, i.e. those below `max_level`. A feature already at the finest level therefore did not protect its neighbours: their own sensor was low, so they coarsened, the feature reached the coarser leaves at the next regrid, they refined again, and so on. In the Sedov smoke test the block count flip-flopped; with the fix it grows steadily (176 → 470 blocks by t = 0.05, with 11 of 36 regrids changing the mesh). Now every leaf above `f_refine`, at any level, is a source of the rings, and leaves within the rings are kept from coarsening.
- The wedge and the sphere (offline and in the loop) give the same results to every printed digit with the same final meshes; the forward step and the MPI runs are still bit-identical to shared memory (`study/stage-d/bufferfix`).
- The forward step keeps more fine blocks: 39,552 cells at the end (25,920 before), 1.9e8 cell-steps (1.4e8), the same wall time (160 s against 162 s; regrids change less, so they cost 6.3 s instead of 15.5 s) and the same accuracy (1.74% from uniform 320, against 1.77%). That is 1.8× fewer cell-steps than uniform 160 and 1.46× less wall time.

**Results** (t = 0.5, shared memory; wall times measured again on 2026-12-16, since the first ones included a garbage collection at every `dt_history` and spells of Windows standby):

| Mesh | Cells at end | Cell-steps | Wall | R err | Spread | L1 ρ | Peak ρ |
|---|---|---|---|---|---|---|---|
| Uniform 64 | 262,144 | 1.8e8 | 177 s | +1.03% | 1.51% | 21.9% | 4.31 |
| AMR 32 + 1 level, 4³ leaves | 132,224 | 3.7e7 | 61 s | +0.99% | 1.62% | 22.0% | 4.28 |
| AMR 32 + 2 levels, 4³ leaves | 541,696 | 1.5e8 | 250 s | +0.95% | 2.77% | 24.8% | 4.31 |
| AMR 32 + 2 levels, 8³ leaves | 950,272 | 4.1e8 | 377 s | +0.85% | 3.06% | 23.1% | 4.44 |
| Uniform 128 | 2,097,152 | 2.5e9 | 2,806 s | +0.83% | 3.12% | 23.4% | 4.47 |

- **One level reproduces uniform 64** (shock radius, roundness, peak, L1 density) with 4.8× fewer cell-steps and 2.9× less wall time. Energy is conserved to round-off in every run.
- **Leaf size matters in 3D:** 8³ leaves make the refined shell about twice as thick as 4³ leaves (the one-block buffer, and coarsening by whole families), for 2.7× the cell-steps at the same accuracy. 4³ leaves are the default for this case. OpenFOAM's cell-based AMR wraps the shock more tightly still (212k cells for two levels).
- **Two levels reproduce uniform 128** (shock radius within 0.3% on every ray, spread, L1 density) with 16.5× fewer cell-steps and about 9–11× less wall time (uniform 128 slowed as the laptop heated: 2,806 s as run, about 2,200 s at its early speed). On 1/128 cells, with or without AMR, the shock is less round than on 1/64 (spread 3.1% against 1.5%): along the axis, where the two symmetry walls meet, the column of cells against both walls shows wall heating (density low by up to 25% at the same pressure) and the shock runs 2.5% ahead. That is lmr's scheme on finer cells, not AMR.
- **MPI:** two levels on an 8-block base, 4 ranks against shared memory, to t = 0.15: bit-identical at every snapshot (up to 3,669 blocks), about the same speed as 20 threads (89 s against 82 s).

## 13. Stage E status

### E1: subcycling (done, 2026-12-16)

**Built** (`subcycle.d`; hook H8 in `patches/0009`): `config.amr.subcycle = true`, for transient runs, in shared memory or under MPI, with an explicit scheme of the form U_new = U_old + Δt Σ b_s dU/dt_s (euler, pc, midpoint, classic_rk3, tvd_rk3, classic_rk4).
- **Time groups:** each level takes r = 1 or 2 substeps per substep of the level above. Levels with r = 1 join the level above in a group, which one call of the core's increment steps together, with the ordinary coarse-fine joins inside it. Groups step recursively, coarse first.
- **Between groups:** while a finer group steps, its ghost cells are prolonged from the coarse state interpolated in time (conserved quantities, linear over the coarse step) at each stage's time. The fluxes through the join are recorded on both sides at every stage (weighted by b_s Δt), and the coarse cells get the difference once the finer group has caught up. Subcycled steps therefore conserve to round-off: with subcycling forced on every level (`LMR_AMR_SUBCYCLE_FORCE=1`), the Sedov energy drifts by 8e-13 of E/8, as without it.
- **Choosing the ratios:** every `cfl_count` steps, and at once after a regrid that changed the mesh, all sets of ratios are tried. Each gets the largest coarse step all levels' own CFL limits allow (with the core's growth and `dt_max` rules), and the set with the least work per unit of simulated time wins: each level's cells times its substeps, plus a fixed cost per increment. Plain stepping is one of the sets, so subcycling switches itself off where it does not pay.
  - This replaced a fixed ratio of 2 per level, which made the Sedov blast 2.3× slower: its hot core is smooth, so it is coarse, and it has the highest sound speed, so the coarse level sets the step.
  - A level's step can only be a half of the level above's, so a level whose limit is 0.6 of the level above must run at 0.5. With most of the work at that level, plain stepping at 0.6 is cheaper.
- **Cost of an increment:** the core's increment visits every local block in each of its phases, active or not, which cost a level-0 increment with 13 blocks 15 ms. The driver now gives it only the stepping group's blocks (about 4 ms).
- **Regridding:** `regrid_interval` counts substeps of the finest level, so features move as far between regrids as without subcycling.

**Results** (corrected build, measured again on 2026-12-16; one run each, on a laptop that slows by up to half as it heats, so differences of a few per cent in wall time mean little):

| Case | Cell-steps, plain → subcycled | Wall, 4 MPI ranks | Wall, 20 threads | Accuracy |
|---|---|---|---|---|
| Forward step, 40 + 3 levels | 9.12e8 → 7.86e8 (−14%) | 821 → 687 s (−16%) | 756 → 724 s (−4%) | 1.35% → 1.36% from uniform 320 |
| Forward step, 40 + 2 levels | 1.89e8 → 1.85e8 (−2%) | not run | 184 → 183 s | 1.74% → 1.74% |
| Sedov, 32 + 2 levels | never chosen: 1.49e8 | not run | 282 s | as plain stepping |

- **The gain is bounded by 1/f**, where f is the finest level's share of the cell-steps: those cells take as many steps as before. Block AMR with buffers keeps f high: 0.83, 0.73 and 0.73 here, so 1.2–1.4× at best. Subcycling would pay more where the refined region is small and the coarse levels are not the ones that limit the step.
- **Off by default** (`subcycle = false`): with it off, the forward step is bit-identical to Stage D's, MPI runs to shared memory, and the in-loop wedge is unchanged.
- **Open:** the regrid counter restarts from zero on restart.

**Under MPI** (added 2026-12-16, no new hook):
- Every rank steps every time group, even one it holds no blocks of, because the core's increment contains global reductions. The per-level time-step limits, CFL numbers and work are reduced over the ranks, so all ranks choose the same ratios.
- The halo messages (H10, H11) carry only what the stepping group needs. Coarse states interpolated in time go to the fine blocks on other ranks; fine fluxes go back at every stage, and the rank that owns the coarse cell refluxes the joins inside a group at once and keeps the registers of the joins between groups.
- The leaves of each group are spread evenly over the ranks (`balance.by_group`), so that no rank waits while a group steps. On the forest-ordered forward step it makes no difference (687 s with or without).
- **Checks, subcycling forced on every level:** the forward step (to t = 1, 618 blocks) on 1, 2 and 4 ranks and with 20 threads is bit-identical at every snapshot; so is the 3D Sedov blast (2,738 blocks) on 4 ranks, with the energy conserved to 1.4e-12 of E/8.

**Two faults in the first version, found by the MPI checks and fixed:**
- The runtime's state was thread-local (D's default for module variables), so worker threads saw every block as level 0 and checked fine blocks against the coarse time step. Subcycled runs on several threads were not repeatable and reported CFL numbers above the limit. Plain stepping was not affected. The results above are from the corrected build.
- After a regrid that created a new finest level, the time step was not checked until the next multiple of `cfl_count`, so new cells could run at up to twice their limit. It is now checked at once, with or without subcycling, and `regrid_interval` no longer has to be a multiple of `cfl_count`.

### E2: GPU spike (done, 2026-12-16)

**Built** (`gpu/`, a separate program; no gdtk change, no port of `lmr-amr`): the Sedov blast with the forest and leaf choice in D on the host, behind a C interface (`forest_c.d`), and everything that touches cells on the device (`amr_gpu.cu`): a pool of equal blocks, one kernel launch over all of them, numerics written to follow `lmr`'s. The same source builds for the CPU with OpenMP, which gives a fair GPU-against-CPU comparison. Tables and checks are in `gpu/README.md`.

**Results** (RTX 3050 Ti Laptop against 20 threads of a Core i7-12700H; two levels on a 32³ base):

| Blocks | Precision | GPU | CPU | Ratio | One launch per block: stepping slower by |
|---|---|---|---|---|---|
| 4³ | single | 1.9 s | 10.9 s | 5.6× | 144× |
| 8³ | single | 3.0 s | 18.6 s | 6.2× | 22× |
| 4³ | double | 10.6 s | 13.8 s | 1.3× | 31× |
| 8³ | double | 24.8 s | 26.3 s | 1.1× | 4.9× |

- **Tree-of-blocks AMR suits a GPU.** A cell-step costs the same with AMR as on a uniform mesh, a whole run moves 6–30 MB between host and device, and the joins conserve to round-off.
- **Packing is not optional.** With one launch per block, as `chicken` has it, the launches dominate. A port through `chicken` would have to start there.
- **Single precision gives the same errors as double** on this case, and is where a consumer GPU pays.
- **The host's leaf choice was the next limit**, and is fixed (next section): with 4³ blocks it took 4 of 5.2 s, and at three levels regridding took 34 of 39 s.
- **Not answered:** curvilinear grids, viscous terms, other gas models, several GPUs, and double precision on a data-centre GPU.

**Timing lesson:** wall times taken before 2026-12-16 may be too high. Under WSL2, Windows' standby (which starts when the screen turns off) and the laptop's heat control slow runs several times over. `gpu/run-study.sh` times a short run before and after each measurement. The Sedov and forward-step tables were measured again that way; older tables (Stages A–C and D1) were not.

### Neighbour search (done, 2026-12-16)

`Forest.allNeighbours` and `faceNeighbours` sampled every lattice point (spacing half a block in finest cells) on a leaf's surface, with a hash-table search per level at each, about 45 µs per leaf in 3D. Now:
- **Within a root** they look the neighbours up: each box of the leaf's own size next to it is a leaf, or lies in a coarser one, or is split into finer ones, of which those that touch the leaf are its neighbours. Nothing is assumed about 2:1 balance.
- **Across roots** they still go through the lattice points on the shared boundary, but the matches between roots, which depend on the base grids alone, are worked out once, when the forest is built.

**Checks:** a unit test (`testNeighbourSearch`) compares both with the old sampling on 2D and 3D forests, with a rotated join, a ring joined to itself and unbalanced trees: every list is equal. Final snapshots from `lmr` are bit-identical to the old build's: the Sedov blast with two levels (threads, and 4 ranks to t = 0.15) and the forward step with two and three levels.

**Results:**
- GPU spike, two levels of 4³ blocks: the search takes 0.33 s instead of 3.26 s. Single precision: 5.2 → 1.9 s; three levels: 39 → 10 s.
- `lmr`, two-level Sedov to t = 0.25, old and new builds in turn (means of three old runs and two new ones; the third new run was slow in every phase, stepping included, so it is left out): the neighbour phase 1.58 → 0.09 s, the boundary phase (which uses `faceNeighbours`) 2.11 → 0.69 s, regridding 19.4 → 15.5 s, and the time loop 120 → 116 s. On the forward step the regrid is too small a part of the run for a difference to show.
- **What is left in `lmr`'s regrid** is mostly the creation of new blocks: 8.6 of 13.1 s in the phases timed.

## 14. Stage F status: stress cases (done, 2026-12-17)

Eight transient cases with known solutions, each run with in-loop AMR and on uniform meshes. Tables are in each example's README; subcycling under MPI, also Stage F, is in §13.

| Case | Reference | AMR against the uniform mesh of its finest cells | Cell-steps | Wall time |
|---|---|---|---|---|
| Double Mach reflection, 3 levels | three-shock theory | within 0.45% (0.26% since §23) | 6.6× fewer | 4.4× less |
| Reflected shock tunnel, 3 levels | one-dimensional theory | same errors | 8.1× fewer | 4.6× less |
| Oblique detonation, 2 levels | exact solution | same error (0.48%) | 3.0× fewer | 2.2× less |
| Scramjet inlet, 3 levels | oblique-shock theory | same errors | 2.5× fewer | 1.7× less |
| Flat plate, 2 levels | similarity solution | same within 0.3% | 2.3× fewer | 1.6× less |
| Shock / boundary-layer interaction, 2 levels | Hakkinen's measurements | separation within 0.01 mm | 1.4× fewer | 1.1× less |
| EAST nozzle, two-temperature, 2 levels | Sharma's measurements | T_v within 1.0%, p within 0.3% | 2.9× fewer | 2.5× less |
| Lehr's reacting sphere, 2 levels | Lehr's photograph | standoff within 0.001 R | 1.7× fewer | 1.3× less |

**What the cases showed about the AMR:**
- **It reproduces the uniform mesh of its finest cells,** in inviscid, viscous, reacting and two-temperature flow. The EAST nozzle is the exception: its throat is refined by one level only.
- **The saving depends on how much of the domain needs refining.** It is large for thin moving features, and small when boundary layers, shocks and flames fill the domain, or when the base mesh is already clustered where it matters. With one level AMR was slower than the uniform mesh on the flat plate and the boundary-layer interaction (before run blocks; timed again in §20).
- **One fault found and fixed** (`regrid.d`): wall blocks reused across a regrid kept the flag `is_interior_to_domain` on their ghost cells, and lost their wall shear. Only viscous gradients read it, so the earlier, inviscid results are not affected.
- **Jump sensors do not see smooth expansions.** The EAST throat needed a threshold of 3% instead of 10%.
- **Viscous flow under MPI** is bit-identical on 4 ranks and 1 (flat plate).

**What does not agree with its reference, on uniform meshes as well:**
- Hakkinen's bubble: the flow separates 4–5 mm early, and refining makes the bubble longer. Cause not tested.
- The EAST reservoir: 4% low in pressure and 3% in temperature against one-dimensional theory.
- Lehr's sphere: not converged with the mesh. With 3 levels the shock is within 1.5% R (rms) of the photograph (1.6% merged, v0.1.0).
- The flat plate's heat flux: not converged; its error halves with the cell size.
- Steady Newton–Krylov stalls on the plate and the inlet with or without AMR, so these cases march in time.

**A fault in gdtk, reported as [issue 186](https://github.com/gdtk-uq/gdtk/issues/186):** the reactor for multi-temperature gases takes its relaxation rates from modal temperatures that it updates only between substeps, so its error control does nothing, and it diverges when the time step exceeds about the relaxation time. The EAST case caps `config.dt_max`.

**Not run (over 4 hours on this machine, estimated):** double Mach at a uniform 960 cells per unit (about 6 h), Lehr's sphere on uniform 256 (about 4½ h) and with 4 levels (about 8 h).

## 15. History cells and loads in the loop (done, 2026-12-17)

**History cells.** The core names a history point by block and cell, which a regrid changes. In the loop a point is a place: the one given to `setHistoryPoint{x=, y=, z=}` (`amr.lua` keeps it in `amr.json`), or the centre of the base cell given by index.
- After every change of the mesh and after a restart, `followHistoryPoints` (`regrid.d`) moves each point to the cell whose centre is nearest, the core's own rule at prep. Among cells equally near, it takes the first in forest order, so the choice does not depend on the number of ranks.
- `GlobalConfig.hcells` is updated in place, and the core writes as usual. Hook H13 keeps the file name.
- The value is the cell's, not interpolated, so a signal can step when the cell changes size.

**Loads.** The leaves already carry their base block's boundary groups, so the core's loads files needed only the check at start-up removed, for transient and steady runs. Run-time loads keep a list of faces, which `listRunTimeLoadFaces` makes again after each change of the mesh.

**Garbage collection (H14).** The core collects all garbage after every history or loads write. On the forward step that took 0.15 s a time: writing at each of 233 steps took the run from 2.8 s to 37 s. In-loop runs now leave it to D's collector: 3.9 s against 3.7 s without the output, with the same peak memory (276 MB).

**`lmr-amr snapshot`** failed on runs with history cells; it now places them as the run does. The directory it writes also has regridding off: its blocks include coarse-fine joins and cannot be the base of another in-loop run, which used to stop at the first regrid.

**Checks** (runs in `study/history-loads`; `tests/history-loads` repeats the first group):

| Case | Result |
|---|---|
| Forward step, 2 levels, to t = 1 | History lines equal the snapshots' cells exactly. History and loads files are byte-identical in shared memory and on 2 and 4 ranks, and on 2 ranks with subcycling. After a restart they go on within 1e-14. Forces are within 0.12% (rms) of uniform 160 (base mesh: 0.9% and 3.9%). |
| Sedov blast, 3D, 1 level, to t = 0.1 | Byte-identical on 4 ranks. Wall forces within 0.02% of uniform 64, and equal in the three directions. History pressures within 0.09% (rms) of uniform 64. |
| Flat plate, viscous, 1 level, one flow length | Drag within 0.04% of uniform 48 (base mesh: 1.8%). Run-time loads equal the sums over the loads files to round-off. |
| Wedge, steady, 2 cycles | Wall pressure behind the shock within 0.004% of theory. The force is 0.4% low, from the first cells at the corner. |

**A supervisor script changes the last digits.** With `config.udf_supervisor_file`, the core encodes every cell's conserved quantities again at each step, with or without AMR. Runs on different numbers of ranks then agree to round-off instead of exactly, because a block that changes rank carries its conserved quantities.

## 16. Bases split for many ranks (2026-12-17)

A run on many MPI ranks needs at least as many base blocks as ranks, so the base is split finely. With base blocks of exactly one leaf, the first regrids stopped with an error (`AmrRestrict: ... 0 fine faces, expected 4`), in shared memory too.

**Cause:** the forest's roots held the base blocks' own grids. A leaf-sized base block can be reused for another leaf, which wrote that leaf's vertices into the root's grid. Later children of the root were then placed wrongly. Larger base blocks are never reused, so they were not affected, and none of the stored studies used leaf-sized ones.

**Fix:** each root has its own copy of the base grid (`regrid.d`).

**Checks:** `tests/leaf-sized-base` (fails before the fix). The Sedov blast, two levels to t = 0.04, on 512 base blocks of 4³ cells is byte-identical in shared memory and on 4 and 10 ranks, and agrees with 64 base blocks to round-off (1.4e-15 of the range).

**Open:** the core's `lmr prep-grid` gets slow with many blocks: 2 s for 64, about 2 minutes for 512 (it grows with the square of the number).

## 17. Faster stepping in the core (2026-12-17)

A profile of `lmr`'s explicit step (forward step and Sedov, uniform and AMR, one core) found 16–21% of the time in `set_face_flowstates_to_averages_from_cells`. In a structured block, the first- and second-order flux calculations set every face's flow state again before anything but a shock detector reads it.

**Change** (`patches/0011`, not an AMR hook): `gasdynamic_explicit_increment_with_fixed_grid` skips the average in structured blocks unless the shock detector runs in that stage, the order is above two, or the flux calculator is an ASF one. The adaptive flux calculators, gdtk's default among them, switch the detector on, but it runs only in the first stage of a step, so the later stages still skip. Reported as [gdtk issue 187](https://github.com/gdtk-uq/gdtk/issues/187). Unstructured blocks are unchanged. The makefile also takes `OPT` (default `-O2`, as before) and `MCPU` (default none).

**Speed,** built with `OPT=-O3 MCPU=x86-64-v3`, ms per step, best of three:

| Case | Ranks | Before | After | Gain |
|---|---|---|---|---|
| Forward step, uniform 160 | 1 | 95.0 | 66.7 | 1.42× |
| Forward step, 40 + 2 levels | 1 | 32.3 | 24.1 | 1.34× |
| Sedov, 32 + 2 levels | 1 | 172 | 126 | 1.36× |
| Hakkinen (viscous), uniform 64 | 1 | 20.4 | 16.1 | 1.27× |
| Hakkinen (viscous), uniform 64 | 4 | 8.5 | 7.1 | 1.20× |
| Hakkinen (viscous), 32 + 2 levels | 1 | 33.4 | 27.4 | 1.22× |
| Oblique detonation, 64 + 1 level | 1 | 17.1 | 12.5 | 1.37× |
| EAST nozzle (two-temperature), 1 level | 1 | 15.0 | 10.6 | 1.41× |
| Lehr's sphere (hydrogen), 1 level | 1 | 65.4 | 45.4 | 1.44× |

The first three were timed with a trial build whose skip also required an inviscid run. None of these cases uses the shock detector. With it on, skipping the later stages alone gains 1.09× on the forward step with AMR and 1.07× on the viscous Hakkinen case (`adaptive_hanel_ausmdv`, one core). On all 20 threads of the laptop the gain is smaller (0–20%).

**Checks:** 14 cases give byte-identical snapshots and loads with the old and the new build: viscous, reacting and two-temperature flow, a shock detector, first and third order, subcycling, 3D, and two steady Newton–Krylov runs (which do not use the changed step, only the new compiler settings). The final version, which also skips the later stages when the detector is on, was checked the same way on 12 cases, one with the detector frozen partway. The package's tests pass. Not tested: user-defined boundary conditions, MHD, mixed structured and unstructured blocks.

On gdtk's `master` without the AMR (16459d48), the same change gives byte-identical snapshots on ten runs of gdtk's own examples, including a turbulent one and two on unstructured grids.

Wall times quoted elsewhere in this document and in the examples are from before this change.

**Upstream since 2026-12-20:** gdtk 9f4ce29 skips the same average, also when the shock detector runs and in the other explicit updates, so on gdtk `master` `patches/0011` keeps only the makefile switches (§20).

**Where the rest goes:** flux and reconstruction are 40–50% of a step; ghost cells, exchange and boundaries 5% on 32² blocks and 25% on 4³ leaves; coarse-fine joins 1–2%. On one core `lmr` costs the same per cell in cache and out of it, so memory bandwidth is not the first limit.

## 18. Cheaper ghost cells for small blocks (2026-12-18)

On the forward step (one rank), an AMR cell-step cost about 1.5× a uniform one. **The cost comes from small blocks, not from the AMR machinery:** a uniform mesh cut into 8×8 blocks costs the same per cell-step as AMR with 8×8 leaves, and regrids and coarse-fine joins add about 2%.

| µs per cell-step, laptop, one rank | |
|---|---|
| Uniform 160, 32×32 blocks | 1.01 |
| Uniform 160, 16×16 blocks | 1.12 |
| Uniform 160, 8×8 blocks | 1.47 |
| AMR 40 + 2 levels, 8×8 leaves | 1.51 |
| AMR 80 + 1 level, 8×8 leaves | 1.48 |
| AMR 80 + 1 level, 16×16 leaves | 1.11 |

Leaves of 16×16 cells cost less per cell-step but refine 32% more cells here, so the wall time is the same.

**Where the extra time goes** (profile, uniform 8×8 against 32×32 blocks): the same-level full-face copies (about 17 s of 40), of which the copies themselves are about 11 s, since an 8×8 block has as many ghost cells as interior cells; `encode_conserved` on every ghost cell (5 s); and more faces per cell (2.25 against 2.06) with poorer memory locality (the rest).

**Change** (`patches/0012`, not an AMR hook):
- `GhostCellFullFaceCopy` remembered nothing about where its neighbour is, so under MPI each of its exchange phases searched the rank's list of blocks (`localFluidBlockIds`) at every stage: work that grows with the square of the number of blocks. It now caches the answer until the list changes, which the core marks with a new counter, `GlobalConfig.localFluidBlockIdsVersion`; `regrid.d` increments it whenever a regrid replaces the list.
- `apply_structured_grid` encoded the conserved quantities of every ghost cell; only block marching reads them, so it now does so only then.

**Speed** (Azure D8as_v4, one rank, `lmr-mpi-run`, mean of two alternating rounds that agree within 1–5%; µs per cell-step):

| Case | Before | After | Gain |
|---|---|---|---|
| Uniform 160, 32×32 blocks | 1.57 | 1.51 | 3% |
| Uniform 160, 16×16 blocks | 1.80 | 1.73 | 4% |
| Uniform 160, 8×8 blocks | 2.50 | 2.29 | 8% |
| AMR 40 + 2 levels, 8×8 leaves | 2.39 | 2.17 | 9% |
| AMR 80 + 1 level, 8×8 leaves | 2.44 | 2.18 | 11% |
| AMR 80 + 1 level, 16×16 leaves | 1.77 | 1.66 | 6% |

An AMR cell-step now costs 1.43× a uniform one (1.53× before).

**Checks:** 19 cases give byte-identical snapshots and loads with the old and the new build (`study/profile/compare.sh`, with two cases added on 4 MPI ranks): viscous, reacting and two-temperature flow, subcycling, the shock detector, first and third order, 3D, and steady Newton–Krylov. Only the time stamp in `restart-metadata` differs.

**What is left:** the ghost copies themselves (most of it), the extra faces and memory locality. The next step is in the package: run a family of same-level leaves as one larger block (planned in §19).

## 19. Run groups of leaves as one block (planned and built 2026-12-19)

**Goal.** Keep refinement as fine-grained as it is now (8×8 leaves) but run most of the mesh in larger blocks, which cost less per cell-step (§18: on the VM, 2.17 µs per cell-step with 8×8 leaves, 1.66 with 16×16, about 1.5 with 32×32).

**Configuration.** `config.amr.run_block_size`, in cells per side: `block_size` times a power of two. The default equals `block_size`: no merging, and runs stay exactly as they are now. `block_size = {4, 4}` with `run_block_size = {8, 8}` runs groups of four 4×4 leaves as one 8×8 block; `{8, 8}` with `{16, 16}` does the same for 8×8 leaves. `amr.lua` checks the value.

**How much there is to gain.** In the saved forests of ten study runs (`study/cellstep/families.py`), 80–96% of leaves belong to a complete same-level family (all 2^d children of one parent are leaves), and 12–71% to a complete group one level up. Under the first version's rule below, which also requires every face of a merged block to suit the existing joins, 64–88% of leaves would run in 16×16 blocks (`study/cellstep/conforming.py`; faces between base blocks not checked). At the costs above, that makes an AMR cell-step about 15–20% cheaper, with the same cells and the same solution.

### Design

- **The forest does not change.** Leaves, the sensor, flags, buffers, 2:1 balance and family coarsening work on leaves exactly as now.
- **A new layer, run blocks.** After the leaf set is chosen, the leaves are grouped into run blocks: an aligned box of same-level leaves inside one root, all of them leaves, of `run_block_size`. Each run block is one `SFluidBlock`. Block ids are run blocks in forest order.
- **Geometry is exact.** `makeLeafGrid` places every node from the base grid alone, so a run block's grid is the union of its leaves' grids to the bit. Merging or splitting leaves is a re-indexing of cells: the flow is copied, not transferred.
- **The solution should not change.** Inside a run block, a former join face now reads interior cells where it read ghost cells holding exact copies, so the flux, the update and the result should be byte-identical with and without merging. This is the main test.

### First version: whole-face joins only

A group merges only if each face of the merged block sees one of:
- a physical boundary;
- exactly one same-level block with the same face (a full-face copy, as now);
- only coarser blocks: always exactly one, because a family's face is its parent's face (an `amr_prolong` join, as now);
- only finer blocks, of any size (`amr_restrict` and `amr_reflux` with a list of partners, as now).

Faces of different lengths at the same level, and faces that are partly same-level and partly coarse-fine, are what this rule avoids. The rule is applied to a fixed point: dropping one group can make a neighbouring group's face mixed. `buildCoarseJoin` already matches faces by position over any list of fine blocks, but its checks and the halo plan must be confirmed for blocks of unequal size.

### Steps

1. **Grouping** (`adapt.d`, `forest.d`): `run_block_size` in `AmrParams` and `amr.lua`; `chooseRunBlocks(F, P)` returns the run blocks (leaves, level, index box) under the rule above; neighbour lists at run-block level; unit tests in `amr_test.d` (rule cases in 2D and 3D, across base blocks with other orientations).
2. **Block descriptions** (`adapt.d`): `runBlockGrid` and `runBlockJson`, with `runBlockFaceBC` in place of `leafFaceBC`. The partition cost of a run block is its cells plus its joins, as for leaves now.
3. **Regrid** (`regrid.d`):
   - the sensor maxima go back to leaves (each cell knows its leaf through its index in the run block);
   - a run block that survives unchanged keeps its `SFluidBlock`, as a leaf does now;
   - a run block that merges or splits takes its cells from the old blocks by exact copy;
   - new leaves get the transferred solution, as now;
   - under MPI, a run block moves between ranks like a leaf now.
4. **Snapshots, restart and post-processing:**
   - `amr-forest.json` gains a `blocks` list (base block, level, index box). A snapshot without it reads as one block per leaf, so old runs still read.
   - Updated to use it: restart (`restore`), `post.d` (H6), `lmr-amr vtk` and `snapshot`, and `examples/lmrsnap.py` (level per block from `blocks`).
5. **Subcycling, history and loads:**
   - **Subcycling:** a run block has one level, so the time groups are unchanged.
   - **History and loads:** history points are found by position, and run-block faces on physical boundaries keep their boundary groups, so both should work as they are. They are checked with `tests/history-loads`.
6. **Checks:**
   - **Byte-identity:** merged against unmerged on the forward step, double Mach, Sedov (3D), the flat plate (viscous) and the detonation (reacting): in shared memory, on 1, 2 and 4 ranks, with subcycling, after a restart, and with history and loads.
   - **The package's tests and a new `tests/run-blocks`.**
   - **The regression set:** `study/profile/compare.sh` on the default setting, which must be unchanged.
7. **Timing** (Azure VM, one rank, then 4): `study/cellstep/run.sh` with merging on and off, and the AMR-against-uniform pairs. Regrid cost is watched too: blocks that merge and split as neighbours change add work at each regrid.

### Later: general joins

Merging groups one level further up (32×32 run blocks from 8×8 leaves), and merging next to faces that mix kinds, needs joins that work on part of a face:
- **A same-level cell copy** for faces of different lengths (`amr_copy`: each ghost cell from a named cell of a partner block). Under MPI the remote partners go through the halo (`halo.d`), like the coarse-fine partners now.
- **Prolong, restrict and reflux on part of a face.**

The rule above stays as an option, so this can be measured against it.

### Risks

- **Fewer, larger blocks:** under MPI there must still be at least as many blocks as ranks. The partition then works with coarser pieces, so balance may suffer on many ranks. If blocks would run short, merging can be limited.
- **Regrid churn:** a group's merge state can change when a neighbour changes, so more blocks are rebuilt per regrid. Rebuilding by exact copy keeps this cheap, and it will be measured.
- **Join code that assumes one block per leaf:** `buildCoarseJoin` checks counts per coarse face, which still holds, but the fine side, the halo plan and the cost model must be checked for unequal block sizes.

### Built (2026-12-19)

**What changed from the plan:**
- **The whole-face rule alone merged nothing.** Base blocks of the forward step near the step hold 2×1 leaves, which never form a complete group; a merged neighbour then sees two leaves across one face, splits, and the split spreads through the whole mesh. A same-level join for faces that do not match whole was therefore built at once: `amr_copy` (`coarsefine.d`). Each ghost cell, two layers deep, copies the flow state of the partner cell in its place, and its geometry once; under MPI the partners come through the halo like coarse-fine ones. Both sides compute the same face fluxes from the same data, so the join conserves without refluxing. Groups now split only where a face mixes kinds, sees two coarser blocks, or a finer block reaches beyond it; the split no longer spreads. On the forward step 89% of the leaves run in merged blocks.
- **Viscous runs** first used `amr_copy` only in inviscid runs (they merged only where same-level faces matched whole): a full-face copy also copies viscous gradients into its ghost cells and marks them interior, which needed core hooks after the later exchanges. They were added the same day (hooks H15–H17, below).
- **Slopes inside run blocks.** The prolongation (tangential slopes) and the regrid's linear transfer stop at the edges of the block they read. Inside a run block they now reach across former leaf edges, which is better (the zero slopes at coarse block edges were an open issue, §10) but changes results at shocks. `LMR_AMR_LEAF_EDGE_SLOPES=1` (for tests) keeps the leaf-edge slopes.
- **Hook H6** (patch 0006) reads blocks of different sizes; `lmr-amr vtk` and `snapshot` read run-block snapshots (`snapshot` cuts them back into leaves), as do `examples/lmrsnap.py` and the validation scripts. Snapshots list the run blocks in `amr-forest.json` (`blocks`); older snapshots read as one block per leaf. The regrid log has a fifth column, the cells.
- **Exactness:** a leaf that existed before takes its cells exactly, U[0] included, from whatever block held it, by the same rule as without merging; others are transferred, as before.

**Checks:**
- With `LMR_AMR_LEAF_EDGE_SLOPES=1`, merged runs equal unmerged ones bit for bit at every snapshot (`tests/run-blocks`): the forward step (two levels of 8×8 leaves in 16×16 blocks) in shared memory, on 4 ranks and subcycled, and the 3D Sedov blast (4³ leaves in 8³ blocks) on 4 ranks. A merged run restarted halfway agrees to 1.1e-10, as an unmerged one does.
- With the default setting, 10 cases give snapshots and loads byte-identical to the previous build (`study/profile/compare.sh`), two of them on 4 ranks.
- Unit tests: every leaf in one aligned box of its level, no face breaking the rule, in 2D (one root, and two roots with a rotated join) and 3D.
- Normal runs (second-order slopes inside run blocks) give the same validated results to every printed digit, with the same cells and cell-steps: the forward step to t = 4 (1.74% from uniform 320, 1.47% from OpenFOAM), the double Mach reflection at t = 0.2 (three-shock values, 0.72% from uniform 384), and the Sedov blast (+0.99% in radius, energy to 2.4e-12 of E/8).

**Speed** (Azure D8as_v4, `study/cellstep`; one rank: mean of two alternating rounds, which differed by up to 20% this time; four ranks: one run):

| Case | Cell-steps | 1 rank, µs per cell-step: leaves → run blocks | 4 ranks, wall time |
|---|---|---|---|
| Forward step, 40 + 2, 8×8 → 16×16 | 3.5e7 | 2.28 → 1.85 (−19%) | 24.3 → 20.1 s (−17%) |
| Forward step, 80 + 1, 8×8 → 16×16 | 4.3e7 | 2.29 → 1.77 (−23%) | |
| Forward step, 80 + 1, 8×8 → 32×32 | 4.3e7 | 2.29 → 1.70 (−26%) | |
| Double Mach, 48 + 2, 8×8 → 16×16 | 5.3e7 | 2.47 → 2.07 (−16%) | 44.3 → 36.3 s (−18%) |
| Sedov 3D, 32 + 1, 4³ → 8³ | 3.7e7 | 4.83 → 3.28 (−32%) | 93.1 → 46.4 s (−50%) |

With run blocks an AMR cell-step on the forward step costs about 1.2× a uniform one in 32×32 blocks (1.51 µs, §18), against 1.43× before. In 3D the gain is largest, because a 4³ leaf has more ghost cells per cell than any 2D block.

### Viscous runs: hooks H15–H17 (2026-12-19)

**Change** (`patches/0013`, `halo.d`, `coarsefine.d`): the ghost cells of `amr_copy` joins are marked interior to the domain, as a full-face copy marks its own. Three hooks at the ends of the core's later ghost-cell exchanges (`simcore_exchange.d`) let them take their partners' viscous gradients (H15), shock detector values (H16) and mu_t, k_t (H17), through the halo under MPI (copy items only). Viscous runs now merge like inviscid ones: on the flat plate, 267 leaves run in 81 blocks.

**Checks:**
- **Fluxes at the joins.** A test switch, `LMR_AMR_CHECK_COPY_FLUX=1`, compares every flux on both sides of each same-level copy whose partner is on the same rank. With the hooks the worst mismatch is 2e-12 to 7e-12 of the flux (flat plate, forward step, subcycled, 4 ranks); with the gradient copies switched off it is 2.0. This is the real test of the hooks: they change the flat plate's solution by at most 2e-4 of the range, too little to see against the next point. The remaining 1e-12 is round-off in how each side assembles its face gradients: the core's own full-face copies differ by up to 3e-8 on near-zero flux components.
- **Merged against one block per leaf** (flat plate, `LMR_AMR_LEAF_EDGE_SLOPES=1`): within 5.2e-4 of the range, not equal. The core treats a block's boundary faces apart from its interior faces when it works out viscous gradients (and transport properties at boundary faces), so a merged block's interior faces see slightly different gradients than the same faces between leaves.
- **MPI:** the merged flat plate on 4 ranks equals shared memory bit for bit at every snapshot.
- **Default setting:** 16 cases byte-identical to the previous build (`study/profile/compare.sh`, without the two Newton–Krylov cases), two on 4 ranks.
- **`tests/run-blocks`** adds these cases and the flux check, and passes.
- **Validation:** the flat plate (24 + 2 levels, 6 plate lengths) merged gives the same results as unmerged: wall shear 6.7764 Pa against 6.7759 (0.37% from the similarity solution, against 0.36%), heat flux 315.7 against 315.9 W/m², the same cells (17,664), steps and cell-steps (1.34e9). Hakkinen's interaction (32 + 2 levels, 12 flow lengths) likewise: separation at 37.72 mm and reattachment at 58.12 mm in both, skin friction ahead of the bubble −3.04% against −3.03% of the measurement, wall pressure 4.43% rms in both, and the same cell-steps (1.98e9); the final mesh differs by 3 leaves (29,248 cells against 29,440).

**Speed** (Azure D8as_v4, `study/cellstep/vm-vis`; one rank: mean of two alternating rounds, which agreed within 4%; four ranks: one run):

| Case | Cell-steps | 1 rank, µs per cell-step: leaves → run blocks | 4 ranks, wall time |
|---|---|---|---|
| Flat plate, 24 + 2, to 0.3 plate lengths, 8×8 → 16×16 | 5.9e7 | 4.49 → 3.57 (−21%) | 101.9 → 82.7 s (−19%) |
| Hakkinen, 32 + 2, to half a flow length, 8×8 → 16×16 | 6.4e7 | 4.77 → 3.76 (−21%) | (3 base blocks: too few for 4 ranks) |

### On by default (v0.1.0, 2026-12-20)

`amr.lua` sets `run_block_size` to twice `block_size` in transient runs when it is not given; steady runs still default to one block per leaf (run blocks were never validated with Newton–Krylov), and `run_block_size = block_size` turns merging off. The examples' `*_RUNBS` variables and `tests/run-blocks` name the leaf size for their unmerged runs.

**Revalidation** (laptop, the README's headline AMR runs, merged by default): the same validated results as the unmerged runs. Shock tunnel 16 + 3 and detonation 64 + 2 agree to every printed digit (p5 43.456 against 43.455); double Mach 48 + 2 and + 3 to every printed digit (L1 0.78% and 0.45% from uniform 384); EAST + 2 levels within 1.03% of uniform 4 in T_v (1.04% before) and + 3 levels 0.47% (0.44%), with the same shock speed and reservoir; scramjet inlet 16 + 2 and + 3 with the same ramp values, L1 (1.42% and 0.71% of p), p0, mass flow, cells and cell-steps (isolator pressure 0.301% against 0.298% from theory); Lehr's sphere 32 + 2 and + 3 within the run's own unsteadiness: standoff 0.2843 against 0.2865 R with 2 levels (spread over the averaging time 0.008 to 0.013 R; uniform 128 0.2868) and 0.2215 against 0.2228 R with 3, shock shape 1.59% against 1.54% R rms from the photograph, the same water fraction and peak temperature, cell-steps within 1%. The forward step, Sedov, the flat plate and Hakkinen were validated merged before (above).

**Open:** run blocks in offline `lmr-amr adapt` (it keeps one block per leaf); regrid cost of the grouping on large forests (it classifies every face of every merged block at each pass; small here).

## 20. Patches on gdtk master (2026-12-23)

The patches now apply to gdtk `master` at 65ea885b, 54 commits after e8d014b5. Tag v0.1.0 keeps the old versions.

**What changed:**
- `0002`: the makefile gained a `SCALAR_SHOCK_FUNCTION` block where the AMR switch goes; both are kept.
- `0011`: only `OPT` and `MCPU` are left. gdtk 9f4ce29 now skips the face average itself.
- The others add and remove the same lines as before, at new line numbers.
- The multi-temperature reactor fix that the local builds carried is no longer needed: gdtk f2d979c fixes it.

**Upstream changes that touch the AMR:**
- Newton–Krylov now runs on several threads (d4eb4765). Before, it always ran on one.
- The settings file of Newton–Krylov changed (`cfl_schedule` moved into the phases), so an older `lmr` can't run a simulation prepared by this one.
- One-snapshot commands now refuse two snapshots, or `--snapshot` with `--final` (e161667a). The examples ask for one snapshot only.

**Checks** (laptop, against the build on e8d014b5, `study/rebase`):
- **Byte-identical snapshots and loads in 16 short cases:**
  - inviscid, viscous and reacting H2–O2 flow;
  - a shock detector, frozen partway, and first and third order;
  - subcycling and 3D Sedov;
  - 4 MPI ranks (forward step, Sedov).
- **To round-off (1e-11 of each variable's range):**
  - EAST (two-temperature), where gdtk's reactor fix replaces the local one;
  - the steady wedge with one adaptation cycle, and the steady flat plate. Newton–Krylov's CFL control and line search changed upstream, so the wedge takes 131 steps instead of 132.
- **Threads:** the steady wedge with AMR on 20 threads and on one gives the same files, byte for byte.
- **Tests:** the unit tests and the run tests (`tests/`: snapping, history and loads, base blocks of one leaf, run blocks) pass.
- **Speed:** wall times are the same within the laptop's noise.

**Viscous cases timed again on the VM** (2027-01-02, v0.2.1, 4 ranks, EPYC 7452, each AMR run and its balanced uniform mesh back to back, two rounds within 0.4%):

| One level | Uniform | AMR | Less wall time | v0.1.0, processor not recorded |
|---|---|---|---|---|
| Flat plate, 24 + 1 | 401.8 s | 279.6 s | 1.44× | 207.0 / 152.2 s, 1.36× |
| Hakkinen, 32 + 1 | 403.9 s | 369.1 s | 1.09× | 203.1 / 214.0 s, 0.95× |

- At v0.1.0 the uniform runs came after a restart of the VM, so that pair was less certain.
- Steps, cells and validation results are those of v0.1.0. An AMR cell-step costs 1.00× and 1.04× a uniform one.
- The runs take twice as long as at v0.1.0, and gdtk is not the cause: on the same machine the v0.1.0 build takes the same time per step (12.2 ms). The speed agrees with the benchmark of 2026-12-17 on the same processor model, so the v0.1.0 runs probably had a faster one (an EPYC 7763 came up for double Mach the same day). Why viscous runs would gain 2× from it and inviscid ones 1.3× was not investigated.
- Hakkinen's interaction is therefore about even, and the sign may depend on the processor. The timing script now records the processor of every run, and `savings.py` refuses a pair from two.

**Not yet redone:** the full validation studies of the examples, and VM timings of the other cases (double Mach is in §23). EAST still caps `dt_max`: its results were made with the cap, and gdtk since f2d979c no longer needs it.

## 21. Löhner's error estimator and Richardson convergence checks (2026-12-24)

The jump sensors compare neighbouring cells, so their thresholds depend on the flow: the double Mach
reflection uses a 5% density jump, and the EAST nozzle needs a 3% pressure jump, because its throat is
a smooth expansion that a 10% jump never refines. Error estimators of the size of a jump don't know
when smooth flow is resolved.

### Löhner's estimator (`sensor = "lohner"`)

**What it computes** (`adapt.d`: `lohnerTerms`, `lohnerValue`; `regrid.d`: `lohnerSensor`): in each
cell, along each index direction d, with neighbours q₋ and q₊,

    E = sqrt( Σ_d (q₊ − 2q + q₋)² / Σ_d (|q₊ − q| + |q − q₋| + ε (|q₊| + 2|q| + |q₋|))² ),

the form of Löhner (1987) used by PARAMESH and FLASH, without the mixed derivatives, so that only face
neighbours are read.
- **Range:** E runs from 0 (linear) to 1 (an isolated jump).
- **Smooth flow:** E falls with the cell size, about h|q''|/(2|q'|), so smooth regions refine until
  they are resolved and then stop.
- **The filter** ε (0.01) ignores ripples small against the variable itself.
- **Several variables:** the cell takes the largest E over the variables:
  - `rho`, `p`, `T`;
  - `vel`: each component, filtered by speed plus sound speed;
  - `tv`: the first modal temperature.
- **Neighbours:**
  - they come from the faces' stencils, so they include the ghost cells of block joins;
  - a direction whose neighbour lies beyond a physical boundary is left out, as the jump sensors leave
    out those faces.

**Thresholds:**
- The defaults are FLASH's: `lohner = {refine = 0.8, coarsen = 0.2, filter = 0.01}`, with variables
  `{"rho", "p"}`.
- E is mapped linearly onto the jump sensors' scale, so that `coarsen` goes to `f_coarsen` and `refine`
  to `f_refine`. The leaf choice is unchanged: a cell refines if any sensor is above its own refine
  threshold, and coarsens only if all are below their own coarsen thresholds.

**Where it runs:**
- in the loop only: transient runs and steady Newton–Krylov cycles;
- `lmr-amr adapt` (offline) still takes the jump sensors only.

**Results** (laptop, shared memory, base + 2 levels, against the runs of §14 on the same meshes):

| Case | Sensor | Accuracy | Cells at end | Cell-steps |
|---|---|---|---|---|
| Double Mach, 48 + 2 | density jump 5% (tuned) | triple point 9.82°, L1 0.78% from uniform 384 | 45,120 | 5.32e7 |
| | **Löhner, defaults** | 9.80°, 0.80% | 42,432 | 5.16e7 |
| EAST, + 2 levels | pressure jump 10% | T_v 1.67% from uniform 4, p 0.76%, 5/15 in the error bars | 13,056 | 6.8e7 |
| | pressure jump 3% (tuned) | 1.04%, 0.28%, 7/15 | 18,432 | 1.34e8 |
| | Löhner (rho, p) | 1.64%, 0.50%, 6/15 | 18,048 | 1.01e8 |
| | Löhner (rho, p), refine 0.5 | 1.24%, 0.39%, 7/15 | 21,888 | 1.88e8 |
| | **Löhner (rho, p, tv)** | **0.84%**, 0.42%, 7/15; rms from the measurements 0.035 (0.036 tuned) | 19,200 | 1.62e8 |

- **Double Mach:** at its default thresholds Löhner gives what the hand-tuned density jump gave, with
  6% fewer cells.
- **EAST:** on density and pressure Löhner sees the smooth throat no better than the 10% jump. The
  estimator is right that density and pressure are resolved there; what isn't is the vibrational
  temperature, which freezes in the expansion. With `tv` among its variables it beats the tuned 3% jump
  in T_v, for 21% more cell-steps. The variables carry the physics: choose those whose error matters.

**Checks:**
- unit tests (`amr_test.d`, `testLohner`): 0 on linear profiles, nearly 1 at a jump, never above 1,
  falling with the cell size on a smooth profile, the threshold map, and the settings;
- with any jump sensor alone, solutions are byte-identical to the build before (forward step, subcycled,
  viscous plate, Sedov, steady wedge, 4 ranks); only the forest file changes, which now records the
  Löhner settings;
- under MPI (`tests/lohner`): the forward step with Löhner on 4 ranks chooses the same leaves at every
  regrid and gives every cell bit for bit what shared memory gives.

### Löhner on the other stress cases (2026-12-24)

The six other stress cases of §14, with Löhner at its default thresholds and no tuning. Laptop, shared
memory; cell-steps, not wall times, compare the runs (`study/lohner`). The jump-sensor runs are those of
v0.1.0 (`study/defaults`) where they exist, and those of §14 for the flat plate and Hakkinen (run blocks
change neither result, §19).

| Case | Sensor | Accuracy | Cells at end | Cell-steps |
|---|---|---|---|---|
| Shock tunnel, 16 + 3 | pressure jump 5% (tuned) | L1(ρ) in the tube 0.33%; p₅/p₁ 43.46; ṁ 1.015; p₀ 0.996 | 16,704 | 1.73e8 |
| | **Löhner (ρ, p)** | 0.41% (uniform 64: 0.39%); 43.06; 1.015; 0.992 | 16,128 | 1.44e8 |
| | Löhner, refine 0.5 | 0.41%; 43.03; 1.014; 0.994 | 18,048 | 1.65e8 |
| Detonation wave, 64 + 2 | pressure jump 10% | smooth ρ 0.203%, p 0.055%, B 0.266%; angle 45.043° | 20,416 | 1.45e8 |
| | **Löhner (ρ, p)** | 0.203%, 0.054%, 0.267%; 45.043° | 18,496 | 1.30e8 |
| Scramjet inlet, 16 + 2 | pressure jump 10% | L1(p) 1.42%; p₀ 0.6108; ṁ 0.9934 | 20,032 | 1.71e8 |
| | **Löhner (ρ, p)** | 1.42%; 0.6109; 0.9933 | 17,728 | 1.50e8 |
| Scramjet inlet, 16 + 3 | pressure jump 10% | 0.71%; 0.6176; 0.9968 | 52,096 | 9.16e8 |
| | **Löhner (ρ, p)** | 0.71%; 0.6176; 0.9966 | 44,608 | 7.85e8 |
| Lehr's sphere, 32 + 2 | density jump 10% | standoff 0.284 R (spread 0.008); shape 7.2% rms | 19,136 | 3.26e8 |
| | **Löhner (ρ, p)** | 0.286 R; 7.6% | 18,560 | 3.10e8 |
| Lehr's sphere, 32 + 3 | density jump 10% | 0.222 R; 1.59% | 45,824 | 1.62e9 |
| | **Löhner (ρ, p)** | 0.223 R; 1.53% | 46,784 | 1.55e9 |
| Flat plate, 24 + 2 | velocity jump 2% (tuned) | τ_w +0.36%; q_w 316 W/m²; u 0.47% rms, T 0.39 K rms | 17,664 | 1.34e9 |
| | Löhner (ρ, p, vel) | never refines: uniform 24 (τ_w +0.90%; q_w 953; 2.44%, 2.84 K) | 2,496 | 3.7e7 |
| | Löhner, refine 0.3, coarsen 0.1 | τ_w −0.07%; q_w 325; 0.89%, 0.90 K; τ_w jumps 166% between columns; the mesh never settles | 23,040 | 1.75e9 |
| Hakkinen, 32 + 2 | p + velocity jump 3% (tuned) | separation 37.72 mm, reattachment 58.12 mm; C_f ahead −3.03%; τ_w 0.46% rms from uniform 128 | 29,440 | 1.98e9 |
| | Löhner (ρ, p, vel) | never refines: uniform 32 (46.14, 51.20 mm; −44.1%) | 2,560 | 3.8e7 |
| | **Löhner, refine 0.3, coarsen 0.1** | 37.74, 58.21 mm; −2.94%; 1.04% | 24,256 | 1.63e9 |

**Where the defaults work: strong shocks, contacts and flames.** In the shock tunnel's reservoir and
nozzle, the detonation, the inlet and Lehr's sphere, Löhner at 0.8/0.2 gives the tuned jump sensors'
results within the runs' own scatter, with 4–17% fewer cell-steps. With the double Mach reflection
(above), that is five of the eight cases with no tuning at all.

**Where they don't:**
- **Smooth gradients.** The shock tunnel's expansion fan is nearly linear, so its interior scores close to 0,
  and the fan stays on levels 0–1 (dx 0.031–0.063 against 0.016). The tube's density error rises from
  0.33% to 0.41%, all of it in the fan (0.158% against 0.086%). A lower refine threshold (0.5) changes
  nothing. EAST's throat (above) is the same failure. A gradient sensor sees these; Löhner, by design,
  does not.
- **Boundary layers.** Across the plate's layer on its base mesh (7 cells), E is at most 0.39 (velocity)
  and 0.45 (density), so it never reaches 0.8. By Löhner's measure the profile is resolved; the wall
  heat flux, at 7.7 times the similarity value, is not. At refine 0.3 the layer refines, but its edge
  then sits near both thresholds: blocks along the wall keep changing level (4,053 of 7,700 regrids
  changed the mesh), the wall shear spikes where they do, and the profiles end twice as far from the
  similarity solution as with the velocity jump, for 31% more cell-steps.
- **Weak, smeared shocks.** Hakkinen's shocks raise the pressure by about 1.2 each and are spread over
  3–4 cells of the base mesh. The filter term ε(|q₊| + 2|q| + |q₋|) ≈ 0.04 p is then as large as the
  differences, and E peaks at 0.28–0.42; without the filter it would reach 1, but so would the
  free stream's ripples. At refine 0.3 the shocks refine to the finest level (a captured shock stays a
  few cells wide on every level, so its E doesn't fall) and the result is the tuned jump sensor's, with
  18% fewer cell-steps.

**So:** "near 1 at any discontinuity" holds for sharp ones only. Löhner's defaults suit flows dominated
by strong discontinuities; weak shocks need a lower refine threshold (0.3 worked for Hakkinen); smooth
expansions and wall layers need a jump sensor, alone or joined with Löhner (tried on the tunnel in §22).

**Validator fix:** the scramjet inlet's exit plane was the cells at the largest x, which is one column
only when the exit cells are all on one level. Löhner's 2-level mesh ended with mixed levels there and
read half the mass flow. The exit is now sampled along a line through the outermost centres; every earlier
run gives the same values as before.

### Richardson extrapolation (`examples/richardson.py`)

**What it gives:**
- the observed order of accuracy p from three meshes, finest first;
- the extrapolated value;
- Roache's grid convergence index (GCI, safety factor 1.25);
- the asymptotic-range check GCI₃₂ / (r^p GCI₂₁), which is 1 when the meshes are in range.

It follows Celik et al., J. Fluids Eng. 130 (2008), so the two refinement ratios need not be equal.

**Two modes:**
- **Scalars** (`--values F1 F2 F3`).
- **Fields of three runs:**
  - the finer runs are averaged by volume onto the coarsest one's cells (nearest centre), so that cell
    averages, the finite-volume unknowns, are compared;
  - the order comes from the volume-weighted L1 norms of the differences;
  - each cell is classed as converging monotonically, oscillating or diverging;
  - `--region` limits the comparison, e.g. to smooth flow, or to where AMR runs are at their finest level.

**On the existing studies:**
- **Flat plate, uniform 96/48/24:**
  - T and u have L1 order 1.2–1.3. The 41% of cells that converge monotonically have a median order of
    1.9, so the smooth flow is second order and the leading edge holds the global order down.
  - **The wall heat flux** (318, 518, 953 W/m²): order 1.1, but the asymptotic check gives 0.61, so the
    meshes are not yet in range. The extrapolated 148 W/m² (fine-mesh GCI 67%) is only indicative.
  - **The wall shear** is converged to 0.33% (check 1.00).
- **Double Mach, uniform 384/192/96:** ρ and p have order 0.6–0.7, as shock-dominated flow should
  (discontinuities converge at first order or less in L1). The monotone cells have a median order of 1.5–1.6.
- **EAST, uniform 4/2/1:**
  - global T has an order near 0, dominated by where the moving shocks and the contact surface sit;
  - p has order 0.45;
  - a smooth region (`--region`) is the meaningful check there.

**Open:**
- Löhner in `lmr-amr adapt`;
- the mixed second derivatives (they need corner ghost cells);
- a Richardson error estimate in the loop: built since, see §22;
- Löhner joined with a jump sensor on the flat plate and EAST (on the shock tunnel it doesn't help, §22);
- hysteresis for Löhner's thresholds on wall layers (the plate's mesh never settled at refine 0.3).

## 22. A Richardson sensor from the residual (2026-12-24)

Löhner's estimator misses smooth gradients, wall layers and weak shocks (§21). A Richardson sensor measures
the error itself: it compares the solver's result on two meshes. This section records the tests that led to
it, the sensor, and its first two cases. **Outcome:** it is accurate at one tolerance on both cases, but costs more
than the tuned jump sensors, so it stays an option for cases with no tuned sensor and was not taken further.

### Tests before building

- **Löhner joined with a jump sensor** on the shock tunnel (16 + 3), jump thresholds at their defaults
  (0.1/0.05): L1(ρ) in the tube 0.381% with `pressure_jump+lohner` (0.378% for the 10% jump alone) and 0.401%
  with `velocity_jump+lohner`. Neither refines the fan; the tuned 5% jump gives 0.33%.
- **The total error** (coarse against fine uniform meshes) lies where Löhner is blind, but also in places
  the validated values don't depend on, such as EAST's outlet and the plate's leading-edge shock.
- **The local error, in one step**, on the flat plate (24/48): medians 1.4e-4 and 1.1e-4 in the inner and outer
  halves of the layer, 1.6e-5 along the leading-edge Mach line, 1.5e-6 elsewhere. All cells must
  share one time step: scaled by their own, the small wall cells lose.
- **The tunnel's fan** (32/64, t = 1): 1.0e-7 inside the fan, 1.8e-5 and 4.7e-4 at its two kinks. The fan's error
  is carried there from the kinks, so no local estimate refines its interior; a jump sensor does.
- **Berger–Oliger** (two fine steps against one coarse) gives the same values within 0.5–1.2×, so the
  residual form, which needs no trial steps, is enough.

### The sensor (`sensor = "richardson"`, `richardson.d`)

With R(U) the rate of change from the solver's own spatial operator, and I the volume average onto cells twice
as large,

    tau = R_2h(I U_h) − I R_h(U_h),   value = max over the equations of |tau| dt / scale.

- **Scales:** ρ for mass and species, ρs for momentum, ρs² for energies, with s = |u| + a. dt is the
  CFL-1 step of the base mesh, the same for every cell and level. Turbulence variables and chemistry
  are left out.
- **R_2h** comes from a shadow of the block set: the same leaves and run blocks on every second grid line. It is
  a second `AmrRuntime`, kept and joined as the run's own blocks are. For each evaluation the core's
  block lists point at it, then back, so every join and boundary condition works unchanged. No new core hook.
- **Thresholds:** a leaf's value is the error of the mesh one level coarser; its own is about 2^order
  smaller. It refines when value > 2^order × `tolerance` and may coarsen when value < `coarsen` × `tolerance`:
  `richardson = {tolerance = 4e-5, coarsen = 0.5, order = 2}`. It joins with other sensors by `+`.
- **Scope:** transient runs, in shared memory or under MPI, `block_size` of 8 or more, no subcycling. Other uses
  are refused.
- **Cost:** about 10% per step on both cases (300 steps on a fixed mesh, 8 threads, two repeats; including one
  build of the shadow).

### Under MPI

- **Placement:** each shadow block is on the rank of the run's block it covers, so averaging and comparing stay
  local. The shadow follows the run's layout and partition at every mesh change.
- **Halo:** the shadow has its own proxies and message plan, swapped with the run's along with the core's block
  lists. Its proxies take every second line of the run's own grid, as the blocks they stand for do. Fluxes at
  joins across ranks are exchanged before the rates are taken, as in a step (hook H11).
- **Reductions:** the reference time step and the largest value are taken over all ranks.
- **Velocities are put back after each evaluation.** The core's reconstruction turns cell velocities into each
  face's frame and back in place, which changes them by about 1e-17, so an extra evaluation moved the run at
  round-off (Hakkinen by 1e-14 after 300 steps, in shared memory too). Saved and restored, a sensor that never
  refines leaves the run bit for bit as it is without it.
- **Cost** (laptop, 300 steps on a fixed mesh, two repeats): 5–7% per step on Hakkinen on 3 ranks, 10–22% on the
  plate on 4 ranks, whose steps are short (3.6 ms) and its timings noisy.

### Flat plate and Hakkinen (base + 2 levels)

Laptop, shared memory. The jump-sensor runs are those of §14 (without run blocks, so compare cell-steps, not wall times).

| Flat plate 24 + 2 | τ_w | q_w (W/m²) | u rms | T rms | τ_w rms from uniform 96 | Cells | Cell-steps |
|---|---|---|---|---|---|---|---|
| Uniform 96 | +0.70% | 318 | 0.51% | 0.37 K | – | 39,936 | 3.09e9 |
| Velocity jump 2% (tuned) | +0.36% | 316 | 0.47% | 0.39 K | 0.47% | 17,664 | 1.34e9 |
| Richardson 1e-5 | +0.51% | 317 | 0.50% | 0.37 K | 0.09% | 28,416 | 2.20e9 |
| Richardson 2e-5 | +0.47% | 317 | 0.49% | 0.38 K | 0.12% | 24,576 | 1.90e9 |
| **Richardson 4e-5** | +0.39% | 316 | 0.49% | 0.37 K | 0.18% | 20,928 | 1.60e9 |
| Richardson 8e-5 | +1.85% | 292 | 0.88% | 0.65 K | 0.97% | 13,248 | 1.04e9 |

| Hakkinen 32 + 2 | Separation | Reattachment | C_f ahead | τ_w rms from uniform 128 | Cells | Cell-steps |
|---|---|---|---|---|---|---|
| Uniform 128 | 37.73 mm | 58.12 mm | −3.07% | – | 40,960 | 2.84e9 |
| p + velocity jump 3% (tuned) | 37.72 | 58.12 | −3.03% | 0.23% | 29,440 | 1.98e9 |
| Richardson 1e-5 | 37.72 | 58.12 | −3.07% | 0.18% | 37,312 | 2.54e9 |
| Richardson 2e-5 | 37.75 | 58.12 | −3.03% | 0.17% | 35,584 | 2.42e9 |
| **Richardson 4e-5** | 37.74 | 58.12 | −3.06% | 0.21% | 34,240 | 2.32e9 |
| Richardson 8e-5 | 37.72 | 58.10 | −3.03% | 0.15% | 29,440 | 1.99e9 |

τ_w rms is over 5–97% of the wall length, relative to the uniform run's rms; §21's Hakkinen figures (0.46% for the
jump sensor) used another measure.

- **Accuracy:** up to 4e-5 every value is the uniform mesh's. At 8e-5 Hakkinen still is, with the tuned
  sensor's cells, but the plate leaves part of its layer coarse and loses its wall shear and heat flux.
- **Cost:** at 4e-5, 19% (plate) and 17% (Hakkinen) more cell-steps than the tuned sensors, plus the sensor's
  own 10%. The plate's extra cells are mostly outside its layer.
- **Settling:** the plate's mesh changed at 157 of 7,700 regrids at 4e-5 (tuned jump: 10; Löhner at refine 0.3:
  4,053), Hakkinen's at 1,159 of 6,900 (484; 1,610).
- **The tolerance was chosen on these two cases**; the six others follow.

### The other stress cases (tolerance 4e-5, no gate)

Laptop, shared memory, several runs side by side: compare cell-steps, not wall times (`study/richardson/cases`).
"Tuned" is each example's own jump sensor.

| Case | Sensor | Accuracy | Cells at end | Cell-steps |
|---|---|---|---|---|
| Shock tunnel, 16 + 3 | tuned (p 5%) | L1(ρ) in the tube 0.330% | 16,704 | 1.73e8 |
| | Richardson | 0.285% (uniform 128: 0.283%) | 158,976 | 6.28e8 |
| | Richardson, 1.6e-4 | 0.285% | 130,560 | 4.18e8 |
| Detonation, 64 + 2 | tuned (p 10%) | smooth ρ 0.203% | 20,416 | 1.45e8 |
| | Richardson | 0.224% (uniform 256: 0.224%) | 31,744 | 2.24e8 |
| Double Mach, 48 + 2 | tuned (ρ 5%) | L1(ρ) 0.78% from uniform 384 | 45,120 | 5.32e7 |
| | Richardson | 0.81% | 84,096 | 8.26e7 |
| EAST, + 2 | tuned (p 3%) | T_v 1.03%, p 0.29% from uniform 4 | 18,240 | 1.34e8 |
| | Richardson | 0.03%, 0.01% | 29,568 (uniform 30,720) | 2.54e8 |
| Scramjet inlet, 16 + 2 | tuned (p 10%) | L1(p) 1.42% | 20,032 | 1.71e8 |
| | Richardson | 1.47% (uniform 64: 1.47%) | 28,864 | 2.28e8 |
| Lehr's sphere, 32 + 2 | tuned (ρ 10%) | standoff 0.284 R; shape 7.2% rms | 19,136 | 3.26e8 |
| | Richardson | 0.285 R; 7.3% (uniform 128: 0.287 R; 7.5%) | 20,864 | 3.48e8 |
| Lehr's sphere, 32 + 3 | tuned (ρ 10%) | 0.222 R; 1.59% | 45,824 | 1.62e9 |
| | Richardson | 0.224 R; 1.49% | 62,720 | 2.15e9 |

The tolerance carries over: every run is close to the uniform mesh of its finest cells, where there is one
(double Mach: 0.81% against uniform 192's 0.72%). But it costs 7–263% more cell-steps than the tuned sensors, and only EAST, by refining nearly the whole nozzle, and the tunnel gain accuracy. In the tunnel the
extra cells are in the nearly uniform gas behind the shock, where weak acoustic ripples give tau of about 1e-4.

### A gated hybrid with Löhner (`richardson.gate`)

**Switching at shocks does not help.** The idea was to leave shocks to Löhner and smooth flow to Richardson, by
Löhner's E (`study/richardson/hybrid`, both values in every cell of finished runs). Either sensor refines a shock, and
51–98% of the cells with tau above the tolerance have E < 0.1, depending on the case (over 90% have E < 0.4 on the
plate and Hakkinen), so the switch changes almost nothing.

**The gate:** the estimate counts only where density, pressure or velocity jumps by more than `gate` between
neighbouring cells (a leaf may coarsen below half of it). Off by default (`gate = 0`). It was run as
`sensor = "lohner+richardson"`, `gate = 0.02`, against a plain jump sensor on the same variables and thresholds
(2%, 1%), both untuned (`study/richardson/gate`):

| Case | Sensor | Accuracy | Cells at end | Cell-steps |
|---|---|---|---|---|
| Shock tunnel | gated | L1(ρ) 0.289% | 43,968 | 3.01e8 |
| | plain 2% jump | 0.288% | 44,544 | 3.05e8 |
| EAST | gated | T_v 0.04%, p 0.03% | 29,184 | 2.49e8 |
| | plain 2% jump | 0.01%, 0.01% | 29,376 | 2.50e8 |
| Flat plate | gated | τ_w +0.31%; u 0.49% rms | 20,544 | 1.56e9 |
| | plain 2% jump | +0.44%; 0.49% | 27,072 | 2.05e9 |
| Hakkinen | gated | 37.72, 58.13 mm | 30,400 | 2.07e9 |
| | plain 2% jump | 37.76, 58.13 mm | 32,320 | 2.21e9 |

- **Against no gate:** 52% fewer cell-steps on the tunnel, 11% on Hakkinen, 2–3% on the plate and EAST, at the same
  accuracy.
- **Against the plain jump:** 24% fewer on the plate, 6% on Hakkinen, about 1% or less on the tunnel and EAST. The
  evaluation costs about 7% per step (one thread; Löhner about 1%), so only the plate gains.
- **Against the tuned sensors:** 5% (Hakkinen) to 86% (EAST) more cell-steps.
- **The plain 2% jump on density, pressure and velocity** gives the uniform mesh's answer in all four cases without
  tuning, and is the simplest choice where no threshold is known.

### Checks

- `tests/richardson`: the sensor's values inside a run equal tau from separate one-step runs on the plate's 24
  and 48 meshes to 7e-7 (median) and 4e-6 (99%); an adapting run refines the wall.
- Bit for bit against shared memory, in leaves, every variable and the sensor's values: the plate on 1, 2 and 4 ranks,
  and Hakkinen on 3 ranks and restarted on 2 (`tests/richardson`). The forward step on 4 ranks (41 regrids, refining
  and coarsening) and restarted on 2 passed too; that one is not in the test. With the gate, the plate on 4 ranks and Hakkinen on 3,
  restarted on 2, pass as well (`PLATE_RICHARDSON_GATE=0.02`, `SWBLI_RICHARDSON_GATE=0.02`).
- Unit tests: the threshold map, settling under a second-order error with and without the gate, and the settings.
- Without the gate, a short tunnel run is byte-identical to the build before it, with the jump sensors joined to Löhner
  and with Richardson joined to the pressure jump.
- With jump sensors, short runs are byte-identical to the build before.

### Open

- subcycling and steady runs;
- a cheaper evaluation, taking R_h from the step's own first stage instead of evaluating it again: the core
  leaves that rate and the state it belongs to in the cells after a step, so the ~7% could fall to about 2% (an estimate);
- weighting the error by what it does to the wanted result (adjoint-style), which would drop the leading-edge shock.

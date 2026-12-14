# Patch-based (block-structured) AMR for Eilmer 5: research and design

Companion to `EILMER_AMR_PLAN.md`, which designs cell-based (OpenFOAM hexRef8-style) AMR on `UFluidBlock`. This note looks at patch-based AMR instead. It is aimed at Eilmer's `FluidBlock` architecture and its structured-grid users, kept separate from the core code, with GPU acceleration possible later. It is grounded in a read of `~/gdtk` (commit e8d014b5, `src/lmr`) and in the OpenFOAM study in this repo (PLAN.md Phases 0–5).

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

- **Package:** `src/lmr/amr/` (D) and `src/lmr/lua-modules/amr.lua` (prep). Build with `make WITH_AMR=1` (`-version=amr`). Without it, the core compiles exactly as today.
- **Hooks in the core:** about eight call sites of a few lines each, all `version(amr) { if (amr.enabled) ... }`:

| # | Where (`src/lmr`) | What |
|---|---|---|
| H1 | `lua-modules/globalconfig.lua` | Nothing needed. `configOptionsHidden` is a global, so `amr.lua` can register `configOptionsHidden.amr = {enabled=false}` when loaded. Without that, `config.amr = ...` is rejected ("cannot be set in 'config' table"). |
| H2 | `prepsim.lua` | One line: `if config.amr.enabled then amr.prep(...) end`. It writes `config/amr.json`, checks the block sizes, and writes the base-forest file. |
| H3 | `init.d` (after the blocks are built) | `amr.initialize()`: read `amr.json` and build the forest over the base blocks. |
| H4 | `timemarching.d` (top of the loop, **before** `determine_time_step_size()`) | `amr.regrid()` every N steps. It creates and destroys `SFluidBlock`s; updates `globalBlocks`, `localFluidBlocks` and `localFluidBlocksBySize`; and resizes `local_dt_allow`, `local_cfl_max` and the like, which are sized once at loop entry. Doing it before the time-step calculation avoids the Courant jump seen in OpenFOAM (R15). |
| H5 | `timemarching.d`, snapshot write | `amr.writeForest(tindx)`: the leaf list (ids, levels, parents, ranks) per snapshot. Grids are written per snapshot, as for moving grids. |
| H6 | `main.d` command table | `commands["amr-..."]`: post-processing aware of changing blocks (`snapshot2vtk` reads a fixed `nFluidBlocks`). |
| H7 | `newtonkrylovsolver.d` (optional) | Regrid between NK phases for steady runs. |
| H8 | `simcore_gasdynamic_step.d` (only for subcycling) | Let the AMR driver step the levels itself. |

- **No hook needed** for the coarse-fine ghost cells and fluxes. `BoundaryCondition` holds plain lists (`preReconAction`, `postConvFluxAction`, `postDiffFluxAction`), so the package can build its own `GhostCellEffect` and `BoundaryFluxEffect` objects in D and append them. The JSON factory (`make_GCE_from_json`) is not involved.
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

  Start with (b).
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
- **v2: Berger–Oliger subcycling.** Each level steps at its own Δt, with ghost data interpolated in time and fluxes accumulated over the fine substeps. Coarse levels do up to 2^L fewer updates. This needs hook H8, and is fiddly with multistage Runge–Kutta (Chombo and AMReX describe how).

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
   regrid_interval = 10,      -- steps (transient) or NK phases (steady)
   buffer_blocks = 1,
   protect_patches = {"wall"},
   max_blocks = 100000,
   subcycle = false,          -- v2
   balance = {enabled = true, interval = 10, imbalance = 0.2},
}
```

## 8. Staged plan (rough)

| Stage | Scope | Core changes | Effort |
|---|---|---|---|
| A | Offline steady adaptation (`lmr-amr adapt`): forest over the base blocks, curvilinear child grids, sensors, mapped-cell joins, solution transfer. Validate on a wedge and a cone with NK. | none | 4–6 weeks |
| B | In-loop transient AMR with one global Δt: hooks H1–H6, runtime block creation and destruction, coarse-fine prolongation/restriction, refluxing. Shared memory first. | about 8 hooks, `version(amr)` | 6–8 weeks |
| C | MPI: rank map, block migration (serialised block state), Morton balancing | none beyond B | 4–6 weeks |
| D | Steady NK regrid in the loop (H7), Sedov and forward-step validation against the OpenFOAM results in this repo | 1 hook | 2–3 weeks |
| E | Subcycling (H8), and a GPU spike with chicken-style fixed blocks | 1 hook | open |

Validation reuses this repo's cases:
- `cases/wedgeMach5AMR` (oblique-shock theory);
- `cases/forwardStepMach3AMR` (uniform references at 80/160/320 per unit);
- `cases/sedovBlast3DAMR` (the exact solution, uniform 32³/64³/128³ references).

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

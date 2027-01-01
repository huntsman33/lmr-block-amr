# Adaptive mesh refinement for Eilmer 5 (`lmr`)

Plan to bring OpenFOAM-style cell-based AMR (hexRef8 / `dynamicRefineFvMesh`) to Eilmer 5, in D, for 2D (quadtree) and especially 3D (octree) simulations. It builds on the OpenFOAM AMR study in this repo (`templates/wedgeAMR`, `cases/wedgeMach5AMR/CASE.md`, PLAN.md Phases 0–5). Every design requirement below traces back to something that study measured.

**See also `EILMER_PATCH_AMR.md`:** a block-based (tree of fixed-size structured blocks) alternative, recommended for Eilmer's structured-grid users. It keeps AMR in a separate package behind `version(amr)` hooks.

Source facts about Eilmer are from `~/gdtk` at commit `e8d014b5` (`src/lmr`). Facts about OpenFOAM are from v2606 (`src/dynamicMesh/polyTopoChange/polyTopoChange/hexRef8`, `src/dynamicFvMesh/dynamicRefineFvMesh`).

**Status:** the requirements (§1) still hold, but the cell-based design was not built; the block-based one was. The OpenFOAM study's files
(`cases/`, `templates/`, `PLAN.md`) are not in this repository.

---

## 1. What the OpenFOAM study established

The test was Mach 5 inviscid flow over a 15° ramp: a 40-cell-high base mesh with 2 or 3 refinement levels, compared against uniform meshes as fine as the finest AMR cells. All runs used 4 MPI ranks, one at a time on an idle machine.

| Finding | Evidence | Requirement for Eilmer |
|---|---|---|
| AMR reproduces the fine uniform answer | amr2 matches uniform160 (β −0.048°, p₂ +0.03%); amr3 matches uniform320 (β −0.030°, p₂ +0.01%). The base mesh alone fails (β +0.48°, p₂ +1.4%) | **R1.** Acceptance test: AMR at L levels matches the uniform mesh at Δx₀/2^L to within the measurement noise (±0.05° in β, ±0.05% in plateaus) |
| Big savings in cells and work | 4.4× fewer cells than uniform at 2 levels, 5.4× at 3 levels; cell-steps (cells summed over all time steps) fall by about the same factors | **R2.** Report cells, cell-steps and wall time for every validation run |
| **Adaptation frequency dominates the cost** | With adaptation every step, the mesh changed on 98% of steps and amr2 took 466 s, barely faster than uniform (543 s). Adapting every 5, 10 and 20 steps gave 210, 153 and 139 s, with the same accuracy | **R3.** Adaptation must be cheap and infrequent. Default interval 10, with the rule *interval × CFL ≲ 2 finest cells*. Time the adaptation separately from the flow solve |
| **No load balancing means poor parallel scaling** | v2606 cannot rebalance a refining mesh. amr2 ran only 1.3–1.4× faster on 4 ranks than serially | **R4.** Load balancing is a requirement for 3D, not an optional extra |
| **Refining 2D cells through the depth is wasteful** | hexRef8 splits 2×2×2, so a one-cell-deep 2D case also refines through the depth. 82% of amr3's cells were finest-level copies stacked through the depth; quadtree refinement would need about 12k cells instead of 57k | **R5.** Eilmer 2D is truly planar, so refine quads into 4, never extrude. Avoid "thin 3D slab" stand-ins for 2D cases |
| **The indicator must scale with the local cell size** | Scaling by the base size Δx₀ instead of the local Δx refined 1.7× (amr2) and 2.6× (amr3) more cells for the same accuracy. A refined cell's score grows by 2^level, so the shock's tails get refined | **R6.** Indicators are per-cell or per-face jumps (dimensionless, local), never gradients times a fixed length |
| The finest cell sets the time step | AMR runs took as many steps as their uniform equivalents (about 8,000 and 16,100) | **R7.** Remaining gains for transient runs come from local time stepping / subcycling, a later phase. For steady runs, the Newton–Krylov solver already uses local time steps |
| The indicator must exist at the first adaptation; restarts resume counters | Crash at the first mesh update until the indicator was loaded at start-up; the step counter carries over on restart | **R8.** Compute the indicator inside the adaptation call, never from a lagged output field. Restart files carry the refinement state (cell levels and history) |
| Uninitialised data causes floating-point crashes | OpenFOAM's expression `vol()` field left its boundary values uninitialised; a signalling NaN killed a 1 h run | **R9.** After every mapping, check that all mapped cells are finite and physically valid (ρ, p, T > 0). D initialises floats to NaN, so missed initialisation is caught early |
| Fluxes are rebuilt every step | rhoCentralFoam needed no flux mapping (`correctFluxes ... none`) | **R10.** Map only the conserved state. Fluxes, gradients, limiters and the shock detector are recomputed |
| Output and post-processing must handle changing meshes | `reconstructPar` failed; `redistributePar` was needed; an unthrottled output wrote 8,000 time directories (1.6 GB) | **R11.** Write a grid per snapshot (Eilmer already does this for moving grids). Every `lmr` post-processing command must accept a changed grid |
| Benchmark hygiene | Concurrent runs tripled wall times; the same run took 324 s one evening and 434–466 s overnight | **R12.** Benchmarks run sequentially on an idle machine, quoting cell-steps alongside wall time |
| **AMR can lose on feature-rich flows** | Mach 3 forward step (`cases/forwardStepMach3AMR/CASE.md`): about half the domain ended up refined (29% at level 2, 23% at level 1). Base 40 + 2 levels used 84k cells against uniform160's 65k, took 2.8× the wall time, and was slightly less accurate (1.7% vs 1.4% density difference against uniform320). The cheapest AMR variant matched uniform80's accuracy at 3× its time. The finest cell sets the global time step, so AMR saved no steps | **R13.** Expect AMR to pay only where coarse cells cover most of the domain. Log the refined fraction per level, and validate every AMR case against uniform meshes one and two levels coarser, not only the finest. Sub-cycling coarse levels (R7, Phase 9) is the next lever for transient runs |
| **AMR wins clearly in 3D** | Sedov–Taylor blast, one octant (`cases/sedovBlast3DAMR/CASE.md`). Base 32³ + 2 levels with blastAMR balancing: 212k cells against uniform 128³'s 2.1M, 43× fewer cell-steps, 25× faster (171 s against 4,314 s), and at least as accurate (radius +0.12%, spread 0.4% against 2.3%). 3 levels reach 1/256 (16.8M uniform-equivalent) with 956k cells, 3.9× faster than uniform 128³ | Confirms the 3D focus (R5). A coarse hot core also raised the global Δt (1,873 against 3,683 steps), so leaving smooth regions coarse saves steps as well as cells |
| Sensor field matters | The density sensor refined the whole low-density core: 2.8× the cells and 3.7× the wall time | **R14.** Default to a pressure-jump sensor scaled by the local Δx. Offer density and the existing detectors as options |
| Refining just after choosing Δt is unsafe | OpenFOAM chooses Δt before `mesh.update()`, so new fine cells run one step at about 2× maxCo. That made T negative when a strong shock was refined late | **R15.** Regrid at the top of the step, **before** the time step is computed |
| Migration must carry the full state | blastAMR rebuilds boundary conditions from dictionaries on the receiving rank; `gradientEnergy` divided by zero there | **R16.** Move complete cell and boundary state (serialised blocks) and never re-derive it on arrival. Test migration onto ranks that had no boundary faces before |
| Load balancing pays in 3D | Sedov amr2 at 4 ranks: 171 s balanced against 223 s unbalanced; OpenFOAM's own `dynamicRefineFvMesh` 248 s. Post-processing must handle a different block set at each time (`redistributePar -newTimes` failed after balancing) | **R17.** Balance by block count along a space-filling curve; per-snapshot block metadata |

---

## 2. Eilmer 5 facts that shape the design

| Area | What the code does | Consequence |
|---|---|---|
| Block types | `SFluidBlock` (structured, ijk-indexed) and `UFluidBlock` (unstructured). `lmr structured2unstructured` converts a structured setup | AMR applies to **unstructured blocks only**. Structured cases convert first |
| Cell types | `USGCell_type`: triangle, quad, (polygon, disallowed), tetra, wedge, hexahedron, pyramid | v1 refines quads (2D) and hexahedra (3D) only. Other cells are protected, as in OpenFOAM, which refines only hexes |
| **Geometry** | `FluidFVCell.update_2D/3D_geometric_data` dispatches on **vertex count** (2D: 3 or 4; 3D: 4, 5, 6 or 8). `FVInterface` handles 2-vertex edges and 3- or 4-vertex faces only | An OpenFOAM-style coarse cell with hanging vertices (e.g. 12-vertex polyhedra) would break the geometry code. See §3.2 for the design that avoids this |
| Connectivity | Dense data in `FluidCellData` (`coredata.d`): jagged `c2f`, `c2v`, `outsigns`, `cell_cloud_indices`; `FluidFVCell.iface[]` is variable length | A cell can already have any number of faces, so a coarse cell can list split sub-faces |
| Hidden assumptions | e.g. `fluidfvcell.d:1015` `third_face = iface.length - 1; // will be Face.top for structured grid` | These need auditing (Phase 0) |
| Gradients and reconstruction | Least squares over `cell_cloud` (`lsqinterp.d`, `flowgradients.d`) | Works on irregular stencils. Check its accuracy at coarse–fine interfaces |
| Block interfaces | Unstructured blocks connect through `GhostCellMappedCellCopy` (1:1 cell copies, built from `mapped_cells` by `ugrid_partition` (METIS) or `lmr prep-mapped-cells`) | v1 keeps the same level on both sides of a block interface, so faces stay 1:1 and conservative (§3.6) |
| MPI | Blocks are assigned to ranks statically at prep (`mpi.lua`: round-robin or load-balance by cells; `mpimap` file); threads within a rank | Load balancing = **move whole blocks between ranks** (§3.9) |
| Builds | Real (`lmr`) and complex (`lmrZ`, `number = Complex!double`) for the Newton–Krylov Fréchet derivatives | AMR code is either generic in `number` or runs outside the complex paths (it does: adaptation happens between solves) |
| Time marching | `timemarching.d: integrateInTime`, with `gasdynamic_step` function pointers; moving grids write a grid per snapshot (`gridFilename(tindx, blk)`) | The adaptation hook goes between steps in `integrateInTime`. Snapshot I/O reuses the moving-grid path |
| Steady solver | `newtonkrylovsolver.d` | Adaptation fits between Newton–Krylov solves (solve, adapt, map, re-solve) |
| Shock detectors | `shockdetectors.d`: PJ, NNG and KAD; face values in `iface.fs.S`; `diffuse_shock_marker`, `shock_cells_to_faces`; config `compression_tolerance`, `shear_tolerance`, `shock_detector_smoothing` | Reusable as one indicator; see §3.7 for the choice |
| Theory tools | `src/gasdyn/idealgasflow.d`: oblique shock, `beta_cone`/`theta_cone` (Taylor–Maccoll) | Exact references for the wedge and cone validations |
| License | gdtk is GPL-3.0-or-later; OpenFOAM is GPL-3.0-or-later | Translating hexRef8 algorithms is allowed. Translated files must keep the OpenFOAM (OpenCFD) copyright and license notice alongside the gdtk one. Upstreaming is the gdtk maintainers' call |

---

## 3. Design

### 3.1 Approach: cell-based quadtree/octree refinement

Each marked quad splits into 4 and each marked hex into 8, with a 2:1 level balance between neighbours. Unmarked parents of 4 or 8 children can merge back. This is hexRef8's model, and it matches the OpenFOAM experience.

The alternative is block-structured patch AMR (Berger–Colella: refined child blocks over flagged regions). It would suit Eilmer's structured blocks and mapped-cell exchange. But it needs flux correction ("refluxing") at coarse–fine boundaries, and it refines whole rectangles, so it wastes cells along oblique shocks. Revisit it only if structured-block AMR becomes a requirement.

### 3.2 Hanging nodes without touching the geometry code

**Rule: a cell's vertex list is always its 4 (2D) or 8 (3D) corners. On a side whose neighbour is finer, its face list holds the neighbour's sub-faces in place of the single coarse face.**

- **Geometry is unchanged.** Volume, centroid and lengths still come from the corner vertices through the existing `xyplane_quad_cell_properties` and `hex_cell_properties`. Hanging vertices lie on the coarse cell's edges and faces, so they don't change its shape.
- **Faces are unchanged.** Every sub-face is still a 2-vertex edge (2D) or 4-vertex quad (3D), so `FVInterface` geometry needs no changes.
- **Free-stream is preserved exactly.**
  - The vector area of a closed loop doesn't depend on the surface spanning it. So the 4 sub-quads of a split face, with any face-centre point, have vector areas summing exactly to the original face's (`quad_properties` uses ½ d₁×d₂, the loop's vector area). A coarse cell's outward area vectors therefore still sum to zero.
  - In 2D, the two halves of a straight edge sum exactly too, including the axisymmetric per-radian areas, which are linear in y.
  - Phase 0 checks this on a hand-built mesh: uniform flow must give a machine-zero residual.
- **Conservation.** Each sub-face carries one flux, used with opposite signs by the fine cell and the coarse cell, so it holds exactly.
- **2:1 balance.**
  - Refinement levels across a face differ by at most 1 (hexRef8's `consistentRefinement`).
  - In 3D, the same holds across an edge, so a coarse face is split at most once and its sub-faces are proper quads.
  - Unrefinement must not break the balance (hexRef8's `consistentUnrefinement`).
- **Boundaries.** New boundary vertices go at edge and face midpoints, as in hexRef8. On curved walls, the refined surface stays faceted at the base-mesh resolution. Projecting new boundary vertices onto the true surface (Eilmer builds grids from Lua `Path`/`Surface` objects) is a later phase. It matters for blunt-body heat flux.
- **Not refined in v1:**
  - non-quad and non-hex cells (they are protected, along with their buffer);
  - fluid–solid coupled boundaries;
  - shock-fitting or moving grids (the combination is disallowed).

### 3.3 Refinement state

| Data | Purpose | Storage |
|---|---|---|
| `cellLevel[cell]` | Refinement level, 0 = base | In the snapshot, as a field |
| `pointLevel[vertex]` | Level at which a vertex was created; needed for the 2:1 checks and for finding coarsenable "split points" (hexRef8) | In the per-block AMR state file |
| Refinement history | Parent → children tree, so children can be merged back into the original parent (hexRef8 `refinementHistory`) | Per-block AMR state file, written with each snapshot |
| Base grid | Level-0 grid, for restarts and post-processing reference | `lmrsim/grid/` (unchanged) |

### 3.4 Mapping the flow state (conservative)

Only conserved quantities U (mass, momentum, energy, species, turbulence) are mapped. The primitive state is then recovered through the gas model's decode. Everything derived is recomputed (R10): gradients, limiters, the shock detector, wall distances and the Newton–Krylov Jacobian or preconditioner.

- **Refinement:**
  - *First order:* each child takes the parent's U.
  - *Second order:* add the parent's limited gradient applied to the offset of the child centroid from the parent centroid.
  - The second-order version is conservative only if Σ V_child (x_child − x_parent) = 0. That holds exactly when x_parent is the true volume centroid, so set `config.true_centroids = true` for AMR runs, or renormalise the children to the parent's total.
- **Unrefinement:** the parent takes the volume-weighted mean of its children's U. This is exactly conservative. OpenFOAM's `cellMapper` uses equal weights (1/n) instead, which is conservative only when the children have equal volumes; don't copy that.
- **Validity check (R9):** all mapped cells must be finite, with ρ, p, T > 0 and mass fractions within [0, 1]. On failure, fall back to first-order mapping for that parent. Count fallbacks and warn.
- **Check:** total mass, momentum and energy per block are equal before and after adaptation, to round-off. Log the difference every adaptation.

### 3.5 Applying a topology change: rebuild the block

OpenFOAM edits the mesh in place (`polyTopoChange`, about 4,000 lines). Eilmer's dense data structures (`FluidCellData`, `FVInterfaceData`, halo arrays, workspaces) are sized at construction, so the simplest robust route is:

1. Build the new block's `UnstructuredGrid` (vertices, faces, cells) from the old one plus the refine and unrefine sets.
2. Construct a fresh `UFluidBlock` from it through the normal initialisation path.
3. Copy in the mapped conserved state, then decode.
4. Rebuild the ghost-cell mappings (§3.6).

This costs O(N) per adaptation. With an interval of about 10–50 steps it is amortised. Target: under 10% of run time (R3). Measure it in Phase 0, before committing to it. If it is too slow in 3D, the fallback is in-place array growth with cell and face recycling.

### 3.6 Block and MPI interfaces

**v1 rule: cells on the two sides of an inter-block (mapped-cell) boundary always have equal levels.**

- When a cell next to a block boundary is marked, its mapped partner is marked too. The marks are exchanged over MPI and iterated, together with the 2:1 balance, until nothing changes. This is the analogue of OpenFOAM's `syncTools` and the parallel loop in `consistentRefinement`.
- The children of matching parents are created in a geometrically defined order. The new `mapped_cells` entries are then regenerated deterministically by matching child-face centroids, reusing the `prep-mapped-cells` logic.
- Faces stay 1:1 across blocks, so ghost-cell copies remain exact and conservative.
- Test: one block against the same domain split into 2, 4 and 8 blocks, serial and MPI. Results must agree to round-off.
- Later: allow a level difference across block boundaries, using sub-face fluxes exchanged between blocks.

### 3.7 Refinement indicator: Eilmer's shock detector or a custom one?

**Recommendation: make the indicator pluggable and ship two, a density jump (the default) and Eilmer's NNG/KAD detectors. Decide the default from the Phase 4 study.**

| Indicator | Fires on | Continuous? | Suitable for AMR? |
|---|---|---|---|
| **density_jump** (custom): per face \|ρ_R − ρ_L\| / min(ρ_L, ρ_R); per cell, the maximum over its faces | Shocks, contact surfaces, slip lines and shear layers with a density change; weakly on smooth gradients, falling 2× per level | Yes | **Yes, the default.** This is the face-jump form of the sensor validated in OpenFOAM (\|∇ρ\|·Δx/ρ, refine above 0.02, coarsen below 0.01). It is local by construction (R6) |
| **NNG** (Eilmer): HLLC wave-speed factor q − 1, scaled by a tuning parameter | Compressive waves (shocks) only | Yes, in [0, 1] | Yes, for shock-only refinement. Misses contacts and slip lines |
| **KAD** (Eilmer): 1 − 1/(1 + (g·Δp/p_min)²) | Pressure jumps: shocks *and* expansions; not contacts | Yes, in [0, 1) | Yes, but it also refines expansion fans (which may be wanted) and misses contacts |
| **PJ** (Eilmer): binary; compression below `compression_tolerance` and shear below `shear_tolerance` | Shocks without strong shear | **No (0 or 1)** | Poor. Hysteresis between refine and unrefine thresholds needs a continuous value. The shear test suppresses detection in shear layers |
| **lua** (user-defined): per-cell function through Eilmer's Lua hooks | Anything (e.g. a temperature gradient, a species front, a region box) | n/a | Yes, as the escape hatch |

- **Combination:** the per-cell maximum of the selected indicators, each normalised to [0, 1].
- **Why not only the existing detector:**
  - Eilmer's detectors were tuned to *switch flux calculators*, which is a different job.
  - AMR also needs contacts and slip lines (Mach reflection, shock tubes, jets), and the shock-only detectors miss them.
  - AMR needs a continuous value for hysteresis.
  - Reusing NNG/KAD costs almost nothing: they are face functions already in `detect_shock_points`, so the indicator calls the same functions at adaptation time.
- **Decision test (Phase 4):** run the wedge, forward-facing step (slip line from the triple point) and 3D Sod (contact) with each indicator. Compare accuracy against cell-steps. Default to the indicator with the best accuracy per cell-step that never misses a feature the reference solution has.
- **Starting thresholds:** refine above 0.02, coarsen below 0.01, from the OpenFOAM study, with 1 buffer layer.

### 3.8 Controls (Lua configuration)

```lua
config.amr = {
   enabled = true,
   max_level = 2,              -- levels above the base grid
   indicator = {"density_jump"},  -- or {"density_jump", "NNG"}, "lua"
   refine_above = 0.02,
   unrefine_below = 0.01,      -- must be < refine_above (hysteresis)
   buffer_layers = 1,
   interval_steps = 10,        -- transient; keep interval*CFL <~ 2 finest cells
   max_cells = 2.0e6,          -- global cap; stop refining beyond it
   min_cell_size = 0.0,        -- optional absolute floor
   protect_boundaries = {},    -- boundary groups never refined
   steady_cycles = 4,          -- steady mode: solve/adapt cycles
   rebalance_imbalance = 1.2,  -- trigger rebalancing above max/mean load
}
```

### 3.9 Load balancing (requirement R4; essential in 3D)

**Over-decompose and migrate whole blocks.**

- Partition the base grid into many more blocks than ranks (about 8–16 per rank) with `ugrid_partition`.
- After each adaptation, compute each block's load (cells, later weighted by chemistry cost). If max/mean load exceeds `rebalance_imbalance`, reassign blocks to ranks with a greedy largest-first bin packing.
- Move blocks by serialising grid, state and AMR state. The snapshot I/O code already does this; send the bytes over MPI instead of to disk.
- Then rebuild the communication maps (mapped-cell exchange partners).
- Within a rank, schedule blocks to threads dynamically.

Cost: granularity limits balance quality (one block is the smallest unit), but no global repartitioning is needed. ParMETIS repartitioning of the refined grid is the heavier alternative, only if block migration proves too coarse.

**Target** (vs OpenFOAM's 1.3–1.4× on 4 ranks): at least 3× on 4 ranks, and at least 70% parallel efficiency on 16 ranks for a 3D case of about 1–5 million cells.

### 3.10 Time stepping

- **Transient:** a global time step set by the finest cell (R7), with adaptation every `interval_steps`.
- **Later phase:** subcycling (Berger–Oliger: each level steps at its own Δt, with flux correction at level interfaces) or local time stepping. Expected gain: up to 2^L fewer coarse-cell updates.
- **Steady (Newton–Krylov):** the cycle is
  1. converge to a moderate residual drop;
  2. adapt and map;
  3. re-solve, warm-started.

  Repeat for `steady_cycles` cycles or until the indicator's refined set stops changing. The final cycle converges fully.

### 3.11 Snapshots, restarts and post-processing

- Each snapshot writes per-block grids (the moving-grid path), the `cellLevel` field and the AMR state file.
- A restart reads the snapshot's grid and state, not the base grid.
- Audit and fix all commands that read snapshots: `snapshot2vtk`, `probe-flow`, `slice-flow`, `extract-line`, `compute-norms`, `loads2vtk`, `limiter2vtk`, `residual2vtk`, `gradient2vtk`.
- Port `checkShock.py` (shock-angle fit, plateaus, thickness, cost table, plot) to read `lmr extract-line` output, so the same validation and benchmark tables come out of both codes.

### 3.12 Porting map: OpenFOAM C++ to D

Port the algorithms, not the code line by line. OpenFOAM's data model (`polyMesh`, `labelList`, `syncTools`) doesn't map onto Eilmer's.

| OpenFOAM (C++, v2606) | Size | What to port | New D module |
|---|---|---|---|
| `hexRef8::setRefinement` | (in hexRef8.C, 5.9k lines) | Adding points (edge midpoints, face centres, cell centre), splitting faces into 4 and cells into 8, anchor points, sub-face orientation, `pointLevel` and `cellLevel` updates | `lmr/amr/refine3d.d` |
| (none: v2606 has no planar refinement) | n/a | The 2D analogue: quads into 4, edges into 2 | `lmr/amr/refine2d.d` |
| `hexRef8::consistentRefinement`, `consistentSlowRefinement(2)` | | 2:1 balance across faces (and, in 3D, edges), with a parallel sync loop | `lmr/amr/balance.d` |
| `hexRef8::getSplitPoints`, `consistentUnrefinement`, `setUnrefinement` | | Finding coarsenable parents (all children unmarked, at the same level, no finer neighbour that would break 2:1) and merging them | `lmr/amr/unrefine.d` |
| `refinementHistory` | 2.2k lines | Parent–child tree with compaction and I/O | `lmr/amr/history.d` |
| `dynamicRefineFvMesh` | 1.7k lines | Selecting candidates (indicator thresholds, `maxCells`, protected cells), buffer-layer extension, choosing unrefine points, adaptation interval | `lmr/amr/adapt.d` |
| `polyTopoChange` | 4.1k lines | **Not ported.** Replaced by building a fresh grid and block (§3.5) | `lmr/amr/topology.d` |
| `mapFields`, `correctFluxes` | | Conservative mapping of U; no flux mapping | `lmr/amr/mapping.d` |
| `redistributePar`, `reconstructPar` | | **Not needed.** Eilmer writes per-block grids | n/a |
| Indicator (our coded function object) | | density jump, plus wrappers for NNG/KAD, plus the Lua hook | `lmr/amr/indicators.d` |
| Load balancing (absent in v2606) | | Block load metric, bin packing, block migration | `lmr/amr/rebalance.d` |

**Reference oracle:**
- OpenFOAM's `refineHexMesh` utility applies hexRef8 to a chosen cell set. Running it on the same small hex mesh and set gives golden cell, face and point counts, and level fields, for unit tests of `refine3d.d` and `balance.d`.
- Keep a tiny OpenFOAM case in this repo that exports these for the tests.

---

## 4. Phases

Each phase ends with something runnable and a measured result, as in the OpenFOAM work. The effort figures are rough, for one experienced developer.

### Phase 0: Spike and audit (1–2 weeks). No AMR code yet.
1. Build `lmr` and `lmrZ`. Run `examples/lmr/2D/wedge` (steady Newton–Krylov) and `2D/forward-facing-step` (transient) to get baseline times.
2. **Hanging-face proof.** Hand-build two meshes in Python and write them as SU2, then check them as below:
   - a 2D quad mesh with one refined cell;
   - a 3D hex mesh with one refined cell.

   Each coarse neighbour keeps 4 or 8 corner vertices and lists the sub-faces. Checks:
   - the block constructs without errors;
   - uniform flow gives a machine-zero residual (free-stream preservation);
   - a Gaussian density pulse conserves mass to round-off.
3. **Audit** every place that assumes face counts, face ordering or "structured-like" layouts in unstructured blocks: `fluidfvcell.d:1015`, the viscous-gradient stencils, `lsqinterp.d` cloud building, Jacobian stencils and the boundary-condition code. Produce a fix list.
4. **Rebuild cost.** Time how long it takes to construct a `UFluidBlock` and its ghost mappings from an in-memory grid with 1e4, 1e5 and 1e6 cells.

**Exit:** both meshes pass, the audit list is written, and the rebuild costs less than about 2× one flow step per block. Otherwise switch to the in-place design before Phase 1.

### Phase 1: Core 2D refinement, offline (2–3 weeks)
- `refine2d.d`, `balance.d`, `unrefine.d`, `history.d` and `mapping.d`, single block, serial.
- A new command, `lmr adapt --snapshot=N`, reads a snapshot, evaluates the indicator, then refines, coarsens and balances. It writes a new grid, AMR state and mapped flow as a snapshot to restart from.
- Unit tests:
  - 2:1 invariants;
  - refine then unrefine returns the original grid exactly;
  - mass, momentum and energy are conserved through refine and unrefine;
  - free-stream preservation.

### Phase 2: Steady adaptation loop and 2D validation (2 weeks)
- Solve/adapt/re-solve cycles inside the Newton–Krylov run (`steady_cycles`).
- **Validation** (R1, R2), against uniform grids at the finest AMR size:

| Case | Reference | Pass criterion |
|---|---|---|
| Wedge M3, 15° (`examples/lmr/2D/wedge`, Ghia et al. B.2) | Oblique shock: β 32.240°, p₂/p₁ 2.8216, ρ₂/ρ₁ 2.0324, T₂/T₁ 1.3883, M₂ 2.2549 | β within 0.2°; plateaus within 1%; AMR = finest uniform within noise |
| Wedge M5, 15° (same geometry as `cases/wedgeMach5AMR`) | β 24.322°, p₂/p₁ 4.7808, plus the OpenFOAM AMR results (amr2: β −0.048°, p₂ +0.03%) | Same, plus agreement with OpenFOAM to within the noise |
| Sharp cone 20°, M1.5, axisymmetric (`2D/sharp-cone-20-degrees`) | Taylor–Maccoll (`idealgasflow.beta_cone`) | Shock angle within 0.2°; cone-surface pressure within 1% |

### Phase 3: Transient in-loop adaptation in 2D (2–3 weeks)
- An adaptation hook in `integrateInTime` every `interval_steps`.
- Restarts from adapted snapshots.
- Per-snapshot grids, and the post-processing audit fixes (§3.11).
- The `interval_steps` sweep, repeating the OpenFOAM finding (R3).
- **Validation:**
  - Mach 3 forward-facing step (`examples/lmr/2D/forward-facing-step`, Woodward & Colella), compared with `cases/forwardStepMach3` (OpenFOAM, 160 cells per unit length: post-shock p/p∞ 10.40 vs 10.333 theory, pitot 12.055 vs 12.061);
  - the Sod shock tube in 2D, against the exact Riemann solution (shock, contact and fan positions within 1 finest cell).

### Phase 4: Indicator study and decision (1 week)
- Run the indicators in §3.7 on the wedge, forward step and Sod cases, and tabulate accuracy against cell-steps.
- Choose the default and thresholds; record the evidence in the docs.
- Expected result: density_jump alone, or density_jump combined with NNG, because NNG/KAD miss the Sod contact and the forward step's slip line.

### Phase 5: 3D hexahedral refinement (3–4 weeks)
- `refine3d.d`: the full hexRef8 port (8 children; 12 edge points, 6 face points and 1 centre point per cell; sub-faces), with edge-aware 2:1 balance in `balance.d` and 3D unrefinement.
- Golden tests against OpenFOAM's `refineHexMesh` on small meshes.
- **Validation:**

| Case | Reference | Notes |
|---|---|---|
| 3D Sod (`examples/lmr/3D/sod-shock-tube`) | Exact Riemann solution | Refinement must follow a plane wave front evenly in all directions |
| Sharp cone 20° at zero incidence, full 3D | Taylor–Maccoll, and the Phase 2 axisymmetric AMR run | The main 3D accuracy test |
| Wedge M5 as a 3D extrusion (a few cells deep, symmetry sides) | Oblique-shock theory, Phase 2 | Checks that 3D gives the 2D answer. The OpenFOAM study showed thin-slab 3D is not an efficient way to *run* 2D cases (R5); here it is only a check |
| Sphere bow shock, Mach 5–8 (cf. `2D/sphere-*` examples) | Billig's shock-standoff correlation; the 2D axisymmetric run | Curved shock; tests the faceting of curved boundaries |

### Phase 6: Multi-block and MPI (2–3 weeks)
- Mark exchange and level matching at mapped-cell boundaries; deterministic regeneration of mapped cells (§3.6).
- Tests: 1 block, then 2, 4 and 8 blocks, serial and MPI. Results must match to round-off.

### Phase 7: Load balancing (2–3 weeks)
- Block load metric, bin packing, block migration over MPI, rebuilt exchange maps (§3.9).
- **Scaling study:** 3D cone or sphere at 1–5 million cells on 1, 2, 4, 8 and 16 ranks. Compare no AMR, AMR without rebalancing, and AMR with rebalancing.
- Target: at least 70% efficiency on 16 ranks; at least 3× on 4 ranks.

### Phase 8: Performance and robustness (2 weeks)
- Profile adaptation cost (target under 10% of run time). Tune `interval_steps` and buffer layers for 3D.
- Check the complex-number build and that Newton–Krylov warm starts work after adaptation.
- Memory high-water marks during rebuild.
- Long-run stability: hours of transient running with no drift in conserved totals.

### Phase 9 (optional): Extensions
- Subcycling or local time stepping for transient runs (R7).
- Projecting new boundary vertices onto the true geometry.
- Refining prisms and tetrahedra (boundary-layer meshes).
- Anisotropic refinement (shock-aligned).
- AMR on structured blocks without conversion.
- Fluid–solid coupled boundaries.

### Phase 10: Documentation and upstreaming
- A user guide section, with the config reference, the indicator choice and the pitfalls from §1.
- Example cases: wedge, cone, forward step, sphere.
- Discuss upstreaming with the gdtk maintainers early (before Phase 5) to agree module layout, licensing headers and code-review expectations.

Total: about 20–28 weeks for Phases 0–8.

---

## 5. Risks

| Risk | Mitigation |
|---|---|
| Hidden assumptions about face counts or ordering in unstructured-block code | Phase 0 audit and the hanging-face proof meshes before any AMR code |
| Rebuilding a block per adaptation is too slow in 3D | Measured in Phase 0. Fallbacks: a longer interval, then in-place growth with recycling |
| Accuracy of least-squares reconstruction at coarse–fine interfaces | Order-of-accuracy check with the manufactured-solutions examples (`examples/lmr/*/manufactured-solutions`) on AMR meshes |
| Viscous and heat-flux accuracy at level changes in boundary layers | Laminar flat-plate example on AMR meshes; protect wall layers if needed |
| Mapped-cell regeneration bugs in parallel | Results must be identical whatever the block count (Phase 6) |
| Complex-number build or Newton–Krylov interactions | AMR runs between solves; the Jacobian and preconditioner are rebuilt after each adaptation |
| Indicator mis-tuned for reacting or viscous flows | Pluggable indicators and the Lua hook; the Phase 4 study |
| Scope creep (subcycling, tets) | Kept in Phase 9, after the core is validated |
| Upstream acceptance | Early engagement (Phase 10 discussion moved before Phase 5) |

---

## 6. Open decisions

1. **Upstream to gdtk or a private fork?** This affects code style, review cadence and licence headers from day one.
2. **Steady first or transient first?** The plan does steady first (Phases 1–2), because offline `lmr adapt` exercises all the core code without touching the time loop. If transient hypersonic work is the priority, swap Phases 2 and 3.
3. **Default indicator:** decided by the Phase 4 study. Expected: density_jump, optionally combined with NNG.
4. **Structured blocks:** require `lmr structured2unstructured` (v1), or invest in patch-based AMR later (Phase 9)?

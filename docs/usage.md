# Using lmr-block-amr

For installing it and a first run, see the [README](../README.md).
Stage and hook numbers (H1–H17) refer to the design record, [EILMER_PATCH_AMR.md](../EILMER_PATCH_AMR.md).

- [Turning it on](#turning-it-on)
- [Sensors](#sensors)
- [Checking convergence](#checking-convergence)
- [Transient runs](#transient-runs)
- [MPI](#mpi)
- [Subcycling](#subcycling)
- [Run blocks](#run-blocks)
- [Steady runs](#steady-runs)
- [History points and surface loads](#history-points-and-surface-loads)
- [What refinement does](#what-refinement-does)

## Turning it on

In the job file given to `lmr prep-sim` (and in the grid script, for curved-boundary snapping):

```lua
require 'amr'
config.amr = {enabled=true, max_level=2, block_size={8, 8}, f_refine=0.1, f_coarsen=0.05, buffer_blocks=1}
```

**In smooth flow, keep `f_coarsen` well below half of `f_refine`** (a quarter, say): the jump between cells halves when they are
refined, so a leaf just above `f_refine` would otherwise be coarsened at the next regrid and refined again at the one after. On the 3D sphere
that made the stagnation pressure oscillate by 1–4%.

## Sensors

**Which one?**
- **You know the flow's features:** a jump sensor on the right variable, tuned, is the cheapest.
- **You have no threshold to start from:** a plain 2% jump on all three variables, below.
- **Strong shocks, contacts or flames:** `lohner` at its defaults.

The choices (`sensor`, one or several joined by `+`; a cell takes the largest):

| Sensor | Value in a cell | Thresholds |
|---|---|---|
| `pressure_jump` (default), `density_jump` | the largest relative jump to a face neighbour, \|Δq\| / min(q) | `f_refine`, `f_coarsen` |
| `velocity_jump` | \|ΔV\| over the mean of speed plus sound speed (shear layers) | `f_refine`, `f_coarsen` |
| `lohner` | Löhner's error estimator, 0 to 1: second differences over filtered first differences, along each index direction, largest over its variables | `lohner.refine`, `lohner.coarsen` (0.8, 0.2) |
| `richardson` | Richardson's estimate of the local truncation error: the solver's residual on the mesh and on every second grid line, compared | `richardson.tolerance` (4e-5), `richardson.coarsen` (0.5), `richardson.gate` (0: off) |

```lua
config.amr = {..., sensor = "lohner", lohner = {variables = {"rho", "p", "tv"}, refine = 0.8, coarsen = 0.2, filter = 0.01}}
```

Löhner's estimator is normalised, so its thresholds carry from case to case: it is near 1 at a sharp
discontinuity, and in smooth flow it falls as the cells shrink, so smooth regions refine until they are
resolved and then stop. Its variables are `rho`, `p`, `T`, `vel` (each component) and `tv` (the first
modal temperature of a multi-temperature gas). At its default thresholds, with no tuning, it gives the
hand-tuned jump sensors' results on five of the eight stress cases (double Mach, shock tunnel reservoir
and nozzle, detonation, scramjet inlet, Lehr's sphere) with up to 17% fewer cell-steps, and on the EAST
nozzle, with `tv` among its variables, it beats the pressure jump at 3% (vibrational temperature 0.84%
from uniform 4 against 1.04%). It does not refine what is smooth on the coarse mesh: expansion fans, a
nozzle throat on density and pressure, boundary layers (the flat plate never refines). Weak shocks smeared
over several cells score 0.3–0.4: Hakkinen's interaction needs `refine = 0.3`, and then matches the tuned
jump sensor with 18% fewer cell-steps ([EILMER_PATCH_AMR.md](../EILMER_PATCH_AMR.md) §21). Combined with a jump sensor, each keeps its own
thresholds. `lmr-amr adapt` (offline) takes the jump sensors only.

The Richardson sensor measures the error itself, viscous terms included, so it sees the wall layers and weak
shocks that Löhner misses. At one tolerance (4e-5) it reproduces the uniform mesh of the finest cells on
all eight stress cases. It also refines errors that don't affect the wanted result: it takes 7–90% more
cell-steps than the tuned jump sensors (3.6 times as many on the shock tunnel), and 5–20% more time per step. With
`richardson.gate = 0.02` it counts only where density, pressure or velocity changes by more than 2% between
neighbouring cells, which halves the tunnel's cell-steps and loses no accuracy. Prefer a jump sensor where a good
threshold is known. Where none is, a plain 2% jump on all three (`sensor =
"density_jump+pressure_jump+velocity_jump"`, `f_refine = 0.02`, `f_coarsen = 0.01`) gave the uniform mesh's answer in
the four cases tried, for about the same work as the gated sensor except on the flat plate (24% less with the gate). It runs in transient runs only, without subcycling, with a `block_size` of 8 or
more, in shared memory or under MPI with bit-identical results ([EILMER_PATCH_AMR.md](../EILMER_PATCH_AMR.md) §22).

## Checking convergence

[examples/richardson.py](../examples/richardson.py) gives the observed order of
accuracy, the Richardson-extrapolated value and the grid convergence index (GCI) from three meshes,
for a scalar (`--values F1 F2 F3`) or for fields of three runs, averaged onto the coarsest run's cells:

```
python3 examples/richardson.py uniform-96 uniform-48 uniform-24 --var T --var p   # finest first
python3 examples/richardson.py --values 318 518 953                               # e.g. a wall heat flux
```

It says when the meshes are not yet in the asymptotic range, where the extrapolation means nothing.
It needs scipy.

## Transient runs

Nothing else is needed: `lmr run` regrids every `regrid_interval`
steps (default 10). Each snapshot keeps its own
blocks. `lmr` built with `WITH_AMR=1` reads every snapshot with its own blocks, so the usual commands work on the run directly: `lmr snapshot2vtk -a`
gives a ParaView time series in which the mesh changes from frame to frame, and
`extract-line`, `probe-flow`, `slice-flow` and `compute-norms` read adapted
snapshots too. Run them from the case directory (the one holding `lmrsim/`).

```
lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua && lmr run
lmr snapshot2vtk -a                  # lmrsim/vtk/fluid.pvd: every snapshot, each with its own blocks
lmr-amr vtk                          # or: lmrsim/vtk-amr/amr.pvd, from lmr-amr alone, with each block's level
lmr-amr snapshot --snapshot=40 --out=t4/lmrsim   # one snapshot as a standalone simulation directory
```

`lmr-amr vtk` needs no AMR build of `lmr`: it writes each block as a VTK
structured grid with the fluid variables, the block's AMR level and its id
(colour by `level` to see the mesh), and one `amr.pvd` over all the snapshots
(`--snapshots=all|last|N,M,...`).

`LMR_AMR_VERBOSE=1 lmr run` prints one line per regrid (sensor flags, block
counts, time per phase); `lmrsim/amr/regrid.log` records the block count at
every regrid.

### The initial state

The run refines its first mesh before the first step. Where `initialState` is a Lua function of position, `lmr prep-sim` evaluates it
on the refined cells near its jumps, so a slanted shock starts as sharp as the finest cells, not as a staircase of base cells
(`lmrsim/amr/start/`; prep prints how many leaves it evaluated). Nothing needs setting; `exact_start = false` turns it off.

- **Constant states** need nothing, and elsewhere the state is smooth, so new leaves take it from the cells under them.
- **A state read from an earlier solution** (a `FlowSolution`) is evaluated in the same way, at no better than that
  solution's own resolution.
- **Curved walls** are not snapped for this evaluation: the places differ from the cells' centres by about 1e-4 of a cell in the test.
- **`max_blocks`** limits it; prep warns if it is reached.
- **Steady runs and `lmr-amr adapt`** don't use it: their start does not stay in the answer.

### Restarting

To continue a run, restart it from a snapshot as usual, e.g. `lmr run -s -1`
(the last one). The snapshot's leaves are rebuilt exactly, so the run carries on
as if it had not stopped. The AMR thresholds (`f_refine`, `f_coarsen`,
`buffer_blocks`, `regrid_interval`, ...) may change between legs, but
`block_size` must not, and `max_level` must not drop below the snapshot's
deepest level. A snapshot with leaf blocks needs in-loop AMR to restart from;
`lmr run` without it says so.

## MPI

Run `lmr-mpi-run` on any number of ranks up to the number of
base blocks: with in-loop AMR, an `mpimap` from prep that does not fit the
number of ranks is replaced by a spread of the base blocks over them,
so no `mpiDistributeBlocks` is needed. From the first regrid the leaves are
spread over all ranks, in forest order, by cost (cells plus coarse-fine work;
`balance = {enabled = false}` spreads them by count). A run may restart on any
number of ranks, or with `lmr run`: the snapshot's leaves are spread over the
ranks of the new run. `lmr-amr adapt` and `lmr-amr snapshot` take `--ranks=N`
to write an `mpimap` for a fixed adapted mesh.

```
mpirun -np 4 lmr-mpi-run
```

## Subcycling

Subcycling (`subcycle = true`, transient runs with an explicit scheme,
in shared memory or under MPI) lets coarse levels take longer steps than fine ones. Every
`cfl_count` steps the runtime picks, for each level, one or two substeps per
step of the level above, so as to do the least work per unit of simulated time;
plain stepping is one of the choices, so subcycling is used only where it pays.
The gain is at most the inverse of the finest level's share of the cell-steps:
on the Mach 3 step it saved 2% of the cell-steps with two levels and 14% with
three, at the same accuracy. With three levels that was 16% of the wall time on
4 MPI ranks and 4% on 20 threads; with two levels, nothing. `regrid_interval` then counts substeps of the
finest level.

## Run blocks

Run blocks (`run_block_size`, transient runs) step complete groups of same-level
leaves as one block: with `block_size={8, 8}`, `run_block_size={16, 16}` runs each
aligned 2×2 group of leaves of one level and base block as a 16×16 block (`{32, 32}`
also allows 4×4 groups). Refinement still works on the leaves, so the cells and
cell-steps do not change; only the cost per cell-step does. Transient runs merge
by default, into blocks of twice `block_size`; steady runs do not. Setting
`run_block_size` to `block_size` turns merging off.

```lua
config.amr = {enabled=true, max_level=2, block_size={8, 8}, run_block_size={8, 8}}  -- one block per leaf
```

Same-level faces that do not match whole (a run block next to two leaves) are joined
by a cell copy of their own (`amr_copy`). On an Azure D8as_v4 (4 cores),
with identical cells and cell-steps and the same validated results:

| Case | 1 rank: µs per cell-step | 4 ranks: wall time |
|---|---|---|
| Forward step, 40 + 2 levels, 8×8 leaves in 16×16 | 2.28 → 1.85 (−19%) | 24.3 → 20.1 s |
| Double Mach, 48 + 2 levels, 8×8 in 16×16 | 2.47 → 2.07 (−16%) | 44.3 → 36.3 s |
| Sedov 3D, 32 + 1 level, 4³ in 8³ | 4.83 → 3.28 (−32%) | 93.1 → 46.4 s |
| Flat plate (viscous), 24 + 2 levels, 8×8 in 16×16 | 4.49 → 3.57 (−21%) | 101.9 → 82.7 s |
| Hakkinen (viscous), 32 + 2 levels, 8×8 in 16×16 | 4.77 → 3.76 (−21%) | |

Inside a run block the coarse-fine prolongation and the regrid's transfer reach across
former leaf edges, so their slopes there are second order; the results differ from
unmerged runs at shocks only, by less than the measured errors.
`LMR_AMR_LEAF_EDGE_SLOPES=1` restores the leaf-edge slopes, and merged runs then equal
unmerged ones bit for bit (`tests/run-blocks`) in inviscid runs. Viscous runs merge as
fully: `amr_copy` joins take their partners' viscous gradients
(`patches/0013`). There they stay within 5e-4 of the range of unmerged runs, because
the core treats a block's boundary faces apart from its interior ones.

## Steady runs

Either adapt in the loop, with `steady_cycles` in
`config.amr`, in one run:

```lua
config.amr = {enabled=true, max_level=2, block_size={8, 8}, steady_cycles=2}
```

or adapt offline, between solves:

```
lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua && lmr run
lmr-amr adapt --out=lmrsim-next && mv lmrsim lmrsim-cycle0 && mv lmrsim-next lmrsim && lmr run
```

In the loop, a cycle regrids once the solution has converged on its mesh (the
stopping criteria); `steady_drop = 1e-4` regrids earlier, once the relative
residual has fallen that much since the last regrid (it saved only a few
steps on the wedge).

The offline cycle is: converge on the base mesh; `lmr-amr adapt` refines and coarsens whole blocks and writes a
new simulation directory; `lmr run` restarts from the transferred solution; repeat.

`lmr-amr help` lists the options. Each one overrides `config.amr`.

For steady runs on fine structured meshes, set `config.epsilon_van_albada = 1.0e-6`. With the default (1e-12), Newton–Krylov can freeze in a limit cycle; see [examples/wedge/README.md](../examples/wedge/README.md).

## History points and surface loads

They work in in-loop runs as in any other `lmr` run (`setHistoryPoint`, `config.write_loads`,
`config.compute_run_time_loads`):
- A history point is a fixed place. After each regrid it moves to the cell whose centre is nearest, and its file carries on; the
  `pos` and `vol` columns show which cell each line came from. Put `require 'amr'` before `setHistoryPoint`, so that the place
  itself is remembered and not just its base cell. A signal can step slightly when its cell changes size.
- Loads files are written per block face, and the blocks differ from one loads time to the next. `loads()` and `force()` in
  [examples/lmrsnap.py](../examples/lmrsnap.py) join them; `history()` reads the history files.
- `tests/history-loads/run.sh` checks all of this in about a minute and a half.

## What refinement does

- **Forest:** 2:1 balance across faces, edges, corners and base-block joins, for any block-connection orientation.
- **Sensor:** pressure jump (or another sensor, above), inside blocks and across block joins, with buffer rings.
- **Child grids:** cubic index-space interpolation. Vertices on curved boundaries are then snapped onto the geometry that built the
  grid, for 2D grids built from a surface (`psurface`) and 3D ones built from a volume (`pvolume`), if the grid script has `require 'amr'`.
  The vertices inside follow smoothly. Imported grids and grid arrays are not snapped.
- **Solution transfer** (`transfer`): limited linear reconstruction on refinement; conservative averaging on coarsening.
  - `"linear"` (the default in 2D) has no slopes across the edges of a block;
  - `"linear-across"` (the default in 3D) has them, from the ghost cells. It matters in smooth flow with small blocks: in a 4³-cell
    leaf half of the cells along each direction lie on an edge. In-loop runs only; `lmr-amr adapt` uses `"linear"` instead;
  - `"inject"` copies the coarse value.
- **Curved 3D blocks, in the loop:** where a coarse face meets four fine ones, its area and centre are taken from the fine faces, so
  every cell stays closed and a uniform stream stays uniform to round-off (`tests/curved-3d`). A regrid scales what it transfers to
  the new cells' volumes: a uniform state stays uniform, and mass is conserved only as far as the volumes of parent and children
  agree (to round-off on straight-sided meshes). `lmr-amr adapt` does not adjust the coarse faces.
- **Joins:**
  - same level: full-face copies;
  - coarse-fine: conservative (`amr_prolong`, `amr_restrict`, `amr_reflux`; `coarsefine.d`), or with `--joins=mapped`, a one-cell copy (`exchange_using_mapped_cells` with the mapping found by search).

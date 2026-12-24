# lmr-block-amr: block-structured AMR for Eilmer 5

Adaptive mesh refinement for [Eilmer 5](https://github.com/gdtk-uq/gdtk) (`lmr`)
as a **tree of fixed-size structured blocks**, in the style of ForestClaw and
Parthenon. Each base block is the root of a quadtree (2D) or octree (3D). A
refined block is replaced by 2^d child blocks of the same cell count, and the
leaves tile the domain, so every leaf is an ordinary `SFluidBlock`.

The package is meant to stay as self-contained as possible, touching the lmr
core only through a few essential hooks. The design is in
[EILMER_PATCH_AMR.md](EILMER_PATCH_AMR.md); §9–§19 give the status of each stage.
[EILMER_AMR_PLAN.md](EILMER_AMR_PLAN.md) holds the requirements, taken from an
OpenFOAM AMR study, and an earlier cell-based design.

![Double Mach reflection with block AMR](docs/img/double-mach-amr.png)

*Double Mach reflection (Mach 10 shock on a 30° wedge) at t = 0.20: base 48 cells per L + 3 levels of 8 × 8-cell leaves. Triple-point angle 9.79° (validate.py). 106,752 cells at the end; 2.41e+08 cell-steps. Commit v0.1.0.*

## What AMR saves

Each validated case against a uniform mesh of its finest cells, both giving the same validated
results (each example's `validate.py`): whole runs on 4 MPI ranks of an Azure D8as_v4, tag v0.1.0
(runs: `docs/figures/fig3-runs.sh`; figure and table: `docs/figures/savings.py`).

![AMR savings against uniform meshes](docs/img/savings.png)

| Case | Uniform reference | Cell-steps, AMR | Fewer cell-steps | Wall time, AMR / uniform | Less wall time |
|---|---|---|---|---|---|
| Sedov blast (3D), 32 + 2 | uniform 128 | 1.5e+08 | 16.5× | 230 / 2351 s | 10.2× |
| Sedov blast (3D), 32 + 1 | uniform 64 | 3.7e+07 | 4.8× | 54 / 182 s | 3.4× |
| Shock tunnel, 16 + 3 | uniform 128 | 1.7e+08 | 8.1× | 143 / 849 s | 5.9× |
| Double Mach, 48 + 3 | uniform 384 | 2.4e+08 | 6.5× | 207 / 932 s | 4.5× |
| Double Mach, 48 + 2 | uniform 192 | 5.3e+07 | 3.8× | 48 / 122 s | 2.5× |
| Detonation, 64 + 2 | uniform 256 | 1.5e+08 | 3.0× | 132 / 303 s | 2.3× |
| EAST nozzle (2T), base + 2 | uniform 4 | 1.3e+08 | 2.9× | 276 / 701 s | 2.5× |
| Scramjet inlet, 16 + 3 | uniform 128 | 9.2e+08 | 2.5× | 689 / 1332 s | 1.9× |
| Lehr's sphere (H2–O2), 32 + 2 | uniform 128 | 3.3e+08 | 1.7× | 2011 / 4103 s | 2.0× |
| Forward step, 40 + 2 | uniform 160 | 1.9e+08 | 1.8× | 148 / 206 s | 1.4× |
| Flat plate (viscous), 24 + 1 | uniform 48 | 2.3e+08 | 1.4× | 152 / 207 s | 1.4× |
| Hakkinen SWBLI (viscous), 32 + 1 | uniform 64 | 2.9e+08 | 1.1× | 214 / 203 s | 0.95× (slower) |

AMR saves wall time wherever it saves well over 1.3× in cell-steps: on these ranks an AMR cell-step
costs a median of about 1.3× a uniform one (1.2× on one rank). Where the features fill much of the
domain it gains little, and Hakkinen's interaction with one level is 5% slower than uniform. Lehr's
sphere saves more wall time than cell-steps: its uniform run is slower per cell-step here (probably the
burning region's work spread unevenly over the ranks; not investigated). The viscous uniform meshes
are split into 16-cell blocks, which balance over 4 ranks (their 32-cell splits did not).

## Status: Stages A–F done

Stage B, all inside `lmr` built with `WITH_AMR=1` (see Requirements):
1. **Conservative coarse-fine joins:** prolongation into fine ghost cells,
   restriction into coarse ghost cells, and refluxing of the coarse face fluxes.
2. **In-loop AMR for transient runs:** every `regrid_interval` steps, at the top
   of the step and before the time step is chosen, blocks are refined and
   coarsened in place (hooks H3–H5).

   A transient run can restart from any snapshot, adapted or not
   (`lmr run -s N`): the leaves are rebuilt from the snapshot's
   `amr-forest.json`, grids and flow files (hook H3c), and the run continues
   as if it had not stopped.

Stage C: **MPI** (`lmr-mpi-run`, hooks H10–H12).
- Coarse-fine joins across ranks: each rank keeps proxies of the remote partners
  of its joins, refreshed by an exchange of its own.
- In-loop AMR under MPI: every rank makes the same leaf choice, the leaves are
  spread over the ranks in forest order at every regrid, and blocks move between
  ranks with their state, exactly. Restart works under MPI too.
- Results are bit-identical to shared memory on 1, 2, 4 and 8 ranks.

Stage D: **steady runs adapt in the loop** (hook H7). With
`config.amr.steady_cycles = N`, one Newton–Krylov run converges on the base
mesh, regrids, converges again, and so on N times, as the offline cycles of
Stage A do but without stopping (each cycle starts like a fresh run: new
reference residuals, the phase's start CFL). The wedge and the sphere give the
offline results to every printed digit, in the same number of steps; restarts
and MPI work (4 ranks: 3× faster than one, since Newton–Krylov runs on one
thread in shared memory).

Stage D also took the transient in-loop AMR to **3D** (the Sedov blast): two
levels on a 32³ base reproduce uniform 128³ with 16.5× fewer cell-steps and
about 9–11× less wall time, and 4 MPI ranks are bit-identical to shared memory.

Stage E: **subcycling** (hook H8). With `config.amr.subcycle = true`,
each level of a transient run steps with its own time step where that saves
work, and stays conservative to round-off. It runs in shared memory and under MPI,
with bit-identical results.

Stage E also has a **GPU spike** ([gpu/](gpu/README.md)), a separate program: the
package's forest and leaf choice on the host, every cell on the device, on the Sedov
blast. In single precision a laptop RTX 3050 Ti runs it 6× faster than the same source on
20 CPU threads; in double precision they are level. All blocks must go in one kernel
launch (one launch per block is 5–144× slower), and small blocks (4³) pay
only with a fast neighbour search on the host, which the forest now has. `lmr` itself does not run on a GPU.

After Stage F: **run blocks** (`config.amr.run_block_size`). Small leaves refine
precisely but cost more per cell-step (more ghost cells and faces per cell).
Complete groups of same-level leaves now run as one larger block (the default in
transient runs since v0.1.0), with the same leaves and the same validated results:
on the Azure D8as_v4, 16–32% less time per cell-step on one rank (21% in viscous
runs), and up to 2× faster on four (Sedov).

Stage A, offline steady adaptation: `lmr-amr adapt` runs between steady Newton–Krylov solves:
1. converge on the base mesh;
2. `lmr-amr adapt` refines and coarsens whole blocks and writes a new simulation directory;
3. `lmr run` restarts from the transferred solution;
4. repeat.

What it does:
- **Forest:** 2:1 balance across faces, edges, corners and base-block joins, for any block-connection orientation.
- **Sensor:** pressure jump (or density jump), inside blocks and across block joins, with buffer rings.
- **Child grids:** cubic index-space interpolation. In 2D, vertices on curved boundaries are snapped onto the geometry that built the grid.
- **Solution transfer:** limited linear reconstruction on refinement; conservative averaging on coarsening.
- **Joins:**
  - same level: full-face copies;
  - coarse-fine: conservative (`amr_prolong`, `amr_restrict`, `amr_reflux`; `coarsefine.d`), or with `--joins=mapped`, Stage A's one-cell copy (`exchange_using_mapped_cells` with the mapping found by search).

**History points and surface loads** work in in-loop runs as in any other `lmr` run (`setHistoryPoint`, `config.write_loads`,
`config.compute_run_time_loads`):
- A history point is a fixed place. After each regrid it moves to the cell whose centre is nearest, and its file carries on; the
  `pos` and `vol` columns show which cell each line came from. Put `require 'amr'` before `setHistoryPoint`, so that the place
  itself is remembered and not just its base cell. A signal can step slightly when its cell changes size.
- Loads files are written per block face, and the blocks differ from one loads time to the next. `loads()` and `force()` in
  [examples/lmrsnap.py](examples/lmrsnap.py) join them; `history()` reads the history files.
- `tests/history-loads/run.sh` checks all of this in about a minute and a half.

Validation: [examples/](examples/), with theory comparisons and cost tables.

| Case | Result |
|---|---|
| Mach 3, 15° wedge | Base 32 + 2 levels with 8×8 blocks reproduces the uniform 128 mesh against oblique-shock theory, using 2.7× fewer cells and 7.2× fewer cell-steps |
| Mach 1.5, 20° cone | Passes Taylor–Maccoll at every resolution; fine meshes do not converge below ~2e-3, with or without AMR (open) |
| Mach 6 sphere (argon) | Base 8 + 2 levels matches uniform 32 at the stagnation point (−0.00% against −0.02%) with conservative joins; Stage A's mapped joins gave −0.40% |
| Mach 3 forward step, transient (in-loop) | Base 40 + 2 levels: density along the OpenFOAM study's lines nearly as close to Eilmer's uniform 320 as uniform 160 (1.74% against 1.55%), with 1.8× fewer cell-steps and 1.2× less wall time; see [examples/forward-step](examples/forward-step/README.md) |
| Sedov blast, 3D, transient (in-loop) | Base 32 + 1 level reproduces uniform 64 with 4.8× fewer cell-steps and 2.9× less wall time; base 32 + 2 levels reproduces uniform 128 with 16.5× fewer cell-steps and about 9–11× less wall time; see [examples/sedov](examples/sedov/README.md) |
| Double Mach reflection, Mach 10, transient | Base 48 + 3 levels is within 0.45% of uniform 384 and matches exact three-shock theory at the triple point, with 6.6× fewer cell-steps and 4.4× less wall time; see [examples/double-mach](examples/double-mach/README.md) |
| Reflected shock tunnel, Mach 3 shock, transient | The incident shock is exact to 0.1%, and the reservoir pressure about 1% from one-dimensional theory, as on uniform 128; 8.1× fewer cell-steps and 4.6× less wall time with 3 levels; see [examples/shock-tunnel](examples/shock-tunnel/README.md) |
| Oblique detonation, one-step reaction | Base 64 + 2 levels matches uniform 256 against the exact solution (0.48% against 0.49% in density), with 3.0× fewer cell-steps and 2.2× less wall time; see [examples/detonation-wave](examples/detonation-wave/README.md) |
| Scramjet inlet, Mach 6, two ramps | Base 16 + 3 levels matches uniform 128 against oblique-shock theory in every region (isolator pressure 0.17% against 0.18%), with 2.5× fewer cell-steps and 1.7× less wall time; see [examples/scramjet-inlet](examples/scramjet-inlet/README.md) |
| Laminar flat plate, Mach 2.9, viscous | Base 24 + 2 levels matches uniform 96 (wall shear within 0.4% of the similarity solution, uniform 0.7%), with 2.3× fewer cell-steps and 1.6× less wall time; the heat flux is not converged on either; see [examples/flat-plate](examples/flat-plate/README.md) |
| Shock / laminar boundary-layer interaction, Mach 2 | Base 32 + 2 levels matches uniform 128 (separation within 0.01 mm) but costs nearly as much (1.4× fewer cell-steps, 1.1× less wall time). On every mesh that resolves the layer the bubble is longer than Hakkinen's measured one: separation is 4–5 mm early; see [examples/hakkinen-swbli](examples/hakkinen-swbli/README.md) |
| EAST shock-tunnel nozzle, two-temperature nitrogen | Vibrational temperatures within 0.026 of the reservoir temperature (rms) of Sharma's measurements with base + 2 levels, as on the uniform mesh 4× finer than the base, with 2.9× fewer cell-steps and 2.5× less wall time; the reservoir pressure is 4% below one-dimensional theory on every mesh; see [examples/east-nozzle](examples/east-nozzle/README.md) |
| Lehr's sphere, Mach 3.55 in hydrogen–oxygen | Base 32 + 2 levels matches uniform 128 with 1.7× fewer cell-steps and 1.3× less wall time, but both put the bow shock too far out; 3 levels put it within 1.6% of the nose radius (rms) of Lehr's photograph. Not converged with the mesh; see [examples/lehr-sphere](examples/lehr-sphere/README.md) |

Limitations:
- Under MPI, coarse-fine joins need a steady (Newton–Krylov) run or a transient
  run with an explicit update scheme (the reflux waits for hook H11, which sits
  in those two).
- Structured base blocks only.
- Curved-boundary snapping is 2D only.
- In-loop runs do not support solid blocks or moving grids.

These remain open.

## Requirements

- A gdtk checkout and an installed `lmr` (`$DGD` set).
- LDC (the D compiler that gdtk uses).
- Python 3, for the validation scripts. The cone needs numpy and `gdtk.ideal_gas_flow`; `examples/richardson.py` needs scipy.
- **The core patches in [patches/](patches/)** applied to gdtk `master` at 65ea885b (2026-12-23), and `lmr` built with the AMR runtime.
  Older versions of the patches, for gdtk e8d014b5, are in tag v0.1.0.

  ```
  cd ~/gdtk && git checkout 65ea885b && for p in /path/to/lmr-block-amr/patches/*.diff; do git apply "$p"; done
  cd src/lmr && make FLAVOUR=fast WITH_AMR=1 AMR_DIR=/path/to/lmr-block-amr install
  ```

  | Patch | What |
  |---|---|
  | `0001-mapped-cell-gradient-guard` | `exchange_convective_gradient_phase2` skips least-squares gradients that structured blocks never allocate; without it, second-order runs with `--joins=mapped` segfault |
  | `0002-amr-build-switch` | `make WITH_AMR=1` adds `-version=amr` and the sources in `$(AMR_DIR)/amr_files.mk` (`AMR_DIR` defaults to `src/lmr/amr`) |
  | `0003-amr-bc-factory-hooks` | the boundary-condition factories build the AMR effects named in the config (hook H9) |
  | `0004-amr-time-loop-hooks` | `timemarching.d`: set up in-loop AMR and restore an adapted snapshot on restart (H3), regrid at the top of the step (H4), write each snapshot's block layout (H5) |
  | `0005-amr-mpi-hooks` | under MPI: refresh the proxies of remote coarse-fine partners after each ghost-cell exchange (H10, `simcore_exchange.d`), and reflux once the remote fine fluxes are in (H11, explicit fixed-grid step) |
  | `0006-amr-post-processing-hook` | `FlowSolution` (`flowsolution.d`) reads an adapted snapshot with its own blocks, so `snapshot2vtk`, `extract-line`, `probe-flow` and the rest work on in-loop runs, run blocks of any size included (H6) |
  | `0007-amr-base-mpimap-hook` | `initLocalBlocks` (`init.d`): with in-loop AMR, a base-block `mpimap` that does not fit the number of MPI ranks gives way to the package's own spread, so runs start and restart on any number of ranks (H12) |
  | `0008-amr-newton-krylov-hooks` | `newtonkrylovsolver.d`: set-up and restart (H3), regrid when a cycle is due and start the new mesh afresh (H7), regrid instead of stopping while cycles remain (H7), each snapshot's block layout and whole-directory snapshot rotation (H5), and the MPI reflux in the residual (H11) |
  | `0009-amr-subcycling-hook` | `timemarching.d`: with subcycling, the AMR driver chooses the coarse time step and steps each level itself (H8) |
  | `0010-amr-history-hooks` | `history.d`: a history point keeps one file while its cell changes with the mesh (H13); `timemarching.d`: no forced garbage collection after each history or loads write in in-loop runs (H14) |
  | `0011-faster-stepping` | not an AMR hook: the makefile takes `OPT` and `MCPU`. (Its other part, skipping a face average that structured blocks overwrite, is in gdtk itself since 9f4ce29.) |
  | `0012-faster-ghost-copies` | not an AMR hook: a full-face copy between same-level blocks remembers whether its neighbour is on the same MPI rank (instead of searching the rank's block list in every exchange, which grows with the square of the number of blocks), and ghost cells encode their conserved quantities only for block marching. Identical results; an AMR cell-step about 10% cheaper on one rank (`EILMER_PATCH_AMR.md` §18) |
  | `0013-amr-copy-exchange-hooks` | `simcore_exchange.d`: after the core exchanges viscous gradients, shock detector values and turbulent viscosity across block joins, the same-level copies of run blocks take them too (H15–H17), so viscous runs merge as fully as inviscid ones |

  For a faster `lmr`, add `OPT=-O3 MCPU=x86-64-v3` to the second command (any processor with AVX2). With the skipped face average this was 1.2–1.4× faster, with identical results (`EILMER_PATCH_AMR.md` §17).

  An `lmr` without `WITH_AMR=1` rejects the conservative joins as an unknown effect type; use `lmr-amr adapt --joins=mapped` with it.

## Build and install

```
make GDTK_SRC=~/gdtk/src install   # lmr-amr to $DGD/bin (INSTALL_DIR), amr.lua to $DGD/lib
make GDTK_SRC=~/gdtk/src test      # unit tests
```

## Use

In the job file given to `lmr prep-sim` (and in the grid script, for curved-boundary snapping):

```lua
require 'amr'
config.amr = {enabled=true, max_level=2, block_size={8, 8}, f_refine=0.1, f_coarsen=0.05, buffer_blocks=1}
```

**Sensors** (`sensor`, one or several joined by `+`; a cell takes the largest):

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
jump sensor with 18% fewer cell-steps (EILMER_PATCH_AMR.md §21). Combined with a jump sensor, each keeps its own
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
more, in shared memory or under MPI with bit-identical results (EILMER_PATCH_AMR.md §22).

**Checking convergence:** [examples/richardson.py](examples/richardson.py) gives the observed order of
accuracy, the Richardson-extrapolated value and the grid convergence index (GCI) from three meshes,
for a scalar (`--values F1 F2 F3`) or for fields of three runs, averaged onto the coarsest run's cells:

```
python3 examples/richardson.py uniform-96 uniform-48 uniform-24 --var T --var p   # finest first
python3 examples/richardson.py --values 318 518 953                               # e.g. a wall heat flux
```

It says when the meshes are not yet in the asymptotic range, where the extrapolation means nothing.
It needs scipy.

For a **transient** run, that is all: `lmr run` regrids every `regrid_interval`
steps (default 10). Each snapshot keeps its own
blocks. `lmr` built with `WITH_AMR=1` reads every snapshot with its own blocks
(hook H6), so the usual commands work on the run directly: `lmr snapshot2vtk -a`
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

To continue a run, restart it from a snapshot as usual, e.g. `lmr run -s -1`
(the last one). The snapshot's leaves are rebuilt exactly, so the run carries on
as if it had not stopped. The AMR thresholds (`f_refine`, `f_coarsen`,
`buffer_blocks`, `regrid_interval`, ...) may change between legs, but
`block_size` must not, and `max_level` must not drop below the snapshot's
deepest level. A snapshot with leaf blocks needs in-loop AMR to restart from;
`lmr run` without it says so.

Under **MPI**, run `lmr-mpi-run` on any number of ranks up to the number of
base blocks: with in-loop AMR, an `mpimap` from prep that does not fit the
number of ranks is replaced by a spread of the base blocks over them (hook H12),
so no `mpiDistributeBlocks` is needed. From the first regrid the leaves are
spread over all ranks, in forest order, by cost (cells plus coarse-fine work;
`balance = {enabled = false}` spreads them by count). A run may restart on any
number of ranks, or with `lmr run`: the snapshot's leaves are spread over the
ranks of the new run. `lmr-amr adapt` and `lmr-amr snapshot` take `--ranks=N`
to write an `mpimap` for a fixed adapted mesh.

```
mpirun -np 4 lmr-mpi-run
```

**Subcycling** (`subcycle = true`, transient runs with an explicit scheme,
in shared memory or under MPI) lets coarse levels take longer steps than fine ones. Every
`cfl_count` steps the runtime picks, for each level, one or two substeps per
step of the level above, so as to do the least work per unit of simulated time;
plain stepping is one of the choices, so subcycling is used only where it pays.
The gain is at most the inverse of the finest level's share of the cell-steps:
on the Mach 3 step it saved 2% of the cell-steps with two levels and 14% with
three, at the same accuracy. With three levels that was 16% of the wall time on
4 MPI ranks and 4% on 20 threads; with two levels, nothing. `regrid_interval` then counts substeps of the
finest level.

**Run blocks** (`run_block_size`, transient runs) step complete groups of same-level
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
by a cell copy of their own (`amr_copy`). On the Azure D8as_v4 (`study/cellstep`),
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
fully: `amr_copy` joins take their partners' viscous gradients through hooks H15–H17
(`patches/0013`). There they stay within 5e-4 of the range of unmerged runs, because
the core treats a block's boundary faces apart from its interior ones.

For a **steady** run, either adapt in the loop, with `steady_cycles` in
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

`lmr-amr help` lists the options. Each one overrides `config.amr`.

For steady runs on fine structured meshes, set `config.epsilon_van_albada = 1.0e-6`. With the default (1e-12), Newton–Krylov can freeze in a limit cycle; see [examples/wedge/README.md](examples/wedge/README.md).

## Layout

| Path | Contents |
|---|---|
| `lmramr.d`, `forest.d`, `gridinterp.d`, `transfer.d`, `simfiles.d` | `lmr-amr` (D) |
| `adapt.d` | the adaptation core shared by `lmr-amr` and `lmr`: leaf choice, child grids, leaf boundary conditions |
| `blocks.d` | run blocks: groups of leaves stepped as one block, their grids, joins and costs |
| `coarsefine.d`, `halo.d`, `regrid.d`, `richardson.d`, `subcycle.d`, `post.d`, `amr_files.mk` | the AMR runtime compiled into `lmr` (`WITH_AMR=1`): conservative coarse-fine joins, their MPI halo, in-loop regrid and restart, the Richardson sensor, subcycling, and post-processing of adapted snapshots |
| `lua/amr.lua` | prep-time module (`config.amr`, curved-boundary data) |
| `examples/` | wedge, cone and sphere (steady), forward step, Sedov blast, double Mach reflection, shock tunnel, oblique detonation, scramjet inlet, flat plate, shock / boundary-layer interaction, two-temperature nozzle and reacting sphere (transient) validation studies |
| `amr_test.d` | unit tests (`make test`) |
| `gpu/` | the GPU spike (Stage E2): a CUDA/OpenMP test program, not part of `lmr` |
| `tests/` | run tests: curved-boundary snapping, history and loads, base blocks of one leaf, run blocks, the Löhner sensor under MPI, the Richardson sensor against separate runs and under MPI |
| `patches/` | changes needed in the gdtk core |

In gdtk itself, this directory would sit at `src/lmr/amr`, and `lua/amr.lua` at `src/lmr/lua-modules/amr.lua`.

## License

GPL-3.0-or-later, the same as gdtk. See [LICENSE](LICENSE).

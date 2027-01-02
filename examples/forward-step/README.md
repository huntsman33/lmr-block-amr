# Forward-facing step, Mach 3: in-loop block AMR (Stage B)

The Woodward & Colella (1984) Mach 3 step, transient: a tunnel 3 long and 1
high with a step 0.2 high at x = 0.6, ideal air (γ = 1.4) entering at Mach 3
into a tunnel already filled with the inflow state. The same flow as the
OpenFOAM AMR study's `cases/forwardStepMach3AMR`. Times are in units of
L/a∞, so t = 1–4 match that study's normalised gas.

The AMR run starts from a base of 40 cells per unit (3 blocks) with two
levels of 8×8 leaves, so the finest cells are 160 per unit. `lmr run` regrids
every 10 steps (`regrid_interval`), before the time step is chosen. The sensor
is the pressure jump, refining above 0.1 and coarsening below 0.05, with one
buffer ring.

![Density and refinement levels at t = 4](../../docs/img/forward-step-amr.png)

*Base 40 + 2 levels at t = 4 (v0.2.1): 39,552 cells. Made by [forward_step.py](../../docs/figures/forward_step.py) from `./run-study.sh amr`.*

```
./run-study.sh all                 # uniform 40, 80, 160, then AMR (study/ by default; STUDY overrides)
./run-study.sh uniform 320         # the reference (about 30 minutes)
./run-study.sh validate --ref=study/uniform-320
```

## Checks (`validate.py`)

There is no exact solution. As in the OpenFOAM study, runs are compared along
three lines at t = 1, 2, 3 and 4:
- into the step at mid step height;
- up the step face;
- along the top wall.

The **density difference** is the mean |ρ − ρ_ref| / mean ρ_ref along each
line, averaged over the lines and times. The reference is Eilmer's own
uniform 320 mesh, and the OpenFOAM uniform 160 run (`rhoCentralFoam`) is a
second comparison. Snapshots of AMR runs are sampled through `lmr-amr snapshot`.

## Results (2026-12-15; wall times measured again on 2026-12-16)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

Shared memory, 20 threads, one run at a time. The wall times of uniform 40 and
320 are the first ones, which ran in Windows' low-power standby and are probably
too high; the others were measured again with the machine kept awake.

| Mesh | Cells at end (peak) | Steps | Cell-steps | Wall | Standoff | ρ diff vs uniform 320 | vs OpenFOAM 160 |
|---|---|---|---|---|---|---|---|
| Uniform 40 | 4,032 | 1,322 | 5.3e6 | (7 s) | 0.2830 | 5.43% | 3.99% |
| Uniform 80 | 16,128 | 2,658 | 4.3e7 | 32 s | 0.2862 | 3.09% | 2.26% |
| Uniform 160 | 64,512 | 5,359 | 3.5e8 | 183 s | 0.2861 | 1.55% | 2.03% |
| **AMR 40 + 2 levels** | **39,552 (43,584)** | 5,288 | **1.9e8** | **153 s** | 0.2865 | **1.74%** | **1.47%** |
| Uniform 320 | 258,048 | 10,847 | 2.8e9 | (1,689 s) | 0.2871 | ref | 2.10% |

- **Accuracy:** AMR, whose finest level is 160 per unit, is nearly as accurate
  as uniform 160 (1.74% against 1.55%). Against OpenFOAM's uniform 160, it is
  closer than Eilmer's own uniform 160.
- **Cost:** AMR needs 1.8× fewer cell-steps than uniform 160, and 1.4× less wall time on 4 ranks (v0.1.0).
  - It takes as many time steps, because the finest cells set the global step.
  - In these runs a cell-step costs 0.81 µs, against 0.53 µs for uniform 160. Regridding takes about 6 s (529 regrids, 4%). The rest, 0.78 µs per cell-step, is 1.5× uniform 160's: the overhead of 8×8 blocks (their ghost cells) and the GC.
- **Refined region at t = 4:** 52% of the domain at level 2 and 34% at level 1.
- **Before the feature-buffer fix** (Stage D2), blocks next to a feature already at the finest level could coarsen, so the mesh flip-flopped: 25,920 cells at the end, 1.4e8 cell-steps, 162 s and 1.77%. The fix keeps those blocks, which costs 1.3× the cell-steps for the same accuracy and (in those first timings) wall time (regrids change less, so they are cheaper).
- **The opposite of OpenFOAM:** on the same flow, OpenFOAM's cell-based AMR
  (`amr2`, 1.73% against its own uniform 320) used 1.4× the cell-steps of its
  uniform 160 and ran 2.8× slower. Its 2D refinement splits cells through the
  depth too; block refinement here is planar.

The standoff is insensitive to the mesh above 80 per unit, as in the OpenFOAM
study. The peak step pressure on the sampled line scatters by ±3% between
meshes (the line runs half a fine cell from the step face, through the corner
region), so it is not a useful measure here.

## Notes

- **Post-processing:** each snapshot has its own blocks. From the case
  directory, `lmr snapshot2vtk -a` (lmr built `WITH_AMR=1`) or `lmr-amr vtk`
  writes a ParaView time series in which the mesh changes from frame to frame;
  `lmr-amr vtk` adds each block's AMR `level`.
  `lmrsim/amr/regrid.log` records the block count at every regrid.
- **`LMR_AMR_VERBOSE=1 lmr run`** prints one line per regrid: flags, buffer,
  balance, refined and coarsened blocks, and the time in each phase.
- **The uniform meshes** are split into blocks of about 32×32
  (`STEP_SPLIT=1`), for thread parallelism. The AMR base keeps one block per
  patch, since the runtime tiles them into leaves.
- **MPI** (Stage C): the base needs at least as many blocks as ranks, so split
  it (`STEP_SPLIT=1`, with `STEP_SPLIT_CELLS=16` for 15 blocks at base 40), then
  `mpirun -np N lmr-mpi-run`. The base blocks are spread over the ranks for
  you (`STEP_NTASKS=N` still writes a matching `mpimap` at prep), the leaves at
  every regrid, and the results are bit-identical to `lmr run`
  (EILMER_PATCH_AMR.md §11). A run may restart on any number of ranks.

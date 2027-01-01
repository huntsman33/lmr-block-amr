# Sedov–Taylor blast in 3D: in-loop block AMR (Stage D2)

A point blast in one octant, transient. Energy E = 1 for the full sphere (E/8 in
the octant) is released at the corner of a unit cube of gas at rest (ρ0 = 1,
p0 = 1e-3, γ = 1.4, gas constant 1e-3, so T0 = 1). It starts as high pressure in
a corner cube of side a = 0.0625, which is 2 cells at 32 per side, the same
physical block on every mesh. The three faces through the corner are slip walls
(symmetry) and the other three are outflow. The spherical shock reaches
R = 0.7827 at t = 0.5. This is the same case as the OpenFOAM AMR study's
`cases/sedovBlast3DAMR`, with the same thresholds, buffer and base.

The AMR runs start from a base of 32 cells per side (one block) with leaves of
4×4×4 cells. `lmr run` regrids every 10 steps on the pressure-jump sensor
(refine above 0.1, coarsen below 0.05, one buffer ring).

```
./run-study.sh all                 # uniform 32 and 64, then AMR with 1 and 2 levels (study/ by default; STUDY overrides)
./run-study.sh uniform 128         # the reference for 2 levels (about 45 minutes)
./run-study.sh validate
```

## Checks (`validate.py`)

The exact solution is `sedov_exact.py` (from the OpenFOAM study). Each run's
last snapshot is sampled along three rays from the corner (OpenFOAM's: the
axis, the face diagonal and the body diagonal, each offset by a fraction of a
cell so that it never runs along cell faces):
- **R err:** the mean error of the shock radius (where p crosses half its peak) over the rays;
- **spread:** max − min of the radius over the rays, a measure of how round the shock stays;
- **L1:** mean |q − q_exact| / mean |q_exact| along the rays for r < 1.2 R, for ρ, p and |u|;
- **peak ρ:** the largest density on the rays (exact: 6);
- **dE:** the change of total energy over the run, relative to E/8.

## Results (2026-12-15; wall times measured again on 2026-12-16)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

Shared memory, 20 threads, one run at a time. Exact R = 0.7827 at t = 0.5. Wall
times are the mean of two runs that agree within 4%, except for 8³ leaves and
uniform 128 (one run each).

| Mesh | Finest per side | Cells at end | Steps | Cell-steps | Wall | R err | Spread | L1 ρ / p / \|u\| | Peak ρ |
|---|---|---|---|---|---|---|---|---|---|
| Uniform 32 | 32 | 32,768 | 451 | 1.5e7 | 17 s | +1.28% | 3.67% | 31.0 / 8.4 / 25.3% | 3.40 |
| Uniform 64 | 64 | 262,144 | 680 | 1.8e8 | 177 s | +1.03% | 1.51% | 21.9 / 4.8 / 17.0% | 4.31 |
| **AMR 32 + 1 level** | 64 | **132,224** | 586 | **3.7e7** | **61 s** | +0.99% | 1.62% | 22.0 / 6.6 / 14.0% | 4.28 |
| **AMR 32 + 2 levels** | 128 | **541,696** | 788 | **1.5e8** | **250 s** | +0.95% | 2.77% | 24.8 / 10.1 / 15.7% | 4.31 |
| AMR 32 + 2 levels, 8³ leaves | 128 | 950,272 | 1,007 | 4.1e8 | 377 s | +0.85% | 3.06% | 23.1 / 8.9 / 15.8% | 4.44 |
| Uniform 128 | 128 | 2,097,152 | 1,174 | 2.5e9 | 2,806 s | +0.83% | 3.12% | 23.4 / 5.2 / 24.5% | 4.47 |

Uniform 128 heats the laptop for 47 minutes and slows down as it goes: 1.9 s per
step early on, 2.4 s on average. At its early speed it would take about 2,200 s.

Every run conserves energy to round-off (|dE| ≤ 1.4e-11 of E/8), including the
regrids and the coarse-fine joins.

- **One level reproduces uniform 64:** the same shock radius, roundness, peak
  and L1 density, with half the cells, 4.8× fewer cell-steps (3.4× less wall time on
  4 ranks, v0.1.0). It takes fewer steps than uniform 64 (586 against 680): the hot core,
  where the sound speed is highest, is left coarse, and it sets the global step.
  The L1 pressure error is higher (6.6% against 4.8%), but that norm is
  dominated by the shock foot, where the exact pressure is p0 = 1e-3 and any
  smearing ahead of R counts in full.
- **Two levels reproduce uniform 128** with a quarter of its cells at the end,
  16.5× fewer cell-steps and 10.2× less wall time on 4 ranks (v0.1.0).
  The shock radius on each ray agrees within 0.3% (axis +2.46% against +2.51%,
  face +0.70% against +0.59%, body −0.31% against −0.61%), and so do the spread
  and the L1 density error; the velocity profile is closer to exact (L1 |u|
  15.7% against 24.5%).
  - **The shock is less round on 1/128 cells than on 1/64** (spread 3.1%
    against 1.5%), with or without AMR. Along the axis, the column of cells
    against both symmetry walls shows wall heating: behind the shock the density
    is low by up to 25% at the same pressure, and the shock runs ahead (+2.5%).
    One cell away from the walls the peak density is 4.2, as good as anywhere.
    Uniform 128 has the same corner (peak 3.25 on the axis against AMR's 3.35),
    so this is lmr's scheme on finer cells, not AMR.
  - The L1 norms are dominated by where the shock sits on each ray, so on
    this case they stop improving past 64 per side; the shock radius, its peak
    and the velocity keep improving.
- **Leaf size:** 4³ leaves need 0.57× the cells and 0.37× the cell-steps of 8³
  leaves for the same accuracy. With 8³ leaves the one-block buffer and the
  coarsening of whole families make the refined shell about twice as thick:
  at t = 0.5 it spans r = 0.5–1.0 for a shock at 0.78.
- **Against OpenFOAM** (`rhoCentralFoam`, cell-based AMR, 4 processes): its
  two-level run ended with 211,569 cells (cell-based refinement wraps the shock
  more tightly than 4³ blocks) in 1.8e8 cell-steps and 171 s, with R err +0.12%,
  spread 0.37%, L1 ρ 13.4% and peak 4.97. Its uniform 64 had R err −1.64%,
  spread 4.4% and L1 ρ 25.5%, so Eilmer's uniform 64 is the better of the two;
  its uniform 128 had spread 2.3% and L1 ρ 14.7%. The two codes' schemes differ
  (Kurganov against AUSMDV), so compare each AMR run with its own
  uniform meshes.

## Notes

- **`config.dt_history`:** `job.lua` sets it beyond the end of the run. lmr's default (1e-3) runs a
  full garbage collection at every history time, even without history cells, and on a heap
  this size each takes up to a second.
- **Wall times first published here** (1,270 s for two levels, 8,449 s for uniform 128) were too
  high, by 3–5×: they included those collections, and the machine was in Windows' low-power
  standby for part of the runs, which slows everything under WSL2. Meshes, steps and
  errors are unaffected.
- **Sensor:** `pressure_jump` is the largest relative pressure jump across a
  face, |Δp| / min(p). It reads higher in smooth flow than OpenFOAM's
  |∇p| Δx / p, so the same thresholds refine a little more.
- **Settings:** `config.dt_max = 1.0`, since lmr's default (1e-3) caps the step
  for most of the run, and `config.flowstate_limits_max_temp = 1e9`, since the
  blast starts at T = 2e5 and lmr's default limit (5e4) marks those cells bad.
- **Variables:** `SEDOV_LEVELS`, `SEDOV_BS` (cells per leaf side),
  `SEDOV_FREFINE`, `SEDOV_FCOARSEN`, `SEDOV_REGRID`, `SEDOV_CFL`, `SEDOV_TEND`,
  `SEDOV_DTPLOT`, `SEDOV_FLUX`; `SEDOV_AMR=0` gives the fixed base mesh. See
  `job.lua`.
- **MPI:** `NP=4 ./run-study.sh amr` splits the base into enough blocks (8 here) and runs
  `mpirun -np 4 lmr-mpi-run`. On that base, two levels to t = 0.15 on 4 ranks
  are bit-identical to shared memory at every snapshot (up to 3,669 blocks), at
  about the same speed as 20 threads (89 s against 82 s).

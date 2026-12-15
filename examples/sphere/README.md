# Sphere, Mach 6 argon: block-AMR validation (Stages A and B)

Axisymmetric Mach 6 flow of ideal argon (p = 10 kPa, T = 300 K) over a sphere of
radius 10 mm, from a CFD course tutorial: a clean, detached bow shock. One
structured block of 3N × 4N cells (`SPHERE_N`). The sphere surface is an arc, so
refined wall vertices are snapped to it (`require 'amr'` in `grid.lua`).

Checks (`validate.py`):
- **Stagnation pressure:** against the exact Rayleigh pitot pressure (533.23 kPa), within 1%.
- **Shock standoff:** along the axis. It is compared with the uniform meshes, and
  with Lobb's correlation Δ/R ≈ 0.78 ρ₁/ρ₂ = 0.211 for information only.

```
./run-study.sh all        # uniform N = 8, 16, 32, then AMR (base N = 8, 8x8 blocks, two cycles)
./run-study.sh validate
SPHERE_BS=8 AMR_TAG=-shock LMR_AMR_ARGS="--f-refine=0.3 --buffer=0" ./run-study.sh amr   # shock-only variant
```

## Starting the steady solver

The domain must start **partly filled** with free stream. `SPHERE_INIT` (default
0.2) gives free-stream p and T moving at that fraction of the free-stream speed.
- On N = 8, a full free-stream fill, 10% and still gas all fail a thermodynamic
  update in a nose cell on the first Newton step; 20% and 50% converge.
- On N = 16 and 32, 50% fails too.
- The fine N = 32 cold start also needs NK's physicality check and line search
  (now on in `job.lua`).

## Stage D: in-loop adaptation (2026-12-15)

`SPHERE_CYCLES=2` at `lmr prep-sim` sets `config.amr.steady_cycles`: one
`lmr run` then converges on the base mesh, adapts, converges, adapts and
converges, as the two offline cycles do. It takes 130 + 28 + 54 NK steps
(offline: 130 + 28 + 55), ends with the same 9,984 cells, and gives the same
result: −0.00% of the Rayleigh pitot pressure, standoff 0.2172 R.

## Stage B: conservative coarse-fine joins (2026-12-15)

`lmr-amr adapt` now writes conservative coarse-fine joins by default
(prolongation, restriction and refluxing; `lmr` built with `WITH_AMR=1`).
Same meshes, same settings:

| Mesh | Cells | NK steps | Cell-steps | Wall | Stagnation p | Standoff | Mass balance |
|---|---|---|---|---|---|---|---|
| Uniform N=32 (Stage A) | 12,288 | 625 | 7.68M | 200 s | −0.02% | 0.2171 R | 6e-14 |
| AMR 8 + 2 levels | 9,984 | 130 + 28 + 55 | 0.73M | 62 s | **−0.00%** | **0.2172 R** | 1.9e-13 |
| AMR 8 + 2 levels, shock only | 4,608 | 130 + 27 + 46 | 0.37M | 25 s | **−0.05%** | **0.2178 R** | 1.4e-13 |

Both AMR runs now match uniform N=32, the acceptance test for Stage B step 1.
The shock-only run's cycle 1 (15 coarse-fine joins) gives −0.02% and 0.2177 R,
against −1.08% and 0.2193 R with Stage A's joins. The mass balance (lmr's net
mass flux through the physical boundaries) is at round-off, as on a uniform
mesh; with Stage A's joins it was 1e-5 to 1e-4.

The base mesh takes 130 NK steps with this lmr build against 104 with Stage A's,
to the same solution: step counts are not comparable across builds.
Stage B runs are in `study/stage-b/sphere`.

## Stage A results (2026-12-15)

| Mesh | Cells | NK steps | Cell-steps | Wall | Stagnation p | Standoff |
|---|---|---|---|---|---|---|
| Uniform N=8 | 768 | 104 | 0.08M | 2 s | −0.10% | 0.2172 R |
| Uniform N=16 | 3,072 | 222 | 0.68M | 14 s | +0.07% | 0.2174 R |
| Uniform N=32* | 12,288 | 625 | 7.68M | 200 s | −0.02% | 0.2171 R |
| AMR 8 + 2 levels (f_refine 0.1, buffer 1) | 9,984 | 104 + 28 + 100 | 1.16M | 98 s | −0.40% | 0.2185 R |
| AMR 8 + 2 levels, shock only (f_refine 0.3, buffer 0) | 4,608 | 104 + 40 + 53 | 0.41M | 21 s | −1.00% | 0.2217 R |

\* With the physicality check and line search; the other runs had them off.

The uniform meshes agree to 0.1% in standoff even at N = 8, but **both AMR
meshes are less accurate than the base mesh**. The cause is Stage A's
coarse-fine joins:
- AMR cycle 1 of the default run refined every block, so it has **no**
  coarse-fine joins. It matches uniform N = 16 exactly (+0.07%, 0.2174 R), so
  snapping, transfer and the block layout are sound.
- Cycle 1 of the shock-only run has 15 coarse-fine joins. It is off by −1.08% in
  stagnation pressure and +0.9% in standoff.

Stage A joins copy one cell into each ghost cell: first order and not
conservative (EILMER_PATCH_AMR.md §3). On the wedge they crossed only supersonic
flow, which carries errors downstream harmlessly. Here they cross the subsonic
stagnation region between the shock and the sphere, where errors feed back.
Conservative coarse-fine treatment (prolongation, restriction and refluxing,
§4.3) is therefore a requirement for blunt bodies, not a refinement.

The sphere also shows a granularity limit. The tutorial domain is little more
than the shock layer: the inflow boundary is 1.4 standoff distances from the
nose. So with 3 × 4 base blocks, one buffer ring takes every block to level 1.

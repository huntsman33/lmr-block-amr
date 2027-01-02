# Sphere in 3D, Mach 6 argon: AMR on curved blocks

The flow of [../sphere](../sphere/README.md) (ideal argon, p = 10 kPa, T = 300 K, radius 10 mm), solved in 3D: it tests refinement of curved
blocks in the loop. The mesh is an octant of 3 × 2N × N × N cells in three blocks, as on a cubed sphere. They meet with rotated index
directions, and nothing in the mesh is symmetric about the flow's axis. Inviscid, run in time from an impulsive start until steady
(the free stream travels 20 radii).

```
./run-study.sh all         # uniform N = 8, 16, 32, then AMR on base N = 8 (4³-cell leaves): about half an hour on 20 threads
./run-study.sh validate
SPHERE_LEVELS=1 SPHERE_TEND=3 ./run-study.sh amr -quick       # half a minute
NP=4 ./run-study.sh amr                                       # under MPI
```

## What is exact

A blunt body in supersonic flow has no exact solution for the whole field. For steady inviscid flow these values are exact, and
`validate.py` checks each one:

- **Stagnation pressure** p₀: Rayleigh's pitot formula, 533.23 kPa.
- **Entropy along the whole wall:** the value behind a normal shock, as the streamline on the wall crossed the shock on the axis. Mean
  and worst error up to 80° from the axis.
- **Total enthalpy** in every cell: the free stream's. Mean error, shock cells included.
- **Symmetry about the axis:** the wall pressure may depend on the angle θ from the axis only. Its rms variation around the axis, over p₀.

Two more compare with the axisymmetric solution of ../sphere on its finest mesh, itself computed (`axisymmetric.dat`):

- **p(θ):** rms difference of the wall pressure, over p₀.
- **Shock standoff** on the axis, over the radius: 0.2171 there. Lighthill's closed solution, which takes the density behind the shock as constant,
  gives 0.191, and Lobb's correlation 0.211.

## Results (2027-01-02)

| Mesh | Cells | Cell-steps | p₀ | Wall entropy, mean (worst) | Total enthalpy | Around the axis | p(θ) | Standoff |
|---|---|---|---|---|---|---|---|---|
| Uniform 8 | 3,072 | 5.1e6 | −0.05% | 1.98% (+8.6%) | 0.200% | 0.33% | 0.70% | 0.2158 |
| Uniform 16 | 24,576 | 7.8e7 | −0.03% | 1.41% (+5.8%) | 0.109% | 0.25% | 0.51% | 0.2171 |
| Uniform 32 | 196,608 | 1.22e9 | −0.03% | 0.87% (+3.5%) | 0.059% | 0.22% | 0.34% | 0.2171 |
| AMR 8 + 1 level | 19,200 | 5.8e7 | −0.03% | 1.41% (+5.8%) | 0.110% | 0.25% | 0.51% | 0.2171 |
| AMR 8 + 2 levels | 134,336 | 7.8e8 | −0.12% | 0.84% (+3.4%) | 0.056% | 0.23% | 0.37% | 0.2170 |
| AMR 8 + 2 levels, refine at 20% | 111,936 | 6.5e8 | −0.11% | 0.76% (+3.1%) | 0.056% | 0.28% | 0.39% | 0.2169 |
| **AMR 8 + 2 levels, refine at 30%** | **83,264** | **4.9e8** | −0.28% | 0.73% (+2.9%) | 0.058% | 0.25% | 0.36% | 0.2170 |

- **AMR gives the uniform mesh of its finest cells:** one level matches uniform 16 in every column; two levels match uniform 32 in all but p₀.
- **The saving is modest here:** 1.35× fewer cell-steps with one level, 1.6× with two, and 2.5× when only the shock and the steep part of the
  wall pressure are refined (30%). The domain is fitted tightly around the shock layer, so a 10% threshold refines most of it.
- **p₀ depends on where the joins are.** It is −0.03% when the cells around the nose are all of one size, −0.12% with a join between
  levels 1 and 2 about 20° from the axis, and −0.28% with one between levels 0 and 1 there. The offset is steady.
- **The error around the axis is the mesh's own:** it sits at the edges and the corner where the three blocks meet, on uniform meshes too, and
  falls slowly as they are refined.
- **Wall times** (laptop, 20 threads, one run each, so to be read loosely): uniform 32 744 s, AMR with 2 levels 462 s; uniform 16 49 s, AMR with 1 level
  46 s. The 20% and 30% runs shared the machine with other work and were not timed.

## Settings that matter

- **`f_coarsen` at a quarter of `f_refine`** (the default here). In smooth flow the jump between cells halves when they are refined, so at half
  the leaves at the nose were refined and coarsened in turn every 60–80 steps, and p₀ rang between −1.6% and +3.7%.
- **`transfer = "linear-across"`** (the package's default in 3D): with `"linear"` the same ringing was six times larger (±3% against ±0.5%).

## Steady solver

The same mesh with Newton–Krylov and one cycle in the loop (base 8 + 1 level) converged to 1e-8 in 81 steps, adapted, and
converged again in 24. Its results are those of uniform 16 (entropy 1.27%, standoff 0.2170), with p₀ −0.26%: its nose stayed at the base
level, with a join about 20° away as above.

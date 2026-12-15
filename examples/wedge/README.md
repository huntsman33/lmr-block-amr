# Structured wedge: block-AMR validation (Stage A)

Mach 3 inviscid flow over a 15° wedge: the geometry and flow of
`examples/lmr/2D/wedge` (Ghia et al. 2010), kept as two structured blocks so
that `lmr-amr` can refine it. Oblique-shock theory: β = 32.240°,
p₂/p₁ = 2.8216, ρ₂/ρ₁ = 2.0324, T₂/T₁ = 1.3883, M₂ = 2.2549.

## Running

Needs `lmr` and, from the repository root, `make install` (which installs `lmr-amr` and `amr.lua`).
AMR leaf size: `WEDGE_BS` (default 8).

```
./run-study.sh all        # uniform N = 32, 64, 128, then AMR (base 32, two adapt cycles)
./run-study.sh validate   # theory comparison and cost for every finished run
```

Runs go in `./study/` (or `$STUDY`), one at a time. `validate.py` samples the
final snapshot with `lmr extract-line`, so it works on any block layout.
Pass criteria (EILMER_AMR_PLAN.md Phase 2): β within 0.2°, plateaus within 1%.

**In-loop adaptation (Stage D):** `WEDGE_CYCLES=2` at `lmr prep-sim` sets
`config.amr.steady_cycles`, and a single `lmr run` then does both adapt cycles
itself: 79 + 53 + 77 NK steps, with the offline result to every printed digit
(EILMER_PATCH_AMR.md §12). `WEDGE_SPLIT=k` at `lmr prep-grid` splits each patch
into k × k base blocks, for MPI (which needs at least as many base blocks as
ranks): `WEDGE_SPLIT=2` gives 8, and `mpirun -np 4 lmrZ-mpi-run` runs the
in-loop case 3× faster than one rank.

## Results (2026-12-15, e8d014b5 plus the mapped-cell gradient guard)

All runs converge to a relative residual of 1e-10. AMR cycles restart from the
solution transferred by `lmr-amr` (warm start).

| Mesh | Final cells | NK steps | Cell-steps | Wall | β error | p₂/p₁ | ρ₂/ρ₁ | T₂/T₁ | M₂ |
|---|---|---|---|---|---|---|---|---|---|
| Uniform 32 | 2,048 | 79 | 0.16M | 3 s | +0.189° | −0.10% | −0.71% | +0.62% | −0.62% |
| Uniform 64 | 8,192 | 140 | 1.15M | 22 s | −0.008° | −0.04% | −0.19% | +0.16% | −0.16% |
| Uniform 128 | 32,768 | 297 | 9.73M | 217 s | −0.044° | −0.00% | −0.04% | +0.04% | −0.04% |
| AMR 32 + 2 levels, 16×16 leaves | 18,176 | 79 + 53 + 87 | 2.10M | 102 s | −0.044° | −0.00% | −0.04% | +0.04% | −0.04% |
| **AMR 32 + 2 levels, 8×8 leaves** | **12,032** | 79 + 54 + 74 | **1.35M** | **73 s** | −0.044° | −0.00% | −0.04% | +0.04% | −0.04% |

All pass. Both AMR runs reproduce uniform 128 to the printed digits (R1).
With 8×8 leaves, AMR uses 2.7× fewer cells, 7.2× fewer cell-steps and 3.0×
less wall time than uniform 128. (The 8×8 row uses the sensor that also sees
across block joins; with the in-block sensor only, the final mesh had 11,264
cells and cost 1.44M cell-steps and 78 s, with the same accuracy. The 16×16
row predates the cross-block sensor.) The 16×16 leaves refine too coarsely: 47% of
the domain ends at the finest level, against 26% with 8×8.

Cycle 2 with 8×8 leaves (in-block sensor) had 176 blocks and 75 coarse-fine
(mapped-cell) joins, and it also coarsened one sibling family.

### Limiter smoothing (`epsilon_van_albada`)

`job.lua` sets `config.epsilon_van_albada = 1.0e-6`. With the default (1e-12),
steady Newton–Krylov froze in a two-step cycle (relative residual 1e-5 to 7e-5,
for 1,500 steps) on fine meshes of many small blocks, whether built by prep or
by `lmr-amr`. Most of the residual sat in one to three cells of the flat
post-shock plateau, where the structured van Albada limiter (`onedinterp.d`)
acts as a hard switch.

Restarting the stalled state with 1e-6, or with the limiter off, converged it
in 5 to 8 steps. A finite-difference Jacobian, tighter linear solves and
`frozen_limiter_for_residual` did not help; the last applies only to
unstructured blocks. The smoothing does not change accuracy: the uniform
results above are identical with 1e-12 and 1e-6.

# Laminar flat plate: viscous in-loop block AMR

A Mach 2.9 laminar boundary layer (604.5 m/s, 2.303 kPa, 108.1 K, wall at 269.5 K), as in gdtk's
`examples/lmr/2D/laminar-flat-plate` (after Poggie et al. 2014). `similarity.dat` holds the
self-similar profile at x = 0.28 m. This tests AMR with viscous fluxes: shear and heat
flux at walls whose blocks are created, reused and removed as the layer grows.

The pressure is uniform through the layer, so the sensor is `velocity_jump`. The base mesh has 24 cells up, stretched away from the wall.

```
./run-study.sh uniform 48 -tr  # 24, 48, 96 cells up
./run-study.sh amr 2 -tr       # base 24 + 2 levels
./run-study.sh validate
```

The runs march in time for 6 plate lengths of free stream; the wall shear then changes by about 0.1% per plate
length. `PLATE_MODE=steady` (Newton–Krylov) falls into a limit cycle on these meshes, with or without AMR.

## Results (2026-12-17; `lmr run`, 20 threads, one run each)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

At x = 0.28 m; similarity solution: τ_w = 6.751 Pa, q_w = 123.9 W/m² into the gas, exponent −0.5.

| Mesh | τ_w (Pa) | Error | q_w (W/m²) | u, rms | T, rms | τ_w ∝ xⁿ, n | Cells at end | Cell-steps | Wall |
|---|---|---|---|---|---|---|---|---|---|
| Uniform 24 | 6.812 | 0.90% | 953 | 2.44% | 2.84 K | −0.493 | 2,496 | 3.7e7 | 55 s |
| Uniform 48 | 6.804 | 0.77% | 518 | 1.05% | 0.85 K | −0.496 | 9,984 | 3.3e8 | 483 s |
| **AMR, 1 level** | 6.778 | 0.39% | 514 | 0.99% | 0.92 K | −0.500 | 7,104 | 2.3e8 | 585 s |
| Uniform 96 | 6.798 | 0.70% | 318 | 0.51% | 0.37 K | −0.499 | 39,936 | 3.1e9 | 4,383 s |
| **AMR, 2 levels** | 6.776 | 0.36% | 316 | 0.47% | 0.39 K | −0.500 | 17,664 | 1.3e9 | 2,691 s |

- **AMR matches the uniform mesh of its finest cells** in shear, heat flux and profiles. Its smaller shear error is not a real
  gain: τ_w√x varies by a few tenths of a percent along the plate in every run.
- **Cost:** with 2 levels, 2.3× fewer cell-steps. With 1 level, 1.4× fewer cell-steps and 1.4× less wall time on 4 ranks (v0.2.1, Azure,
  EPYC 7452; before run blocks it was slower than uniform 48): it still needs 71% of the cells, because the base mesh is already clustered at the wall.
- **The heat flux is not converged on any of these meshes.** It is a small difference (3%) of two large terms, conduction
  and viscous work, and its error halves with the cell size; extrapolating the two finest meshes gives 118 W/m².
- **MPI:** a shorter run (0.3 plate lengths, 2 levels) is bit-identical on 4 ranks and 1.
- **Subcycling** gives no saving here (2,693 s, the same cell-steps).

Wall values are read between the first two cells, not between the wall and the first cell, where `lmr` leaves a small slip on
coarse meshes (see `flat_wall` in `../lmrsnap.py`).

## Run blocks (2026-12-19)

`PLATE_RUNBS=16 ./run-study.sh amr 2 -tr-rb16` runs complete groups of same-level 8×8 leaves as 16×16 blocks
(`EILMER_PATCH_AMR.md` §19). The results are those of the table above: τ_w 6.7764 Pa (0.37%), q_w 315.7 W/m²,
the same cells and cell-steps. On the Azure D8as_v4 a cell-step costs 21% less on one rank, and the run to 0.3 plate
lengths takes 19% less wall time on four.

## Löhner's error estimator (2026-12-24)

At its default thresholds (0.8, 0.2) Löhner never refines the layer, even on density, pressure and
velocity together: across the layer on the base mesh it is at most 0.45, so by its measure 7 cells resolve
the profile, and the run is uniform 24 (q_w 953 W/m²). With `PLATE_LOHNER_REFINE=0.3 PLATE_LOHNER_COARSEN=0.1`
the layer refines, but blocks along its edge keep changing level (4,053 of 7,700 regrids changed the mesh):
the wall shear spikes by up to 166% between columns where they do, and the profiles end twice as far from
the similarity solution as with `velocity_jump` (u 0.89% rms, T 0.90 K), for 31% more cell-steps. Keep the
velocity jump for wall layers. EILMER_PATCH_AMR.md §21.

## Richardson sensor (2026-12-24)

`PLATE_SENSOR=richardson` (`PLATE_RICHARDSON_TOL`, default 4e-5) refines the layer to the finest level and settles.
At 4e-5: τ_w +0.39%, u 0.49% rms and T 0.37 K rms from the similarity solution, 20,928 cells, 1.60e9 cell-steps
(velocity jump: +0.36%, 0.47%, 0.39 K, 17,664 cells, 1.34e9). The extra cells are mostly outside the layer.
At 8e-5 part of the layer stays coarse (τ_w +1.85%). EILMER_PATCH_AMR.md §22.

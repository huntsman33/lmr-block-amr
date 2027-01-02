# Shock / laminar boundary-layer interaction (Hakkinen et al. 1959)

The condition of Hakkinen et al.'s Figure 6b: Mach 2, 6.205 kPa, 164.4 K, and a 3.09° shock generator whose shock
strikes a laminar boundary layer and separates it. The geometry and the digitised measurements (`hakkinen-cf.dat`,
`hakkinen-p.dat`) are those of gdtk's `examples/lmr/2D/flat-plate-hakkinen-swbli`. This tests AMR on shocks, a
boundary layer and a separation bubble together.

The sensor is `pressure_jump+velocity_jump` with a threshold of 3%. The base mesh has 32 cells up, clustered at the plate.

```
./run-study.sh uniform 64      # 32, 64, 128 cells up
./run-study.sh amr 2           # base 32 + 2 levels
./run-study.sh validate
```

The runs march in time for 12 flow lengths (90 mm of free stream each). The bubble settles slowly: on uniform 128 its
separation point moves from 39.6 to 37.7 mm between 5 and 12 flow lengths, and still by 0.1 mm in the last one.

## Results (2026-12-17; `lmr run`, 20 threads, one run each)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

| Mesh | Separation (mm) | Reattachment (mm) | C_f ahead of the bubble | Wall pressure, rms | Cells at end | Cell-steps | Wall |
|---|---|---|---|---|---|---|---|
| **Experiment** | about 43.1 | 55.8 to 58.3 | | | | | |
| Uniform 32 | 46.14 | 51.20 | −44.1% | 5.24% | 2,560 | 3.8e7 | 96 s |
| Uniform 64 | 39.41 | 56.37 | −2.8% | 4.43% | 10,240 | 3.3e8 | 550 s |
| **AMR, 1 level** | 39.43 | 56.36 | −2.8% | 4.43% | 9,280 | 2.9e8 | 629 s |
| Uniform 128 | 37.73 | 58.12 | −3.1% | 4.43% | 40,960 | 2.8e9 | 3,911 s |
| **AMR, 2 levels** | 37.72 | 58.12 | −3.0% | 4.43% | 29,440 | 2.0e9 | 3,560 s |

The errors are against the measurements. The pressure behind the interaction is 1.40 times the free stream's on every
mesh; the experiment gives 1.41 and inviscid theory 1.400.

- **AMR matches the uniform mesh of its finest cells:** separation and reattachment agree within 0.02 mm, and with 2 levels
  the skin friction along the plate differs from uniform 128 by 0.2% rms.
- **The computed bubble is longer than the measured one,** with or without AMR: it separates about 5 mm early, and the skin
  friction behind it recovers too slowly. Refining the mesh and running for longer both lengthen it. The solution is also
  not converged: separation moves 1.7 mm from uniform 64 to 128. The cause of the difference was not tested; the
  calculation is two-dimensional, while the wind-tunnel model has a finite span.
- **AMR hardly pays here.** With 2 levels it takes 1.4× fewer cell-steps; with 1 level, 1.1× fewer, and it is about even
  with uniform 64 in wall time on 4 ranks: 9% faster on an EPYC 7452 (v0.2.1), 5% slower in
  earlier runs on an unrecorded processor (v0.1.0). The boundary layer and the shocks between them need most of the domain refined, and the base mesh is already
  clustered at the plate.
- **Uniform 32 is too coarse** to hold the boundary layer, so it says nothing about the interaction.

## Run blocks (2026-12-19)

`SWBLI_RUNBS=16 ./run-study.sh amr 2 -t12-rb16` runs complete groups of same-level 8×8 leaves as 16×16 blocks
(`EILMER_PATCH_AMR.md` §19). With 2 levels the results are those of the table above: separation at 37.72 mm,
reattachment at 58.12 mm, C_f ahead of the bubble −3.04%, with the same cell-steps. On the Azure D8as_v4 a cell-step
costs 21% less on one rank.

## Löhner's error estimator (2026-12-24)

At its default thresholds (0.8, 0.2) Löhner never refines here, on density, pressure and velocity
together: the shocks raise the pressure by about 1.2 each and are spread over 3–4 cells of the base mesh, so
the filter holds the estimator to 0.28–0.42, and the run is uniform 32. With
`SWBLI_SENSOR=lohner SWBLI_LOHNER_VARS=rho,p,vel SWBLI_LOHNER_REFINE=0.3 SWBLI_LOHNER_COARSEN=0.1` it gives
the tuned jump sensor's result: separation 37.74 mm, reattachment 58.21 mm, C_f ahead of the bubble −2.94%,
wall shear 1.0% rms from uniform 128 (0.5% for the jump sensor), with 24,256 cells against 29,440 and
1.63e9 cell-steps against 1.98e9. EILMER_PATCH_AMR.md §21.

## Richardson sensor (2026-12-24)

`SWBLI_SENSOR=richardson` (`SWBLI_RICHARDSON_TOL`, default 4e-5) gives separation at 37.74 mm, reattachment at
58.12 mm and C_f ahead −3.06%, as uniform 128 does (37.73, 58.12, −3.07%), with 34,240 cells and 2.32e9 cell-steps
(tuned jump sensor: 29,440 cells, 1.98e9). EILMER_PATCH_AMR.md §22.

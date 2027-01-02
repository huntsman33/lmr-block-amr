# Double Mach reflection: in-loop block AMR

Woodward & Colella's (1984) problem: a Mach 10 shock in ideal air (γ = 1.4) meets
a 30° wedge, here the bottom of a rectangle 3.17 × 1 from x = 1/6 on, with the
shock at 60° to it. The shock's exact motion is imposed along the top
(`top-bc.lua`). At t = 0.2 (in units of L/a ahead of the shock), a Mach stem, a
reflected shock and a slipstream meet at the triple point, and a jet runs along the wall.

The AMR base has 48 cells per unit. The sensor is `density_jump`: across the
slipstream the pressure is continuous.

```
./run-study.sh uniform 96      # 48, 96, 192, 384 cells per unit
./run-study.sh amr 3           # base 48 + 3 levels: finest 384 per unit
./run-study.sh validate
```

## Checks (`validate.py`)

- **Behind the incident shock:** exact normal-shock values (density ratio 5.714, pressure ratio 116.5).
- **At the triple point:** exact three-shock theory (`theory.py`). The flow on
  either side of the slipstream follows from the incident shock and the angle χ at
  which the triple point leaves the wedge tip. χ is read from each run, so it is an
  input to this check and is not tested by it.
- **χ itself** has no exact value. Three-shock theory closes if the stem is
  straight and normal to the wedge, which gives 7.73°. Here the wall jet pushes the
  foot of the stem forward, and every mesh gives 9.8–9.9°.
- **Whole field:** mean |ρ − ρ_ref| / mean ρ_ref behind the shocks, against uniform 384.

## Löhner's error estimator

`DMR_SENSOR=lohner ./run-study.sh amr 2 -lohner` (density and pressure, default thresholds 0.8 and 0.2,
no tuning) gives nearly what the tuned 5% density jump gives: triple point 9.84° (9.84°), L1 0.76% from
uniform 384 (0.72%), with 40,896 cells against 45,120 and 4.9e7 cell-steps against 5.3e7 (v0.2.1).
The comparison with other sensors is in EILMER_PATCH_AMR.md §21.

![Schlieren and refinement levels at t = 0.2, with close-ups of the triple point](../../docs/img/double-mach-amr.png)

*Base 48 + 3 levels at t = 0.2 (106,560 cells), by [double_mach.py](../../docs/figures/double_mach.py). For the
[animation](../../docs/img/double-mach-amr.gif), run `DMR_DTPLOT=0.0025 ./run-study.sh amr 3`, then
[double_mach_anim.py](../../docs/figures/double_mach_anim.py) on `study/amr-L3` (it needs ffmpeg).*

## Results (v0.2.1, 2027-01-02; `lmr run`, 20 threads, one run each)

*Wall times are from one laptop, where repeats spread by 25–50%; compare them within this table only. Times on 4 ranks of a cloud machine are in the
[main README](../../README.md#what-amr-saves). The uniform runs are from 2027-01-01.*

| Mesh | χ | ρ₂ (theory) | p₂ (theory) | ρ₃ (theory) | ρ diff | Cells at end | Cell-steps | Wall |
|---|---|---|---|---|---|---|---|---|
| Uniform 48 | 9.86° | 7.15 (8.22) | 165.5 (195.0) | 8.32 (5.83) | 2.68% | 7,296 | 3.9e6 | 4 s |
| Uniform 96 | 9.90° | 8.87 (8.23) | 221.3 (195.2) | 6.19 (5.83) | 1.37% | 29,184 | 2.7e7 | 23 s |
| **AMR, 1 level** | 9.90° | 8.87 (8.23) | 221.3 (195.2) | 6.19 (5.83) | 1.37% | 18,816 | 1.3e7 | 11 s |
| Uniform 192 | 9.84° | 8.26 (8.22) | 198.8 (194.8) | 5.81 (5.83) | 0.72% | 116,736 | 2.0e8 | 110 s |
| **AMR, 2 levels** | 9.84° | 8.25 (8.22) | 198.7 (194.8) | 5.81 (5.83) | 0.72% | 45,120 | 5.3e7 | 33 s |
| Uniform 384 | 9.85° | 8.26 (8.22) | 198.1 (194.9) | 5.84 (5.83) | ref | 466,944 | 1.6e9 | 631 s |
| **AMR, 3 levels** | 9.85° | 8.26 (8.22) | 198.0 (194.9) | 5.83 (5.83) | 0.26% | 106,560 | 2.3e8 | 131 s |

Subscripts: 2 behind the reflected shock, 3 behind the stem, all over the state ahead of the incident shock.

- **Each AMR run gives the answer of the uniform mesh of its finest cells:** the same triple-point angle, and plateaus within 0.1%.
- **The saving grows with depth:** 2.1×, 3.8× and 6.7× fewer cell-steps with 1, 2 and 3 levels. On 4 ranks, 2.5× and 4.5× less
  wall time with 2 and 3 (measured at v0.1.0).
- **Below 192 cells per unit** the region between the reflected shock and the slipstream is only a few cells wide where it is sampled, so ρ₂ and p₂ mean little there.

## Error against cost

![Density error against cell-steps, uniform meshes and AMR](../../docs/img/double-mach-pareto.png)

*Density difference from a uniform 768 run at t = 0.2, over the region behind the shocks (left) and the same without the wall jet
(right), against cell-steps. Labels give the finest cells per unit. AMR at v0.2.1, uniform meshes at v0.2.0, by
[double_mach_pareto.py](../../docs/figures/double_mach_pareto.py); numbers in
[double-mach-pareto.csv](../../docs/img/double-mach-pareto.csv).*

| AMR | Density error | Uniform mesh of its finest cells | Fewer cell-steps, same finest cells | Fewer cell-steps, same error |
|---|---|---|---|---|
| 1 level | 1.67% | 1.67% | 2.1× | 2.1× |
| 2 levels | 0.99% | 0.98% | 3.8× | 3.7× |
| 3 levels | 0.52% | 0.50% | 6.7× | 6.0× |

- **The last column is the fair saving.** It interpolates between the uniform runs to the AMR run's error. Without the wall jet it is
  2.1×, 3.7× and 5.6×.
- **How the run starts matters.** Up to v0.2.0 the first refined mesh took its state from the base cells, so the slanted shock
  started as a staircase of 1/48 steps. Its ripples stayed in the flow: 0.63% with 3 levels, and only 3.3× at equal error. The
  initial state is now evaluated on the refined cells ([`exact_start`](../../docs/usage.md#the-initial-state), EILMER_PATCH_AMR.md §23).
- **The wall jet does not settle.** Inviscid flow has no smallest scale: at 768 cells the slip line rolls up into small vortices, and the jet pushes the
  foot of the stem further forward, with a kink. At uniform 384 the jet's corner (x > 2.25, y < 0.2) is 8% of the area and holds 63% of the
  difference.
- **Uniform 768 has an error of its own**, so the finest meshes look a little better than they are, uniform and AMR alike. The run takes
  6,933 steps, 1.3e10 cell-steps and 15 GB: `DMR_SPLIT_CELLS=64 ./run-study.sh uniform 768`.
- These errors are averages over 1/96 cells; the "ρ diff" column above samples the nearest cell, so the two differ slightly.

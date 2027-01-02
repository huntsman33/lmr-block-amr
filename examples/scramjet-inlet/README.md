# Scramjet inlet at its design point: in-loop block AMR

A planar two-ramp inlet at Mach 6 (ideal air, inviscid; 8° ramp, then 8° more). At the
design point both ramp shocks meet the cowl lip, the cowl turns the flow back to the axis in
one shock, and that shock is cancelled at the ramp's shoulder. Oblique-shock relations
then give the whole flow (`theory.py`), which here contains every shock, two of them
meeting at a point, and a throat with uniform flow.

```
./run-study.sh uniform 64      # 16, 32, 64, 128 cells over the capture height
./run-study.sh amr 3           # base 16 + 3 levels
./run-study.sh validate
```

The runs start from the free stream and march in time for 2.5 H/a∞, about 15 capture heights of free
stream. The sensor is `pressure_jump`.

## Checks (`validate.py`)

- **Each uniform region** (behind ramp 1, behind ramp 2, the isolator): mean pressure and Mach number, away from shocks and corners.
- **L1(p):** mean pressure error over the whole inlet, shocks included, in % of the mean exact pressure.
- **Exit:** total pressure recovery (exact: 0.6250) and mass flow over the captured flow (exact: 1).

## Results (2026-12-17; `lmr run`, 20 threads, one run each)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

Errors against theory:

| Mesh | Ramp 1: p | M | Ramp 2: p | M | Isolator: p | M | L1(p) | p₀ | ṁ | Cells at end | Cell-steps | Wall |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Uniform 16 | 1.29% | −0.64% | −0.13% | −1.02% | 0.97% | −2.10% | 5.53% | 0.5720 | 0.9745 | 2,176 | 4.4e6 | 5 s |
| Uniform 32 | 0.21% | −0.31% | −0.19% | −0.61% | 0.52% | −1.09% | 2.89% | 0.5976 | 0.9870 | 8,704 | 3.6e7 | 33 s |
| Uniform 64 | −0.08% | −0.14% | −0.06% | −0.34% | 0.30% | −0.56% | 1.47% | 0.6111 | 0.9933 | 34,816 | 2.9e8 | 278 s |
| **AMR, 2 levels** | −0.08% | −0.14% | −0.06% | −0.34% | 0.30% | −0.56% | 1.42% | 0.6108 | 0.9934 | 20,032 | 1.7e8 | 209 s |
| Uniform 128 | −0.01% | −0.08% | −0.01% | −0.18% | 0.18% | −0.29% | 0.75% | 0.6179 | 0.9968 | 139,264 | 2.3e9 | 1,620 s |
| **AMR, 3 levels** | −0.01% | −0.08% | −0.01% | −0.18% | 0.17% | −0.29% | 0.71% | 0.6176 | 0.9967 | 52,096 | 9.2e8 | 932 s |

- **AMR is as accurate as the uniform mesh of its finest cells** in every region.
- **The saving is modest:** 1.7× and 2.5× fewer cell-steps with 2 and 3 levels, and 1.9× less wall time with 3 on 4
  ranks (v0.1.0).
  The shocks cross most of this narrow inlet, so the 3-level mesh still ends with 37% of uniform 128's cells.
- **All errors fall with the cell size** towards the exact solution, at first order for L1(p).

![Pressure and refinement levels in the inlet](../../docs/img/scramjet-inlet.png)

*Base 16 + 3 levels (v0.2.1), with the exact shocks dashed. Made by [inlet.py](../../docs/figures/inlet.py).*

## Steady solver

`INLET_MODE=steady` uses Newton–Krylov. It converges on 16 cells (8e-9 in 430 steps), but stalls on finer meshes, with or
without AMR: after 1,500 steps the residual is 3.5e-3 on uniform 32, and 5.2e-4 with 1 level of AMR. The stalled solutions
are as accurate as the time-marched ones (L1(p) 2.90% and 2.87%), but on uniform 32 the
steady run took ten times longer (343 s against 33 s).

## Löhner's error estimator (2026-12-24)

`INLET_SENSOR=lohner ./run-study.sh amr 3 -tr-lohner` (density and pressure, default thresholds 0.8 and
0.2) gives the pressure jump's results in every region and at the exit: with 3 levels L1(p) 0.71%, p₀ 0.6176,
ṁ 0.9966, with 44,608 cells against 52,096 and 7.85e8 cell-steps against 9.16e8; with 2 levels the same
again, with 12% fewer cell-steps. EILMER_PATCH_AMR.md §21.

`validate.py` now samples the exit plane along a line through the outermost cell centres: it used to take
the cells at the largest x, which is one column only when every exit cell is on the same level. The earlier
runs give the same values as before.

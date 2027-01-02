# EAST shock-tunnel nozzle: two-temperature nitrogen with in-loop block AMR

The end of NASA Ames's EAST shock tube and its two-dimensional nozzle (Sharma et al. 1993): nitrogen at 150 torr
and 300 K, a 2.6 km/s incident shock that reflects from the end wall, and a nozzle in which the vibrational
temperature freezes. Sharma et al. measured it along the axis (`sharma-tvib.dat`, 15 points, digitised by P. Jacobs for
gdtk, whose `examples/lmr/2D/nozzle-sharma` gives the nozzle). This tests AMR with thermal nonequilibrium. The nitrogen
does not dissociate in this model.

```
./run-study.sh uniform 2       # the base mesh refined 1, 2 or 4 times
./run-study.sh amr 2           # base + 2 levels
./run-study.sh validate        # validate.py; --T0=run for the second comparison below
```

## Results (2026-12-17; `lmr run`, 20 threads, one run each)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

Means over 160 to 200 µs. "Measured" is the difference in T_v/T_0 from the measurements, with the run's own reservoir temperature
as T_0; "uniform 4" is the mean difference along the axis from the finest uniform mesh.

| Mesh | Measured, mean | Measured, rms | Inside the error bars | T_v from uniform 4 | p from uniform 4 | Cells at end | Cell-steps | Wall |
|---|---|---|---|---|---|---|---|---|
| Uniform 1 | −0.025 | 0.034 | 8 of 15 | 3.08% | 1.58% | 1,920 | 9.7e6 | 32 s |
| Uniform 2 | −0.014 | 0.029 | 7 of 15 | 1.86% | 0.64% | 7,680 | 5.3e7 | 118 s |
| **AMR, 1 level** | −0.015 | 0.029 | 8 of 15 | 1.98% | 0.70% | 6,336 | 3.6e7 | 100 s |
| Uniform 4 | +0.002 | 0.026 | 9 of 15 | | | 30,720 | 3.9e8 | 721 s |
| **AMR, 2 levels** | −0.006 | 0.026 | 8 of 15 | 1.04% | 0.28% | 18,432 | 1.3e8 | 286 s |
| **AMR, 3 levels** | −0.002 | 0.025 | 9 of 15 | 0.44% | 0.82% | 42,048 | 4.9e8 | 1,018 s |
| AMR, 2 levels, threshold 0.1 | −0.012 | 0.027 | 9 of 15 | 1.67% | 0.76% | 13,056 | 6.8e7 | 178 s |

- **The shock tube:** on every mesh but the coarsest the incident shock travels at 2,599 to 2,604 m/s (theory 2,600), and the pressure
  behind it is within 0.3% of theory.
- **The reservoir is off the theory on every mesh:** 10.3 MPa against 10.7 (−4%) and about 5,780 K against 5,948 (−3%), and its pressure
  drifts by 4 to 5% while the averages are taken. The theory is one-dimensional and in equilibrium; the tube has a nozzle that drains it.
- **The vibrational temperature** agrees with the measurements to 0.025 to 0.03 of T_0 rms, about the size of the error bars, on every mesh
  but the coarsest. With the theory's 5,948 K as T_0 the runs sit lower: uniform 4 by 0.019 on average and AMR with 2 levels by 0.027, with
  7 of 15 points inside the error bars for both.
- **AMR with 2 levels** lies between uniform 2 and uniform 4 in T_v, and within 0.3% of uniform 4 in pressure, with 2.9× fewer
  cell-steps than uniform 4, and 2.5× less wall time on 4 ranks (v0.1.0).
- **The threshold matters here.** The throat flow is a smooth expansion, so the usual 10% pressure jump never refines it, and the
  vibrational temperature is set there. With 0.1, two levels were little better than uniform 2. The default is now 0.03 (0.015 to
  coarsen), which refines the throat by one level and the nozzle behind it by two.

![Vibrational temperature along the nozzle axis against measurements](../../docs/img/east-tv.png)

*Vibrational temperature on the axis over the theory's reservoir temperature (5,948 K), means over 160 to 200 µs, with the measurements and their error
bars (v0.2.1). Every run lies below most of the points downstream of 3 cm. Made by [east_tv.py](../../docs/figures/east_tv.py).*

## Löhner's error estimator (2026-12-24)

`EAST_SENSOR=lohner EAST_LOHNER_VARS=rho,p,tv ./run-study.sh amr 2 -lohner-tv` refines with Löhner's
estimator on density, pressure and the vibrational temperature, at its default thresholds (0.8, 0.2):
T_v 0.84% from uniform 4 (the tuned 3% pressure jump: 1.04%), p 0.42%, 0.035 rms from the measurements,
7 of 15 points inside the error bars; 19,200 cells and 1.6e8 cell-steps (21% more than the tuned jump).
On density and pressure alone it sees the throat no better than the 10% jump (1.64%): the vibrational
temperature, which freezes in the expansion, is what needs the cells. EILMER_PATCH_AMR.md §21.

## A limit on the time step

`job.lua` sets `config.dt_max` to 4e-8 s. Without it the runs crash when the shock reflects, with or without AMR. gdtk's
reactor for multi-temperature gases updates the modal energies within a substep but takes its relaxation rates from the modal
temperatures, which it updates only between substeps. Its error estimate is then zero, `errTol` has no effect, and the relaxation
diverges once the step exceeds about the relaxation time (1e-7 s at 8 MPa and 5,600 K). A closed box of this gas at rest shows the same. gdtk fixed this in f2d979c (2026-12-19), on which the patches now build; the
limit stays because the results here were made with it.

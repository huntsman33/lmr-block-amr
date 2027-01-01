# Lehr's sphere: shock-induced combustion with in-loop block AMR

A sphere of 7.5 mm radius at Mach 3.55 (1,892 m/s) in stoichiometric hydrogen–oxygen at 186 mm Hg and 292 K (Lehr 1972, Fig. 5),
axisymmetric, with Rogers–Schexnayder kinetics, as in gdtk's `examples/lmr/2D/sphere-lehr`. gdtk fits the shock; here it is captured,
and AMR resolves it and the flame. The reference is the bow shock in Lehr's photograph (`lehr-shock-m355.dat`): it stands
0.23 to 0.25 nose radii off the body.

The sensor is `density_jump`: the flame is a density drop at almost constant pressure. The base mesh has 32 cells from the outer
boundary to the body.

```
./run-study.sh uniform 64      # 32, 64, 128
./run-study.sh amr 3           # base 32 + 3 levels
LEHR_REACTING=0 ./run-study.sh uniform 64    # frozen chemistry
./run-study.sh validate
```

## Results (2026-12-17; `lmr run`, 20 threads, one run each)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

Means over the second half of 20 body lengths of free stream. "Shape" is the shock's distance from the photographed one, in % of the nose
radius; the photograph's own upper and lower halves differ by 0.94%.

| Mesh | Standoff (nose radii) | Shape, mean | Shape, rms | Cells at end | Cell-steps | Wall |
|---|---|---|---|---|---|---|
| **Lehr's photograph** | 0.23 to 0.25 | | 0.94% | | | |
| Uniform 64 | 0.688 | +47.8% | 47.9% | 8,192 | 6.3e7 | 581 s |
| **AMR, 1 level** | 0.688 | +47.8% | 47.8% | 5,120 | 4.1e7 | 318 s |
| Uniform 128 | 0.287 | +7.0% | 7.5% | 32,768 | 5.5e8 | 1,989 s |
| **AMR, 2 levels** | 0.287 | +7.0% | 7.4% | 19,136 | 3.2e8 | 1,528 s |
| **AMR, 3 levels** | 0.223 | −1.2% | 1.5% | 46,592 | 1.6e9 | 6,721 s |
| Frozen chemistry, uniform 64 | 0.180 | −5.4% | 5.5% | 8,192 | 4.6e7 | 166 s |

- **AMR matches the uniform mesh of its finest cells** at both levels where there is one to compare: 1.6× and 1.7× fewer
  cell-steps with 1 and 2 levels. With 2, 2.0× less wall time on 4 ranks (v0.1.0), where the uniform run is unusually slow per cell-step.
- **With 3 levels the shock is close to the photographed one:** 1.5% of the nose radius rms, and a standoff 3% below the measured
  range.
- **The solution is not converged with the mesh,** so that agreement is not proof. The standoff falls from 0.69 to 0.29 to 0.22, and
  the next level may take it lower; the frozen flow's 0.18 is the natural floor. The gas behind the shock (about 1,000 K, 4.5 bar) is at
  its ignition limit, and on coarse cells the flame creeps upstream and pushes the shock out. Uniform 256 (about 4½ h here) and a
  fourth level (about 8 h) were not run.
- **Whether the gas burns depends on the start.** The starting transient lights it. If the chemistry is switched on only after the shock has settled
  (`LEHR_DELAY=10`, 1 and 2 levels), the gas never lights within the run, and the shock stays at its frozen position.
- **Uniform 32 gave no result:** its shock reached the outer boundary, which then stood 0.5 nose radii ahead of the body. It was moved to
  0.75 for the runs above, and uniform 32 was not repeated. The shocks at 0.69 are close to the new boundary too.

## Run blocks (v0.1.0, 2026-12-20)

Transient runs now merge complete groups of same-level leaves into 16×16 run blocks by default (`EILMER_PATCH_AMR.md` §19).
On this case the results stay within the run's own unsteadiness: with 2 levels the standoff is 0.284 R (0.287 before; it varies by
0.008 to 0.013 R over the averaging time), and with 3 levels 0.222 R with the shock 1.6% of the nose radius rms from the photograph
(1.5% before), with the same cell-steps to within 1%.

## Löhner's error estimator (2026-12-24)

`LEHR_SENSOR=lohner ./run-study.sh amr 3 -lohner` (density and pressure, default thresholds 0.8 and 0.2)
gives the density jump's results: with 3 levels a standoff of 0.223 R and the shock 1.53% of the nose radius
rms from the photograph (0.222 R, 1.59%), with 4% fewer cell-steps; with 2 levels 0.286 R (0.284 R, within
the spread of 0.008 R), with 5% fewer. EILMER_PATCH_AMR.md §21.

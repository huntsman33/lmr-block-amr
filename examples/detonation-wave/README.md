# Oblique detonation wave: reacting in-loop block AMR

The Powers–Aslam (2006) oblique detonation: a Mach 3 stream of an ideal gas with
one irreversible reaction (A → B) runs into a curved wall shaped so that a straight
detonation stands at 45°. The whole steady field has an exact solution
(`analytic.lua`, from gdtk's `examples/lmr/2D/oblique-detonation-wave`), which makes
this the sharpest test here of AMR with chemistry: refinement, coarsening
and the coarse-fine joins all carry mass fractions and a source term.

```
./run-study.sh uniform 128     # 64, 128, 256 cells a side
./run-study.sh amr 2           # base 64 + 2 levels
./run-study.sh validate
```

`validate.py` gives the wave's angle and the L1 errors of density, pressure and the mass fraction of B
against the exact solution, over the smooth region behind the wave and over the whole domain.

## Results (2026-12-16; `lmr run`, 20 threads, one run each)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

| Mesh | Angle (exact 45°) | Smooth: ρ | p | B | All: ρ | p | B | Cells at end | Cell-steps | Wall |
|---|---|---|---|---|---|---|---|---|---|---|
| Uniform 64 | 45.131° | 0.659% | 0.168% | 0.788% | 1.861% | 1.400% | 1.021% | 4,096 | 7.2e6 | 19 s |
| Uniform 128 | 45.067° | 0.414% | 0.088% | 0.514% | 0.949% | 0.625% | 0.644% | 16,384 | 5.6e7 | 53 s |
| **AMR, 1 level** | 45.066° | 0.400% | 0.096% | 0.512% | 0.939% | 0.632% | 0.642% | 9,472 | 3.3e7 | 37 s |
| Uniform 256 | 45.044° | 0.224% | 0.047% | 0.272% | 0.491% | 0.306% | 0.338% | 65,536 | 4.4e8 | 399 s |
| **AMR, 2 levels** | 45.043° | 0.203% | 0.055% | 0.266% | 0.476% | 0.314% | 0.333% | 20,416 | 1.5e8 | 183 s |

- **AMR is as accurate as the uniform mesh of its finest cells**, also behind the wave, where the reaction is refined only next to the front.
- **Cost:** 1.7× and 3.0× fewer cell-steps with 1 and 2 levels, and 2.3× less wall time with 2 on 4 ranks (v0.1.0).
- **Every error falls at close to first order**, as expected behind a captured shock.

![Density with AMR, the exact density, and the refinement levels](../../docs/img/detonation.png)

![L1 errors against cells, uniform meshes and AMR](../../docs/img/detonation-l1.png)

*Top: base 64 + 2 levels against the exact solution on the same cells. Bottom: the "all" errors of the table against the cells at the end
([csv](../../docs/img/detonation-l1.csv)). Both at v0.2.1, made by [detonation.py](../../docs/figures/detonation.py).*

## Löhner's error estimator (2026-12-24)

`ODW_SENSOR=lohner ./run-study.sh amr 2 -lohner` (density and pressure, default thresholds 0.8 and 0.2)
gives the pressure jump's results: wave angle 45.043°, smooth-region errors ρ 0.203%, p 0.054%, B 0.267%,
with 18,496 cells against 20,416 and 1.30e8 cell-steps against 1.45e8. EILMER_PATCH_AMR.md §21.

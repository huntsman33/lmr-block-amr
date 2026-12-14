# 20-degree cone: block-AMR validation (Stage A)

Mach 1.5 axisymmetric flow over a 20° cone: the flow of
`examples/lmr/2D/sharp-cone-20-degrees/sg-minimal`, with block sizes that are
multiples of 8 (scale `CONE_M`: blocks of 2M × 8M and 6M × 8M cells). The
Taylor–Maccoll theory comes from `gdtk.ideal_gas_flow` (needs numpy):
shock 48.962°, cone-surface p 154.34 kPa, T 1264.7 K.

The sg-minimal NK settings are demonstration-grade and do not converge on
refined meshes, so `job.lua` uses the wedge example's verification-grade
settings and `epsilon_van_albada = 1e-6` (see `../wedge/README.md`).

```
./run-study.sh all        # uniform M = 4, 8, 16, then AMR (base M = 4, 8x8 leaves, two cycles)
./run-study.sh validate
```

## Results (2026-12-15)

| Mesh | Cells | NK steps | Stop | Shock error | Cone p | Cone T |
|---|---|---|---|---|---|---|
| Uniform M=4 | 1,024 | 42 | converged | −0.142° | −0.50% | +0.39% |
| Uniform M=8 | 4,096 | 68 | converged | +0.028° | −0.14% | +0.29% |
| Uniform M=16 | 16,384 | 1500 | **stalled, 2e-3** | +0.019° | −0.04% | +0.18% |
| AMR M=4 + 2 levels, 8×8 | 10,048 | 42 + 1500 + 1500 | **stalled** | +0.037° | +0.23% | +0.24% |

All pass the theory criteria (0.2°, 1%). The finer runs do not converge,
**whether or not AMR is used**: uniform M=16 built by prep stalls at a relative
residual of about 2e-3 with CFL near 8. The residual is spread along the shock,
not pinned at block joins or coarse-fine joins (AMR cycle 1's largest residuals
are all in blocks without mapped-cell faces).

Restart probes from the stalled state changed little:
- the Hänel flux halved the residual but did not converge;
- `epsilon_van_albada = 1e-4` and extrema clipping had no effect.

Starting from free stream does not help either: uniform M=16 from a full
free-stream fill stalls at 7e-3 after 400 steps, and from a 50% fill at 0.19.
Freezing a PJ shock detector with first-order reconstruction at the shock also
leaves it at 2e-3.

This is an open lmr shock-capturing/NK robustness issue for this case, separate
from the wedge's limiter stall. Note also that AMR cycle 1, at M=8-equivalent
resolution in 8×8 blocks with a warm start, stalls, while uniform M=8 in 2
blocks from the initial condition converges.

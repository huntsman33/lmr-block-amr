# Reflected shock tunnel: in-loop block AMR

A planar, ideal-gas reflected shock tunnel (`theory.py` gives every design value):
- a driver (p₄/p₁ = 55.5, T₄/T₁ = 4.33) sends a Mach 3 shock down the tube (10 kPa, 300 K);
- the shock reflects from the end wall and leaves a reservoir at p₅ = 42.9 p₁;
- the reservoir feeds a nozzle (throat a quarter of the tube's height, 15° divergence) into a low-pressure dump.

The driver is tailored: the contact surface stops when the reflected shock meets
it, so nothing disturbs the reservoir afterwards. The AMR base has 16 cells over the
tube's half-height, and the sensor is `pressure_jump`.

```
./run-study.sh uniform 64      # 16, 32, 64, 128 cells per half-height
./run-study.sh amr 3           # base 16 + 3 levels
./run-study.sh validate
```

`TUNNEL_DTHIST=0.01` also records the pressure at the end wall, above the nozzle entry.

## Checks (`validate.py`)

Times are in half-heights over a₁.
- **Before reflection (t = 1):** shock speed, pressure and density behind it, and the L1 density error along
  the tube, against the exact Riemann solution. Later than this, the expansion from the starting nozzle
  has run up the tube and speeds the incident shock up, so a check at t = 1.5 reads Mach 3.025.
- **Reservoir (t = 4–5):** p₅ and the reflected shock's speed, against one-dimensional theory with the nozzle's
  mass flow taken out.
- **Nozzle (t = 5):** mass flow over the choked flow of the theoretical reservoir, and total pressure along the
  centreline over the reservoir's.

## Results (2026-12-16; `lmr run`, 20 threads, one run each)

*Wall times here are from the laptop builds of that date, before run blocks; compare them within this table only. Newer ones are in the
[main README](../../README.md#what-amr-saves).*

| Mesh | Mₛ | ρ₂/ρ₁ | L1(ρ) in tube | p₅/p₁ | Reflected shock | ṁ/theory | p₀/theory | Peak cells | Cell-steps | Wall |
|---|---|---|---|---|---|---|---|---|---|---|
| Theory | 3.000 | 3.8571 | – | 42.93 | 0.928 | 1 | 1 | | | |
| Uniform 16 | 2.997 | 3.823 | 1.00% | 43.29 | 0.938 | 0.992 | 0.996 | 3,072 | 3.2e6 | 4 s |
| Uniform 32 | 3.001 | 3.860 | 0.60% | 43.22 | 0.920 | 1.004 | 0.988 | 12,288 | 2.3e7 | 23 s |
| **AMR, 1 level** | 3.000 | 3.855 | 0.62% | 43.09 | 0.919 | 1.004 | 0.991 | 7,296 | 1.0e7 | 13 s |
| Uniform 64 | 3.001 | 3.857 | 0.39% | 43.30 | 0.918 | 1.018 | 0.991 | 49,152 | 1.7e8 | 158 s |
| **AMR, 2 levels** | 3.000 | 3.855 | 0.41% | 43.01 | 0.917 | 1.016 | 0.995 | 14,976 | 4.0e7 | 59 s |
| Uniform 128 | 3.000 | 3.857 | 0.28% | 43.44 | 0.913 | 1.016 | 0.993 | 196,608 | 1.4e9 | 919 s |
| **AMR, 3 levels** | 3.000 | 3.857 | 0.33% | 43.46 | 0.914 | 1.015 | 0.996 | 39,936 | 1.7e8 | 199 s |

- **The incident shock is exact** to 0.1% from 32 cells on, with or without AMR.
- **AMR follows the uniform mesh of its finest cells**, with 2.2×, 4.3× and 8.1× fewer cell-steps (1, 2, 3 levels) and 5.9× less wall time with 3 on 4 ranks (v0.1.0).
- **The reservoir settles within about 1% of the one-dimensional theory** on every mesh, and does not move towards it as the mesh is
  refined: waves still cross the two-dimensional reservoir at t = 4–5 (p₅ varies by 1.4–4% between the snapshots averaged).

![Pressure and refinement level along the tube against time](../../docs/img/shock-tunnel-xt.png)

*Along the tube (y = 0.76) against time, base 16 + 3 levels, 251 snapshots (v0.2.1). Dashed: one-dimensional theory. The mesh follows the incident and
the reflected shock. There is no contact surface to see, because the driver is tailored.*

![End-wall pressure against time on every mesh](../../docs/img/shock-tunnel-p5.png)

*Pressure at the end wall, above the nozzle entry. AMR lies on uniform 128 throughout. While the nozzle starts, the pressure is below the
theory's, which assumes a nozzle already flowing, and the reflected shock falls behind its theoretical path above. From t = 4 to 5 the mean is 2.2–2.6%
above the theory on every mesh (the table's p₅ is a mean along the tube instead). Both made by
[shock_tunnel.py](../../docs/figures/shock_tunnel.py), from runs with `TUNNEL_DTHIST=0.01` (and `TUNNEL_DTPLOT=0.02` for the first).*

## Löhner's error estimator (2026-12-24)

`TUNNEL_SENSOR=lohner ./run-study.sh amr 3 -lohner` (density and pressure, default thresholds 0.8 and 0.2)
gives the same shock, reservoir and nozzle as the pressure jump at 5% (p₅/p₁ 43.06, ṁ 1.015, p₀ 0.992), with
16,128 cells against 16,704 and 1.44e8 cell-steps against 1.73e8. The density error along the tube is 0.41%
against 0.33%, as on uniform 64, and all of the difference is in the expansion fan: its interior is nearly
linear, so Löhner leaves it on levels 0–1. `TUNNEL_LOHNER_REFINE=0.5` changes nothing (0.41%).
EILMER_PATCH_AMR.md §21.

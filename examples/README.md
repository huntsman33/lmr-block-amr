# Validation cases

Each folder has the job files, `run-study.sh` (uniform and AMR runs, one at a time), `validate.py` (the comparison with theory or
measurements) and a README with the full results. Uniform N means N cells per reference length; "base + L levels" is the AMR
run whose finest cells are 2^L times smaller than the base mesh's.

The savings here are in **cell-steps** (cells summed over all time steps), which don't depend on the machine. For wall times see
[What AMR saves](../README.md#what-amr-saves). The wall times in the case READMEs are older, from a laptop before run blocks, and compare runs
within one table only.

| Case | Result |
|---|---|
| Mach 3, 15° wedge | Base 32 + 2 levels with 8×8 blocks reproduces the uniform 128 mesh against oblique-shock theory, using 2.7× fewer cells and 7.2× fewer cell-steps ([details](wedge/README.md)) |
| Mach 1.5, 20° cone | Passes Taylor–Maccoll at every resolution; fine meshes do not converge below ~2e-3, with or without AMR (open) ([details](cone/README.md)) |
| Mach 6 sphere (argon) | Base 8 + 2 levels matches uniform 32 at the stagnation point (−0.00% against −0.02%) with conservative joins; the older mapped joins gave −0.40% ([details](sphere/README.md)) |
| Mach 3 forward step, transient (in-loop) | Base 40 + 2 levels: density along the OpenFOAM study's lines nearly as close to Eilmer's uniform 320 as uniform 160 (1.74% against 1.55%), with 1.8× fewer cell-steps ([details](forward-step/README.md)) |
| Sedov blast, 3D, transient (in-loop) | Base 32 + 1 level reproduces uniform 64 with 4.8× fewer cell-steps; base 32 + 2 levels reproduces uniform 128 with 16.5× fewer cell-steps ([details](sedov/README.md)) |
| Mach 6 sphere in 3D, curved blocks, transient (in-loop) | Base 8 + 1 level matches uniform 16 and base 8 + 2 levels uniform 32 in wall entropy, total enthalpy, symmetry and standoff; 1.35–2.5× fewer cell-steps. Stagnation pressure within 0.3% of exact (uniform 0.03%) ([details](sphere-3d/README.md)) |
| Double Mach reflection, Mach 10, transient | Base 48 + 3 levels is within 0.26% of uniform 384 and matches exact three-shock theory at the triple point, with 6.7× fewer cell-steps (6.0× for the same density error) ([details](double-mach/README.md)) |
| Reflected shock tunnel, Mach 3 shock, transient | The incident shock is exact to 0.1%, and the reservoir pressure about 1% from one-dimensional theory, as on uniform 128; 8.1× fewer cell-steps with 3 levels ([details](shock-tunnel/README.md)) |
| Oblique detonation, one-step reaction | Base 64 + 2 levels matches uniform 256 against the exact solution (0.48% against 0.49% in density), with 3.0× fewer cell-steps ([details](detonation-wave/README.md)) |
| Scramjet inlet, Mach 6, two ramps | Base 16 + 3 levels matches uniform 128 against oblique-shock theory in every region (isolator pressure 0.17% against 0.18%), with 2.5× fewer cell-steps ([details](scramjet-inlet/README.md)) |
| Laminar flat plate, Mach 2.9, viscous | Base 24 + 2 levels matches uniform 96 (wall shear within 0.4% of the similarity solution, uniform 0.7%), with 2.3× fewer cell-steps; the heat flux is not converged on either ([details](flat-plate/README.md)) |
| Shock / laminar boundary-layer interaction, Mach 2 | Base 32 + 2 levels matches uniform 128 (separation within 0.01 mm) but costs nearly as much (1.4× fewer cell-steps). On every mesh that resolves the layer the bubble is longer than Hakkinen's measured one: separation is 4–5 mm early ([details](hakkinen-swbli/README.md)) |
| EAST shock-tunnel nozzle, two-temperature nitrogen | Vibrational temperatures within 0.026 of the reservoir temperature (rms) of Sharma's measurements with base + 2 levels, as on the uniform mesh 4× finer than the base, with 2.9× fewer cell-steps; the reservoir pressure is 4% below one-dimensional theory on every mesh ([details](east-nozzle/README.md)) |
| Lehr's sphere, Mach 3.55 in hydrogen–oxygen | Base 32 + 2 levels matches uniform 128 with 1.7× fewer cell-steps, but both put the bow shock too far out; 3 levels put it within 1.6% of the nose radius (rms) of Lehr's photograph. Not converged with the mesh ([details](lehr-sphere/README.md)) |

# GPU spike: tree-of-blocks AMR with the cells on the device (Stage E2)

A small, separate program that asks one question before any work on a GPU solver:
**does this package's kind of AMR suit a GPU, and what limits it?** It runs the
3D Sedov blast of [examples/sedov](../examples/sedov/README.md) with
- **the forest on the host:** leaf choice, 2:1 balance and neighbour lists are the D code
  of `lmr-amr` (`forest.d`, `adapt.d`), as a shared library with a C interface (`forest_c.d`);
- **the cells on the device:** sensor, ghost cells, fluxes, coarse-fine joins, update and
  regrid transfer are kernels over a pool of equal blocks (`amr_gpu.cu`).

One source builds for CUDA and, with OpenMP, for the CPU, in single or double precision and
with blocks of 4³ or 8³ cells. It does not touch gdtk.

It is not a solver: ideal gas, inviscid, uniform Cartesian cells, slip walls and outflow, one GPU.

## Answers

1. **The AMR carries over.** Only block lists and one number per block cross the bus (6 to
   30 MB over a whole two-level run), blocks that survive a regrid are not copied, and the
   joins conserve energy to round-off (5e-14 of E/8 in double precision, 2e-7 in single).
2. **All blocks must go in one kernel launch.** One launch per block, as gdtk's `chicken`
   does, makes the steps 22× slower with 8³ blocks and 144× with 4³ (single precision).
   Each launch costs about 9 µs here (WSL2; native Linux may be cheaper), and a two-level run
   needs 6 to 19 million of them instead of 7 to 8 thousand.
3. **Single precision is where this GPU pays:** 6.1× faster than 20 CPU threads with 8³ blocks,
   with the same errors against the exact solution as double precision. In double precision it
   only matches the CPU (1.1–1.2×): a consumer GPU has very little double-precision hardware.
   A data-centre GPU would differ, and this does not show by how much.
4. **With small blocks, the leaf choice on the host becomes the bottleneck:** 4³ blocks need
   2.7× fewer cell-steps than 8³, but 4.0 of their 5.2 s go to regridding, nearly all of it the
   leaf choice. At three levels it is worse: 34 of 39 s. 90% of the leaf choice is the search for
   the neighbours of leaves next to a change (`Forest.allNeighbours`, about 45 µs per leaf),
   which can be made much cheaper.

## Results (2026-12-16)

RTX 3050 Ti Laptop (4 GB, 45 W) and Core i7-12700H (20 threads), WSL2. Every run started and ended with the processor at full speed (see Notes).

**Two levels on a 32³ base**, finest 128 per side, t = 0.5, whole run:

| Blocks | Precision | GPU | of which regrid | CPU, 20 threads | CPU, 10 threads | GPU against 20 threads |
|---|---|---|---|---|---|---|
| 8³ | single | **3.5 s** | 0.9 s | 21.2 s | 30.2 s | 6.1× |
| 4³ | single | 5.2 s | 4.0 s | 14.5 s | 18.3 s | 2.8× |
| 4³ | double | 14.7 s | 4.4 s | 18.0 s | 21.9 s | 1.2× |
| 8³ | double | 26.1 s | 1.5 s | 27.5 s | 37.8 s | 1.1× |

Stepping alone, in single precision, is 7.8× (8³) and 8.3× (4³) faster than 20 threads. One CPU
thread takes 147 s (8³, double).

**Against uniform meshes** (GPU unless stated):

| Mesh | Cells at end | Cell-steps | Single | Double |
|---|---|---|---|---|
| Uniform 64, 8³ blocks | 262,144 | 1.8e8 | 1.2 s | – |
| 32 + 1 level, 8³ | 211,968 | 7.3e7 | 0.7 s | 4.9 s |
| 32 + 1 level, 4³ | 132,224 | 3.7e7 | 0.7 s | 3.0 s |
| Uniform 128, 8³ blocks | 2,097,152 | 2.5e9 | 15.9 s | 144 s (CPU, 20 threads: 164 s) |
| 32 + 2 levels, 8³ | 950,272 | 4.1e8 | **3.5 s** | 26.1 s |
| 32 + 2 levels, 4³ | 548,416 | 1.5e8 | 5.2 s | **14.7 s** |
| 32 + 3 levels, 8³ | 4,007,424 | 2.2e9 | 20.6 s | – |
| 32 + 3 levels, 4³ | 2,096,256 | 6.8e8 | 39.3 s | – |

So two-level AMR beats uniform 128³ by 4.5× in single precision (8³ blocks) and 9.8× in double
(4³). The faster the stepping, the more the host's share counts.

**Cost per cell-step** hardly depends on the mesh: 0.0063–0.0065 µs in single precision with
8³ blocks, AMR or uniform, and 0.0083 µs with 4³ (more ghost cells); 0.059–0.061 and 0.069 µs in
double.

**One launch per block** (`--per-block`), two levels:

| Blocks | Precision | One launch for all: stepping | One per block: stepping | Slower by |
|---|---|---|---|---|
| 8³ | single | 2.6 s | 56 s | 22× |
| 4³ | single | 1.2 s | 180 s | 144× |
| 8³ | double | 24.6 s | 119 s | 4.9× |
| 4³ | double | 10.3 s | 323 s | 31× |

**Where the time goes** (`--timers`, which waits for the device after each kernel, so the totals
are a little higher), in s:

| Phase | 8³ single | 4³ single | 8³ double | 4³ double |
|---|---|---|---|---|
| Regrid: leaf choice (host) | 0.67 | **4.04** | 0.64 | 3.81 |
| Regrid: sensor, transfer, tables | 0.32 | 0.38 | 0.86 | 0.46 |
| Ghost cells, coarse-fine joins included | 0.81 | 0.51 | 1.53 | 1.01 |
| Fluxes | 1.16 | 0.62 | **20.7** | **8.24** |
| Reflux | 0.25 | 0.17 | 0.44 | 0.33 |
| Update and time step | 0.92 | 0.46 | 1.77 | 0.82 |

In double precision the flux kernel takes 80% of the 8³ run; everything else stays cheap.

## Checks

- **Against the exact solution**, by the measures of `examples/sedov` (`validate.py`):

  | Run | R err | Spread | L1 ρ / p / \|u\| | Peak ρ |
  |---|---|---|---|---|
  | Uniform 128, spike | +0.75% | 2.91% | 23.2 / 5.1 / 24.6% | 4.45 |
  | Uniform 128, `lmr` | +0.83% | 3.12% | 23.4 / 5.2 / 24.5% | 4.47 |
  | Two levels 4³, spike | +0.86% | 2.79% | 24.6 / 9.9 / 15.5% | 4.37 |
  | Two levels 4³, `lmr` | +0.95% | 2.77% | 24.8 / 10.1 / 15.7% | 4.31 |
  | Two levels 8³, spike | +0.83% | 2.75% | 22.5 / 8.7 / 16.0% | 4.38 |
  | Two levels 8³, `lmr` | +0.85% | 3.06% | 23.1 / 8.9 / 15.8% | 4.44 |

  The scheme is written to follow `lmr`'s but is not a copy, so the runs agree closely, not to the
  last digit. With 8³ blocks the two end on the same number of cells after the same 1,007 steps.
- GPU and CPU builds, both precisions and both ways of launching give the same errors to every
  digit shown.
- **Three levels** (256 per side) sharpen the shock (peak ρ 5.7, exact 6), while the L1 errors do
  not improve, for the reasons given in `examples/sedov`.

## What it means for a GPU port

- Keep the forest, leaf choice and partition in D behind a C interface. Nothing in the results
  calls for porting `lmr-amr` to C++.
- Put the blocks in one pool and launch each kernel over all of them. `chicken`'s one launch per
  block would have to change first.
- Speed up the neighbour search (`Forest.allNeighbours` samples every lattice point on a leaf's
  surface). That would also help `lmr`.
- Not answered here: curvilinear grids, viscous flow, gas models beyond ideal, several GPUs,
  double precision on a data-centre GPU.

**Do not read these times as `lmr` against a GPU.** `lmr` takes about 250 s for the two-level 4³
run on the same 20 threads, against 18 s for this program's CPU build: it handles general grids, gas
models and physics, with per-cell objects, and this program does none of that. The fair
GPU-against-CPU comparison is the one above, of the same source.

## Build and run

```
make cpu                       # amr-cpu-{4,8}[-fp32]; needs ldc2, g++ and a gdtk checkout (GDTK_SRC)
make gpu NVCC=/path/to/nvcc    # amr-gpu-{4,8}[-fp32]; CUDA_ARCH=sm_86 by default
./amr-gpu-8-fp32 --levels 2    # --n --levels --tend --cfl --regrid --slots --out --timers --per-block
./run-study.sh                 # every run above, one at a time; ONLY='^gpu' picks by name
```

## Notes

- **Timing on a laptop:** sustained load can slow the GPU or CPU several times over, for hours, and
  Windows' standby (which starts when the screen turns off) does the same to anything running
  under WSL2. `run-study.sh` therefore times a short run before and after each measurement and
  repeats it if either is slow. Set its limits (`GPU_OK`, `CPU_OK`) for another machine, and keep
  the machine awake.
- **`CUDA_ARCH`** must match the GPU: a driver older than the toolkit refuses its PTX.

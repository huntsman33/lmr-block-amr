# lmr-block-amr

**Adaptive mesh refinement (AMR) for [Eilmer 5](https://github.com/gdtk-uq/gdtk)**, the compressible-flow solver `lmr` of the gdtk
project. The mesh refines itself around shocks, flames and boundary layers as the flow develops, so a run comes
close to the fine-mesh answer with fewer cells.

![Double Mach reflection with block AMR, animated](docs/img/double-mach-amr.gif)

*A Mach 10 shock reflecting from a 30° wedge. Top: numerical schlieren. Bottom: the refinement levels. Base 48 cells per
unit + 3 levels of 8 × 8-cell blocks: 106,560 cells at the end, where the uniform mesh of the same finest cells has 466,944.
A [still with close-ups](examples/double-mach/README.md) is on the case's page; [double_mach_anim.py](docs/figures/double_mach_anim.py) makes the
animation.*

- **Transient and steady runs**, 2D and 3D, in shared memory or under MPI with bit-identical results.
- **Inviscid, viscous, reacting and two-temperature flow**, checked against theory, experiments or fine uniform meshes in
  [13 validation cases](examples/README.md).
- **Conservative** at the joins between coarse and fine blocks.
- **Works with the usual `lmr` commands:** prep, run, restart and post-processing.

This is an independent add-on. It is not part of gdtk, and needs a few [patches](patches/README.md) to its core.

## What AMR saves

Each case against the uniform mesh of its finest cells. AMR comes close to that mesh's results, but not always all the way, so the
saving at equal accuracy can be smaller. It has been measured only for the double Mach reflection, against a mesh twice as fine: with 3 levels the density error is
0.52%, against 0.50% for uniform 384, and a uniform mesh with AMR's error would take
[6.0× the cell-steps, against 6.7×](examples/double-mach/README.md#error-against-cost) for uniform 384.

![AMR savings against uniform meshes](docs/img/savings.png)

| Case | Uniform reference | Cell-steps, AMR | Fewer cell-steps | Wall time, AMR / uniform | Less wall time |
|---|---|---|---|---|---|
| Sedov blast (3D), 32 + 2 | uniform 128 | 1.5e+08 | 16.5× | 230 / 2351 s | 10.2× |
| Sedov blast (3D), 32 + 1 | uniform 64 | 3.7e+07 | 4.8× | 54 / 182 s | 3.4× |
| Shock tunnel, 16 + 3 | uniform 128 | 1.7e+08 | 8.1× | 143 / 849 s | 5.9× |
| Double Mach, 48 + 3 | uniform 384 | 2.3e+08 | 6.7× | 151 / 712 s | 4.7× |
| Double Mach, 48 + 2 | uniform 192 | 5.2e+07 | 3.8× | 34 / 96 s | 2.8× |
| Detonation, 64 + 2 | uniform 256 | 1.5e+08 | 3.0× | 132 / 303 s | 2.3× |
| EAST nozzle (2T), base + 2 | uniform 4 | 1.3e+08 | 2.9× | 276 / 701 s | 2.5× |
| Scramjet inlet, 16 + 3 | uniform 128 | 9.2e+08 | 2.5× | 689 / 1332 s | 1.9× |
| Lehr's sphere (H2–O2), 32 + 2 | uniform 128 | 3.3e+08 | 1.7× | 2011 / 4103 s | 2.0× |
| Forward step, 40 + 2 | uniform 160 | 1.9e+08 | 1.8× | 148 / 206 s | 1.4× |
| Flat plate (viscous), 24 + 1 | uniform 48 | 2.3e+08 | 1.4× | 280 / 402 s | 1.4× |
| Hakkinen SWBLI (viscous), 32 + 1 | uniform 64 | 2.9e+08 | 1.1× | 369 / 404 s | 1.1× (about even) |

*Whole runs on 4 MPI ranks of an Azure D8as_v4 (4 cores). Double Mach and the two viscous cases are at tag v0.2.1, the others at v0.1.0, on
an older gdtk. "32 + 2" is a base of 32 cells and 2 levels. The two runs of each pair come from one session, but Azure can change the processor each time the
machine starts, so compare the savings, not the seconds, between rows: double Mach ran on an EPYC 7763, the viscous cases on an EPYC 7452 (means of two rounds
within 0.4%), and the processor of the others was not recorded. Made by
[fig3-runs.sh](docs/figures/fig3-runs.sh) and [savings.py](docs/figures/savings.py).*

**AMR pays when the features fill a small part of the domain.** An AMR cell-step costs about 1.3× a uniform one on these ranks
(the median), so small savings in cells can be lost again: Hakkinen's interaction is about even, 9% faster than uniform here but 5% slower
in December's runs, which were about twice as fast, probably on another processor. Lehr's sphere gains more
time than cell-steps because its uniform run is unusually slow per cell-step; why was not investigated.

## Quick start

You need Linux, the [tools gdtk needs](https://gdtk.uqcloud.net/docs/getting-started/prerequisites/) (including the LDC
compiler), and Python 3 with numpy and matplotlib.

**1. Get gdtk and this package, and apply the patches** (they are for one gdtk commit):

```bash
cd ~
git clone https://github.com/gdtk-uq/gdtk.git
git clone https://github.com/huntsman33/lmr-block-amr.git
cd gdtk && git checkout 65ea885b
for p in ~/lmr-block-amr/patches/*.diff; do git apply "$p"; done
```

**2. Build `lmr` with AMR, then `lmr-amr`** (about 9 minutes on a laptop; both install into `~/gdtkinst`). Without an AVX2 processor, leave
out `MCPU`.

```bash
cd ~/gdtk/src/lmr
make FLAVOUR=fast OPT=-O3 MCPU=x86-64-v3 WITH_AMR=1 AMR_DIR=$HOME/lmr-block-amr install
cd ~/lmr-block-amr && make GDTK_SRC=$HOME/gdtk/src install
```

**3. Set the environment:**

```bash
export DGD=$HOME/gdtkinst
export PATH=$PATH:$DGD/bin
export DGD_LUA_PATH=$DGD/lib/?.lua DGD_LUA_CPATH=$DGD/lib/?.so
```

**4. Run the double Mach reflection** with 2 levels (about 35 s on a 20-thread laptop), check it and draw it:

```bash
cd ~/lmr-block-amr/examples/double-mach
./run-study.sh amr 2
./run-study.sh validate
python3 ../../docs/figures/double_mach.py study/amr-L2 study    # writes study/double-mach-amr.png
```

The check prints the density and pressure behind each shock beside three-shock theory (its L1 column compares with the finest
uniform run, and reads 0 until there is one, e.g. from `./run-study.sh uniform 192`). For ParaView, run `lmr-amr vtk` in `study/amr-L2` and open `lmrsim/vtk-amr/amr.pvd`; colour by `level` to see the mesh.

## Add it to your own case

In the job script (and in the grid script, if walls are curved):

```lua
require 'amr'
config.amr = {
   enabled = true,
   max_level = 2,                                            -- finest cells: 1/4 of the base mesh's
   sensor = "density_jump+pressure_jump+velocity_jump",      -- refine where any of these jumps
   f_refine = 0.02, f_coarsen = 0.01,                        -- by more than 2% between neighbouring cells
   block_size = {8, 8},
}
```

Then prep and run as usual. These thresholds are a cautious start; raising them, or using only the variable that matters, makes the run
cheaper. [Using lmr-block-amr](docs/usage.md) covers the sensors, restarts, MPI, subcycling, steady runs and history points.

## How it works

Each block of the base mesh is the root of a tree. A block that needs refining is replaced by 4 children (8 in 3D) with the
same number of cells each, as in ForestClaw and Parthenon. Every block is then an ordinary structured `lmr` block, and the solver's own
fluxes, boundary conditions and chemistry work on it unchanged. Neighbours differ by at most one level, and fluxes are
corrected where they do, so that nothing is lost between them.

![A mesh of 8 by 8-cell blocks, one block's tree, and ghost cells and fluxes at a coarse-fine face](docs/img/method-schematic.png)

*(a) and (b) are from a real mesh of the [forward step](examples/forward-step). In (c) to (e), ghost cells are dashed; values are read at the solid
dots and set at the hollow ones. Made by [method.py](docs/figures/method.py).*

## Limitations

- **Structured grids only.** Unstructured base blocks are refused.
- **In-loop runs refuse** solid domains, moving grids and user-defined source terms. Under MPI, transient runs need an explicit
  update scheme.
- **Curved walls are followed** for grids built from surfaces (2D) or volumes (3D) in the grid script. Refined blocks of imported
  grids and grid arrays keep the base mesh's shape.
- **Offline adaptation (`lmr-amr adapt`) of curved 3D meshes** does not keep a uniform flow exactly uniform where levels meet; in-loop
  adaptation does.
- **Not tested:** turbulence models, MHD, and speed on more than 4 cores.
- **Some cases are not converged with the mesh**, with or without AMR: the flat plate's heat flux, Lehr's sphere, and a steady cone on
  fine meshes. Hakkinen's bubble separates 4–5 mm earlier than measured on every mesh that resolves it. Each case's README says so.
- **Most timings above are from v0.1.0**, on an older gdtk. On the gdtk version used here, only double Mach, the flat plate and
  Hakkinen's interaction have been timed again; the other cases have had short checks and the newer sensor studies.

## Where things are

| Path | Contents |
|---|---|
| [docs/usage.md](docs/usage.md) | all the settings and commands |
| [examples/](examples/README.md) | the validation cases and their results |
| [patches/](patches/README.md) | the changes to gdtk's core, one by one |
| [EILMER_PATCH_AMR.md](EILMER_PATCH_AMR.md) | the design, and a record of each stage with its tests |
| [EILMER_AMR_PLAN.md](EILMER_AMR_PLAN.md) | the requirements, and an earlier cell-based design that was not built |
| `lmramr.d`, `forest.d`, `adapt.d`, `gridinterp.d`, `transfer.d`, `simfiles.d` | the `lmr-amr` command: the block tree, sensors, child grids and solution transfer |
| `regrid.d`, `startstate.d`, `coarsefine.d`, `halo.d`, `blocks.d`, `subcycle.d`, `richardson.d`, `post.d` | the runtime compiled into `lmr` |
| `lua/amr.lua` | the prep module behind `config.amr` |
| `amr_test.d`, [tests/](tests/) | unit tests (`make GDTK_SRC=~/gdtk/src test`) and run tests |
| [gpu/](gpu/README.md) | a separate GPU experiment; `lmr` itself does not run on a GPU |

## AI Disclosure

Claude Code was used to generate the majority of the code and documentation in this repo, including the patches to gdtk. The patches, build, unit tests and quick start have been checked on a clean clone of gdtk (commit 65ea885b). The example cases are validated against analytical solutions where possible, and otherwise against experiments or fine uniform meshes.  

## License

GPL-3.0-or-later, the same as gdtk. See [LICENSE](LICENSE).

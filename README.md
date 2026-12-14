# lmr-block-amr: block-structured AMR for Eilmer 5

Adaptive mesh refinement for [Eilmer 5](https://github.com/gdtk-uq/gdtk) (`lmr`)
as a **tree of fixed-size structured blocks**, in the style of ForestClaw and
Parthenon. Each base block is the root of a quadtree (2D) or octree (3D). A
refined block is replaced by 2^d child blocks of the same cell count, and the
leaves tile the domain, so every leaf is an ordinary `SFluidBlock`.

The package is meant to stay as self-contained as possible, touching the lmr
core only through a few essential hooks. The design is in
[EILMER_PATCH_AMR.md](EILMER_PATCH_AMR.md); §9 gives the current status.
[EILMER_AMR_PLAN.md](EILMER_AMR_PLAN.md) holds the requirements, taken from an
OpenFOAM AMR study, and an earlier cell-based design.

## Status: Stage A (offline steady adaptation)

`lmr-amr adapt` runs between steady Newton–Krylov solves:
1. converge on the base mesh;
2. `lmr-amr adapt` refines and coarsens whole blocks and writes a new simulation directory;
3. `lmr run` restarts from the transferred solution;
4. repeat.

What it does:
- **Forest:** 2:1 balance across faces, edges, corners and base-block joins, for any block-connection orientation.
- **Sensor:** pressure jump (or density jump), inside blocks and across block joins, with buffer rings.
- **Child grids:** cubic index-space interpolation. In 2D, vertices on curved boundaries are snapped onto the geometry that built the grid.
- **Solution transfer:** limited linear reconstruction on refinement; conservative averaging on coarsening.
- **Joins:**
  - same level: full-face copies;
  - coarse-fine: `exchange_using_mapped_cells`, with the cell mapping found by search.

Validation: [examples/](examples/), with theory comparisons and cost tables.

| Case | Result |
|---|---|
| Mach 3, 15° wedge | Base 32 + 2 levels with 8×8 blocks reproduces the uniform 128 mesh against oblique-shock theory, using 2.7× fewer cells and 7.2× fewer cell-steps |
| Mach 1.5, 20° cone | Passes Taylor–Maccoll at every resolution; fine meshes do not converge below ~2e-3, with or without AMR (open) |

Limitations:
- Shared-memory runs only: the mapped-cell search sees only blocks in the same process.
- Structured base blocks only.
- Curved-boundary snapping is 2D only.
- Coarse-fine joins are first order and not conservative.

These are the subjects of Stages B–E.

## Requirements

- A gdtk checkout and an installed `lmr` (`$DGD` set).
- LDC (the D compiler that gdtk uses).
- Python 3, for the validation scripts. The cone needs numpy and `gdtk.ideal_gas_flow`.
- **The core patch in [patches/](patches/)** applied to gdtk, for second-order runs with coarse-fine joins:

  ```
  cd ~/gdtk && git apply /path/to/lmr-block-amr/patches/0001-mapped-cell-gradient-guard.diff
  cd src/lmr && make FLAVOUR=fast install
  ```

  Without it, `exchange_convective_gradient_phase2` copies least-squares gradients that structured blocks never allocate, and the run segfaults. It is the first of the hooks intended for upstream gdtk.

## Build and install

```
make GDTK_SRC=~/gdtk/src install   # lmr-amr to $DGD/bin (INSTALL_DIR), amr.lua to $DGD/lib
make GDTK_SRC=~/gdtk/src test      # unit tests
```

## Use

In the job file given to `lmr prep-sim` (and in the grid script, for curved-boundary snapping):

```lua
require 'amr'
config.amr = {enabled=true, max_level=2, block_size={8, 8}, f_refine=0.1, f_coarsen=0.05, buffer_blocks=1}
```

Then:

```
lmr prep-grid --job=grid.lua && lmr prep-sim --job=job.lua && lmr run
lmr-amr adapt --out=lmrsim-next && mv lmrsim lmrsim-cycle0 && mv lmrsim-next lmrsim && lmr run
```

`lmr-amr help` lists the options. Each one overrides `config.amr`.

For steady runs on fine structured meshes, set `config.epsilon_van_albada = 1.0e-6`. With the default (1e-12), Newton–Krylov can freeze in a limit cycle; see [examples/wedge/README.md](examples/wedge/README.md).

## Layout

| Path | Contents |
|---|---|
| `lmramr.d`, `forest.d`, `gridinterp.d`, `transfer.d`, `simfiles.d` | `lmr-amr` (D) |
| `lua/amr.lua` | prep-time module (`config.amr`, curved-boundary data) |
| `examples/` | wedge and cone validation studies |
| `amr_test.d` | unit tests (`make test`) |
| `tests/` | the curved-boundary snapping test |
| `patches/` | changes needed in the gdtk core |

In gdtk itself, this directory would sit at `src/lmr/amr`, and `lua/amr.lua` at `src/lmr/lua-modules/amr.lua`.

## License

GPL-3.0-or-later, the same as gdtk. See [LICENSE](LICENSE).

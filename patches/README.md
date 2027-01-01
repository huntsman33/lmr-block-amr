# Changes to the gdtk core

Plain diffs against gdtk `master` at 65ea885b (2026-12-23); the [README](../README.md) shows how to apply them.
Versions for the older gdtk e8d014b5 are in tag v0.1.0. All but `0001`, `0011` and `0012` act only in an
`lmr` built with `WITH_AMR=1`: their code sits inside `version(amr)`, apart from a few flags that change nothing without it.

| Patch | What |
|---|---|
| `0001-mapped-cell-gradient-guard` | `exchange_convective_gradient_phase2` skips least-squares gradients that structured blocks never allocate; without it, second-order runs with `--joins=mapped` segfault |
| `0002-amr-build-switch` | `make WITH_AMR=1` adds `-version=amr` and the sources in `$(AMR_DIR)/amr_files.mk` (`AMR_DIR` defaults to `src/lmr/amr`) |
| `0003-amr-bc-factory-hooks` | the boundary-condition factories build the AMR effects named in the config (hook H9) |
| `0004-amr-time-loop-hooks` | `timemarching.d`: set up in-loop AMR and restore an adapted snapshot on restart (H3), regrid at the top of the step (H4), write each snapshot's block layout (H5) |
| `0005-amr-mpi-hooks` | under MPI: refresh the proxies of remote coarse-fine partners after each ghost-cell exchange (H10, `simcore_exchange.d`), and reflux once the remote fine fluxes are in (H11, explicit fixed-grid step) |
| `0006-amr-post-processing-hook` | `FlowSolution` (`flowsolution.d`) reads an adapted snapshot with its own blocks, so `snapshot2vtk`, `extract-line`, `probe-flow` and the rest work on in-loop runs, run blocks of any size included (H6) |
| `0007-amr-base-mpimap-hook` | `initLocalBlocks` (`init.d`): with in-loop AMR, a base-block `mpimap` that does not fit the number of MPI ranks gives way to the package's own spread, so runs start and restart on any number of ranks (H12) |
| `0008-amr-newton-krylov-hooks` | `newtonkrylovsolver.d`: set-up and restart (H3), regrid when a cycle is due and start the new mesh afresh (H7), regrid instead of stopping while cycles remain (H7), each snapshot's block layout and whole-directory snapshot rotation (H5), and the MPI reflux in the residual (H11) |
| `0009-amr-subcycling-hook` | `timemarching.d`: with subcycling, the AMR driver chooses the coarse time step and steps each level itself (H8) |
| `0010-amr-history-hooks` | `history.d`: a history point keeps one file while its cell changes with the mesh (H13); `timemarching.d`: no forced garbage collection after each history or loads write in in-loop runs (H14) |
| `0011-faster-stepping` | not an AMR hook: the makefile takes `OPT` and `MCPU`. (Its other part, skipping a face average that structured blocks overwrite, is in gdtk itself since 9f4ce29.) |
| `0012-faster-ghost-copies` | not an AMR hook: a full-face copy between same-level blocks remembers whether its neighbour is on the same MPI rank (instead of searching the rank's block list in every exchange, which grows with the square of the number of blocks), and ghost cells encode their conserved quantities only for block marching. Identical results; an AMR cell-step about 10% cheaper on one rank ([EILMER_PATCH_AMR.md](../EILMER_PATCH_AMR.md) §18) |
| `0013-amr-copy-exchange-hooks` | `simcore_exchange.d`: after the core exchanges viscous gradients, shock detector values and turbulent viscosity across block joins, the same-level copies of run blocks take them too (H15–H17), so viscous runs merge as fully as inviscid ones |

- **Faster builds:** `OPT=-O3 MCPU=x86-64-v3` (patch `0011`) needs a processor with AVX2. With the skipped face average, now in
  gdtk itself, it was 1.2–1.4× faster, with identical results ([EILMER_PATCH_AMR.md](../EILMER_PATCH_AMR.md) §17).
- **Without `WITH_AMR=1`,** `lmr` rejects the conservative joins as an unknown effect type; use
  `lmr-amr adapt --joins=mapped` with it.

# Origin and Roadmap

MORPH has no release yet. This page records where it comes from, the decisions that shaped it, and the work that is
open.

## Where MORPH comes from

MORPH was the mesh-motion component of FUSS, `src/lib/morph`, behind one rule: it must never use a FUSS module, so
that extracting it would be a directory move rather than a rewrite. The first commit of this repository, `40f4849`,
copies 14 files from FUSS commit `2943354329820c795d715323a42eace656c58924` (branch `worktree-porous-pyrolysis`,
2026-10-23, on FUSS's origin), byte for byte: `src/lib/morph/` became `src/lib/`, and `src/lib/morph/test/` became
`test/unit/`. The copied files then had the same git blob hashes in both repositories. From the same FUSS commit
MORPH later took the three `cmake/` flag files, also verbatim, and adapted:

- the build: the LTO archiver block of FUSS's `CMakeLists.txt` (lines 44 to 71), `install.sh`,
  `test/check_build_config.sh` and the guard script;
- the driver's input layer: FUSS's `Registry.f90`, `Backend_INI.f90` and `Read_Ini.f90`, renamed.

## Decisions

1. **A standalone copy, now FUSS's only one.** FUSS builds this repository instead of a copy of its own, as its git
   submodule `lib/MORPH`: its `CMakeLists.txt` adds the submodule (or the tree `MORPH_PATH` names) with
   `add_subdirectory`, which configures `MORPHL` only, with FUSS's flags, and FUSS's library links it. FUSS still calls
   MORPH through `src/lib/numerics/space/Adapter_Morph.f90` alone, and its `test/run_morph_guards.sh` runs this
   repository's guards on the submodule. An edit here reaches FUSS when FUSS moves its submodule pin; the drift guard
   that compared the two copies (`test/check_sync.sh`) went with FUSS's copy. On GitHub, the submodule is on FUSS's
   branch `worktree-porous-pyrolysis`, not yet on its `main`.
2. **A repository of its own**, https://github.com/open-hydra/MORPH, of which FUSS pins a commit.
3. **Interior geometry only.** MORPH fills the cells `1..N` of each block. The ghost-cell metrics
   (`BC_Connect_Metrics`, `BC_Symmetry_Metrics` and `BC_Extrapolate_Metrics` in FUSS's `Lib_Metrics.f90`) need the
   block connectivity and stay in FUSS.

## What has been added since

| Date | Work |
|------|------|
| 2026-10-24 | The library `MORPHL` and the driver `bin/MORPH`, `morph_domain_t`, the test suite and the guards |
| 2026-10-27 | The smoothed interior of `nodeshift` (`interior = line` or `smooth`) |
| 2026-11-23 | `Morph_Run`, the whole run in one call; the events and the `given` law; the wall as one surface across the blocks; the CI |
| 2026-11-24 to 2026-11-28 | The level-set step and reinitialisation on a 2-D grid; the grid of blocks on ranks; the narrow band |
| 2026-11-29 to 2026-12-03 | The front and the distance; the speed in the band; the fill of new blocks; the band that follows the front; the inert field and the start-up; the wall nodes |
| 2026-12-04 to 2026-12-17 | The regression's start, and its wall from a mesh one cell thick; the crests of the wall nodes; hold; the checks of a sub-step |
| 2026-12-18 to 2026-12-23 | The end of a wall in the wall nodes: symmetry planes flagged as mirrors, the lost nodes, the ends walked to the front's crossing with a symmetry plane, the lost anchors on the tip of the front, the thin tips; the start's extension along the body's normal where the propellant's wedge at an end is wider than 90 degrees |
| 2026-12-24 | What the start keeps for the steps that follow, and the block vertices of the wall's map; the sub-steps of the regression (`Morph_Regression_Advance`), through the start's stroke and after it |
| 2026-12-25 | The speed of the front from the sides of the wall, a limited line per side; the state of a regression for a restart (`Morph_Regression_Pack`, `Morph_Regression_Unpack`) |
| 2026-12-26 | The faces that become inert on the casing or an inert plane (`FACE_INERT`); the regression exported by the facade; the fins that vanish all at once (`FIN_CONSUMED`) |

## Next steps

1. **The regression step.** The pieces of the surface regression are tested one by one, the start builds every
   field from a wall, the sub-steps chain the pieces after it, and a run is packed and restarted; the volume law of
   the interior nodes and the remeshing are still to come. Some of the event codes are
   reserved for them, and a chain with an inhibited segment is refused by the
   start until its nodes have a rule ([Surface Regression](../theory/regression/index.md)).
2. **The duplicated-kernel cleanup.** FUSS's `Lib_Metrics.f90` still holds its own copies of the kernels:
   `Check_Mesh_Type`, `Compute_Norm_Area` and `Compute_Metric_Tensor`. The last one is live: the three `BC_*_Metrics`
   call it from 18 sites. The two copies compute the volume with the same expression (FUSS keeps its absolute value,
   MORPH the block's sign times it), and they agree on `M`, the only ghost metric that is read. The ghost metrics stay in
   FUSS (decision 3), so the cleanup is no longer a port of `BC_*_Metrics` into MORPH. Instead:
    - make FUSS's `BC_*_Metrics` call MORPH's per-cell kernel. `Morph_Metric_Tensor` is public in `Morph_Metrics` but
      not exported by `Morph_API`, so the facade must export it first;
    - then delete the three legacy kernels.

    The gate: FUSS's `run_regression.sh -p 1 -k` unchanged, where only `volg`, which nothing reads, may move.
3. **Who owns `blk%node_old`.** At FUSS `2943354`, FUSS allocates `blk%node_old` on a moving mesh
   (`Mod_Allocate_Data.f90:118`) and frees it on remote blocks (`:336`). The adapter writes it (`Adapter_Morph.f90:233`),
   but it builds its own previous positions from the current nodes (`:179`), and nothing else in FUSS reads
   `blk%node_old`. In MORPH's `morph_domain_t` the previous positions belong to MORPH: `Morph_Update` copies `node`
   into `node_old` before applying the law. The options are:
    - FUSS holds a `morph_domain_t`, and `blk%node_old` goes;
    - FUSS keeps passing its own arrays to `Morph_Update` one block at a time, as it does today.

    FUSS's switch to this repository left it open. The first option waits on the ifx crash in `domain%free`
    ([Compilers](compilers.md)): hydra builds FUSS with ifx too.

Smaller items noticed during the copy:

- The driver's registry is a copy of FUSS's `Registry.f90`, and ICE carries a registry of its own: a fix to one
  reaches none of the others.
- `generate_markdown` in the registry has no caller in the repository: FUSS documents its keys through
  `src/app/docgen.f90`; the [Parameter Registry](../user/reference/registry.md) of this site was written with it from a
  program built outside the repository ([Contributing](contributing.md#input-keys)).
- The `>= 0` rule of `amp` is FUSS's, and, as in FUSS, the registry checks no rule on a vector key.

## Hydra's checkout on 2026-10-24

When MORPH was built inside hydra on 2026-10-24, hydra's five FiNeR dependency checkouts were still the clones of
2026-05-25, at the commits FiNeR `cfc9194` tracked (PENF v1.3.13, StringiFor v1.1.7, FACE v1.1.12, FLAP v1.2.13,
BeFoR64 v1.1.8), not at the pins; hydra's own `figaro build` moves them to the same pins
(`scripts/utils/finer_deps.sh`). Its `main` was 9 commits behind `origin/main`, which pins ORION `8cda645` where the
checkout held `5c32b73`: in the Fortran library `8cda645` changes the Tecplot ASCII reader and adds the STRANDID it
reads to `orion_data`. MORPH was accepted against `5c32b73`; a scratch build against `8cda645` also passed all 33
tests of the time and a Tecplot round trip.

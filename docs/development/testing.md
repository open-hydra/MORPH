# Testing

`test/CMakeLists.txt` registers the whole suite with ctest under three labels: the unit programs, the architecture
guards and the driver cases. An OpenMP build registers 114 tests; the CI runs them all on every pull request.

```bash
ctest --test-dir build -j 4              # 114 tests in an OpenMP build
ctest --test-dir build -L unit           # or -L guard, -L driver
ctest --test-dir build -R test_morph_ls  # one family, by name
./test/run_morph_guards.sh --build build # the guards without ctest, and the unit programs built standalone
./test/check_build_config.sh             # build/ against CMakePresets.json
```

| Label | Tests | What they check |
|-------|-------|-----------------|
| `unit` | 78 | The 26 unit programs at 1 and 8 threads, and the two outputs of each compared byte for byte |
| `guard` | 8 | The architecture of the library, the build configuration, the library embedded in another project |
| `driver` | 28 | `bin/MORPH` on three warped blocks, one run per law and per `nodeshift` variant at 1 and 8 threads, the two outputs compared, and seven runs that must be refused |

An 8-thread test asks ctest for 8 processors, so that `ctest -j N` does not oversubscribe a shared machine; the
programs that run simulated ranks, which are threads (the level-set programs on blocks, the regression's start, its sub-steps and its restart state),
ask for at least 4 and are stopped after 300 s if a rank is left waiting. In a build without OpenMP the 8-thread tests and the comparisons are not registered. Without Python 3.6 or
newer, CMake registers no driver test, with only a warning.

---

## Unit programs

Each program prints one line per check. A line that matches `FAIL` fails its test (ctest's
`FAIL_REGULAR_EXPRESSION`), and every program but `test_morph_regression_init` also ends with `error stop 1` on a
failed check. `test/unit/run_unit.sh` runs a program in a directory of its own (some programs write files) with
`OMP_NUM_THREADS` set, and keeps its output, which `test/same_files.sh` compares between 1 and 8 threads.

| Program | Checks | Page |
|---------|--------|------|
| `test_morph_gcl` | The GCL of one distorted cell under arbitrary motion; exact zeros; the unit cube | [Geometry and GCL](../vv/geometry.md) |
| `test_morph_block` | The update of a block over 200 steps: the static law bit for bit, the GCL every step, shared faces | [Geometry and GCL](../vv/geometry.md) |
| `test_morph_nodeshift` | The line law: GCL, the swept volume $-A\delta$, the pinned face, the grading, a consumed line | [Geometry and GCL](../vv/geometry.md) |
| `test_morph_orient` | The first failing cell reported; a left-handed block the mirror image of a right-handed one, bit for bit; the block's sign kept; the cell rule, and a cell that is not finite refused; the normals take the block's sign on a distorted first cell and on one with a face of zero area; FUSS's ten cells within 32 u; the GCL far from the origin | [Geometry and GCL](../vv/geometry.md) |
| `test_morph_handed_pair` | Two blocks sharing a face, the second numbered backwards along i and along j (left-handed): its sign; the surface built across the face, the orientation map honoured; the wall faces turned into their block; the nodes bit for bit; on a mesh where every operation is exact, the volumes bit for bit and the swept volumes equal; on a warped mesh, the volumes and the conservation defect within tolerances borrowed from `test_morph_orient`; two copies of a node one unit apart stay so through the set-up, the surface build and the two laws | [Geometry and GCL](../vv/geometry.md) |
| `test_morph_smooth` | The smoothed interior beside the line law: equal on straight lines, the equilibrium, the maximum principle, 2-D planes, the refusals | [Smoothed Interior](../vv/smoothing.md) |
| `test_morph_events` | The event list: an event below the limit stops, at the limit it does not; `count`; growth; `clear` | |
| `test_morph_given` | The `given` law: the copy rule ($-0.0$ kept), the `pending` order, the shapes | |
| `test_morph_run` | `Morph_Run` against the loop it replaces, written out, bit for bit for every law; the observer; the tolerance; the failures and the refusals; zero steps; the bump | |
| `test_morph_surface` | `Morph_Surface_Build` and `Morph_Fixed_Masks` on small meshes read through `MORPHBC`, the numbers counted by hand | |
| `test_morph_bc` | The reader of the MORPH boundary file: a valid file with every code, five broken ones refused with their own message | |
| `test_morph_ls` | The level-set kernels | [Level-Set Kernels](../vv/regression/level-set.md) |
| `test_morph_ls_blocks` | The grid of blocks and its exchanges | [Grid of Blocks](../vv/regression/blocks.md) |
| `test_morph_ls_band` | The narrow band | [Narrow Band](../vv/regression/narrow-band.md) |
| `test_morph_ls_reinit_blocks` | The reinitialisation on blocks | [Reinitialisation on Blocks](../vv/regression/reinitialisation.md) |
| `test_morph_ls_distance` | The front, its zero level on blocks, the distance | [Front and Distance](../vv/regression/front.md) |
| `test_morph_ls_velocity` | The speed in the band | [Speed in the Band](../vv/regression/velocity.md) |
| `test_morph_ls_fill` | The fill of new blocks | [Fill of New Blocks](../vv/regression/fill.md) |
| `test_morph_ls_band_follow` | The band that follows the front | [Band That Follows the Front](../vv/regression/band-follow.md) |
| `test_morph_ls_startup` | The inert field and the start-up | [Inert Field and Start-Up](../vv/regression/startup.md) |
| `test_morph_ls_nodes` | The wall nodes | [Wall Nodes](../vv/regression/wall-nodes.md) |
| `test_morph_ls_nodes_end` | The wall nodes where a wall ends | [Wall Nodes](../vv/regression/wall-nodes.md) |
| `test_morph_ls_checks` | The checks of a sub-step | [Checks of a Sub-Step](../vv/regression/checks.md) |
| `test_morph_regression_init` | The regression's start, and its wall from a mesh one cell thick | [Regression Start](../vv/regression/start.md) |
| `test_morph_regression_advance` | The regression's sub-steps | [Regression Sub-Steps](../vv/regression/substep.md) |
| `test_morph_regression_state` | The regression's state for a restart | [Restart State](../vv/regression/state.md) |

`test_morph_surface` and `test_morph_bc` write MORPH boundary files and read them with the driver's reader, so they
link `MORPHBC` as well as `MORPHL`; the others link `MORPHL` only, like any other consumer of the library.

---

## Guards

The value of MORPH as a separate component rests on a few rules staying true as code is added: it never depends on
FUSS, it never stops, it does no I/O. A design rule nobody checks decays, so `test/run_morph_guards.sh` checks them
mechanically, in milliseconds. It is FUSS's script, adapted to the standalone layout and split into named guards.

| Test | Checks |
|------|--------|
| `guard_no-fuss` | No MORPH source uses a `FUSS_` module |
| `guard_no-stop` | No `stop` or `error stop` in `src/lib` |
| `guard_no-io` | No `print`, no `write` or `read` on a unit, no `open`, `close`, `inquire` or `flush` in `src/lib` |
| `guard_lib-isolated` | `src/lib` uses no module but `iso_fortran_env`, `omp_lib` and `Morph_*`: no ORION, no FiNeR |
| `guard_wall-clean` | The library compiles standalone, with no other source on the path, and `gfortran -Wall` prints nothing at all |
| `guard_wall-clean-app` | The driver compiles against the modules of the build tree, and `-Wall` prints nothing but one false positive (below) |
| `guard_build-config` | The build tree matches `CMakePresets.json` (`test/check_build_config.sh`); skipped in a tree that is not the preset's `build/` |
| `guard_embed` | `MORPHL` in another CMake project (`test/embed`), from a parent with a module directory and from one without: only `MORPHL` is configured, and a probe translates a unit cube |

The two `-Wall` guards compile with GNU flags and are registered only with gfortran. `guard_wall-clean-app` drops one
gfortran 12 warning, `'.<name>' is used uninitialized`: a compiler false positive on the hidden length of any
deferred-length character array passed to an `intent(out)` dummy, as FiNeR's are. A reproducer of 19 lines in two
files, without FiNeR, shows it too. A Fortran name cannot start with `.`, so no warning about the code itself can be
dropped this way.

`guard_build-config` exists because a build tree once rebuilt with a hand-written `cmake` line instead of the preset
(in FUSS) got CMake's defaults, the opposite of the preset on two options that change results, and the binary
configured, compiled and ran without a single complaint. MORPH's CMake defaults are `USE_OPENMP` OFF and `USE_TECIO`
OFF, and the preset also names the ORION and FiNeR trees the build was made against.

Without arguments `run_morph_guards.sh` runs every guard, and one more, `units`: the unit programs built with the
library sources and `gfortran -O2`, run at 1 and 8 threads with the same output, as FUSS's script does (ctest builds
the unit programs itself, so it does not register this one). The guards that compile list the library's files in
dependency order: a new file of `src/lib` must be added there, and they refuse a list that does not cover `src/lib`.

---

## Driver cases

Seven inputs, each run at 1 and 8 threads by `test/driver/run_case.sh`, checked by `verify.py`, and compared between
the two runs; plus seven refused runs. See [Driver Cases](../vv/driver.md) for what is checked and measured.

---

## On GitHub

`.github/workflows/ctest.yml` builds and runs the suite for every pull request to `main`, every push to `main`, the
merge queue, and by hand:

1. on Ubuntu 24.04 (a named release, so the job changes only with that line), with the image's CMake, git and
   Python and the distribution's `gfortran`;
2. ORION `5c32b73` and FiNeR `09adb98` cloned from GitHub;
3. `./install.sh build --compilers=gnu --use-openmp` against them;
4. a check that at least 114 tests are registered: without Python 3.6 or newer CMake would drop the 28 driver tests
   with only a warning. **Raise that floor when tests are added**;
5. `ctest --test-dir build --output-on-failure --timeout 600 -j $(nproc)`.

`.github/workflows/docs.yml` builds this site in strict mode on every pull request that changes it, and publishes it
on every push to `main` ([Contributing](contributing.md#documentation)).

---

## Adding a test

1. **A unit program.** Write `test/unit/test_morph_<name>.f90`: one line per check, `PASS` or `FAIL`, and
   `error stop 1` on a failure, as the other programs do; an output that does not depend on the number of threads
   (print bits, checksums, counts, not timings). Add its name to the list of programs in `test/CMakeLists.txt`; if it runs simulated ranks,
   add it to the pattern that asks for 4 processors and a 300 s limit.
2. **A driver case.** Add `test/driver/multiblock/input-<name>.ini` and the checks of its law to `verify.py`, then
   the name to the list of driver cases in `test/CMakeLists.txt`; a run that must be refused goes through
   `morph_refusal(<name> <ini> <exit status> <pattern>)`.
3. **The floor.** Raise the number of registered tests that `.github/workflows/ctest.yml` requires.
4. **The documentation.** A page or a row in [Verification & Validation](../vv/index.md), and the
   [Testing](testing.md) tables.

# MORPH

MORPH (Mesh mOtion, Remeshing and Positioning Handler) is the mesh-motion component of FUSS, as a
solver of its own. It works on structured multi-block meshes of hexahedra and does geometry only:

- moves the nodes of a block under a motion law (`static`, `prescribed`, `translation`, `nodeshift`);
  under `nodeshift` the nodes between the receding face and its opposite follow either their grid
  line or an elliptic smoothing of the face displacement (`interior`, below);
- rebuilds each cell's geometry: the signed volume (divergence theorem, four triangles per face), the
  metric tensor, the face normals and areas, and `dl`;
- returns the volume each face swept during the step, and the discrete geometric conservation law
  (GCL) residual `|(V_new - V_old) - sum_f dV_swept(f)|`, which is round-off (about 1e-16 relative);
- checks the mesh quality (an inverted cell, a Jacobian sign flip).

It has two parts:

| target | what | depends on |
|---|---|---|
| `MORPHL` (`libMORPHL.a`) | the library, `src/lib`: the kernels of FUSS's `src/lib/morph`, plus `morph_domain_t`, `Morph_Run` (the whole run in one call), the `given` law, the event list, and the wall as one surface across the blocks with its planes and fixed nodes | `iso_fortran_env` (and `omp_lib`) only |
| `MORPH` (`bin/MORPH`) | the driver, `src/app`: reads a mesh, moves it for a number of steps with one call to `Morph_Run`, writes it | MORPHL, ORION (mesh I/O), FiNeR (`input.ini`) |

The library never stops and does no I/O. Every entry point returns a `morph_status_t` and leaves the
decision to its caller. It uses no FUSS module. The guards check all three rules (see Test).

## Decisions

1. **A standalone copy, now FUSS's only one.** MORPH was copied from FUSS's `src/lib/morph`. FUSS
   now builds this repository instead, as its git submodule `lib/MORPH`, and keeps no copy of its own.
2. **A repository of its own.** MORPH is https://github.com/open-hydra/MORPH; FUSS pins a commit of it
   as its submodule `lib/MORPH`.
3. **Interior geometry only.** MORPH fills cells `1..dim` of each block. The ghost-cell metrics
   (`BC_Connect_Metrics`, `BC_Symmetry_Metrics` and `BC_Extrapolate_Metrics` in FUSS's `Lib_Metrics.f90`)
   need the block connectivity and stay in FUSS.

## Layout

```
CMakeLists.txt          MORPHL always; when top-level also ORION, FiNeR, the driver and the tests
install.sh              build / compile / update (FiNeR's dependencies)
cmake/                  FUSS's flag files, verbatim
src/lib/                the library (MORPHL)
  Morph_API.f90           the facade: the only module a solver needs to use
  base/ metrics/ motion/ quality/   FUSS's kernels; new: base/Morph_Events.f90, motion/Morph_Motion_Given.f90
  motion/Morph_Smooth.f90 the smoothed interior of the nodeshift law (new)
  core/Morph_Block_m.f90  Morph_Init and Morph_Update, moved out of the facade unchanged
  domain/Morph_Domain.f90 morph_domain_t: the multi-block mesh state, its boundaries and its wall (new)
  surface/                the wall as one surface across the blocks, its planes, the fixed-node masks (new)
  levelset/               the level-set kernels on a 2-D grid: the WENO-Z / Godunov / RK3 step and the
                          reinitialisation; the grid of blocks split among ranks, its ghosts and the
                          step on blocks; the front as segments, its zero level on blocks, the nearest
                          point (a tree of boxes), the signed distance, the speed in the band and
                          the fill of the blocks the band activates, the band that follows the
                          front, the inert field and the start-up, the wall nodes (new)
  regression/             the regression's start from a 2-D wall, and that wall from a mesh one cell
                          thick (new)
  parallel/               the exchange between ranks: the interface the library calls and its caller
                          implements (no MPI in the library), one rank's, and simulated ranks for the
                          tests (new)
  run/Morph_Run.f90       Morph_Run: the law installed, every step taken, checked and shown to an observer (new)
src/app/                the driver (MORPH)
  main.f90                read, call Morph_Run, write
  config/                 input.ini: the registry (FUSS's pattern) and Register_Morph
  io/Morph_IO.f90         the mesh through ORION: PLOT3D or Tecplot ASCII
  io/Morph_BC_IO.f90      the reader of the MORPH boundary-condition file, library MORPHBC (not read by the driver yet)
  io/Morph_Output.f90     the driver's observer: the GCL log, the step lines, the snapshots
test/
  CMakeLists.txt          the ctest suite
  unit/                   FUSS's three unit programs, verbatim, the new ones and their runner
  driver/                 run_case.sh and the multiblock case: generate.py, verify.py, input-*.ini
  run_morph_guards.sh     the architecture guards
  check_build_config.sh   the build tree against CMakePresets.json
```

## Build

Run `install.sh` from this directory:

```bash
git clone ../../../lib/third_party/FiNeR <somewhere>/FiNeR       # once: a FiNeR of MORPH's own (below)
./install.sh build --compilers=gnu --use-openmp --include-finer=<somewhere>/FiNeR
                       # wipes build/, fills FiNeR's dependencies, builds, writes CMakePresets.json
./install.sh compile   # incremental rebuild from CMakePresets.json
```

`CMakePresets.json` holds the absolute ORION and FiNeR paths of the last `install.sh build`, so it is
written by the build and ignored by git, as in FUSS. `test/check_build_config.sh` checks `build/`
against it.

`build` options are `--compilers=intel|gnu`, `--use-openmp`, `--use-tecio`, `--include-orion=<ORION tree>`
and `--include-finer=<FiNeR tree>`. Set `CMAKE_BUILD_PARALLEL_LEVEL=<n>` for a parallel build. There
is no MPI, because MORPH is rank-agnostic. By default ORION and FiNeR are hydra's
(`../../../lib/ORION` and `../../../lib/third_party/FiNeR`), the same layout ICE uses. The binary trees
of ORION and FiNeR are created inside MORPH's own build tree.

**Compilers.** MORPH is tested with gfortran 12.2.1. With ifx 2023.1 (`--compilers=intel`) it builds,
but 9 of its 31 tests fail and the 4 comparisons that depend on them do not run (the -Wall guards
are gfortran's and are not registered). The three reasons were found on 2026-10-24 and are not fixed:

- ORION writes PLOT3D values with list-directed output. gfortran writes 17 significant digits, which
  read back to the same bits; ifx writes 15 or 16. Every check of `verify.py` that compares the output
  bit for bit with the input or with the law then fails.
- `nodeshift` stopped at its first step with `allocatable array is already allocated` (`Set_Shift` in
  `main.f90` then; the allocation is now in `Morph_Run`'s law setup, `src/lib/run/Morph_Run.f90`, not
  tried again with ifx). This is an ifx bug: an `allocate( law, source = <structure constructor> )` that omits
  an allocatable component can leave that component with a non-null address, so `allocated()` says
  no and the next `allocate` says yes. The smoothed interior adds a second such component to the
  law, `dsp`, which its first step allocates after the same `allocated()` test; not checked with ifx.
- `prescribed` ends in a segmentation fault inside ifx's runtime, in the deallocation of the blocks
  by `domain%free`, under `-fiopenmp` only. Freeing each component of each block first avoids it; the
  cause is not known.

**FiNeR's dependencies, and why MORPH has its own FiNeR.** FiNeR v2.2.0 tracks none of its five
dependencies (PENF, StringiFor, FACE, FLAP, BeFoR64), although its CMake still adds them from
`src/third_party/`. Before configuring, `install.sh build` (or `install.sh update`) clones each
dependency into the FiNeR tree it is given, at the commit FUSS's `install.sh` pins. A dependency found
at another commit is **moved** to the pin, and the move is printed
(`finer_deps: <dep> moved <old> -> <new>`). hydra's own FiNeR holds other commits of all five, so
`./install.sh build` with the default FiNeR moves hydra's checkouts and changes what hydra's next
build compiles. Point `--include-finer` at a clone of your own, as above.

**hydra's checkout on 2026-10-24.** Its five FiNeR dependency checkouts were still the clones of
2026-05-25, at the commits FiNeR `cfc9194` tracked (PENF v1.3.13, StringiFor v1.1.7, FACE v1.1.12,
FLAP v1.2.13, BeFoR64 v1.1.8), not at the pins; hydra's own `figaro build` moves them to the same pins
(`scripts/utils/finer_deps.sh`). Its `main` was 9 commits behind `origin/main`, which pins ORION
`8cda645` where the checkout holds `5c32b73`: in the Fortran library `8cda645` changes the Tecplot ASCII
reader and adds the STRANDID it reads to `orion_data`. MORPH was accepted against `5c32b73`; a scratch
build against `8cda645` also passes all 33 tests and a Tecplot round trip.

ORION is only read. With `--use-tecio`, however, ORION builds TecIO inside its own source tree, so the
default is off: the driver reads and writes ASCII.

**MORPH as a library.** A solver can add this directory with `add_subdirectory` and link `MORPHL`.
In that case only `src/lib` is configured, with the parent's flags; ORION, FiNeR, the driver and the
tests are left out. The `.mod` files go to the parent's `CMAKE_Fortran_MODULE_DIRECTORY` when it sets
one, and to `<build>/…/src/lib/modules` when it does not; a target that links `MORPHL` finds them
either way. The `guard_embed` test builds such a parent both ways.

## Test

```bash
ctest --test-dir build -j 2              # 99 tests in an OpenMP build
ctest --test-dir build -L unit           # or -L guard, -L driver
./test/run_morph_guards.sh --build build # the guards without ctest, plus the unit programs built
                                         # standalone with gfortran -O2, as FUSS's script does
./test/check_build_config.sh             # build/ against CMakePresets.json
```

| label | tests | what they check |
|---|---|---|
| `unit` | 63 | `test_morph_block`, `test_morph_gcl` and `test_morph_nodeshift` (FUSS's), `test_morph_smooth` (the smoothed interior, below), `test_morph_events`, `test_morph_given`, `test_morph_run`, `test_morph_surface`, `test_morph_bc`, `test_morph_ls` (the level-set kernels, below), `test_morph_ls_blocks` (the level-set grid of blocks and its exchanges, below), `test_morph_ls_band` (its narrow band, below), `test_morph_ls_reinit_blocks` (the reinitialisation on blocks, below), `test_morph_ls_distance` (the front, its zero level on blocks and the distance from it, below), `test_morph_ls_velocity` (the speed in the band, below), `test_morph_ls_fill` (the fill of new blocks, below), `test_morph_ls_band_follow` (the band that follows the front, below) `test_morph_ls_startup` (the inert field and the start-up, below) `test_morph_ls_nodes` (the wall nodes, below), `test_morph_ls_checks` (the checks of a sub-step, below) and `test_morph_regression_init` (the regression's start and its wall from a mesh, below) at 1 and 8 threads, plus the 1-thread and 8-thread outputs compared byte for byte. `test_morph_surface` and `test_morph_bc` write MORPH boundary files and read them with the driver's reader (MORPHBC); each run works in a directory of its own |
| `guard` | 8 | `no-fuss`: no source uses a `FUSS_` module. `no-stop`: no `stop` or `error stop` in `src/lib`. `no-io`: no `print`, no `write`/`read` on a unit, no `open`/`close`/`inquire`/`flush` in `src/lib`. `lib-isolated`: `src/lib` uses only `iso_fortran_env`, `omp_lib` and `Morph_*`. `wall-clean`: the library compiles standalone and `gfortran -Wall` prints nothing. `wall-clean-app`: the same for the driver against the tree's modules. `build-config`: the tree matches the preset. `embed`: MORPHL in another CMake project (`test/embed`). |
| `driver` | 28 | `bin/MORPH` on a three-block warped mesh (`generate.py`: 4x6x4 + 6x2x4 + 6x4x4 cells, three conforming interfaces), one run per law at 1 and 8 threads, three more for the nodeshift variants (the uniform recession smoothed, a bumped recession smoothed, the same bump under the line law), then the two outputs of each compared, plus seven runs that must be refused. A nodeshift run must also show its interior in `run.log`, and a smoothed one the smoothing's settings and its report under the step lines |

**On GitHub.** `.github/workflows/ctest.yml` runs the same build (`install.sh build --compilers=gnu
--use-openmp`, against ORION `5c32b73` and FiNeR `09adb98` cloned from GitHub) and all the tests above
on Ubuntu 24.04: for every pull request to `main`, every push to `main`, the merge queue, and by hand.
It fails when fewer than 99 tests are registered: without python3 >= 3.6, CMake drops the driver tests
with only a warning. Raise that floor when tests are added.

**The driver gate.** In every step of every run the discrete-GCL residual that MORPH logs must stay at
or below 1e-14 relative. FUSS's moving cases give ~1e-15; the measured maximum on this mesh is 4.1e-16
(gfortran 12.2.1, `-O3 -march=native -flto`, 1 and 8 threads), and up to 2.4e-15 with ifx 2023.1. A
real GCL defect does not hide at that level. In scratch builds, dropping one face's swept volume gave
2.0e-2, and the driver itself stopped. An error of 1e-9 relative in one face's swept volume gave
2.0e-11: the driver's own `gcl-tolerance` (1e-10) let it through, and this gate failed it. A
prescribed law evaluated at the start of the step instead of the end kept the GCL at 4.1e-16, and the
node check below caught it (1.0e-4 m).

`verify.py` then checks each law against the mesh MORPH read. Its bit-for-bit checks need the exact
PLOT3D round trip of a gfortran build (Compilers).

- `static`: the output is the input, bit for bit, and every residual is exactly 0.
- `translation`: `vel*dt` is added once per step, bit for bit.
- `prescribed`: the output matches `x_ref + amp*sin(k.x_ref + omega*t_N + phase)` within 1e-15 m. The
  measured difference is 5.6e-17 m, one ulp; the compiler contracts the argument into FMAs.
- `nodeshift`: the receding face moves by its displacement per step (`nodeshift-vel*dt`, bit for
  bit; with the bump of `nodeshift-bump-vel` within 1e-15 m, measured 0, because the compiler may
  contract the bump's arithmetic into FMAs). The opposite face and the other blocks do not move.
  Then, by `interior`:
  - `line` (`input-nodeshift.ini`, `input-nodeshift-bump-line.ini`): the lines in between are
    compressed uniformly, each on its own: they match a replica of the law within 1e-15 m (measured
    1.4e-17 m, one ulp, in both cases).
  - `smooth` (`input-nodeshift-smooth.ini`, `input-nodeshift-bump.ini`): the four edges match the
    replica of the line law (measured 0); the `y` and `z` coordinates, which no face node moves in,
    are untouched bit for bit; and, in every step, from the snapshots `out-diter = 1` writes, the
    solved nodes are in spring equilibrium: the residual `|sum_q w (d_q - d_p)| / sum_q w` with
    `w = 1/|e|` on the step's old nodes is at most 1e-11 of the largest face displacement (ten times
    `smooth-tolerance`; measured 2.7e-13 and 1.9e-13), and every node's displacement lies between the
    prescribed ones (the maximum principle; measured excess 0). On this warped mesh the smoothed
    nodes depart from the line law's `s/L` blend by up to 1.5e-7 m per step with the uniform
    displacement (the lines are not straight) and by up to 9.9e-4 m per step with the bump (the
    centre of the face moves 4.5e-3 m per step).
- for every law, the nodes shared by two blocks hold the same bits in both blocks.

The refused runs cover each exit status of the driver:

| exit status | refused run |
|---|---|
| 1 | an unknown key; a three-component key given two values; a `nodeshift-block` that names no block and a `smooth-omega` of 2 (both refused by `Morph_Run`) |
| 2 | a nodeshift that consumes a whole grid line; a smoothing allowed one sweep (`smooth-maxit = 1`, status 9, its message showing the `smooth-tolerance` of the input) -- MORPH statuses |
| 3 | a `gcl-tolerance` below round-off |

`guard_build-config` is skipped in a tree that is not the preset's `build/`. `wall-clean-app` drops one
gfortran 12 warning, `'.<name>' is used uninitialized`. It is a compiler false positive on the hidden
length of any deferred-length character array passed to an `intent(out)` dummy, as FiNeR's are. A
reproducer of 19 lines in two files, without FiNeR, shows it too. A Fortran name cannot start with
`.`, so no warning about the code itself can be dropped this way.

**The level-set kernels** (`src/lib/levelset`, `test_morph_ls`) are the first pieces of the surface
regression: one step of the level-set equation over a whole 2-D grid (fifth-order WENO-Z derivatives,
Godunov's upwind Hamiltonian, the three-stage strong-stability-preserving Runge-Kutta step), and the
safety reinitialisation with its trigger, the mean eikonal error near the front. Their order of
operations is fixed: built without fused multiply-adds (`-ffp-contract=off`), they give the same bits
as any implementation of the same formulas in the same order. The test uses grids of spacing
h = 1/32 with power-of-two origins and slopes, so that its exact checks are exact by construction.
Measured with gfortran 13.3 on aarch64, release flags:

- WENO-Z: on cubic data, the exact derivative within 0.58 eps of the largest one (bound 8 eps); next
  to a jump, the closed form of its weights within 1 eps (bound 32 eps); on flat data, 0; on data
  scaled by 2^20 or 2^-20, the value scaled, bit for bit (the epsilon scales with the data);
- Godunov's |grad phi|: on a linear field, exact at every node in both branches; at the bottom of a
  valley, 0 exactly for a front moving along +n and 1 - 2.08e-13 for one moving along -n (bound
  1e-12);
- one step: on a plane front, phi + dt; on a cubic profile, p(x + dt), which only a third-order step
  gives (a second-order one misses 5.96e-8); both exact in this build (bounds 4 and 8 eps of
  max |phi|). A zero velocity, +0 or -0, leaves phi untouched, bit for bit;
- a circle of radius 32 h, solid inside and fluid inside, over a stroke of h: the error at the nodes
  within 2h of the front is 1.50e-8 h and 1.75e-8 h, the same within 5.5e-6 (relative) for sub-steps
  of h/4, h/10 and h/100 (bounds 1e-6 h and 1e-3);
- the eikonal error: 0 on a linear field of unit slope, 1/32 on (x^2 - 1)/2, both exactly; the
  reinitialisation runs only when it is strictly above the threshold;
- the reinitialisation: the signed distance of a plane is a fixed point, bit for bit, and the -0 of
  an edge node keeps its sign; not run on the circle's distance (eikonal error 1.22e-4, threshold 0.03); on the circle's zero level with a
  gradient between 0.78 and 1.23, four iterations take the eikonal error from 0.0799 to 0.0226, the
  zero crossings along the grid edges move by 1.074e-3 h at most (bound 5e-3 h), and the eikonal
  error and the sum of phi recorded when the kernels were written come back within 1e-10 (relative;
  five gfortran builds spread them by 3.1e-16, a sum in another order could move them by 2.1e-12).

Each of the test's 40 checks fails under at least one of 67 deliberate changes of the kernels, and 66
of the 67 fail the test, before and after the reinitialisation's kernels were shared with the grid of
blocks (one of the changes had to be re-aimed: it took the correction's gradient from phi before the
step, which the shared kernel no longer receives, and now takes it from phi0). The other one cannot
change any result: the Godunov branch at the nodes
where V = 0, whose rate -V |grad phi| is a zero whose sign comes from V alone (|grad phi| >= 0).

**The level-set grid of blocks** (`levelset/Morph_LS_Grid.f90`, `parallel/`, `test_morph_ls_blocks`)
splits the same grid into blocks of nbn x nbn nodes (nbn >= 3), each block on the rank its caller
chooses. Before each stage of the step, the three ghost layers along each side of a block are filled
with the nodes of the block beyond it (copied when that block is on the same rank, swapped through
the exchange when it is on another) and, at the edge of the grid, with the extrapolation of the whole
grid; the corners are neither filled nor read. Every value a stencil reads is then the one it reads
on the whole grid, so the step on blocks gives the bits of the step on the whole grid, for any
blocks, any split among ranks and any number of threads. The library talks to the other ranks only
through `morph_exchange_t`: a swap of packed buffers with the contract of `MPI_Alltoallv`, an
allgather, and a sum of one partial per block taken in block order (the same bits for any number of
ranks). The caller implements it with its own MPI; `morph_exchange_serial_t` is one rank's.

The step is a collective: every rank checks its own arguments, then all share their verdicts and
whether V moves anything, in one allgather, so that either every rank leaves early or none does (a
rank that left alone would leave the others waiting in the next exchange). The test runs N ranks in
one process with `morph_exchange_sim_t`: each rank is a thread of a parallel region of N threads, and
a collective is: each rank writes its own mailbox, barrier, each reads all of them, barrier. Every
refusal of the simulated exchange is taken by all the ranks together: a team without one thread per
rank (`OMP_THREAD_LIMIT`, a call outside the region), a rank that is not its thread, counts or owners
that two ranks do not agree on. The library's own OpenMP loops, inside a rank's thread, are nested
regions, inactive by default. Built without OpenMP, the test skips the simulated ranks and says so.

Measured with gfortran 13.3 on aarch64, with the release flags (fused multiply-adds allowed) and with
`-ffp-contract=off`: in every case of the test the step on blocks gives the bits of the step on the
whole grid, at 1 and 8 threads (blocks of 3, 5 and 8 nodes; 1 to 20 blocks; 1 to 4 ranks, split as a
checkerboard, in halves, dealt in turn, with a rank that has no block, by rows, scattered). Under
`OMP_THREAD_LIMIT=2` the 9 checks that need 3 or 4 ranks fail, refused by the team check, and no rank
is left waiting. Each of the test's 50 checks fails under at least one of 120 deliberate changes of
the three new files, and 119 of the 120 fail the test (the 6 that remove a barrier of the simulated
exchange, in 20 runs out of 20). The other one cannot change any result: the zeroing of the step's
work array, whose corners no stencil reads.

**The narrow band** (`levelset/Morph_LS_Grid.f90`, `test_morph_ls_band`) keeps only some blocks active: they
hold phi and move, the others hold nothing. The active set is the same on every rank: all the blocks,
or the set given to `Morph_LS_Grid_Init`, then the set of each `Morph_LS_Grid_Update`, a collective in
which a block is active when at least one rank asks for it (the rank whose block the front approaches
asks for the blocks beyond it, whoever owns them). The ghosts toward an inactive neighbour come from
the block's own nodes and no message carries them: at every stage of a step `Morph_LS_Ghosts_Upwind`
takes them line by line from the speed, linear where the characteristics enter the block and quadratic
where they leave it (at the edge of the grid they stay linear, as on the whole grid). The update
returns, for each new slot, the slot its block had before (0 for a block just activated), and
`Morph_LS_Grid_Remap` moves any field of slots with it, leaving a NaN in the new slots for the caller to
fill. Every active node moves at its full speed. There is no window that slows the nodes far from the
front: a node whose speed is zero never changes, so it never comes back into the window, and the
levels ahead of a moving front pile up against it. The band then differs from the whole grid only by
the extrapolated ghosts at its edge and the values a block starts from; the caller chooses how far
from the front the inactive blocks stay, asks for the blocks and fills the new ones.

Why two kinds of ghosts: what the ghosts carry moves into the band where the characteristics enter
it (behind the front) and out of it where they leave (ahead of the front). In a Python emulation of
this scheme (240 x 240 nodes, blocks of 8 x 8, a block active when the front comes within 9.5 h of its
nodes, h the node spacing; times are the distance the front has moved, in h), on an expanding circle
after 39.9 h the band's front was 8.70e-5 h from the whole grid's with linear ghosts, 1.61e-6 h with
exact ghosts where the characteristics leave and linear ones where they enter, and still 8.70e-5 h
the other way round. Quadratic ghosts on every side brought it to 5.34e-7 h, but elsewhere the band
drifted 8100 h away from the whole grid (1330 h after 60 h on two merging circles). The switched
ghosts brought the front 30.4 to 109.5 times closer to the whole grid's than linear ones (an
expanding and a shrinking circle after 39.9 h and 75 h, an expanding circle with a speed from -1 to
1/2 after 39.9 h) and 2.8 times on the merging circles after 60 h, where the side behind the front
matters too; the largest distance elsewhere was the same as with linear ones, to three digits. With
the switched ghosts, blocks activated within 18.5 h of the front, filled with the exact solution and
dropped beyond 26.5 h, the band's front stayed within 4.3% of the whole grid's own error against the
exact solution every 6 h and at the end, on the expanding and the shrinking circle (to 39.9 h) and on
the merging circles (to 54 h); with linear ghosts no margin up to 24.5 h did (24.6% on the merging
circles at 24.5 h).

The test checks the band against an oracle written in the test on the whole grid (the ghosts of a
side from the whole grid when the block beyond is active, else extrapolated as above; then the
kernels' rate and stage), itself the step on the whole grid when every block is active, and
`Morph_LS_Ghosts_Upwind` alone on lines of integers, whose ghosts are exact in any build.

Measured with gfortran 13.3 on aarch64, with the release flags (fused multiply-adds allowed) and with
`-ffp-contract=off`: in every case of the test the band gives the oracle's bits, at 1 and 8 threads, and
the oracle with every block active gives the bits of the step on the whole grid. Each of the test's 62
checks but one fails under at least one of 72 deliberate changes of the band's code (25 in
`Morph_LS_Ghosts_Upwind`, 9 in the ghost fill it shares with the grid of blocks), and all 72 fail the
test: 69 with a failed check, 2 by a crash (an allocation not released before the next, a field read
before it is allocated) and 1 by the time limit (a rank that does not take another rank's refusal
leaves the others waiting). The other check is about the test's own fields: that the edges of two of
its bands hold lines where the characteristics enter and lines where they leave; it fails, alone, when
their speed is zero.

**The reinitialisation on blocks** (`levelset/Morph_LS_Reinit.f90`, `test_morph_ls_reinit_blocks`)
runs the reinitialisation and its trigger on the grid of blocks, every block active or a band. The
computations at the nodes are kernels on one block with its three ghost layers and a flag for each
side: a side that faces the edge of the grid or an inactive block is an edge, where the gradients are
one-sided and no node is cut, as on the edges of the whole grid. The routines on the whole grid call
the same kernels on one block with four edges. On blocks, `Morph_LS_Halo_Fill` fills the ghosts
without V (the nodes of the block beyond, linear toward an inactive block and at the edge of the
grid): those of phi0 once, then at every step those of phi and, with the correction, those of the
step; phi is assigned at the end only, so a refusal or a failed exchange leaves it untouched on every
rank. With every block active the reinitialisation on blocks gives the bits of the whole grid's, for
any blocks, any split among ranks and any number of threads. On a band, a node's value after k steps
depends only on the nodes within L1 distance 4k (WENO-Z reads 3 nodes along each axis, the
correction one more): the nodes farther than that from every inactive node get the bits of the whole
grid started from the same phi. When the band has been updated to the blocks within M of the front
just before, a node within 2 h of the front is farther than M - 2 h from every inactive node (L1 is at
least the distance), so it keeps those bits while 4 iters <= M/h - 2: with the band's margin of
18.5 h, up to 4 iterations, the default. These are distances, not values of phi: where |grad phi| is
g rather than 1, a band and nodes chosen by |phi| reach M/g and 2 h/g, and the bound becomes
4 iters <= (M/h - 2)/g.

The measure sums each block in node order, then the blocks in block order with the exchange's
ordered sum: the same bits on every rank, for any split and any number of ranks and threads, and on
one block covering the grid the bits of the whole grid. On several blocks the additions come in
another order than on the whole grid, which moves the last bits (within 2 (n+1) u E, n the nodes in
the band, u = 2^-53). Every rank checks its own arguments and all share their verdicts in one
allgather; iters, beta and the trigger's threshold are compared between the ranks bit for bit, since
a rank given other iters would make another number of exchanges and leave the others waiting.

In a Python emulation of these kernels on the cases of the narrow band (240 x 240 nodes, blocks of
8 x 8 active within 18.5 h of an expanding circle after 39.9 h, 304 of 900, of a shrinking one after
39.9 h, 180, and of two merging circles after 36 h, 364; phi the exact distance times a factor from 1
to 2, so that the reinitialisation has work to do), 4 and 6 iterations on the band and on the whole
grid from the same phi: no node farther than 4 iters from the inactive nodes differed in its bits, the
farthest that differed was at L1 distance 8 and 12, and none of the 676 to 1370 nodes with
|phi| <= 2 h differed; E on the band had the bits of E on every block. Built with `-ffp-contract=off`,
the Fortran code gives the emulation's bits in four cases (scattered blocks of 5 with and without the
correction, every block of 4, a checkerboard of blocks of 3), at 1 and 8 threads.

The test checks, bit for bit: every block active against the whole grid (blocks of 3, 5 and 8; 4
steps with the correction, 3 without, 0); bands (one block alone, a checkerboard, a frame, scattered
blocks, a ring) against an oracle written in the test on the whole grid, which gives each block the
ghosts the band reads and calls the public kernels; the reach after 2 and 4 steps; the measure against
the oracle's sum and the whole grid; 2 to 4 simulated ranks, one of them with no active block,
against one; the trigger below, at and above its threshold; the refusals, phi untouched (a grid whose
Init was refused among them, on one rank and on one of two); an exchange that fails at each of its
collectives, and the number of collectives of each kind. One check has a
single node in the band, at a corner of the grid, so that E is that node's term alone: across a
linearly extrapolated ghost the central difference is the one-sided one in exact arithmetic, and the
sums of the other checks absorb the rounding by which they differ. Measured with gfortran 13.3 on
aarch64, with the release flags and with `-ffp-contract=off`: its 50 checks pass at 1 and 8 threads,
with the same output (37 without OpenMP, the simulated ranks skipped). Each of the 50 fails under at
least one of 128 deliberate changes of `Morph_LS_Reinit`. The test catches 84 of them (77 with a
failed check, 4 by a crash, 3 by the time limit: ranks that do not compare their iters, or a rank
that ignores the others' refusals, make different numbers of exchanges and wait for each other), 67
that `test_morph_ls` does not; the two together catch 124. The other 4 cannot change any result: each drops the setting of values that
nothing reads (the ghosts of the measure and of phi0 on the whole grid, whose sides are all edges;
the ghost corners of phi0 on blocks; the distance of the subcell fix on edge nodes, which are never
cut), and each passes the whole suite.

**The front and the distance from it** (`levelset/Morph_LS_Distance.f90`, `levelset/Morph_AABB.f90`,
`test_morph_ls_distance`) hold the front of the level set as oriented segments, phi > 0 (the fluid) on
their left, and give the nearest point on it and the signed distance from it. A front is given by its
vertices and segments, or taken as the zero level of phi on the active blocks of the grid
(`Morph_LS_Contour`): a cell belongs to the block of its first node and enters when its four corners
are in active blocks; the point where the zero level crosses a grid edge is computed from the edge's
lower node, so the two cells that share the edge give it the same bits, and where phi is 0 at a node
the point is that node; phi <= 0 is solid (-0.0 too); a saddle is split by the mean of its four
corners, summed in a fixed order. The segments come in the order of block, then cell; those of length
zero (at nodes where phi is 0) are dropped; the vertices are the distinct end points in order of
first appearance. A cell with a corner in an inactive block does not enter, and when its other
corners differ in sign the zero level has reached the edge of the band: the contour is refused, on
every rank. Only those corners decide, so a zero level that lies wholly between the last active nodes
and the next is not seen: the band's margin keeps the front away from its edge. The contour is a
collective: each rank scans its own blocks with the ghosts of `Morph_LS_Halo_Fill` and the first node
of every active block (gathered once, for the cells at the corner of four blocks); the segments are
gathered on every rank and put in block order, so that every rank holds the same front, bit for bit,
for any split of the blocks. The grid of blocks holds the position of its first node (`x0`, an
optional argument of `Morph_LS_Grid_Init`: the origin when absent, refused when not finite).

The nearest point on a segment is a kernel that returns the vertex itself at either end, so two
segments that meet there give the same squared distance; a tie goes to the lower index. The tree of
boxes gives the brute force's segment, parameter, point and squared distance, bit for bit, ties
included. The boxes are widened by 8 eps max|x|, and a box is skipped only when its squared distance,
less 8 eps of itself, exceeds the best one found: margins against a multiply-add fused in one of the
two computations and not in the other. The signed distance takes its sign from the segment's left
normal inside the segment and, at a vertex, from the sum of the left normals of the segments that
meet there, in segment order (the pseudo-normal); it is +0.0 on the front.

In a Python emulation of these routines, the Fortran code built with `-ffp-contract=off` gives the
emulation's bits in nine cases on blocks of 8, with spacings that are not powers of 2 (two of them
with an origin that differs per axis): a circle on every block; two merging circles on a band of 58
of 225 blocks; saddles of the four kinds; a row of zeros and a diamond with zero nodes (+0.0 and
-0.0); a front that leaves the grid. It compares the vertices, segments, neighbours, pseudo-normals,
lengths and tangents and, at 1564 to 2068 queries per case (16018 in all: at random, at every vertex
and midpoint, far away), the nearest point by brute force and by the tree and the signed distance. A
band whose edge the front crosses is refused by both.

The test checks, bit for bit: the kernels on values that make every operation exact (the crossing at
either end of an edge, +0.0 and -0.0, and inside; the nearest point before, inside and past a segment;
the stable sort of pairs); fronts given by hand (lengths, tangents, pseudo-normals whose sum depends
on its order, the segments before and after where a vertex joins one segment in and one out and where
it joins more; the break flags) and from end points; the zero level against an oracle written in the
test on the whole grid, which calls the public kernels: circles, saddles of the four kinds and three
whose centre value is 0 or > 0 only in the order of the sum, rows and nodes of zeros (+0.0 and -0.0),
fronts that leave the grid or lie in the first or the last block alone, blocks of 3, 5 and 8 nodes,
the band's edge refused with the first cell named, a zero level just beyond the band's edge not seen;
2 to 4 simulated ranks, with cells at the corner of four blocks of four ranks cut by the zero level
and a rank without active blocks; the tree against the brute force on all those fronts, on random
segments and walks, and on two parallel lines with a tie at every query halfway; the sign against the
even-odd rule on closed fronts; the refusals, taken by every rank, and an exchange that fails at each
of its collectives. Measured with gfortran 13.3 on aarch64, with the release flags and with
`-ffp-contract=off`: its 101 checks pass at 1 and 8 threads, with the same output (88 without OpenMP,
the simulated ranks skipped).

Each of the 101 fails under at least one of 140 deliberate changes of `Morph_LS_Distance` (117),
`Morph_AABB` (19) and the first node of `Morph_LS_Grid` (4). The test catches 131 of them: 123 with a
failed check, 8 by a crash. The 9 others are in the tree, and each passes the whole suite: six change
only which boxes are opened and in what order (no pruning, the farther child first, a leaf of one
segment, the split always along x, the split unsorted, the box distance along x only), which cannot
change the result; three remove the margins of the pruning and of the boxes (each, and both), which
guard against a multiply-add fused in one computation and not in the other: a rounding that the
test's fronts do not produce with this compiler.

**The speed in the band** (`levelset/Morph_LS_Velocity.f90`, `test_morph_ls_velocity`) carries a speed
given per segment of the front to the nodes of the band. Each segment holds a value, the mean of the
speed along it, and a slope along the arc (`Morph_LS_Velocity_Slopes`): the difference of its two
neighbours' values over the arc between their centres, one-sided with one neighbour, 0 with none; a
neighbour across a break vertex (an anchor, the edge of a patch, an interface between materials) does
not count, so nothing is smeared across it. At a point of a segment the speed is its value plus the
slope times the arc from the segment's centre (`Morph_LS_Velocity_At`), so its mean along the segment
is the value. A nearest point at a vertex where one segment comes in and one goes out goes to the
segment on the node's side of the bisector of their tangents, and on the bisector to the lower index
(`Morph_LS_Velocity_Vertex`): where two segments carry different speeds, each node takes its own
side's. `Morph_LS_Velocity_Extend` gives every node of the rank's active blocks the speed at its
nearest point on the front, found with the tree of boxes, as V = -(that speed), the speed of the step.
Each node is computed on its own and nothing talks to another rank, so the bits do not depend on the
split of the blocks among ranks or threads. The tree must be built from the front given: one of
another size is refused, one of another front of the same size is not seen.

In a Python emulation, the Fortran code built with `-ffp-contract=off` gives the emulation's bits in
five cases: a circle with three breaks and the zero level of two merging circles (520 segments) on
a 240 x 240 grid of blocks of 8 (h = 1.2/239) with inactive blocks; three open polylines with five
breaks on the same grid; a square with a break at each
corner, on nodes of a grid of spacing 1/32, with queries on the diagonals out of its corners (ties of
the vertex rule); a vertex with two segments in and two out. It compares the slopes; at 1557 to 2580
queries per case (8966 in all: at random, at every vertex and midpoint, far away) the segment,
parameter and speed after the vertex rule; and V at every node of the active blocks (163456 in all).

The test checks, bit for bit: linear values on a straight front whose lengths, values, origin and
spacing are dyadic, so that every operation is exact with or without fused multiply-adds (the slopes,
the speed at five points of each segment, the mean, the two segments at each inner vertex); a
one-segment front and two separate segments; values 1, 1, 5, 5 with and without a break between them;
the vertex rule at a right-angled corner with a break, the incoming segment listed first and second,
on either side of the bisector and on it, from either segment, and without the break (the speed then
continuous); an open end and a vertex with two segments in and two out; a segment index of 0 and of
ns + 1 (no point moved, a NaN for the speed); V on a grid of blocks with inactive blocks against an
oracle that calls the public kernels at every node, for an ellipse with breaks, a square whose corners
put nodes on the bisectors (the lower index's speed there) and an open polyline along a row of nodes
(one speed per column: constant along the normals); a rank with no active block; each refusal with
its code and message, the results untouched; 2 to 4 simulated ranks, one of them with no active
block. Measured with gfortran 13.3 on aarch64, with the release flags, with `-ffp-contract=off` and
with the bounds checked: its 47 checks pass at 1 and 8 threads, with the same output (39 without
OpenMP, the simulated ranks skipped).

Each of the 47 fails under at least one of 86 deliberate changes of `Morph_LS_Velocity`. The test
catches 84 of them: 83 with a failed check (among them s and t shared by the threads of the loop over
the nodes: caught in 20 runs of 20 at 4 threads), 1 by a crash (the guard against a segment index
outside the front removed: a read outside the front's arrays). The 2 others change only the order
of the operations, in the slope's denominator and in the speed's product, which the test cannot see:
a release build may fuse a multiply and an add, so the test compares the kernels with themselves.
Each passes the whole suite, and the cross-check against the emulation, built with
`-ffp-contract=off`, fails on both.

**The fill of new blocks** (`levelset/Morph_LS_Fill.f90`, `test_morph_ls_fill`) gives the blocks that
the band's update activates their first phi: at each node, the signed distance from the zero level of
the Catmull-Rom bicubic of phi as it was before the update, rather than from the piecewise-linear front.
The bicubic of a 4 x 4 block of nodes (`Morph_LS_Bicubic`) reproduces any polynomial of degree 2 or
less along each axis; at a point (`Morph_LS_Fill_Eval`) it reads the 4 x 4 nodes around the point's
cell, the cell limited along each axis so that they stay in the grid. From the node's nearest point on
the front (`Morph_LS_Fill_Value`), 4 Newton steps along the gradient reach the bicubic's zero level;
there 8 steps of the secant, along the tangent, find the point of the level where the node's offset is
normal to it, and the value is the node's distance from that point, with the sign of its distance from
the front. The numbers of steps are fixed and every rank reads the same gather, so the bits of a node do
not depend on the rank or the thread. A node whose iterations read a node not gathered, meet a zero
gradient, or reach a point not finite or more than 1e9 cells from the grid's first node along an axis
falls back to its signed distance from the front, and is counted.

The values are read from a gather made before the update (`Morph_LS_Fill_Gather`): the active nodes
within 3 nodes of a corner of a cell that the zero level cuts, collected on every rank with their phi,
so a filled block reads phi of before only, never another filled block. The iterations read within 1
node of those corners on the fronts measured; a cell limited at the edge of the grid reads one node
further (its 4 x 4 nodes shifted inward by one), and the radius leaves one to spare.
`Morph_LS_Fill_Blocks` fills the slots given, after `Morph_LS_Grid_Update` and `Morph_LS_Grid_Remap`,
and counts the fallbacks of all the ranks. Both are collectives: every rank checks its own arguments and
all share their verdicts, so either every rank refuses or none does. A fallback compares the NaN that
marks a node not gathered, or divides by a zero gradient: a build that traps invalid operations or
divisions by zero stops there (none of this repository's builds traps them).

In a Python emulation, the Fortran code built with `-ffp-contract=off` gives the emulation's bits in 13
cases on a 240 x 240 grid of blocks of 8 (h = 1.2/239), the band before the update the blocks with a
node within 16h of the zero level, after it also those with a node of the solid within 34h: a growing
circle, two merging circles and a shrinking disk, each after 1 to 180 steps of the level-set equation
(10 cases); a circle across the two low edges of the grid and one across the two high edges (87 to 111
nodes per edge whose start lies in a limited cell); a case with two blocks crossed by the zero level
taken out of the gather (535 fallbacks, as in the emulation). It compares the zero level, the gather
node by node (43705 nodes around 5480 cut cells in all) and the values of the 1388 new blocks (88832
nodes), with the count of fallbacks.

The test checks: the kernel, bit for bit, on the 9 monomials x^p y^q (p, q <= 2) and a sum of them at
dyadic places inside the cell and up to 2 cells beyond it (every operation exact); the bicubic of a
gather at a point, on a grid of 12 x 8 nodes from a cubic (which it does not reproduce, so the cell
counts): the cell chosen inside, on a grid line, at each edge of each axis, at a corner and beyond the
grid, and each fallback with the value and the gradient zero; the distance on a 128 x 128 grid (h =
1/64): straight zero levels along each axis, where the nearest point of every node is a vertex on a grid
line (the exact distance, bit for bit), one at 45 degrees (within 4 eps), a circle (the nodes 18.5h to
32.5h from it within 7.45e-5 h of the exact distance, where the bicubic's level lies), and starts 0.4 to
0.6 radians off the foot on a circle that the bicubic reproduces, its gradient 2R long, the nodes inside
and outside it (within 16 eps R; 2.50 eps R measured); each fallback with its cause and the value sd (a
saddle, a node missing in the start's cell, a node missing only on the secant's path, a parabola without
zero); the sign, negative where sd is +0.0 or -0.0; on a grid of 80 x 72 nodes with four circles (inside
the grid and across three of its edges) and a zero level on a row of nodes, the gather against an oracle
on the whole grid node by node, and Gather, Update, Remap and Fill_Blocks against an oracle that calls
the public kernels at every node of the new blocks (`Morph_LS_Nearest_Brute`, `Morph_LS_Signed_Value`,
`Morph_LS_Fill_Value`): the same bits, the other slots untouched, every node falling back to sd with the
gather emptied, the oracle's values and count with one block of it removed; a zero level along the edge
of an inactive block (no cell with a corner in it cut); a cell at the corner of four blocks cut by the
node across the corner alone; each refusal of both with an input that no later refusal rejects, the
gather empty, phi untouched, the count 0; an exchange that fails at each of its calls; 2 to 4 simulated
ranks (cut cells at the corner of four blocks of four ranks, one of them cut by a node of another rank
alone; a rank with no active block; the gather emptied on 3 ranks): the same gather on every rank, the
bits and the count of one rank. Measured with gfortran 13.3 on aarch64, with the release flags, with
`-ffp-contract=off` and with the bounds checked: its 62 checks pass at 1 and 8 threads, with the same
output (53 without OpenMP, the simulated ranks skipped).

Each of the 62 fails under at least one of 209 deliberate changes of `Morph_LS_Fill`. The test catches
203 of them: 197 with a failed check (among them three that change the OpenMP clauses of the loop over
the nodes: the count not reduced, the cause shared, the distance and the value shared, each caught in 20
runs of 20 at 4 threads), 6 by a crash (a read or a write outside an array: the first nodes of the
blocks not collected, the table of places not cleared or its places not counted, the list of cut cells
not grown, a mark not limited to the grid along y or to the rank's active blocks). The 6 others stay
within the test's tolerances: three change only the order of the operations (in a weight, in a term of
the bicubic, in the secant's step), one multiplies by the reciprocal where the unit tangent divides, one
stops the secant a step early and one keeps the older point where the secant's last two residuals are
equal. The test cannot pin those bits: a release build may fuse a multiply and an add, so the test
compares the kernels with themselves, or with a tolerance. Each passes the whole suite, and the
cross-check against the emulation, built with `-ffp-contract=off`, fails on each.

**The band that follows the front** (`levelset/Morph_LS_Band.f90`, `test_morph_ls_band_follow`) decides,
after each step, which blocks hold phi, and fills those it adds. A block is wanted when the least distance
of its nodes from the front, the piecewise-linear zero level of phi after the step, is at most a
threshold: `m_on` for an inactive block, `m_off` for an active one, so that with `m_on <= m_off` a block
switches on within `m_on` of the front and off only beyond `m_off`. The distance of a node is the one to
its nearest point on the front; the least is taken over the squared distances, then one square root.
Bounds settle a block without measuring its nodes when the distance of the centre of the box of the
nodes, minus or plus the box's half diagonal, lies beyond the threshold or within it by more than 1e-9 h.
The distance to a set moves no more than the point that measures it, so the bounds hold, and the slack
covers the roundings: on the test's grids, checked block by block against every node, and in the
cross-check below, they changed no decision. `Morph_LS_Band_Block` decides one block and says whether it
measured every node.

`Morph_LS_Band_Follow` is the update after a step, a collective: the zero level (`Morph_LS_Contour`), the
tree of its segments, the decision of each block of this rank, active or not, the gather of phi, the new
set (`Morph_LS_Grid_Update`, each rank asking for its own blocks), phi moved to its slots and the blocks
just activated filled (`Morph_LS_Fill_Blocks`). It returns, for each new slot, the slot its block had
before, for the other fields the caller keeps by slot, and the count of the fill's fallbacks. Every rank
has the same front, so the decisions and the new set do not depend on how the blocks are split. The
thresholds are arguments. Every rank checks its arguments (a grid not initialised, phi not allocated or
not the grid's, an exchange not the grid's, grids of different sizes on different ranks, a threshold to
switch on not finite or not positive, one to switch off not finite or below it) and all share their
verdicts; then the zero level, an empty front and the gather may refuse. Every refusal comes before the
new set, with the grid and phi untouched; an exchange that fails in the fill, after the new set, returns
its status with it.

In a Python emulation of the band in a loop of steps, the Fortran code built with `-ffp-contract=off`
gives the emulation's bits at every step, on a 240 x 240 grid of blocks of 8 (h = 1.2/239), dt = 0.3 h,
V = -1, the thresholds 24.5 h to switch on and 32.5 h to switch off, the band at the start every block
within 24.5 h of the zero level: a growing circle and a shrinking disk over 133 steps (39.9 h), two
merging circles over 180 (54 h). The emulation steps as the step on blocks does, bit for bit, takes the
zero level, decides by the rule above and fills as the fill's emulation does; after the start, 172 to
560 of the 900 blocks were active, 912 were switched on and 476 off, and no node fell back. It compares,
after each step and each update, the active blocks and two sums of the bits of phi over them, the count
of fallbacks and the blocks switched on and off, and every 20 steps phi on the whole grid.

The test checks, on a grid of 80 x 72 nodes (h = 1/32, x0(1) /= x0(2), every node coordinate exact): the
decision of every block against the least distance of its 64 nodes by the brute force, on the front of a
circle inside the grid, circles across an edge and across the two corners (the corner block wanted) and
a zero level at 45 degrees (where the bound below is tight at the node across the diagonal), at
thresholds from 0 to 24.5 h, at each block's own least distance (wanted, every node measured) and at
the number just below it (not wanted, every node measured), the blocks that the bounds must settle
settled by them; an empty front (no block wanted); the update against an oracle made of the public
kernels and the brute force on the four circles (the same set, slots, count and bits, no NaN, blocks
switched on and off; a second call changes nothing); the four cases of the hysteresis on a zero level
along a row of nodes, with the ties at both thresholds (the set written by hand, the new blocks the exact
distance); a growing circle over 60 steps, each followed by the update, against the oracle at every
step; each refusal with an input that no later refusal rejects, and its message (the grid and phi
untouched, the slots unchanged, the count 0); an exchange that fails at each of its calls; 2 to 4
simulated ranks, one of them without active blocks (the set, the count and the bits of one rank, also
over the 60 steps); a refusal on one rank taken by all; grids of different sizes on two ranks. Measured
with gfortran 13.3 on aarch64, with the release flags, with `-ffp-contract=off` and with the bounds
checked: its 38 checks pass at 1 and 8 threads, with the same output (with the bounds checked, apart from
the build's run-time notices of array temporaries in the step, whose number varies); 28
without OpenMP, the simulated ranks skipped.

Each of the 38 fails under at least one of 72 deliberate changes of `Morph_LS_Band`. The test catches 69
of them: 68 with a failed check (among them the threshold shared by the threads of the loop over the
blocks, caught in 20 runs of 20 at 4 threads), 1 by a crash (phi's allocation not checked: its shape is
then read). The 3 others change no result: the sign of the slack of the bound above (by the geometry of
the box, that bound lies at least (n - 2) h/sqrt(2) above the least distance of the nodes, n nodes along
a side: 4.2 h for blocks of 8, so no decision can move); every rank deciding every block rather than its
own (the front is the same on every rank, so is the union of the requests); the return after a refused
zero level removed (a refused zero level leaves the front empty, and the refusal of an empty front keeps
the first failure's status). Each passes the whole suite and the cross-check against the emulation.

**The inert field and the start-up** (`levelset/Morph_LS_Inert.f90`, `levelset/Morph_LS_Startup.f90`,
`test_morph_ls_startup`) give phi_I, the level set of the inert bodies, and phi at the start of the
regression. At each node of a rank's active blocks phi_I is the least of the signed distance from the
casing, a front with the propellant on its left (nearest point by the brute force, sign from the
pseudo-normals), and, for each plane, the distance (q - p).u with the plane's normal made unit; a node
whose nearest casing point is an open end of the casing is refused, so the casing must cover the grid.
`Morph_LS_Psi` composes the fluid boundary, min(max(phi_p0, phi), phi_I).

The start-up sets phi = phi0 + D, with D the displacement at the node's nearest point on the initial
burning front: per segment a value and the slope of `Morph_LS_Velocity_Slopes` (none across a break
vertex, so none across an interface between materials), and per node that point (segment and
parameter) and the node's material, which the caller gives (0 for a node outside every material). Where
the point lies on a segment of the node's material, or the node has none, D is that segment's linear
reconstruction, as the speed's. Otherwise the walk goes along the front both ways, adding the lengths,
to the first segment of the node's material, and D is that segment's line extended to the node's point
over the arc; the shorter arc wins, backward on a tie, at most one turn of a closed front. A node of a
material that no segment reachable has keeps its own segment's value and is counted as a fallback. With
a displacement uniform per material, D is the value of the node's material, to the bit. Neither routine
talks to another rank.

A Python emulation computes both node by node in the same order. Built with `-ffp-contract=off`, the
Fortran gives its bits on a 7-point star with a vertical interface between two materials at three
positions, two of them within 3.4e-7 of a vertex of the star (135424 nodes each, 2367 to 39012 of them through the
walk, no fallback), with a displacement uniform per material and with one linear in x per material (10
to 16 slopes not zero, so the walk extends lines that slope; the same formula with its parentheses
moved changes 1 to 46 nodes there), on two circles with a displacement linear in x (320 slopes, none
zero) and on a casing and a plane over an axisymmetric grain (38016 nodes); on the star the start-up
with a displacement uniform per material equals phi0 + c t0 with c the node's material's, to the bit.

The test checks, on a grid of 40 x 32 nodes with dyadic coordinates (every operation exact): phi_I of a
straight casing, of a stepped casing against the distances from the geometry (bit for bit), of
two planes with normals of length 2 and 4, of both together and of no body; psi; the start-up on a
straight front with a different linear displacement for each of two materials, every node of either
material on its own line, the walk backward and forward across the interface, a node on the interface
vertex, the material of the side, a displacement uniform per material, material 0, a material on no
segment (one fallback per node), that material on every other column (the fallbacks counted node by
node); on a closed front of six equal segments an equal arc both ways
(backward), a shorter arc either way, the extended line both ways and a material absent (the walk
stopped); on an open chain the material only backward though the forward arc to the open end is shorter;
each refusal with an input that no later refusal rejects, or its own message where the next refusal has
the same code (phi, phi_I and the count untouched); 2 to 4 simulated ranks (the bits of one rank).
Measured with gfortran 13.3 on aarch64, with the release flags and with the bounds checked: its 53 checks
pass at 1 and 8 threads, with the same output; 50 without OpenMP, the simulated ranks skipped.

Each of the 53 fails under at least one of 72 deliberate changes of the two modules (the inert value
is now computed in `Morph_LS_Inert_Value`, which the wall nodes share). In three rounds the test
catches 67, 67 and 66: 64, 64 and 63 with a failed check, 1 by the time limit (the walk without its
bound on a closed front), 2 by a crash (the shape of the nearest segments and their upper bound not
checked: they are then read out of bounds). Of the 11 that drop a variable from a loop's private list
or remove a reduction, each run 20 times at 8 threads, 5 are caught in every round, in 3 to 20 runs
of 20; the flag of a fallback shared, in 4, 1 and 0 runs of 20 (a race the test seldom shows). The 5
others: the reduction of the count of nodes beyond the casing removed (each write is a value read plus one, so the count stays above 0 and
the refusal holds; only the number in the message may change); the nearest point and the body of the
inert value shared (the field does not use them); the flag of a point beyond the casing shared, a
race between its assignment and its reading next to it that the test did not show in 20 runs.

**The wall nodes** (`levelset/Morph_LS_Nodes.f90`, `test_morph_ls_nodes`) follow the burning surface on
the zero level of phi, as chains of nodes (open, with their two ends on the inert bodies, or closed)
split into spans by anchors (fixed nodes, such as the corners of the grain). Each node keeps u, its
arc coordinate in its span. A step (`Morph_LS_Nodes_Step`) takes the gather of phi (the bicubic of
`Morph_LS_Fill`), its zero level and the tree built from it, the stroke ds since the last step and the
inert bodies as `Morph_LS_Inert_Field` takes them (the casing and the planes; `Morph_LS_Inert_Value`
now gives phi_I at a point with the body that gives it and its nearest point, `Morph_LS_Inert_Unit`
the unit normals). In order: Newton on the bicubic's zero level, 5 steps (an anchor's from kp,
below), each node's move capped at 3 ds; an open end slides along its body's tangent to the zero
level, and dies (counted, consumed) when it does not reach it; the anchors go to their crests (below);
a node behind a body goes to its nearest point on it; each span puts its inner nodes at u times its
length along the polyline of its nodes; an inner node on a body where the propellant is gone stays on
the body (inert), one within 3h of an anchor at its crest goes onto its side's line (below), the
others take 2 more Newton steps; the anchors, the ends and the first node of a closed chain without
anchors take their places from the first steps (an anchor at its crest from there).

With the anchors managed, nodes pass between the two spans of an anchor: dA and dB, the sides that
touch the anchor before and after it, change as the spans grow and shrink (every side of a span
scales with it, so a stretching given to the nodes is kept). The anchor keeps r0, the ratio dA/dB at
the start (or at its last passing). One node moved from the span after to the one before changes
dA/dB by about gA = (nA/(nA+1)) ((nB-1)/nB) for spans of nA and nB sides: when dA/dB over r0 passes
1/gA, a node passes that way (gB the other way, with the sides swapped), again until the ratio is back
in the band, in one direction in a step; the anchor stays where it is on the wall and the role moves
to the next node in the chain, the nodes passed go to its place, both spans resample their u on the
new number of sides (the old u interpolated at k n/n', so a span keeps its shape) and are spread
again, and r0 becomes the new ratio. Where the span that would give a node has one side left, the
anchor goes instead and the two spans become one, every node keeping its place (counted, merged; beside a
held node or an open end its last node passes, below).
The order is the chain's, anchor after anchor. The caller may hold nodes (hold, an optional flag per
node, such as the corners of its mesh blocks; refused at an open end). An anchor on a held node stays on
it: no node crosses it and no union removes it. A held node that is not an anchor moves with its span like
the others, until a passing brings an anchor onto it: the passing stops there. Where the span of one side
whose anchor goes ends on a held node, or at an open end still alive (the slide comes first), the last node
passes too: the other span, resampled on one side more, is spread over both. Left at its place, that node
would stay a sliver away from the held node or the end, which no node crosses; beside a symmetry plane (where
the edge between the flat top of a star's point and its flank reaches the plane) it could also land on the
plane on the gas side, count as inert and fold the chain along the plane. Beside a consumed end every node
keeps its place. Nothing here talks to another rank: with the same gather (and the same hold) every
rank moves the nodes to the same bits; each node is computed on its own within a step, so they do not
depend on the threads.

The crests (h the grid's spacing, given at the start). The bicubic rounds a sharp edge of the solid,
and Newton alone leaves an anchor inside the rounding, off the edge. At the start each anchor keeps,
per side, the first vertex of the wall where it turns by more than 0.45 degrees (a bend; concave or
convex for the solid, the chain running with the fluid on its left) and d0, the direction of that
side (the principal direction of the anchor and the nodes within 8h of arc, up to the bend). In a
step, at an anchor that reached the zero level (or was capped), each side takes its nodes on the
level between 3h and 8h from the anchor's place K, before the bend (3h before a convex one) and away
from the span's other anchor: where they extend at least 3h, their least-squares line (its
direction, turned as the old one, becomes d0), else the line through their mean along d0. Where
both sides have a line, the lines turn by at least 0.45 degrees and cross within 3h of K, the
anchor goes to their crossing (counted, crossed; else uncrossed, the anchor at K; an empty window
on either side: K, nothing counted), and its inner
nodes within 3h, before the bend, go onto their side's line (the foot), unless the foot is farther
from the node than the crossing. K, cut onto the bodies, is kept (kp): the anchor's next Newton
starts there, not from the crossing beyond the rounded level. A passing gives the new anchor the old
one's bends, d0 and kp; a union gives the anchors left the removed one's bends where they have
none, and d0 and the bend of the side between them where that side is one node long.

A Python emulation does every step node by node in the same order, the crests included. Built with
`-ffp-contract=off`, the Fortran gives its bits at every step (the places, the counts, d0, kp and the
bends) in 13 cases: the regression of a slotted grain and of a stepped grain in a casing (197 and 190
steps at 0.3 h, without and with the passing: 108 nodes passed on the slotted grain, 277 passed and 2
unions on the stepped one), a 7-point star shrinking (284 steps, a closed chain with an anchor at each
crest), and 8 closed fronts round solids with crests, 27 steps of 0.3 h: two trapezoids whose two
crests unite; a strip 8h wide whose crests unite as it is consumed (13 steps); a right-angled crest
whose side bends by 25 degrees 6h away, convex and concave; an edge rounded with a radius of 8h, whose
front runs out after 18 steps (the 9 steps after it refused, the nodes unchanged); straight crests of
140 and 60 degrees; four of the 8 with a burning rate that varies linearly along the wall, so that
their sides turn. Three more hold anchors: the slotted grain with both its anchors held (no node passed;
at every step the bits and counts of its run without the passing) and the stepped grain with one of its
three anchors held, then another (207 and 315 nodes passed at the others, one union each); the held
anchors stay anchors at every step. Fourteen more hold other nodes, 25 in all, 2 of them anchors at the start:
five cases of the slotted grain, three of the stepped one, four of the trapezoids, two of the strip. A
passing stops on a held node 19 times, in 12 of the 14, and at 4 unions the last node passes too
(one from the span before the anchor, three from the span after it). Six more burn a wall whose edge reaches
a symmetry plane: half a point of a 7-point star, its top flat, with the plane on a grid line and with the
plane between two lines (133 steps each), a rectangular fin burnt past the step at which it vanishes
(27 steps), half a tooth (the test's, 16 steps), and the second star and the fin mirrored. There, and in one
case of the stepped grain, the edge's anchor goes beside an open end alive: seven unions, four at the first end
of a chain and three at the last. While the wall is there (the fins up to step 17) no two consecutive sides of
these six chains turn by more than 90 degrees; with the node left at its place the emulation folds the star
between two lines at all 107 steps from the union on, and the tooth at 7 of 8. Two unions on the stepped
grain are beside a consumed end. In all 7505 crossings of these 36 cases, none refused. The branches no case
reaches (a side of length zero or a chain turning back at the start, d0 none, turned or zero, lines nearly
parallel, a crossing beyond the gate, the near nodes stopped at a bend or taken by a nearer anchor, the foot
refused) are the test's.

The test checks, on straight fronts with dyadic coordinates between two planes, on products of lines
(the bicubic exact: a corner of the solid moving along its bisector, a pillar, a step), on lines that
turn by about 0.45 degrees and on a circle: u and r0 at the start (sides of 1/16 and 1/8, a side of
length zero); the bends and d0 at the start (concave and convex, turns of 0.4 and 0.5 degrees, a side
of length zero, a chain turning back, a curved side, places whose squares overflow); with the passing
off, and with the ratio inside the band either way, nothing passes; one node passing each way, with
the places, u, the anchor, r0, d0, kp and the bend after it; three passing in one step until the
giver has one side, and no union in that step; the union of a span of one side, either side of the
anchor, with the d0 and the bends it passes; two anchors on a chain (the second sees the span the
first left; 6h apart, their windows empty); anchors held (one that would pass, and one that would unite,
stays where it is: the bits and counts of the step with the passing off; of two anchors that both pass,
the one held stays while the other passes); held nodes that are not anchors (a passing that stops on one
after one node and after two, each way, with the bits of the step whose ratio asks for no more, and passes
nothing in the next; held nodes it does not reach change no bit; two anchors about one, the first stops on
it and the second unites with it a step later); a union beside a held node, each way (u and the places by
hand; held at the far end of the span that receives, it changes no bit); a union beside the first end of an
open chain and beside the last, u by hand (alive: the last node passes too, and goes halfway in a chain of two
sides; consumed before the step or in it: every node keeps its place, as beside free anchors at the first and
the last node of a closed chain's list); half a tooth beside a symmetry plane, its edge burnt onto the plane
(from the union on the chain in order, the sides beside the plane even, no node inert); an inert anchor; the
front moved by less and by more than 3 ds (capped, the ends consumed); at the corner the crossing, kp, the
feet, the gate, an empty window, the line along d0, d0 turned and zero, the least-squares line, a plane that
cuts the crossing (the foot refused), a capped anchor; lines turning by 0.4476, 0.4500023 and 0.4547 degrees
(refused, crossed, crossed); a window ending 3h before a convex bend, a node within 3h of two crossings, a
window across a turn under the threshold, a node past a concave bend; a closed chain whose anchor
passes a node across the chain's start, both anchors crossed, the bits of its places, u and r0 after
the step printed folded, so the 1- and 8-thread outputs compare them, and held, that anchor passing
nothing (the bits of the step with the passing off), and, across that start too, a passing that stops on a
held node, each way, and a union beside one; each refusal of the start and of the step with its
message, the nodes and the counts untouched (among them h not finite and positive, a gather of another
spacing, one hold flag too many or too few, hold at an open end: the first node, the last, each end of an
open chain after a closed one held at its own). Measured with gfortran 13.3 on aarch64, with the release
flags and with the bounds checked: its 152 checks pass at 1 and 8 threads, with the same output.

Each of the 152 fails under at least one of 270 deliberate changes of the module (85 of them written
before the crests, 48 for hold, 21 for the open ends). The test catches 259: 255 with a failed check, 4 by a
crash (the casing empty, not refused: the nearest segment of a casing with none is then read, and a change of
the refusal's message fails its check; hold read without asking whether the caller passed it, in a passing
and in a union: the step reads an absent argument; the far end of a span across a closed chain's start taken
without the chain's length: the span has -12 sides, and its resampling writes outside an empty array; what
that write hits depends on the build and on where the output goes, and elsewhere a check fails). Among the
255, 2 of the 5 that drop a variable from a loop's private list or remove a reduction, each run 20 times at
8 threads: in the eight rounds up to this text, the capped flag shared is caught in 3, 8, 3, 3, 6, 7, 3 and 2
runs of 20, and the first loop's counts not reduced (the capped one) in 15, 16, 18, 18, 13, 17, 16 and 18.
The 11 others pass the whole suite and the guards (`test_morph_regression_init` calls the start through
`Morph_Regression_Init`; the 3 sharing changes among them, 20 runs of both tests at 8 threads): the missed
flag shared in two loops and the count of missed nodes not reduced (no node of the test misses, in any of its
91 steps); the inert nodes (no node of the test is inert: where one lies on a body, phi there is never above
1e-3 h; the emulation above catches it on the stepped grain); the ban on turning back within a step (in the
test the condition for turning back never holds, and the emulation's cases pass without the ban); the last
anchor of an open chain taken as an anchor (equivalent: its contact side after reads the first node's u, 0,
and the anchor is skipped); and four of the crests, equivalent: the guard against a side of length zero (that
side's direction is then 0/0, a NaN, and so is the turn: no bend either, as none of this repository's
builds traps invalid operations; dropped together with the threshold written as "not at most", a NaN
turn is a bend, and its check fails), the window's lowest place started from 0 (the places are taken
from their mean, so the lowest is at most 0; where rounding puts every one above 0, the extent stays
under 3h either way), the return where a window has no principal direction (the direction is then
(0, 0), every place 0, and the line stays refused), and the line along a d0 of zero (along (0, 0) its
determinant with any line is 0, and the crossing refuses it: uncrossed either way).

**The checks of a sub-step** (`levelset/Morph_LS_Checks.f90`, `test_morph_ls_checks`) compare the field psi at
the start and at the end of a sub-step of the regression, psi > 0 the fluid inside the inert bodies (the
caller gives min(phi, phi_I); psi at the start on the blocks of the end, a NaN in those just activated).
`Morph_LS_Checks_Fluid`, a collective, gives ntouch, the walls that touched (two fluid regions that join or a
ring that closes round an island, 1 each), and ngone, the islands burnt out. Both are read from the Euler
characteristic (regions minus holes) of the fluid of the nodes: fluid nodes, minus edges with both ends fluid,
plus cells with four fluid corners, minus the saddles joined by their centre as the zero level joins them. The
region the contour bounds retracts cell by cell onto these nodes, edges and cells, so the count holds at the
edge of the grid too. Its change is read place by place. Each term that changed goes to one of its nodes whose
sign changed, and these nodes form groups, joined where they are at most one apart along each axis (a saddle
whose centre alone changed side is a group by itself). ntouch sums the groups that lower the characteristic,
ngone those that raise it: a touch and an end in the same sub-step are both seen, and only in one group do they
cancel. Every rank gathers the changed nodes of all and joins them by itself. A node that goes back from fluid
to solid is counted (nback). Only the terms whose nodes lie in blocks active in both fields (the grid's flags,
not the ghosts) enter: the blocks a sub-step activates or deactivates lie far from the front. It also gives
dvol, the change of the fluid's volume, cell by cell from the polygon of the zero level (its area in the plane,
2 pi times its first moment about the axis in the meridian plane), summed in block order: the same bits on any
number of ranks and threads. `Morph_LS_Checks_Swept` gives the volume the burning wall faces swept (the
trapezoid of their areas at the start and the end of the sub-step), and `Morph_LS_Checks_Events` the events:
FRONTS_MERGE for the walls that touched, PATCH_CONSUMED with face 0 for the islands burnt out, and with a face
above 0 for each sub-step in which ends of open chains lose their root. The two volumes are a balance for the
caller and give no event. `Morph_LS_Checks_Spans` gives SPAN_BLOCKEDGE when a
span next to a held anchor has collapsed. A caller holds the corners of its mesh blocks (hold of the wall
nodes' step: an anchor on a held node stays on it). The spans run from anchor to anchor (an open chain's
also from its first node and to its last, a closed chain's last one across its start). A held node that is
not an anchor bounds none: it lies inside a span, where the passings keep the spacing. A span with a held
anchor at an end has
collapsed when the sum of its sides' lengths falls below a quarter of the same sides' sum at the reference
places (the start, or the last remeshing). One event counts them, its face the first side of the first, in
the order of the swept volume's sides. It is a state: each sub-step that ends with a span collapsed gives
it, an event that stops the call. The test (112 checks) checks the two counts against a labelling of the
nodes written in it (the regions that joined, the islands that are gone) and against each case's value: regions
that join (across the east and the north side of a block), a ring that closes, an island that burns out, a join
and an island burnt out in one step (both seen), saddles
joined and split both ways and at a centre of exactly 0, a node whose four cells have a centre above 0 and are
no saddles, exact zeros and -0.0, a node back to solid, a region that reaches the edge of the grid in two
places, nodes on its corners, a saddle whose corner lies in the diagonal block, a saddle joined by the order
of the sum of its centre, walls that move over the sides and the corners of blocks with no event. It checks
what makes one group (nodes side by side across a side or a corner of a block, or through a node whose own
terms sum to 0: one touch) and what two (nodes at the two ends of a row; a touch and an end with one
fluid node between them, on each side; two saddles side by side whose centres alone change), and the limit: a
touch and an end in one group cancel. It checks what the band
hides: a block just activated (also inside the fluid, where
the edges into it would count), ghosts at the edge of the band that change sign on its east and north sides, a
block inactive only diagonally (a corner cell that a read of it would change by a known area). It checks the
volumes to the bit in the plane on dyadic fronts, on saddles symmetric or not and on single nodes (their areas
from their triangles, by hand), and within the rounding in the meridian plane; and the swept volume (a slanted
side at its mean radius too), the events, the spans (a quarter exactly gives no event and the double below it
one; held at either end, across a closed chain's start, after chains of both kinds, both of a closed chain,
the last of an open chain, of one side, each against its own reference; none from a held node that is not an
anchor, nor in a closed chain without anchors, every node held), each refusal (an exchange that
fails at each of its calls in turn
too, and on two simulated ranks a refusal on one rank, taken by both), 2 to 4 simulated ranks. Measured with
gfortran 13.3 on aarch64, with the release flags and with the bounds checked, its checks pass at 1 and 8
threads with the same output (without OpenMP 107, the simulated ranks skipped). The Python emulation, in the
same order of operations, gives the same bits with `-ffp-contract=off` on 1 and 3 simulated ranks: on two
ports that merge (125 steps; one touch, at t = 0.146853, 0.325 h before the first contact of the exact
solution), on the two axisymmetric grains with their wall nodes (197 and 190 steps, no touch and no island
burnt out, the end the stepped grain consumes), on the 256 steps with an event among the 8567 of 32 drawn
sections (round ports, ring ports that leave an island, straight walls; 71 steps with a touch and an end
both, up to 6 touches and 5 ends in one), and on 240 pairs of random fields with blocks inactive or just
activated. What the numbers mean is checked against labellings of the nodes before and after: the index on
4000 random fields; the two counts on 6000 random pairs whose nodes only turn to fluid, group by group (a
group with both a touch and an end, 331 of 23281, loses the same number of each, the others none); and on
400 drawn sections burnt to their end (105384 steps, 3154 with an event): the index over the whole grid, one
number, is 0 in 341 of these steps, the two counts are both 0 in one. They miss a touch or an end in 7
(that one included; none is a section's first touch, two cavities that join, or an island that ever had a node
2 h from the front) and give a lower number in 7 more. After each step of the wall nodes the emulation gives
the spans' events with the same bits: on the grains
with anchors held (open chains, the first event at steps 151, 100 and 140) and on four of the closed fronts
round solids with every anchor held (the two trapezoids, the strip and the rounded edge: at steps 9, 12, 10
and 15, the last two of two spans, one of them across the chain's start), each first event as the emulation
alone had found it before the Fortran ran the case; on these four the nodes too give their bits at every
step, and the held anchors stay anchors. In the fourteen cases that hold other nodes, the spans beside a
held node that is an anchor by then give events in 8 (first at steps 150, 167, 167 and 189 of the slotted
grain, 109, 133 and 163 of the stepped one, 11 of the strip), as in the emulation alone, and none in the
others. In the 19 cases without hold no span is held, and none gives an event.

Each of the 112 checks fails under at least one of 283 deliberate changes of the module, and the test catches
282 of them: 280 with a failed check (among them the verdict taken on one rank only, and each of the
seven returns after a collective call dropped), one by a crash (the return after its refusals dropped: the
step goes on with what it refused), one by its time limit (the gather of the changed nodes skipped by a
rank that has none: the ranks no longer make the same calls). The one left passes the whole suite and the
guards, and is equivalent: the early return of a cell with no fluid corner (without it, such a cell takes the
saddle's branch, whose two triangles then have zero area: its volume is 0 either way). The module has no OpenMP
clause to change: its one parallel loop has its index as its only variable, private by OpenMP's rule, and each
block writes its own partials and its own list of changed nodes. Some parts have no change in the list, being
equivalent: which of the changed nodes of an edge or of a cell takes its term (they are neighbours, in one
group either way); in `Morph_LS_Checks_Spans`, the return after its refusal of no chain (the first failure is
kept, and with no chain there is no span to give an event) and the face's 0 at the start (read only once a
span has set it).

**The regression's start** (`regression/Morph_Regression.f90`, `test_morph_regression_init`) takes a 2-D wall
given by the caller (`morph_wall2d_t`: vertices, segments with the fluid on the left, per segment BURNING or
INHIBITED and a material) and builds what the regression starts from: the chains of the wall, the burning
patches extended along their end segments beyond the grid's box (so the front has no end inside the grid),
phi0 (the signed distance from the extended front), the nearest initial point cp0, phiP0 (the initial
propellant), phi_I (the inert bodies), the material of each node (a pure function of the caller), the band of
blocks within M h + t0 of the front, the anchors (the convex edges of the solid sharper than anchor-angle)
and the wall nodes: the wall's vertices in chain order, on the front by construction and not moved. A chain
with an INHIBITED segment is refused until its nodes have a rule. An emulation in the same order of operations
gives the same bits with `-ffp-contract=off` on two axisymmetric grains (free radial faces, and a step) and on
a 7-point star.

**The wall from a mesh one cell thick** (`regression/Morph_Regression_Wall.f90`, `Morph_Regression_Wall_Build`,
tested in `test_morph_regression_init`) turns the wall faces of a domain one cell thick in k, its surface built by
`Morph_Surface_Build`, into the 2-D wall the start takes. In a wedge about the x axis the 2-D place of a node is
(x, sqrt(y*y + z*z)), in a slab thick along z it is (x, y). The vertices are the wall nodes of the layer k = 0,
in the order of the surface's global nodes; segment s is wall face s, with the fluid on its left (the side of
the block's node one layer inside), BURNING where the caller's rate is above 0 and INHIBITED where it is 0, its
material the face's. A map leads back to the mesh: each vertex's node in each layer, the boundary edge at an end
of the wall (what the end touches: a plane, a fixed surface or another boundary), and each mesh plane met at an
end as a 2-D point and a unit normal toward the wall. The casing and the fixed planes still come from the
caller. Refused: no wall face, a block not one cell in k, rates not one per wall face, a rate negative or not
finite, a tolerance negative or not finite, a block turned over in k, a wall face not across the k layer, a node
and its companion in the other layer farther apart in 2-D than the tolerance, the inside node on the line of the
segment, in the wedge a plane met at an end on the axis, a plane that holds the segment at an end. The test
builds the start's grain as three blocks joined by 101 records, in a wedge whose sides are at
(cos, sin) = (4/5, -+3/5) (so that r is exact) and in a slab: the wall is the expected one bit for bit, the same
in both, and the start on it has the grain's nodes; the half grain gives the plane x = 0 at its end, and a
tilted plane its normal within 1e-14; each refusal has an input of its own. An emulation gives the same wall
and, from it, the same start bit for bit on strips one cell thick along the two axisymmetric grains (in a wedge
of 5 degrees and in a slab) and along the 7-point star (in a slab, the block joined to itself).

## The driver

From a case directory holding `input.ini`, run `<MORPH>/bin/MORPH`. The computation is one library
call, `Morph_Run` (`src/lib/run/Morph_Run.f90`): the driver reads `input.ini` and the mesh, makes the
call, and writes what its observer is shown after each step and the mesh at the end. A solver that
holds a `morph_domain_t` can make the same call. Each run writes:

- `mesh-out`, the mesh at the end;
- every `out-diter` steps, `mesh-out` with `_<step>` before the extension;
- `gcl-log`, one row per step: the step, the time, the absolute and the relative GCL residual, the
  block where the relative one is largest, and the largest volume fraction a cell swept out.

The exit status is 0 on success, 1 for input errors, 2 when MORPH returned an error status and 3 when
a step's GCL residual exceeded `gcl-tolerance`.

```ini
[MORPH-IO]
mesh-in     = INPUT/mesh.p3d     ; required
mesh-out    = OUTPUT/mesh.p3d
mesh-format = p3d                ; p3d (17 digits and exact with gfortran) or tecplot (ASCII .tec/.dat, 15 digits)
gcl-log     = OUTPUT/gcl.dat
out-diter   = 0                  ; 0: the final mesh only
shell-diter = 1

[MORPH-Time]
t0    = 0.0
dt    = 1.0e-3                   ; required
steps = 20                       ; required

[MORPH-Motion]
law = prescribed                 ; static | prescribed | translation | nodeshift
amp = 2.0e-3 1.5e-3 1.0e-3       ; prescribed: x_c moves to xr_c + amp_c sin(kx_c xr + ky_c yr + kz_c zr + omega t + phase_c)
kx  = 10.0 5.0 8.0
ky  = 7.0 12.0 3.0
kz  = 4.0 6.0 9.0
omega = 50.0
taper-to-boundary = .false.
vel = 0.0 0.0 0.0                ; translation [m/s]
nodeshift-block = 1              ; nodeshift: this block's face moves, every other block is static
nodeshift-face  = 1              ; 1..6 = i-low, i-high, j-low, j-high, k-low, k-high
nodeshift-vel   = 2.5 0.0 0.0    ; [m/s], every node of the face
nodeshift-bump-vel   = 0.0 0.0 0.0  ; [m/s], added at the centre of the face times (1 - r^2/width^2)^2, r < width
nodeshift-bump-width = 0.25      ; r over the face mapped to the unit square
interior         = line          ; nodeshift: line | smooth, the nodes between the receding and the pinned face
smooth-tolerance = 1.0e-12       ; smooth: a sweep's largest update over the largest face displacement
smooth-maxit     = 100000        ; smooth: sweeps allowed per set of nodes, then status 9 (MORPH_ERR_SMOOTH)
smooth-omega     = 0.0           ; smooth: over-relaxation, below 2; 0 = 2/(1 + sin(pi/N))
gcl-tolerance   = 1.0e-10        ; asserted every step, as FUSS's Update_Mesh does
```

`[MORPH-Motion]` keeps the names of FUSS's `[FUSS-MeshMotion]` keys. The `nodeshift-*` keys are the
driver's own: in FUSS the receding wall gives the displacement. `[MORPH-IO]` and `[MORPH-Time]` belong to
the driver.

### The nodeshift interior

Under `nodeshift` one face of a block moves by a displacement given per node (FUSS: the ablating
wall's recession over the step), the opposite face is pinned, and `interior` says how the nodes
between them move. Both keep the receding face, the pinned face and the line-consumption check
(status `MORPH_ERR_NEGVOL` when a line is shorter than its displacement) the same.

- `line` (the default, `Morph_Motion_Nodeshift.f90`): a node at arc length `s` from the pinned end
  of its line, of length `L`, moves by `disp * s/L`. Each line is compressed uniformly on its own, a
  graded mesh keeps its grading, and a displacement that varies across the face is imprinted, scaled
  by `s/L`, on every node plane down to the pinned face. This is FUSS's law since plan 08: the
  default stays `line` so that FUSS's regression references hold bit for bit. The path's node
  arithmetic is unchanged by the smoothing (only the search for the consumed line moved into a
  procedure of its own): a build of the commit before it, `ae699fc`, writes the same bytes for the
  `nodeshift` driver case and the `test_morph_nodeshift` output (checked 2026-10-27).
- `smooth` (`Morph_Smooth.f90`): the displacement of every node between the faces is the equilibrium
  of lineal springs on the grid edges, stiffness `1/|e|` on the old nodes (Batina 1990): at each solved
  node `sum_q (d_q - d_p)/|e_pq| = 0`, the discrete Laplacian with inverse-distance weights. Along a
  straight line that makes `d` linear in the arc length, which is the line law, so on a block of
  straight lines with a uniform face displacement the two interiors agree to the solver's tolerance
  (`test_morph_smooth`: 0 and 1.4e-17 m on a Cartesian and on a graded block), and a graded line keeps
  its grading; index-space weights would not do that. With a displacement that varies across the face
  the deformation spreads into the block and dies away towards the pinned face instead of being
  imprinted on every plane. The solve runs lowest dimension first, so that an entity is fixed before
  the next is solved: the receding face (`disp`), the pinned face (0), the four edges of the block
  that join them (the line law's closed form, evaluated the same way in every block that holds the
  edge; against the line path's own arithmetic one rounding can differ, the compiler contracting that
  path into FMAs: 1.4e-17 m on 4 of the 20 edge nodes of the test mesh), the four side faces (the
  in-face springs only, Dirichlet on the edges), then the interior (all six springs). Each set is iterated with red-black
  SOR until a sweep's largest update is at most `smooth-tolerance` times the largest face
  displacement, `smooth-maxit` sweeps at most, with `smooth-omega` or, at 0, Young's
  `2/(1 + sin(pi/N))` for the longest extent `N` of the set. A node of one colour reads only the other
  colour and the stopping test is a max-norm, so the result does not depend on the number of threads
  (the `_threads_identical` tests). The start of each step's solve is the previous step's field (the
  line law on the first step): on the test mesh a steady recession converges in about 15-20 interior
  sweeps and 12 per side face. A set that does not converge, or two coincident neighbouring nodes,
  return status 9 (`MORPH_ERR_SMOOTH`) with a message; the nodes are then left where they were.

Two consequences of the smoothed interior to keep in mind:

- **2-D meshes and block seams.** In a 2-D mesh (two node planes in `k`) every node of a seam between
  two blocks is on an edge of each block, and the edges are the line law's closed form: the two
  blocks agree on the seam bit for bit, as FUSS's `Update_Mesh` asserts. The two node planes are
  solved as two side faces with the same data, weights and colouring and come out the same bit for
  bit (`test_morph_smooth`). In a 3-D mesh a seam face has nodes inside it, solved by each block
  with its own sweep order: the two blocks agree there only to the tolerance, not bitwise. FUSS's
  interface assertion would then refuse the step; a 3-D use needs the seam synchronised by the
  caller (or the seam nodes made Dirichlet) first.
- **Restarts.** The warm start makes the field reproducible across a restart only to the
  tolerance (a restart solves the first step from the line law). Nothing else is kept: the law
  still displaces incrementally from the old nodes and needs nothing beyond the mesh.

- Only `[MORPH-*]` sections are read. In those sections the driver refuses an unknown key, a repeated
  section, a value that cannot be read, a vector key without exactly 3 values and a string longer
  than its variable.
- As in every hydra INI file, no comment line contains `=`.
- A 2-D mesh must have two node planes in `k`, as FUSS's meshes do; a single plane is refused.
- `prescribed` takes the mesh as read for its reference `(xr, yr, zr)`. Given a mesh that has already
  been moved, it displaces it a second time; FUSS refuses a restart with this law for that reason,
  and the driver cannot tell the two meshes apart. Because the law is anchored at the reference mesh,
  the first step jumps from the reference to the displaced shape (a swept-outflow ratio of 0.12 on the
  test mesh); later steps move by about `amp*omega*dt`.

## Where MORPH comes from

The first commit (`40f4849`) copies 14 files from FUSS commit
`2943354329820c795d715323a42eace656c58924` (branch `worktree-porous-pyrolysis`, 2026-10-23, which is
on FUSS's origin), byte for byte: `src/lib/morph/` becomes `src/lib/`, and `src/lib/morph/test/`
becomes `test/unit/`. The copied files then had the same git blob hashes in both repositories. From
the same FUSS commit MORPH later took the three `cmake/` flag files, also verbatim, and adapted
these:

- the build: the LTO archiver block of FUSS's `CMakeLists.txt:44-71`, `install.sh`,
  `test/check_build_config.sh` and the guard script;
- the driver's input layer: FUSS's `Registry.f90`, `Backend_INI.f90` and `Read_Ini.f90`, renamed.

**FUSS builds this repository.** FUSS has no `src/lib/morph` any more: its `CMakeLists.txt` adds this
repository with `add_subdirectory` (the submodule `lib/MORPH`, or the tree `MORPH_PATH` names), which
configures `MORPHL` only, with FUSS's flags, and `FUSSL` links it. FUSS still calls MORPH through
`src/lib/numerics/space/Adapter_Morph.f90` alone, and its `test/run_morph_guards.sh` runs this
repository's guards on the submodule. An edit here reaches FUSS when FUSS moves its submodule pin; the
drift guard that compared the two copies (`test/check_sync.sh`) is gone with FUSS's copy.

## Next steps

1. **The duplicated-kernel cleanup.** FUSS's `Lib_Metrics.f90` still holds its own copies of the
   kernels: `Check_Mesh_Type`, `Compute_Norm_Area` and `Compute_Metric_Tensor`. The last one is live:
   the three `BC_*_Metrics` call it from 18 sites. The two copies already
   disagree on the ghost volume (`abs()` five-tetrahedron against MORPH's signed volume), and they
   agree on `M`, the only ghost metric that is read. The ghost metrics stay in FUSS (decision 3), so
   the cleanup is no longer a port of `BC_*_Metrics` into MORPH. Instead:
   - make FUSS's `BC_*_Metrics` call MORPH's per-cell kernel. `Morph_Metric_Tensor` is public in
     `Morph_Metrics` but not exported by `Morph_API`, so the API must export it first;
   - then delete the three legacy kernels.

   The gate: FUSS's `run_regression.sh -p 1 -k` unchanged, where only `volg`, which
   nothing reads, may move.
2. **Who owns `blk%node_old`.** At FUSS `2943354`, FUSS allocates `blk%node_old` on a moving mesh
   (`Mod_Allocate_Data.f90:118`) and frees it on remote blocks (`:336`). The adapter writes it
   (`Adapter_Morph.f90:233`), but it builds its own previous positions from the current nodes
   (`:179`), and nothing else in FUSS reads `blk%node_old`. In MORPH's `morph_domain_t` the previous
   positions belong to MORPH: `Morph_Update` copies `node` into `node_old` before applying the law.
   The options are:
   - FUSS holds a `morph_domain_t`, and `blk%node_old` goes;
   - FUSS keeps passing its own arrays to `Morph_Update` one block at a time, as it does today.

   FUSS's switch to this repository left it open. The first option waits on the ifx crash in
   `domain%free` (Compilers): hydra builds FUSS with ifx too (`figaro build hydra-MF --compilers=intel`).

Smaller items noticed during the copy:

- The driver's registry is a copy of FUSS's `Registry.f90`, and ICE carries a registry of its own: a
  fix to one reaches none of the others.
- `generate_markdown` in the registry has no caller yet: FUSS documents its keys through
  `src/app/docgen.f90`, MORPH through this README.
- `amp`'s `>= 0` rule is FUSS's, and, as in FUSS, the registry does not check rules on vector keys.

## License

MORPH is free and open-source software released under the [GNU General Public License v3.0](LICENSE), as FUSS is.

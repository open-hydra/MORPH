# Installation

MORPH is built with CMake, through the `install.sh` script or by calling CMake directly. A build produces the static
library `libMORPHL.a`, the driver `bin/MORPH`, the static library `libMORPHBC.a` (the reader of the
[boundary-condition file](../user/reference/boundary-conditions.md)) and the unit programs of the test suite.

## Prerequisites

- **CMake** 3.23 or newer.
- **Fortran compiler**: GNU `gfortran`, the compiler MORPH is tested with. Intel `ifx` builds it, but part of the
  suite fails with it: see [Compilers](../development/compilers.md).
- **C++ compiler**: ORION's CMake project enables C++.
- **git**: `install.sh` clones FiNeR's five libraries.
- **ORION and FiNeR source trees**: MORPH has no submodules. By default it takes hydra's (see
  [Building inside hydra](#building-inside-hydra)); outside hydra, clone them and pass their paths.
- **Python 3.6 or newer** (standard library only) for the driver tests; without it CMake registers no driver test.
- **OpenMP**: optional. There is no MPI option: MORPH links no MPI (see [Ranks and Threads](../development/parallel.md)).

### Dependencies

| Library | Commit the CI builds against | Purpose |
|---------|------------------------------|---------|
| [MarcoGrossi92/ORION](https://github.com/MarcoGrossi92/ORION) | `5c32b73` (v1.7.0) | PLOT3D and Tecplot reading and writing for the driver; bundles TecIO |
| [szaghi/FiNeR](https://github.com/szaghi/FiNeR) | `09adb98` (v2.2.0 plus one commit) | `input.ini` parser of the driver |
| PENF, StringiFor, FACE, FLAP, BeFoR64 ([szaghi](https://github.com/szaghi)) | pinned in `install.sh` | FiNeR's own libraries, cloned into `<FiNeR>/src/third_party/` |

MORPH was accepted against ORION `5c32b73`. A scratch build against ORION `8cda645`, whose Fortran library changes the
Tecplot ASCII reader and adds the STRANDID it reads to `orion_data`, also passed every test of the suite of the time
(33) and a Tecplot round trip. The library `MORPHL` needs neither ORION nor FiNeR.

## Build with `install.sh`

Outside hydra, with ORION and FiNeR cloned next to MORPH at the commits of the CI:

```bash
git clone https://github.com/open-hydra/MORPH.git
git clone https://github.com/MarcoGrossi92/ORION.git
git -C ORION checkout 5c32b7342142c84b5d733efa215e97caa7bdfac0
git clone https://github.com/szaghi/FiNeR.git
git -C FiNeR checkout 09adb98a11fd8d10a28bd759f0fadad044b2d962

cd MORPH
./install.sh build --compilers=gnu --use-openmp --include-orion=../ORION --include-finer=../FiNeR
```

Run `install.sh` from the MORPH directory:

```bash
./install.sh [GLOBAL_OPTIONS] COMMAND [COMMAND_OPTIONS]
```

Global options: `-h`, `--help` (usage) and `-v`, `--verbose` (log the configuration).

### `build`

1. Makes the ORION and FiNeR paths absolute and checks that they hold a `CMakeLists.txt`.
2. Puts FiNeR's five libraries at their pinned commits (see [FiNeR's libraries](#finers-libraries)).
3. Sets the compilers, deletes `build/`, configures CMake in `build/` with `CMAKE_BUILD_TYPE=RELEASE` and builds.
4. Writes `CMakePresets.json` with the configuration just used.

| Option | Effect |
|--------|--------|
| `--compilers=gnu` | `gfortran`, `gcc`, `g++` |
| `--compilers=intel` | `ifx`, `icx`, `icpx` |
| (none) | CMake chooses the compilers (`FC` from the environment if set) |
| `--use-openmp` | OpenMP |
| `--use-tecio` | ORION links TecIO for binary Tecplot files; ORION then builds TecIO inside its own source tree |
| `--include-orion=PATH` | ORION source tree (default: hydra's, `../../../lib/ORION`) |
| `--include-finer=PATH` | FiNeR source tree (default: hydra's, `../../../lib/third_party/FiNeR`) |

Set `CMAKE_BUILD_PARALLEL_LEVEL=<n>` for a parallel build:

```bash
CMAKE_BUILD_PARALLEL_LEVEL=4 ./install.sh build --compilers=gnu --use-openmp --include-orion=../ORION --include-finer=../FiNeR
```

### `compile`

Rebuilds without deleting `build/`, with the configuration stored in `CMakePresets.json` (so it needs one earlier
`build`):

```bash
./install.sh compile        # cmake --preset default && cmake --build build
```

`CMakePresets.json` holds the absolute ORION and FiNeR paths of the last `install.sh build`, the build type, the
Fortran compiler and the two options, so it is written by the build and ignored by git. The test
`guard_build-config` (`test/check_build_config.sh`) checks `build/` against it: a tree configured by hand with other
options would otherwise compile and run without a complaint.

### `update`

Puts FiNeR's five libraries at their pinned commits without building:

```bash
./install.sh update --include-finer=../FiNeR
```

### FiNeR's libraries

FiNeR v2.2.0 tracks none of its five dependencies (PENF, StringiFor, FACE, FLAP, BeFoR64), although its CMake still
adds them from `src/third_party/`. Before configuring, `install.sh build` (or `install.sh update`) clones each one
into the FiNeR tree it is given, at the commit FUSS's `install.sh` pins (the same five commits as hydra's
`scripts/utils/finer_deps.sh`, also pinned by IGLOO, ICE and ATLAS). A dependency found at another commit is
**moved** to the pin, and the move is printed:

```text
finer_deps: BeFoR64 moved 00ec290 -> 40d19c5 (/path/to/FiNeR/src/third_party/BeFoR64)
```

FiNeR's own `.gitignore` ignores the clones, so its checkout stays clean. A configure without them stops with a
message that names the missing library and the `install.sh update` command that fills it.

!!! warning "Use a FiNeR of your own"
    Pointed at hydra's FiNeR, `install.sh build` moves hydra's five checkouts to the pins and changes what hydra's
    next build compiles. Point `--include-finer` at a clone of your own, as above.

### Build output

| File | Content |
|------|---------|
| `bin/MORPH` | The driver |
| `build/src/lib/libMORPHL.a` | The library |
| `build/src/app/libMORPHBC.a` | The reader of the MORPH boundary-condition file |
| `build/modules/` | Fortran module files |
| `build/test/unit/` | The unit programs and, after `ctest`, their outputs |
| `build/lib/ORION/`, `build/lib/third_party/FiNeR/` | The binary trees of ORION and FiNeR, inside MORPH's own build tree |

## Build with CMake

`install.sh build` runs the equivalent of:

```bash
cmake -B build -DORION_PATH=<ORION tree> -DFINER_PATH=<FiNeR tree> \
      -DUSE_TECIO=false -DUSE_OPENMP=true -DCMAKE_BUILD_TYPE=RELEASE
cmake --build build
```

- **`ORION_PATH`, `FINER_PATH`**: the two source trees; a relative path is taken from the MORPH directory. When one
  is not given, CMake tries hydra's layout and stops if it does not exist.
- **`USE_OPENMP`** and **`USE_TECIO`** default to OFF. `USE_TECIO` is declared before ORION is added, so ORION keeps
  it OFF unless asked (ORION's own default is ON).
- **`CMAKE_BUILD_TYPE`** is `RELEASE` (default: `-O3 -funroll-loops -finline-functions -flto` with gfortran),
  `DEBUG` (`-O0`, `-Wall`, backtrace, bounds checking) or `TESTING` (`-O2`); every build type adds `-march=native`.
  See `cmake/SetFortranFlags.cmake`, the same file as FUSS's.
- **The archiver.** With `-flto` the object files carry LTO bytecode, which plain `ar` and `ranlib` cannot index:
  the library would get an empty symbol index and the link of `bin/MORPH` would fail with undefined references.
  With GNU compilers the top-level `CMakeLists.txt` therefore archives with `gcc-ar` and `gcc-ranlib`, and warns
  when it cannot find them.

## Optional components

### TecIO

With `--use-tecio` ORION links TecIO, which it builds inside its own source tree; the default is off, and the driver
reads and writes ASCII files only (PLOT3D, or Tecplot `.tec` and `.dat`). See [The Mesh](../user/mesh.md).

### OpenMP

OpenMP shares the cell and node loops of each block among threads. See [Parallel Execution](../user/parallel.md).

## Building inside hydra

MORPH's defaults are hydra's layout: MORPH at `hydra/src/lib/MORPH`, ORION at `hydra/lib/ORION`, FiNeR at
`hydra/lib/third_party/FiNeR`, the same layout ICE uses. There `./install.sh build --compilers=gnu --use-openmp`
needs no path. Mind the warning above: it moves the five FiNeR checkouts of hydra to MORPH's pins, as hydra's own
`figaro build` does.

## MORPH as a library

A solver adds the MORPH directory with `add_subdirectory` and links `MORPHL`. Only `src/lib` is then configured,
with the parent's flags; ORION, FiNeR, the driver and the tests are left out.

```cmake
add_subdirectory(lib/MORPH)
target_link_libraries(mysolver PRIVATE MORPHL)
```

The `.mod` files go to the parent's `CMAKE_Fortran_MODULE_DIRECTORY` when it sets one, and to
`<build>/.../src/lib/modules` when it does not; a target that links `MORPHL` finds them either way. The test
`guard_embed` builds such a parent both ways. See [Using MORPH as a Library](../development/library.md).

## Testing the build

```bash
ctest --test-dir build -j 4
```

An OpenMP build registers 111 tests. See [Testing](../development/testing.md).

## Next steps

- [Quick Start](quick-start.md): move a first mesh and check it.

<p align="center">
  <h1 align="center">MORPH</h1>
  <p align="center"><b>Mesh mOtion, Remeshing and Positioning Handler</b></p>
</p>

<p align="center">
  <a href="https://open-hydra.github.io/MORPH/"><img src="https://img.shields.io/badge/docs-online-brightgreen.svg" alt="Documentation"></a>
  <img src="https://img.shields.io/badge/language-Fortran-734f96.svg" alt="Language: Fortran">
  <a href="https://github.com/open-hydra/MORPH/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-blue.svg" alt="License: GPLv3"></a>
  <img src="https://img.shields.io/badge/status-under%20development-orange.svg" alt="Status: under development">
</p>

---

MORPH is an open-source mesh-motion library for structured multi-block grids of hexahedra. Written in modern Fortran,
it moves the nodes of each block under a motion law and gives a finite-volume solver the geometry it needs from them —
signed cell volumes, metric tensors, face normals and areas, and the volume each face swept — with a discrete geometric
conservation law that holds to round-off. It is the mesh-motion component of the [Hydra](https://github.com/open-hydra)
CFD suite, born inside FUSS, and holds the first pieces of a 2-D surface regression tracked by a level set.

> **Under development.** MORPH has no release yet: its interfaces may change from one commit to the next.

## Features

- **Motion laws** — static, rigid translation, an analytic 3-D wave, a receding face (`nodeshift`), or positions
  decided by the caller (`given`), one law per block.
- **Exact cell geometry** — signed volumes (the exact volume of the trilinear cell), metric tensors, cell lengths, face
  normals and areas; left-handed blocks accepted (one orientation sign per block); an inverted or tangled cell is
  reported, never fatal.
- **Discrete GCL** — swept volumes that telescope: the volume change of every cell equals the volume its faces swept,
  about 1e-16 relative, for any node motion; and the swept-outflow ratio of each step.
- **Receding face** — every grid line compressed uniformly, or the lineal-spring equilibrium of the face displacement
  solved by red-black SOR (the smoothed interior).
- **The wall across the blocks** — one surface built from the boundary records: node classes through the connections,
  planes fitted by least squares, fixed nodes.
- **Surface regression (2-D)** — a level set (WENO-Z, Godunov, SSP Runge–Kutta) on a grid of blocks split among
  ranks, its narrow band, front and distance, and wall nodes with anchors at the crests of the solid, followed to
  the end of a wall on symmetry planes and at thin tips.
- **A library to embed** — it never stops, does no I/O and links no MPI: every call returns a status, and the level set
  talks to the ranks through an exchange the caller implements.
- **Parallel execution** — OpenMP inside the blocks; the tests compare 1 and 8 threads, and 1 to 4 simulated ranks,
  bit for bit.

## Quick Start

### Prerequisites

| Requirement | Details |
|---|---|
| **CMake** | ≥ 3.23 |
| **Fortran compiler** | GNU (`gfortran`); Intel `ifx` builds MORPH, but part of the suite fails with it |
| **C++ compiler** | Required by ORION's CMake project |
| **ORION, FiNeR** | Source trees for the driver; MORPH has no submodules |
| **Python 3** (tests) | ≥ 3.6, standard library only, for the driver tests |

### Build

```bash
git clone https://github.com/open-hydra/MORPH.git
git clone https://github.com/MarcoGrossi92/ORION.git && git -C ORION checkout 5c32b73
git clone https://github.com/szaghi/FiNeR.git && git -C FiNeR checkout 09adb98
cd MORPH

# Build with GNU compilers and OpenMP
./install.sh build --compilers=gnu --use-openmp --include-orion=../ORION --include-finer=../FiNeR
```

Inside hydra (MORPH at `hydra/src/lib/MORPH`) the two paths default to hydra's libraries. The driver is placed in
`bin/MORPH`, the library in `build/src/lib/libMORPHL.a`.

See the [Installation Guide](https://open-hydra.github.io/MORPH/getting-started/installation/) for all build options,
FiNeR's pinned libraries, and the compilers.

### Move a Mesh

```bash
MORPH=$PWD
mkdir -p ../morph-case && cd ../morph-case
python3 $MORPH/test/driver/multiblock/generate.py              # three warped blocks -> INPUT/mesh.p3d
cp $MORPH/test/driver/multiblock/input-prescribed.ini input.ini
$MORPH/bin/MORPH | tee run.log
python3 $MORPH/test/driver/multiblock/verify.py .
```

See the [Quick Start](https://open-hydra.github.io/MORPH/getting-started/quick-start/) for a full walkthrough.

### Run the Test Suite

```bash
ctest --test-dir build -j 4         # 114 tests in an OpenMP build: unit programs, architecture guards, driver cases
ctest --test-dir build -L driver    # or -L unit, -L guard
```

### Use It in a Solver

```cmake
add_subdirectory(lib/MORPH)                      # only the library is configured, with the parent's flags
target_link_libraries(mysolver PRIVATE MORPHL)
```

See [Using MORPH as a Library](https://open-hydra.github.io/MORPH/development/library/).

## Dependencies

The library `MORPHL` needs none: it uses `iso_fortran_env` (and `omp_lib`) only. The driver is built on two companion
libraries:

| Library | Role |
|---|---|
| [ORION](https://github.com/MarcoGrossi92/ORION) | Mesh I/O (PLOT3D, Tecplot ASCII) |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration file parser |

`install.sh` clones FiNeR's own libraries (PENF, StringiFor, FACE, FLAP, BeFoR64) at pinned commits. Optional
external libraries: **OpenMP**, **TecIO** (through ORION, off by default).

## Project Structure

```
MORPH/
├── src/
│   ├── lib/              # The library (MORPHL)
│   │   ├── base/         #   Status codes, geometric types, events
│   │   ├── metrics/      #   Cell geometry and the discrete GCL
│   │   ├── quality/      #   Corner Jacobians, signed volumes
│   │   ├── motion/       #   Motion laws and the smoothed interior
│   │   ├── core/         #   Morph_Init and Morph_Update, one block at a time
│   │   ├── domain/       #   The multi-block domain
│   │   ├── run/          #   Morph_Run: a whole run in one call
│   │   ├── surface/      #   The wall across the blocks, planes, fixed nodes
│   │   ├── levelset/     #   The 2-D level set of the surface regression
│   │   ├── regression/   #   The regression's start, sub-steps and restart state
│   │   └── parallel/     #   The exchange between ranks (no MPI in the library)
│   └── app/              # The driver (bin/MORPH) and the boundary-file reader (MORPHBC)
├── test/                 # The ctest suite
│   ├── unit/             #   Unit programs
│   ├── driver/           #   Driver cases on three warped blocks
│   └── embed/            #   MORPHL inside another CMake project
├── docs/                 # documentation source (Zensical, mkdocs.yml)
├── cmake/                # CMake modules
├── install.sh            # Build helper script
└── CMakeLists.txt
```

## Documentation

Full documentation is available at **[open-hydra.github.io/MORPH](https://open-hydra.github.io/MORPH/)**, covering:

- Installation & quick start
- User guide & input file reference
- Theory guide (cell geometry and the GCL, motion laws, the smoothed interior, the surface regression)
- Verification & validation results
- Developer guide (the library interface, ranks and threads, testing, origin and roadmap)

## License

MORPH is free and open-source software released under the [GNU General Public License v3.0](LICENSE), as FUSS is.

# Getting Started

MORPH (**M**esh m**O**tion, **R**emeshing and **P**ositioning **H**andler) is an open-source mesh-motion library for
structured multi-block meshes of hexahedra, written in Fortran. It is built as a library (`libMORPHL.a`) and a
stand-alone driver (`bin/MORPH`) that moves a mesh read from a file.

This section builds MORPH and runs a first case.

!!! warning "Under development"
    MORPH has no release yet. Its interfaces may still change from one commit to the next, and the surface regression
    is a set of tested pieces with its start and its sub-steps: the law that moves a mesh with it is not written yet.
    The Hydra suite lists it as under development.

!!! info "MORPH within hydra"
    MORPH was the mesh-motion component of FUSS (`src/lib/morph`), copied byte for byte into a repository of its own.
    FUSS's moving-mesh development builds this repository as its git submodule `lib/MORPH` and calls it through one
    adapter, `Adapter_Morph.f90`. See [Origin and Roadmap](../development/roadmap.md).

<div class="grid cards" markdown>

-   :material-download:{ .lg .middle } __Installation__

    ---

    Build the library, the driver and the tests from source

    [:octicons-arrow-right-24: Install MORPH](installation.md)

-   :material-rocket-launch:{ .lg .middle } __Quick Start__

    ---

    Move a mesh of three warped blocks and check it

    [:octicons-arrow-right-24: Quick start tutorial](quick-start.md)

</div>

---

## What MORPH does

MORPH does geometry only. Given the node positions of a block it produces every geometric quantity a finite-volume
solver needs, and it advances those nodes under a motion law. It knows nothing of temperatures, enthalpies or fluxes.

- It **moves the nodes** of each block under a motion law: `static`, `translation`, `prescribed`, `nodeshift` (one
  face recedes, the nodes behind it follow their grid line or an elliptic smoothing), or `given` (the positions are
  decided by the caller).
- It **rebuilds the geometry** of every cell: the signed volume (the exact volume of the trilinear cell), the
  metric tensor, the face normals and areas, and the cell lengths `dl`.
- It returns the **volume each face swept** during the step, and the residual of the discrete geometric conservation
  law (GCL), which is round-off, about $10^{-16}$ relative.
- It **checks the mesh quality**: an inverted cell, a Jacobian sign flip.

<figure>
  --8<-- "docs/getting-started/images/overview-nodeshift-bump.svg"
  <figcaption>The middle k plane of the driver's test mesh, three warped blocks, as read and after the 20 steps of its case nodeshift-bump: block 1's i-low face recedes 50 mm, 90 mm at its centre, the smoothed interior follows, and blocks 2 and 3 stay put. The relative GCL residual of every step stays below 3.5 × 10⁻¹⁶.</figcaption>
</figure>

Its library also holds the first pieces of a **2-D surface regression** tracked by a level set: the regression of a
burning wall, such as a solid-propellant grain in its casing, in a plane or about an axis. See
[Surface Regression](../theory/regression/index.md).

---

## Two parts

| Target | What | Depends on |
|--------|------|------------|
| `MORPHL` (`libMORPHL.a`) | The library, `src/lib`: the geometry and GCL kernels, the motion laws, the multi-block domain `morph_domain_t`, `Morph_Run` (a whole run in one call), the event list, the wall as one surface across the blocks, the level-set and regression kernels | `iso_fortran_env` (and `omp_lib`) only |
| `MORPH` (`bin/MORPH`) | The driver, `src/app`: reads `input.ini` and a mesh, moves the mesh for a number of steps with one call to `Morph_Run`, writes it | `MORPHL`, ORION (mesh I/O), FiNeR (`input.ini`) |
| `MORPHBC` | The reader of the MORPH boundary-condition file, `src/app/io/Morph_BC_IO.f90`: a library of the driver, not read by it yet | `MORPHL` |

The library never stops and does no I/O. Every entry point returns a `morph_status_t` and leaves the decision to its
caller. It uses no FUSS module. These rules are checked mechanically by the [architecture guards](../development/testing.md).

---

## The geometric conservation law

On a moving mesh, the volume of a cell changes by exactly the volume its faces sweep. MORPH computes both sides with
the same triangulated surfaces, so that, for every cell and any node motion,

$$
V^{n+1} - V^{n} = \sum_{f=1}^{6} \Delta V_f
$$

holds to floating-point round-off. A solver that updates its conserved quantities with these swept volumes
(an arbitrary Lagrangian-Eulerian update) then keeps a uniform field uniform on a moving mesh. See
[Geometric Conservation Law](../theory/geometry/gcl.md).

---

## Motion laws

| Law | Nodes | Key parameters | Pages |
|-----|-------|----------------|-------|
| `static` | Do not move | none | [Motion Laws](../user/motion-laws.md) |
| `translation` | Every node moves by `vel*dt` per step | `vel` | [Motion Laws](../user/motion-laws.md) |
| `prescribed` | $x_c = x_{r,c} + a_c \sin(\mathbf{k}_c \cdot \mathbf{x}_r + \omega t + \varphi_c)$ from the mesh as read | `amp`, `kx`, `ky`, `kz`, `omega`, `taper-to-boundary` | [Motion Laws](../user/motion-laws.md) |
| `nodeshift` | One block face recedes, the opposite face is pinned, the nodes between follow (`interior = line` or `smooth`) | `nodeshift-*`, `interior`, `smooth-*` | [Receding Face](../user/nodeshift.md) |
| `given` | Positions decided by the caller, applied block by block | library only | [Using MORPH as a Library](../development/library.md) |

---

## Parallel computing

| Mode | Details |
|------|---------|
| OpenMP | The cell and node loops of each block are shared among threads; the outputs of 1 and 8 threads are compared byte for byte by the tests |
| Ranks | MORPH links no MPI. The level-set routines talk to the other ranks through an exchange the caller implements (`morph_exchange_t`); their results have the same bits for any split of the blocks among ranks |

See [Parallel Execution](../user/parallel.md) and [Ranks and Threads](../development/parallel.md).

---

## Dependencies

| Library | Role | Needed by |
|---------|------|-----------|
| [ORION](https://github.com/MarcoGrossi92/ORION) | PLOT3D and Tecplot reading and writing | The driver |
| [FiNeR](https://github.com/szaghi/FiNeR) | `input.ini` parser; its five libraries (PENF, StringiFor, FACE, FLAP, BeFoR64) are cloned by `install.sh` at pinned commits | The driver |
| OpenMP | Threads | Optional, `--use-openmp` |
| TecIO | Tecplot binary, through ORION | Optional, `--use-tecio`, off by default: the driver reads and writes ASCII |

The library `MORPHL` itself needs none of them. Build tools: CMake 3.23 or newer, a Fortran compiler (gfortran is the
tested one; see [Compilers](../development/compilers.md)) and a C++ compiler (ORION's project enables C++). The driver
tests need Python 3.6 or newer, standard library only. See [Installation](installation.md).

---

## Documentation guide

| Section | Content |
|---------|---------|
| [Getting Started](index.md) | Build and first run |
| [User Guide](../user/index.md) | The case directory, `input.ini`, the motion laws, the output, the log, parallel runs |
| [Input Parameters](../user/reference/registry.md) | Every `input.ini` key with its default and allowed values |
| [Theoretical Guide](../theory/index.md) | Cell geometry and the GCL, the motion laws and the smoothing, the wall across the blocks, the surface regression |
| [Verification & Validation](../vv/index.md) | The driver cases, the unit programs and what they measure |
| [Developer Guide](../development/index.md) | Code structure, the library interface, ranks and threads, tests, compilers, origin and roadmap |
| [About](../about/index.md) | License and acknowledgements |

---

## License

MORPH is released under the [GNU General Public License v3.0](../about/license.md), as FUSS is.

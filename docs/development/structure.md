# Code Structure

This page describes the repository layout, the modules of the library and of the driver, and the order in which the
driver and `Morph_Run` call them.

---

## Repository layout

```text
MORPH/
├── CMakeLists.txt        # MORPHL always; when top-level also ORION, FiNeR, the driver and the tests
├── install.sh            # build / compile / update (FiNeR's dependencies)
├── mkdocs.yml            # documentation site
├── requirements-docs.txt # Zensical, for the site
├── cmake/                # FUSS's flag files, verbatim: compile flags, OpenMP detection
├── src/
│   ├── lib/              # the library, MORPHL: see below
│   └── app/              # the driver, bin/MORPH, and the reader of the boundary file, MORPHBC
├── test/
│   ├── CMakeLists.txt    # the ctest suite: labels unit, guard, driver
│   ├── unit/             # the unit programs and their runner
│   ├── driver/           # run_case.sh and the multiblock case: generate.py, verify.py, input-*.ini
│   ├── embed/            # MORPHL inside another CMake project
│   ├── run_morph_guards.sh    # the architecture guards
│   ├── check_build_config.sh  # the build tree against CMakePresets.json
│   └── same_files.sh          # byte comparison of two outputs
├── docs/                 # documentation sources (Zensical, mkdocs.yml)
└── .github/workflows/    # ctest.yml (the suite on every pull request), docs.yml (this site)
```

`bin/`, `build/` and `CMakePresets.json` are created by the build and ignored by git, as are the site and its cache.

---

## Library sources

| Directory | Modules | Content |
|-----------|---------|---------|
| (top) | `Morph_API` | The facade: the only module a solver needs to use for the mesh motion and the 2-D regression |
| `base/` | `Morph_Types_m`, `Morph_Events` | Status codes and `morph_status_t`, the geometric primitives, `morph_geom_t`; the events and their list |
| `metrics/` | `Morph_GCL`, `Morph_Metrics` | The signed cell volume, the swept volumes, the GCL residual and the outflow ratio; the metric tensor, the cell lengths, the face normals and areas, the mesh type |
| `quality/` | `Morph_Quality` | The corner-Jacobian and signed-volume checks |
| `motion/` | `Morph_Motion_m`, `Morph_Motion_Static`, `Morph_Motion_Translation`, `Morph_Motion_Prescribed`, `Morph_Motion_Nodeshift`, `Morph_Smooth`, `Morph_Motion_Given` | The abstract law and the five laws; the smoothed interior of `nodeshift` |
| `core/` | `Morph_Block_m` | `Morph_Init` and `Morph_Update`, one block at a time, with the swept-volume fill |
| `domain/` | `Morph_Domain_m` | `morph_domain_t`: the multi-block mesh state, its boundaries and its wall |
| `run/` | `Morph_Run_m` | `Morph_Run`: the law installed, every step taken, checked and shown to an observer |
| `surface/` | `Morph_Surface_Types`, `Morph_Surface`, `Morph_Fixed` | The boundary kinds and connections, the wall as one surface across the blocks, the planes, the fixed-node masks |
| `levelset/` | `Morph_LS_HJ`, `Morph_LS_Grid`, `Morph_LS_Reinit`, `Morph_LS_Distance`, `Morph_AABB`, `Morph_LS_Velocity`, `Morph_LS_Fill`, `Morph_LS_Band`, `Morph_LS_Inert`, `Morph_LS_Startup`, `Morph_LS_Nodes`, `Morph_LS_Checks` | The 2-D level set of the surface regression: the step, the reinitialisation, the grid of blocks and its band, the front and the distance, the speed, the fill, the band that follows the front, the inert bodies and the start-up, the wall nodes, the checks of a sub-step |
| `regression/` | `Morph_Regression`, `Morph_Regression_Wall`, `Morph_Regression_Substep`, `Morph_Regression_State` | The regression's start from a 2-D wall, that wall from a mesh one cell thick, the sub-steps that move a started regression, and its state for a restart |
| `parallel/` | `Morph_Exchange`, `Morph_Exchange_Sim` | The exchange between ranks: the interface the library calls and its caller implements (no MPI in the library), one rank's, and simulated ranks for the tests |

`src/lib/CMakeLists.txt` collects every `.f90` under `src/lib` with `GLOB_RECURSE`: a new file is built without
editing it (but the guards that compile the library list its files in dependency order: see
[Contributing](contributing.md)).

## Driver sources

| File | Module | Content |
|------|--------|---------|
| `main.f90` | `MORPH_program` | Read, call `Morph_Run`, write; the exit statuses |
| `config/Morph_Config_Types.f90` | `Morph_Config_Types_m` | One object per section of `input.ini`: `obj_io`, `obj_time`, `obj_motion` |
| `config/Morph_Registry.f90` | `Morph_Input_Registry` | The registry of keys (FUSS's pattern), its validation and its Markdown generator |
| `config/Register_Morph.f90` | `Morph_Register_m` | Every key of the driver |
| `config/Morph_Backend_INI.f90` | `Morph_Backend_INI_m` | The reading of `input.ini` and the checks the registry cannot make |
| `config/Morph_Read_Ini.f90` | `Morph_Read_Ini_m` | `input.ini` to the registry to the validated objects, in one pass |
| `io/Morph_IO.f90` | `Morph_IO_m` | The mesh through ORION: PLOT3D or Tecplot ASCII |
| `io/Morph_Output.f90` | `Morph_Output_m` | The driver's observer: the GCL log, the step lines, the snapshots |
| `io/Morph_BC_IO.f90` | `Morph_BC_IO` | The reader of the MORPH boundary-condition file: library `MORPHBC`, not called by the driver yet |

---

## Dependencies

```mermaid
graph TD
    MORPHL["<b>MORPHL</b><br/>the library<br/>iso_fortran_env, omp_lib"]
    MORPHBC["<b>MORPHBC</b><br/>boundary-file reader"]
    MORPH["<b>bin/MORPH</b><br/>the driver"]
    ORION["<b>ORION</b><br/>PLOT3D / Tecplot I/O"]
    FiNeR["<b>FiNeR</b><br/>INI parser"]
    FDeps["PENF · StringiFor · FACE · FLAP · BeFoR64"]
    TecIO["TecIO (optional, USE_TECIO)"]
    OMP["OpenMP (optional, USE_OPENMP)"]
    Solver["A solver (FUSS)<br/>add_subdirectory + MORPHL"]

    MORPHBC --> MORPHL
    MORPH --> MORPHL
    MORPH --> MORPHBC
    MORPH --> ORION
    MORPH --> FiNeR
    FiNeR --> FDeps
    ORION -.-> TecIO
    MORPHL -.-> OMP
    Solver --> MORPHL
```

The library uses no module but `iso_fortran_env`, `omp_lib` and its own: no ORION, no FiNeR, no FUSS module. The
guards check it ([Testing](testing.md)).

---

## Module dependencies

The main `use` relations of the mesh-motion path (every module also uses `Morph_Types_m`):

```mermaid
graph TB
    API["Morph_API<br/><i>the facade</i>"]
    Run["Morph_Run_m"]
    Domain["Morph_Domain_m"]
    Block["Morph_Block_m"]
    Metrics["Morph_Metrics"]
    GCL["Morph_GCL"]
    Quality["Morph_Quality"]
    Motion["Morph_Motion_m"]
    Laws["Static · Translation · Prescribed · Given"]
    Nodeshift["Morph_Motion_Nodeshift"]
    Smooth["Morph_Smooth"]
    Surface["Morph_Surface · Morph_Fixed"]
    Events["Morph_Events"]

    API --> Run & Domain & Block & Surface & Events & Laws & Nodeshift
    Run --> Domain & Laws & Nodeshift
    Domain --> Block
    Block --> Metrics & GCL & Quality & Motion
    Metrics --> GCL
    Quality --> GCL
    Laws --> Motion
    Nodeshift --> Motion & Smooth
    Surface --> Domain
```

and of the level set (every module also uses `Morph_Types_m`):

```mermaid
graph TB
    HJ["Morph_LS_HJ"]
    Grid["Morph_LS_Grid"]
    Exch["Morph_Exchange"]
    Reinit["Morph_LS_Reinit"]
    Dist["Morph_LS_Distance"]
    AABB["Morph_AABB"]
    Vel["Morph_LS_Velocity"]
    Fill["Morph_LS_Fill"]
    Band["Morph_LS_Band"]
    Inert["Morph_LS_Inert"]
    Start["Morph_LS_Startup"]
    Nodes["Morph_LS_Nodes"]
    Checks["Morph_LS_Checks"]
    Reg["Morph_Regression"]
    RegW["Morph_Regression_Wall"]
    RegS["Morph_Regression_Substep"]
    RegT["Morph_Regression_State"]

    Grid --> HJ & Exch
    Reinit --> Grid
    Dist --> Grid
    AABB --> Dist
    Vel --> AABB
    Fill --> AABB
    Band --> Fill
    Inert --> Dist
    Start --> Vel
    Nodes --> Fill & Inert
    Checks --> Dist
    Reg --> Band & Nodes & Inert & Vel
    RegW --> Reg & Surface2["Morph_Surface"]
    RegS --> Reg & Checks & Reinit
    RegT --> Reg & Grid & Dist
    API2["Morph_API"] --> Reg & RegS & RegT & Exch
```

`Morph_Block_m` holds `Morph_Init` and `Morph_Update`, moved out of the facade unchanged, so that the domain can use the
block core and the facade can export the domain without a cycle.

---

## Call order

### The driver

```mermaid
flowchart LR
    A["Read_Inifile<br/>input.ini"] --> B["Read_Mesh<br/>ORION"]
    B --> C["Morph_Run<br/>with the observer"]
    C --> D["Write_Mesh<br/>ORION"]
```

Any failure stops the driver with exit status 1, 2 or 3 ([Run a Case](../user/run-a-case.md)).

### `Morph_Run`

1. `install_laws`: the law and its parameters checked, then one instance on every block (`nodeshift`: the static law
   on the other blocks, and the face displacement computed once);
2. `domain%init(t0)`: `Morph_Init` on every block;
3. the observer, step 0;
4. for each step: `domain%advance(dt)` (`Morph_Update` on every block: roll the time levels, `law%apply`, the
   geometry, the swept volumes, the quality), `domain%gcl_residual`, `domain%outflow_ratio`, the observer; stop with
   `MORPH_ERR_GCL` when the step's relative residual exceeds `gcl_tol`.

### Data

| Type | Where | Holds |
|------|-------|-------|
| `morph_vec3_t`, `morph_tens3_t` | `Morph_Types_m` | A point or vector `c(3)`; a tensor `c(3,3)` |
| `morph_geom_t` | `Morph_Types_m` | The geometry of a block: `vol`, `vol_old`, `dV_swept(6,i,j,k)` (times `orient`), `M`, `dl`, `dir(3)` (normals times `orient`), `orient` (the block's sign) |
| `morph_status_t` | `Morph_Types_m` | `code`, `message`, `i`, `j`, `k`, `b` |
| `morph_block_t` | `Morph_Domain_m` | `dim`, `node`, `node_old`, `geom`, `law` |
| `morph_domain_t` | `Morph_Domain_m` | `nblocks`, `blk(:)`, `t`, `step`; `conns`, `bfaces`, `planes`, `fixed`, `frozen`, `surf` |
| `morph_run_t`, `morph_run_step_t`, `morph_run_report_t` | `Morph_Run_m` | What to run; one step as the run saw it; how the run ended |
| `morph_event_t`, `morph_event_list_t` | `Morph_Events` | One event; the list a call fills |

Node arrays are `(0:Ni, 0:Nj, 0:Nk)` of `morph_vec3_t`; the cell geometry is filled for the cells `1..N` of each block.

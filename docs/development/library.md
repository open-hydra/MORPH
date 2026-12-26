# Using MORPH as a Library

A solver embeds MORPH by adding its directory to its own CMake project and linking `MORPHL`. It then uses one
module, the facade `Morph_API` (`src/lib/Morph_API.f90`), in one of two ways: it keeps its own node arrays and calls
MORPH one block at a time, as FUSS does, or it lets MORPH hold the mesh in a `morph_domain_t` and runs it with one
call, as the driver does.

## Linking

```cmake
add_subdirectory(lib/MORPH)                       # only src/lib is configured, with the parent's flags
target_link_libraries(mysolver PRIVATE MORPHL)    # or the alias MORPHL::MORPHL
```

ORION, FiNeR, the driver and the tests are left out. The `.mod` files go to the parent's
`CMAKE_Fortran_MODULE_DIRECTORY` when it sets one, else to a directory of the target; a target that links `MORPHL`
finds them either way. The test `guard_embed` builds such a parent both ways and runs a probe in it
([Testing](testing.md)). FUSS adds MORPH as its git submodule `lib/MORPH` (or the tree `MORPH_PATH` names), keeps a
`MORPHL` that a parent already provides, and links it to its own library.

## The rules of the library

- **It never stops.** Every entry point returns a `morph_status_t`; check it, and decide
  ([Status Codes and Events](../user/reference/status-codes.md)).
- **A refused step is not undone.** After a failed status the geometry and the nodes are those of the refused step:
  nothing is restored, `geom`, `node` and `node_old` are left as the refused step made them, and `geom` may hold NaN.
  To retry, the caller restores its nodes and calls `Morph_Init` again.
- **It does no I/O.** What to write, and when, is the caller's.
- **No OpenMP region around it.** `Morph_Update`, the geometry kernels and the domain's procedures open their own
  parallel regions: call them from outside any.
- **It uses no solver module.** The dependency points one way: MORPH never uses a FUSS module, so moving it was a
  directory move rather than a rewrite. Its types are structurally identical to FUSS's geometry types, but Fortran
  treats structurally identical derived types as distinct types: FUSS's adapter packs and unpacks once per call.

## Block by block

The solver keeps the nodes; MORPH builds the geometry and moves them:

```fortran
use Morph_API
type(morph_vec3_t), allocatable    :: node(:,:,:), node_old(:,:,:)   ! (0:dim(1), 0:dim(2), 0:dim(3))
type(morph_geom_t)                 :: geom
type(morph_status_t)               :: status
class(morph_motion_t), allocatable :: law

allocate( law, source = morph_motion_translation_t( name='translation', vel=[1.0_R8, 0.0_R8, 0.0_R8] ) )

call Morph_Init ( node, dim, geom, status )                            ! once, at the start
if ( .not. status%ok() ) error stop 1

do step = 1, nsteps
  call Morph_Update ( node, node_old, dim, t, dt, law, geom, status )  ! each step
  if ( .not. status%ok() ) error stop 2
  call Morph_GCL_Residual ( geom, dim, r_abs, r_rel )                  ! assert it: ~1e-16
  if ( r_rel > 1.0e-14_R8 ) error stop 3
  ! the solver's update with geom%vol, geom%vol_old and geom%dV_swept
  t = t + dt
enddo
```

On entry to `Morph_Update`, `node` holds the positions at $t$; on exit it holds those at $t + \Delta t$, and
`node_old` those at $t$. `geom` then holds the volumes at both time levels, the swept volume of every face of every
cell, the metric tensor, the cell lengths and the face normals and areas
([Cell Geometry](../theory/geometry/index.md)). One law instance serves one block: the `prescribed` law keeps the
mesh of the block it first moves. The ghost cells are the solver's: MORPH fills the cells `1..N` of each block.

## MORPH holds the mesh

`morph_domain_t` holds every block's nodes at two time levels, its geometry and its law; `Morph_Run` installs a law,
starts the domain and advances it, showing every step to the caller's observer:

```fortran
module my_observer_m
  use Morph_API, only: morph_domain_t, morph_run_observer_t, morph_run_step_t
  implicit none
  type, extends(morph_run_observer_t) :: my_observer_t
  contains
    procedure :: on_step => my_on_step
  end type
contains
  !> Step 0 once the run has started, then every step, the refused one included
  subroutine my_on_step ( self, domain, info )
    class(my_observer_t),   intent(inout) :: self
    type(morph_domain_t),   intent(in)    :: domain
    type(morph_run_step_t), intent(in)    :: info
    write(*,*) info%step, domain%t, info%gcl_rel, info%outflow, info%accepted
  end subroutine
end module

program my_run
  use Morph_API
  use my_observer_m
  type(morph_domain_t)     :: domain
  type(morph_run_t)        :: run
  type(morph_run_report_t) :: report
  type(morph_status_t)     :: status
  type(my_observer_t)      :: observer

  call domain%allocate_blocks ( dims, status )      ! dims(3, nblocks): cells per direction
  ! ... fill domain%blk(b)%node(i,j,k)%c for every block ...
  run%law   = 'translation'
  run%vel   = [0.25_R8, 0.0_R8, 0.0_R8]
  run%dt    = 0.1_R8
  run%steps = 10
  call Morph_Run ( domain, run, report, status, observer )
  if ( .not. status%ok() ) error stop 1             ! status%b: the block
  call domain%free ()
end program
```

| `morph_run_t` | Default | Meaning |
|---------------|---------|---------|
| `law` | `'static'` | `static`, `translation`, `prescribed`, `nodeshift` |
| `t0`, `dt`, `steps` | 0, 0, 0 | The time of the mesh as given, the step, the number of steps |
| `gcl_tol` | $10^{-10}$ | The largest relative discrete-GCL residual a step may leave |
| `vel` | 0 | `translation` |
| `amp`, `kx`, `ky`, `kz`, `omega`, `taper` | 0, `.false.` | `prescribed` |
| `shift_block`, `shift_face`, `shift_vel`, `shift_bump_vel`, `shift_bump_width` | 0, 0, 0, 0, 0.25 | `nodeshift`: the face and its displacement |
| `interior`, `smooth_tol`, `smooth_maxit`, `smooth_omega` | `MORPH_INTERIOR_LINE`, $10^{-12}$, 100000, 0 | `nodeshift`: the interior and the smoothing |

`morph_run_step_t` gives the observer the step (0 for the mesh as started), the absolute and relative GCL residuals
of the step and the block of the relative one, the swept-outflow ratio, and whether the step was accepted.
`morph_run_report_t` says where the run ended (`step`), the worst residuals and the last step that moved the mesh.
The observer cannot stop the run.

| Status of `Morph_Run` | Meaning |
|-----------------------|---------|
| `MORPH_ERR_INPUT` | The law or its parameters; nothing was installed, `report%step = 0` |
| `MORPH_ERR_GCL` | Step `report%step` was refused: its relative residual exceeded `gcl_tol`; the mesh is the one that step made |
| any other code | The start (`report%step = 0`) or the advance of step `report%step`, which leaves the domain part-way through that step |

The domain's own procedures (`allocate_blocks`, `init`, `advance`, `gcl_residual`, `outflow_ratio`, `free`) can be
called without `Morph_Run`: see [Motion Laws](../theory/motion/index.md#the-multi-block-domain-and-the-run).

## Positions decided elsewhere: the `given` law

A caller that decides the new positions itself (the surface regression will) installs `morph_motion_given_t` on a
block and, before each update, hands the positions over:

```fortran
type(morph_vec3_t), allocatable :: pos(:,:,:)   ! (0:dim(1), 0:dim(2), 0:dim(3))
logical,            allocatable :: set(:,:,:)   ! .true. where pos holds a new position

select type ( law => domain%blk(b)%law )
type is ( morph_motion_given_t )
  call law%fill ( pos, set, status )            ! moved in, not copied: pos and set come back deallocated
end select
call domain%advance ( dt, status, ib )          ! the update applies them once
```

A second `fill` before the update, or an update without a new `fill`, is refused with `MORPH_ERR_STATE`
([Motion Laws](../theory/motion/index.md)).

## The wall and the fixed nodes

The surface layer works on the domain's boundary kinds and connections:

| Call | What it does |
|------|--------------|
| `Read_Morph_BC(file, domain, msg, ok)` (`MORPHBC`) | Fills `domain%bfaces` and `domain%conns` from a MORPH boundary file; a coupler may fill them itself |
| `Morph_Surface_Build(domain, plane_tol, status, stats)` | The wall as one surface across the blocks, `domain%surf`, and the planes, `domain%planes` |
| `Morph_Fixed_Masks(domain, intervals, status)` | The fixed nodes, `domain%fixed`, closed over the connections |
| `Morph_Surface_Scatter(domain, status)` | Every copy of a wall node takes the bits of its owner copy |

See [The Wall Across the Blocks](../theory/surface.md).

## The level set and the regression

The facade exports the regression of a 2-D wall, its start, its sub-steps, its state for a restart and its free, with
their types and the exchange types ([Surface Regression](../theory/regression/index.md)). The modules of its pieces
(`Morph_LS_*`, `Morph_AABB`) and the wall from a mesh one cell thick (`Morph_Regression_Wall`) are not exported: a
caller uses them directly, also for a casing (`morph_ls_front_t`). The routines that talk to other ranks take an
exchange, an object of a type
that extends `morph_exchange_t`: `morph_exchange_serial_t` for one rank, or the caller's own, implemented with its MPI.
See [Ranks and Threads](parallel.md) and [Surface Regression](../theory/regression/index.md).

## What the facade exports

| Kind | Names |
|------|-------|
| Geometry and status types | `morph_vec3_t`, `morph_tens3_t`, `morph_face_t`, `morph_dir_t`, `morph_geom_t`, `morph_status_t`, `morph_nodefield_t` |
| Motion laws | `morph_motion_t`, `morph_motion_static_t`, `morph_motion_translation_t`, `morph_motion_prescribed_t`, `morph_motion_nodeshift_t`, `morph_motion_given_t`; `morph_smooth_ctl_t`, `morph_smooth_info_t`, `MORPH_INTERIOR_LINE`, `MORPH_INTERIOR_SMOOTH` |
| Domain and run | `morph_domain_t`, `morph_block_t`, `morph_run_t`, `morph_run_step_t`, `morph_run_report_t`, `morph_run_observer_t` |
| Surface | `morph_conn_t`, `morph_bface_t`, `morph_plane_t`, `morph_mask_t`, `morph_surface_t`, `morph_surface_stats_t`, `MORPH_BND_*` |
| Events | `morph_event_t`, `morph_event_list_t`, `MORPH_EV_*`, `MORPH_EV_STOP_LIMIT` |
| The 2-D regression | `morph_regression_t`, `morph_wall2d_t`, `morph_reg_params_t`, `morph_material_at_i`, `MORPH_FACE_BURNING`, `MORPH_FACE_INHIBITED`, `MORPH_REG_STATE_VERSION`; `morph_exchange_t`, `morph_exchange_serial_t` |
| Status codes | `MORPH_OK`, `MORPH_ERR_SINGULAR`, `MORPH_ERR_NEGVOL`, `MORPH_ERR_JACOBIAN`, `MORPH_ERR_SHAPE`, `MORPH_ERR_GCL`, `MORPH_ERR_INPUT`, `MORPH_ERR_STATE`, `MORPH_ERR_EXCHANGE`, `MORPH_ERR_SMOOTH` |
| Entry points | `Morph_Init`, `Morph_Update`, `Morph_Mesh_Type`, `Morph_GCL_Residual`, `Morph_GCL_Volume_Gap`, `Morph_Swept_Outflow_Ratio`, `Morph_Quality_Check`, `Morph_Geom_Allocate`, `Morph_Run`, `Morph_Surface_Build`, `Morph_Surface_Scatter`, `Morph_Fixed_Masks`, `Morph_Regression_Init`, `Morph_Regression_Advance`, `Morph_Regression_Pack`, `Morph_Regression_Unpack`, `Morph_Regression_Free` |

`Morph_Metric_Tensor`, the per-cell kernel, is public in `Morph_Metrics` but not exported by the facade
([Origin and Roadmap](roadmap.md)).

## In FUSS

FUSS calls MORPH through one file, `src/lib/numerics/space/Adapter_Morph.f90`, the only FUSS file that names MORPH's
types (a guard of FUSS checks it). It passes its own node arrays to `Morph_Update` one block at a time and keeps the
ghost-cell metrics, which need the block connectivity. Its `test/run_morph_guards.sh` runs MORPH's guards on the
submodule.

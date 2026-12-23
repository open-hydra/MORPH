!>@brief Types owned by MORPH (Mesh mOtion, Remeshing and Positioning Handler).
!>
!> MORPH is a geometry component: given node positions it produces every
!> geometric quantity a finite-volume solver needs, and advances those nodes
!> under a motion law. It knows nothing about temperature, enthalpy or fluxes.
!>
!> THE ONE RULE: this component must never `use` a FUSS module. The dependency
!> arrow points one way, always, so that extracting MORPH into a standalone
!> hydra solver is a directory move rather than a rewrite. The rule is checked
!> mechanically by test/run_morph_guards.sh -- not left to discipline.
!>
!> Note on the types below: they are deliberately structurally identical to
!> FUSS's geometry types, but Fortran treats structurally identical derived
!> types as DISTINCT types, so this does not buy a copy-free pass-through
!> (as originally hoped). It buys the one-way dependency, which is the point.
!> The adapter on the FUSS side performs one explicit pack/unpack; see
!> Adapter_Morph.f90 for the cost note and the aliasing escape hatch.
module Morph_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  public

  !> Status codes returned by MORPH entry points.
  !> MORPH NEVER calls `stop`: a library that aborts cannot be embedded in
  !> another solver. The caller inspects the status and decides.
  integer(I4), parameter :: MORPH_OK             = 0
  integer(I4), parameter :: MORPH_ERR_SINGULAR   = 1  !> metric tensor determinant is zero
  integer(I4), parameter :: MORPH_ERR_NEGVOL     = 2  !> non-positive cell volume
  integer(I4), parameter :: MORPH_ERR_JACOBIAN   = 3  !> Jacobian sign flip (tangled cell)
  integer(I4), parameter :: MORPH_ERR_SHAPE      = 4  !> inconsistent array extents
  integer(I4), parameter :: MORPH_ERR_GCL        = 5  !> discrete GCL identity violated
  integer(I4), parameter :: MORPH_ERR_INPUT      = 6  !> inconsistent input data (boundary file, connections, planes)
  integer(I4), parameter :: MORPH_ERR_STATE      = 7  !> a restart state that does not match the mesh or the version
  integer(I4), parameter :: MORPH_ERR_EXCHANGE   = 8  !> the caller's exchange (MPI or simulated ranks) failed
  integer(I4), parameter :: MORPH_ERR_SMOOTH     = 9  !> the interior smoothing did not converge, or two nodes coincide

  integer(I4), parameter :: MORPH_MSGLEN = 256

  !! ------------------------------------------------------
  !! Geometric primitives
  !! ------------------------------------------------------
  type :: morph_vec3_t
    real(R8) :: c(3) = 0.0_R8
  end type morph_vec3_t

  type :: morph_tens3_t
    real(R8) :: c(3,3) = 0.0_R8
  end type morph_tens3_t

  !> One interface: outward unit normal and area.
  type :: morph_face_t
    real(R8) :: n(3) = 0.0_R8
    real(R8) :: A    = 0.0_R8
  end type morph_face_t

  !> All interfaces normal to one computational direction.
  type :: morph_dir_t
    type(morph_face_t), allocatable :: f(:,:,:)
  end type morph_dir_t

  !> One value per node of one block, node(0:dim(1), 0:dim(2), 0:dim(3)): the
  !> container for per-block node fields that cross module boundaries
  !> (target positions, displacements).
  type :: morph_nodefield_t
    type(morph_vec3_t), allocatable :: v(:,:,:)
  end type morph_nodefield_t

  !! ------------------------------------------------------
  !! Status
  !! ------------------------------------------------------
  type :: morph_status_t
    integer(I4)                  :: code = MORPH_OK
    character(len=MORPH_MSGLEN)  :: message = ''
    integer(I4)                  :: i = 0, j = 0, k = 0   !> offending cell, 0 if not cell-local
    integer(I4)                  :: b = 0                 !> offending block, 0 if not block-local
  contains
    procedure :: ok    => morph_status_ok
    procedure :: fail  => morph_status_fail
    procedure :: clear => morph_status_clear
  end type morph_status_t

  !! ------------------------------------------------------
  !! The geometry bundle
  !! ------------------------------------------------------
  !> Everything the ALE state update needs, produced by one Morph_Update call.
  !>
  !> `vol_old` and `dV_swept` exist so the caller can honour the discrete
  !> Geometric Conservation Law. `dV_swept(f,i,j,k)` is the volume swept by
  !> face `f` of cell (i,j,k) over the step, signed positive when the face
  !> moves outward. Face ordering matches FUSS's BC face convention:
  !>   1 = i-low, 2 = i-high, 3 = j-low, 4 = j-high, 5 = k-low, 6 = k-high.
  !>
  !> The GCL requires, per cell and to round-off:
  !>   vol - vol_old  ==  sum_f dV_swept(f,...)
  !> Morph_GCL_Residual returns exactly that mismatch so the caller can assert.
  !> `vol` is the cell's signed volume times the block's orientation sign `orient`
  !> (+1 for a right-handed block, -1 for a left-handed one): positive on every
  !> cell Morph_Metrics_Block accepts. `dV_swept` carries the same sign, so it is
  !> positive when the face moves outward from the cell whatever the handedness of
  !> the block, and vol - vol_old == sum_f dV_swept(f) holds on a left-handed block
  !> as on a right-handed one. Morph_Init sets `orient` from the first cell's signed
  !> volume and Morph_Update keeps it: a cell, the first one included, whose volume
  !> or determinant turns to the other sign is refused, never booked with a sign of
  !> its own. Morph_Norm_Area orients the face normals by the same sign.
  !>
  !> There was briefly a second field holding FUSS's legacy unsigned
  !> five-tetrahedron volume, to keep the static path bit-identical with
  !> Phase 0. That legacy formula was wrong for warped cells, so it was fixed
  !> globally instead and the two fields collapsed back into one -- one volume,
  !> one definition, no way to mix them.
  type :: morph_geom_t
    integer(I4)                       :: dim(3) = 0
    real(R8),            allocatable  :: vol(:,:,:)          !> cell volume, orient x the signed volume (> 0)
    real(R8),            allocatable  :: vol_old(:,:,:)      !> the same, previous step
    real(R8),            allocatable  :: dV_swept(:,:,:,:)   !> (6, i, j, k), orient x the swept volume (> 0 outward)
    type(morph_tens3_t), allocatable  :: M(:,:,:)            !> metric transformation tensor
    type(morph_vec3_t),  allocatable  :: dl(:,:,:)           !> average cell length per direction
    type(morph_dir_t)                 :: dir(3)              !> face normals and areas
    real(R8)                          :: orient = 1.0_R8     !> +1 right-handed block, -1 left-handed (Morph_Init)
    logical                           :: allocated_ = .false.
  end type morph_geom_t

contains

  pure logical function morph_status_ok ( self ) result ( res )
    class(morph_status_t), intent(in) :: self
    res = ( self%code == MORPH_OK )
  end function morph_status_ok


  pure subroutine morph_status_clear ( self )
    class(morph_status_t), intent(inout) :: self
    self%code = MORPH_OK
    self%message = ''
    self%i = 0; self%j = 0; self%k = 0; self%b = 0
  end subroutine morph_status_clear


  !> Record a failure. First failure wins, so a loop can call this without
  !> masking the earliest (and usually most diagnostic) problem.
  pure subroutine morph_status_fail ( self, code, message, i, j, k, b )
    class(morph_status_t), intent(inout) :: self
    integer(I4),           intent(in)    :: code
    character(len=*),      intent(in)    :: message
    integer(I4), optional, intent(in)    :: i, j, k, b

    if ( self%code /= MORPH_OK ) return   ! keep the first failure

    self%code = code
    self%message = message
    if ( present(i) ) self%i = i
    if ( present(j) ) self%j = j
    if ( present(k) ) self%k = k
    if ( present(b) ) self%b = b
  end subroutine morph_status_fail

end module Morph_Types_m

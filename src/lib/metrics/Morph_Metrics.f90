!>@brief Geometry kernels: cell volume, metric tensor, cell lengths, face
!>       normals and areas, computed from node positions alone.
!>
!> These routines were MOVED here from FUSS's Lib_Metrics.f90 (Compute_Metric_Tensor,
!> Compute_Norm_Area, Check_Mesh_Type). Three deliberate differences from the
!> originals:
!>
!>   1. Failures return a morph_status_t instead of calling `stop`. MORPH is a
!>      library; the caller decides what to do. (The originals aborted on a
!>      singular metric tensor and on non-positive volume.)
!>   2. In Morph_Norm_Area the `A == 0` test now happens BEFORE the division by
!>      A rather than after. The original divided first and overwrote the result,
!>      which is numerically identical but raises a spurious IEEE divide-by-zero
!>      and would trap under -ffpe-trap. Degenerate faces occur routinely on the
!>      collapsed k-faces of 2-D meshes, so this is not a hypothetical path.
!>   3. THE CELL VOLUME IS NOW SIGNED AND EXACT. The original five-tetrahedron
!>      abs() sum was wrong for warped cells (see Morph_Metric_Tensor). This
!>      CHANGES RESULTS on any non-planar-faced mesh, so the Phase 0 regression
!>      baseline was regenerated when it landed -- deliberately, as a correctness
!>      fix rather than an inert refactor.
!>   4. A BLOCK HAS AN ORIENTATION. A block is right- or left-handed (geom%orient,
!>      the sign of its first cell's volume, set by Morph_Init and kept by
!>      Morph_Update); a cell is valid when its volume and its determinant both
!>      have the block's sign, the volumes and the swept volumes are stored times
!>      that sign, and the face normals take it (Morph_Norm_Area). FUSS's routine
!>      stores |V| and tests V against det cell by cell; MORPH keeps one sign per
!>      block, so that a cell turned over against its neighbours is refused rather
!>      than accepted with a sign of its own.
!>
!> MORPH must never `use` a FUSS module -- see Morph_Types_m.
module Morph_Metrics
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_GCL, only: Morph_Cell_Volume_Signed

  implicit none
  private

  public :: Morph_Mesh_Type
  public :: Morph_Metric_Tensor
  public :: Morph_Norm_Area
  public :: Morph_Metrics_Block
  public :: Morph_Block_Orientation
  public :: Morph_Geom_Allocate

contains

  !> Allocate (or re-use) the geometry bundle for a block of `dim` cells.
  !> Idempotent: a second call with the same dim is a no-op, so this can sit on
  !> the per-step path without churning the allocator.
  subroutine Morph_Geom_Allocate ( geom, dim )
    type(morph_geom_t), intent(inout) :: geom
    integer(I4),        intent(in)    :: dim(3)
    ! Local
    integer(I4) :: d, im, jm, km

    if ( geom%allocated_ .and. all(geom%dim == dim) ) return

    call Morph_Geom_Free ( geom )

    im = dim(1); jm = dim(2); km = dim(3)
    geom%dim = dim

    ! Cell-centred quantities carry one ghost layer, matching FUSS's convention.
    allocate( geom%vol     (0:im+1, 0:jm+1, 0:km+1) )
    allocate( geom%vol_old (0:im+1, 0:jm+1, 0:km+1) )
    allocate( geom%M       (0:im+1, 0:jm+1, 0:km+1) )
    allocate( geom%dl      (0:im+1, 0:jm+1, 0:km+1) )
    allocate( geom%dV_swept(6, 1:im, 1:jm, 1:km) )

    geom%vol      = 0.0_R8
    geom%vol_old  = 0.0_R8
    geom%dV_swept = 0.0_R8

    ! Face arrays: interfaces normal to direction d have one extra plane in d.
    do d = 1, 3
      select case (d)
      case (1); allocate( geom%dir(1)%f(0:im, 1:jm, 1:km) )
      case (2); allocate( geom%dir(2)%f(1:im, 0:jm, 1:km) )
      case (3); allocate( geom%dir(3)%f(1:im, 1:jm, 0:km) )
      end select
    enddo

    geom%allocated_ = .true.

  end subroutine Morph_Geom_Allocate


  subroutine Morph_Geom_Free ( geom )
    type(morph_geom_t), intent(inout) :: geom
    integer(I4) :: d

    if (allocated(geom%vol))      deallocate(geom%vol)
    if (allocated(geom%vol_old))  deallocate(geom%vol_old)
    if (allocated(geom%M))        deallocate(geom%M)
    if (allocated(geom%dl))       deallocate(geom%dl)
    if (allocated(geom%dV_swept)) deallocate(geom%dV_swept)
    do d = 1, 3
      if (allocated(geom%dir(d)%f)) deallocate(geom%dir(d)%f)
    enddo
    geom%allocated_ = .false.
    geom%dim = 0

  end subroutine Morph_Geom_Free


  !> Classify the mesh as 1-D / 2-D / 2-D-axisymmetric / 3-D and return the
  !> axisymmetric wedge angle. Moved verbatim from FUSS Check_Mesh_Type, except
  !> that ndir and delthe are RETURNED rather than written into solver globals.
  subroutine Morph_Mesh_Type ( node, dim, ndir, delthe )
    type(morph_vec3_t), intent(in)  :: node(0:,0:,0:)
    integer(I4),        intent(in)  :: dim(3)
    integer(I4),        intent(out) :: ndir
    real(R8),           intent(out) :: delthe
    ! Local
    real(R8) :: theta1, theta2, theta(2)
    real(R8) :: r0, r1   ! radius sqrt(y^2+z^2) at the k=0 and k=1 probe nodes
    integer(I4) :: jm, km

    jm = dim(2); km = dim(3)
    delthe = 0.0_R8

    if ( dim(3) > 1 ) then
      ! 3D
      ndir = 3
      theta1 = atan2( node(0,1,0)%c(3), node(0,1,0)%c(2) )
      theta2 = atan2( node(0,1,km)%c(3), node(0,1,km)%c(2) )
      theta(1) = theta2 - theta1
      theta1 = atan2( node(0,jm,0)%c(3), node(0,jm,0)%c(2) )
      theta2 = atan2( node(0,jm,km)%c(3), node(0,jm,km)%c(2) )
      theta(2) = theta2 - theta1
      if ( (theta(1)-theta(2)) < 1.d-5 ) then
        delthe = theta(1)
      else
        delthe = 0.0_R8
      endif

    elseif ( dim(3) == 1 .and. dim(2) == 1 ) then
      ! 1D
      ndir = 1

    else
      ! 2D
      ndir = 2
      theta1 = atan2( node(0,1,0)%c(3), node(0,1,0)%c(2) )
      theta2 = atan2( node(0,1,1)%c(3), node(0,1,1)%c(2) )
      theta(1) = theta2 - theta1
      theta1 = atan2( node(0,jm,0)%c(3), node(0,jm,0)%c(2) )
      theta2 = atan2( node(0,jm,1)%c(3), node(0,jm,1)%c(2) )
      theta(2) = theta2 - theta1
      ! For true axisymmetry the radius r=sqrt(y^2+z^2) must be conserved
      ! between k-planes. A flat-plate mesh with z(k=0)=0 at the wall (y=0)
      ! gives r=0, which would falsely satisfy the theta-difference check.
      r0 = sqrt( node(0,1,0)%c(2)**2 + node(0,1,0)%c(3)**2 )
      r1 = sqrt( node(0,1,1)%c(2)**2 + node(0,1,1)%c(3)**2 )
      if ( (theta(1)-theta(2)) < 1.d-5 .and. &
           r0 > 1.d-10 .and. abs(r0-r1) < 1.d-5*r0 ) then
        delthe = theta(1)      ! 2D axisymmetric
      else
        delthe = 0.0_R8        ! 2D planar
      endif
    endif

  end subroutine Morph_Mesh_Type


  !> Metric transformation tensor, average cell lengths and cell volume for one
  !> hexahedral cell given its 8 corner nodes.
  !>
  !> Node ordering follows the FUSS convention:
  !>   N1=(i-1,j-1,k-1) N2=(i-1,j-1,k) N3=(i-1,j,k-1) N4=(i-1,j,k)
  !>   N5=(i  ,j-1,k-1) N6=(i  ,j-1,k) N7=(i  ,j,k-1) N8=(i  ,j,k)
  pure subroutine Morph_Metric_Tensor ( N1, N2, N3, N4, N5, N6, N7, N8, M, dl, vol, status, orient )
    type(morph_vec3_t),   intent(in)    :: N1, N2, N3, N4, N5, N6, N7, N8
    type(morph_tens3_t),  intent(out)   :: M
    type(morph_vec3_t),   intent(out)   :: dl
    real(R8),             intent(out)   :: vol
    type(morph_status_t), intent(inout) :: status
    real(R8), optional,   intent(in)    :: orient   !> the block's sign (Morph_Metrics_Block); absent: vol > 0 required
    ! Local
    integer(I4) :: h
    real(R8)    :: det, A(3,3), cofactor(3,3)
    real(R8)    :: x(3,8)

    ! A is M^-1, the inverse metric tensor:
    !   A = [ xcs, ycs, zcs ; xet, yet, zet ; xzi, yzi, zzi ]
    A(1,:) = N5%c - N1%c + N6%c - N2%c + N7%c - N3%c + N8%c - N4%c
    A(2,:) = N3%c - N1%c + N4%c - N2%c + N7%c - N5%c + N8%c - N6%c
    A(3,:) = N2%c - N1%c + N4%c - N3%c + N6%c - N5%c + N8%c - N7%c
    A = 0.25_R8 * A

    det = A(1,1)*A(2,2)*A(3,3) - A(1,1)*A(2,3)*A(3,2)  &
        - A(1,2)*A(2,1)*A(3,3) + A(1,2)*A(2,3)*A(3,1)  &
        + A(1,3)*A(2,1)*A(3,2) - A(1,3)*A(2,2)*A(3,1)

    if ( abs(det) == 0.0_R8 ) then
      ! The original aborted here. MORPH reports and falls back to the identity
      ! so the caller can decide; it must not silently continue unnoticed.
      call status%fail ( MORPH_ERR_SINGULAR, 'metric tensor determinant is zero' )
      M%c = 0.0_R8
      do h = 1, 3
        M%c(h,h) = 1.0_R8
      enddo
    else
      cofactor(1,1) =  (A(2,2)*A(3,3)-A(2,3)*A(3,2))
      cofactor(1,2) = -(A(2,1)*A(3,3)-A(2,3)*A(3,1))
      cofactor(1,3) =  (A(2,1)*A(3,2)-A(2,2)*A(3,1))
      cofactor(2,1) = -(A(1,2)*A(3,3)-A(1,3)*A(3,2))
      cofactor(2,2) =  (A(1,1)*A(3,3)-A(1,3)*A(3,1))
      cofactor(2,3) = -(A(1,1)*A(3,2)-A(1,2)*A(3,1))
      cofactor(3,1) =  (A(1,2)*A(2,3)-A(1,3)*A(2,2))
      cofactor(3,2) = -(A(1,1)*A(2,3)-A(1,3)*A(2,1))
      cofactor(3,3) =  (A(1,1)*A(2,2)-A(1,2)*A(2,1))
      M%c = cofactor / det
    endif

    do h = 1, 3
      dl%c(h) = sqrt( A(h,1)**2 + A(h,2)**2 + A(h,3)**2 )
    enddo

    ! Cell volume, SIGNED, by the divergence theorem over the six bilinear
    ! faces (see Morph_GCL).
    !
    ! This replaces FUSS's original formula, which summed five tetrahedra taking
    ! the ABSOLUTE value of each. That formula was exact only for planar-faced
    ! cells: for a unit cell with one corner displaced by d it returned
    ! 1 + d/3 instead of the exact trilinear value 1 + d/4 -- a 0.8% error at
    ! d = 0.1, systematic wherever the mesh is warped. Being unsigned it also
    ! reported a positive volume for a tangled cell, so it could not be used as
    ! a validity test, and it could not telescope against signed swept volumes,
    ! so it was unusable for the Geometric Conservation Law.
    !
    ! With the signed formula all three problems go away at once: the volume is
    ! exact for trilinear hexahedra, `vol <= 0` genuinely means inverted, and
    ! the same number satisfies the GCL.
    x(:,1) = N1%c;  x(:,2) = N2%c;  x(:,3) = N3%c;  x(:,4) = N4%c
    x(:,5) = N5%c;  x(:,6) = N6%c;  x(:,7) = N7%c;  x(:,8) = N8%c

    vol = Morph_Cell_Volume_Signed( x )

    ! A volume or determinant that is not finite (an infinity or a NaN) is refused first, read from its bits, with a
    ! message of its own: the comparisons below would refuse a NaN only through their form (every comparison with a
    ! NaN is false), and would accept an infinity of the block's sign
    if ( .not. ( finite_bits( vol ) .and. finite_bits( det ) ) ) then
      call status%fail ( MORPH_ERR_NEGVOL, 'cell volume or determinant not finite' )
    else if ( present(orient) ) then
      ! The cell keeps the sign of its block, in volume and determinant
      if ( .not. ( orient * vol > 0.0_R8 .and. orient * det > 0.0_R8 ) ) then
        call status%fail ( MORPH_ERR_NEGVOL, 'cell turned against its block (volume or determinant of the other sign)' )
      endif
    else if ( vol <= 0.0_R8 ) then
      call status%fail ( MORPH_ERR_NEGVOL, 'non-positive signed cell volume (inverted cell)' )
    endif
    ! The volume stored: |V| = orient V (exact: orient = +-1)
    if ( present(orient) ) vol = orient * vol

  end subroutine Morph_Metric_Tensor


  !> Face outward unit normals and areas for all three directions, outward for a
  !> block of sign geom%orient (set by Morph_Init; the type's default, +1, is a
  !> right-handed block).
  !>
  !> Opens its OWN OpenMP parallel region, exactly as the original did, so it
  !> must NOT be called from inside an existing parallel region.
  subroutine Morph_Norm_Area ( node, dim, geom )
    type(morph_vec3_t), intent(in)    :: node(0:,0:,0:)
    integer(I4),        intent(in)    :: dim(3)
    type(morph_geom_t), intent(inout) :: geom
    ! Local
    real(R8)    :: Ai, snix, sniy, sniz, Aj, snjx, snjy, snjz, Ak, snkx, snky, snkz
    integer(I4) :: i, j, k, im, jm, km
    real(R8)    :: d1(3), d2(3), d3(3)
    real(R8)    :: signi, signj, signk

    im = dim(1); jm = dim(2); km = dim(3)

    ! ---- Orientation: the block's sign. The vector d3 of a face below is its area
    ! vector in the orientation of the cell numbering, the orientation in which
    ! the cell volume is integrated (Morph_GCL), so the sign of the volume is the
    ! sign that turns it outward: times geom%orient, every normal points from
    ! cell i to cell i+1 (and likewise in j and k) on every cell of the block's
    ! sign, the only cells Morph_Metrics_Block accepts. No test on a cell's
    ! shape: a valid but strongly distorted first cell, or one with a face of
    ! zero area, orients its block as any other cell would.
    signi = geom%orient
    signj = geom%orient
    signk = geom%orient

    ! ---- Normals and areas
    !$omp parallel private (d1,d2,d3,i,j,k,snix,sniy,sniz,Ai,Aj,snjx,snjy,snjz,Ak,snkx,snky,snkz)

    !$omp do collapse(3)
    do k = 1, km ; do j = 1, jm ; do i = 0, im
      d1 = node(i,j,k)%c   - node(i,j-1,k-1)%c
      d2 = node(i,j-1,k)%c - node(i,j,k-1)%c
      d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))*.5d0
      d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))*.5d0
      d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))*.5d0
      Ai = sqrt(d3(1)**2+d3(2)**2+d3(3)**2)
      ! Guard BEFORE dividing -- see the module header note (2).
      if (Ai == 0d0) then
        snix = 0d0; sniy = 0d0; sniz = 0d0
      else
        snix = d3(1)/Ai*signi
        sniy = d3(2)/Ai*signi
        sniz = d3(3)/Ai*signi
      end if
      geom%dir(1)%f(i,j,k)%A = Ai
      geom%dir(1)%f(i,j,k)%n = [ snix, sniy, sniz ]
    enddo; enddo; enddo

    !$omp do collapse(3)
    do k = 1, km ; do j = 0, jm ; do i = 1, im
      d1 = node(i-1,j,k)%c - node(i,j,k-1)%c
      d2 = node(i,j,k)%c   - node(i-1,j,k-1)%c
      d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))*.5d0
      d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))*.5d0
      d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))*.5d0
      Aj = sqrt(d3(1)**2+d3(2)**2+d3(3)**2)
      if (Aj == 0d0) then
        snjx = 0d0; snjy = 0d0; snjz = 0d0
      else
        snjx = d3(1)/Aj*signj
        snjy = d3(2)/Aj*signj
        snjz = d3(3)/Aj*signj
      end if
      geom%dir(2)%f(i,j,k)%A = Aj
      geom%dir(2)%f(i,j,k)%n = [ snjx, snjy, snjz ]
    enddo; enddo; enddo

    !$omp do collapse(3)
    do k = 0, km ; do j = 1, jm ; do i = 1, im
      d1 = node(i-1,j,k)%c   - node(i,j-1,k)%c
      d2 = node(i-1,j-1,k)%c - node(i,j,k)%c
      d3(1)=(d1(2)*d2(3)-d1(3)*d2(2))*.5d0
      d3(2)=(d1(3)*d2(1)-d1(1)*d2(3))*.5d0
      d3(3)=(d1(1)*d2(2)-d1(2)*d2(1))*.5d0
      Ak = sqrt(d3(1)**2+d3(2)**2+d3(3)**2)
      if (Ak == 0d0) then
        snkx = 0d0; snky = 0d0; snkz = 0d0
      else
        snkx = d3(1)/Ak*signk
        snky = d3(2)/Ak*signk
        snkz = d3(3)/Ak*signk
      end if
      geom%dir(3)%f(i,j,k)%A = Ak
      geom%dir(3)%f(i,j,k)%n = [ snkx, snky, snkz ]
    enddo; enddo; enddo
    !$omp end parallel

  end subroutine Morph_Norm_Area


  !> Full geometry for one block: volume, metric tensor, cell lengths (per cell)
  !> followed by face normals and areas.
  !>
  !> A failure reports the FIRST failing cell in k, j, i order, whatever the number
  !> of threads: each thread keeps its lowest failing cell (by its linear index),
  !> and the merge keeps the lowest of the threads'.
  !>
  !> Opens OpenMP regions internally; do not call from inside a parallel region.
  subroutine Morph_Metrics_Block ( node, dim, geom, status )
    type(morph_vec3_t),   intent(in)    :: node(0:,0:,0:)
    integer(I4),          intent(in)    :: dim(3)
    type(morph_geom_t),   intent(inout) :: geom
    type(morph_status_t), intent(inout) :: status
    ! Local
    integer(I4) :: i, j, k
    integer(I8) :: lin, lin_thread, lin_first
    type(morph_status_t) :: cell_status, local_status, first_status

    call Morph_Geom_Allocate ( geom, dim )

    call first_status%clear()
    lin_first = huge(lin_first)
    !$omp parallel private(i,j,k,lin,lin_thread,cell_status,local_status) shared(first_status,lin_first)
    call cell_status%clear()
    call local_status%clear()
    lin_thread = huge(lin_thread)
    !$omp do collapse(3)
    do k = 1, dim(3)
    do j = 1, dim(2)
    do i = 1, dim(1)
      call Morph_Metric_Tensor (       &
             node(i-1,j-1,k-1),        &
             node(i-1,j-1,k  ),        &
             node(i-1,j  ,k-1),        &
             node(i-1,j  ,k  ),        &
             node(i  ,j-1,k-1),        &
             node(i  ,j-1,k  ),        &
             node(i  ,j  ,k-1),        &
             node(i  ,j  ,k  ),        &
             geom%M(i,j,k), geom%dl(i,j,k), geom%vol(i,j,k), cell_status, geom%orient )
      if ( .not. cell_status%ok() ) then
        lin = int(i,I8) + int(dim(1),I8) * ( int(j-1,I8) + int(dim(2),I8) * int(k-1,I8) )
        if ( lin < lin_thread ) then
          lin_thread = lin
          local_status = cell_status
          local_status%i = i; local_status%j = j; local_status%k = k
        endif
        call cell_status%clear()
      endif
    enddo; enddo; enddo
    !$omp end do
    ! Merge the per-thread status, keeping the lowest failing cell, so that the
    ! reported cell does not depend on the threads.
    !$omp critical (morph_status_merge)
    if ( .not. local_status%ok() .and. lin_thread < lin_first ) then
      lin_first = lin_thread
      first_status = local_status
    endif
    !$omp end critical (morph_status_merge)
    !$omp end parallel
    if ( .not. first_status%ok() .and. status%ok() ) then
      call status%fail ( first_status%code, first_status%message, &
                         first_status%i, first_status%j, first_status%k )
    endif

    call Morph_Norm_Area ( node, dim, geom )

  end subroutine Morph_Metrics_Block


  !> The orientation sign of a block, that of its first cell's signed volume (+1
  !> right-handed, -1 left-handed). Morph_Init sets geom%orient from it once;
  !> Morph_Update keeps it, so that a cell (the first one included) that turns over
  !> during the run is refused, never booked with a flipped sign.
  pure function Morph_Block_Orientation ( node ) result ( s )
    type(morph_vec3_t), intent(in) :: node(0:,0:,0:)
    real(R8)                       :: s
    real(R8)                       :: x(3,8)
    x(:,1) = node(0,0,0)%c;  x(:,2) = node(0,0,1)%c;  x(:,3) = node(0,1,0)%c;  x(:,4) = node(0,1,1)%c
    x(:,5) = node(1,0,0)%c;  x(:,6) = node(1,0,1)%c;  x(:,7) = node(1,1,0)%c;  x(:,8) = node(1,1,1)%c
    s = sign( 1.0_R8, Morph_Cell_Volume_Signed( x ) )
  end function Morph_Block_Orientation


  !> .true. for a finite number, read from its bits: an exponent field of all ones is an infinity or a NaN. No
  !> rewriting of a floating-point comparison by the compiler can change this answer.
  elemental logical function finite_bits ( x )
    real(R8), intent(in) :: x
    finite_bits = iand( shiftr( transfer( x, 0_I8 ), 52 ), 2047_I8 ) /= 2047_I8
  end function finite_bits

end module Morph_Metrics

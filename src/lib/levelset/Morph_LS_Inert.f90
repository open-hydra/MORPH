!>@brief Inert bodies and the composition of the fluid boundary: the field
!> phi_I of the inert bodies at the nodes of the band, and psi, the level set
!> of the fluid region.
!>
!> THE INERT FIELD (Morph_LS_Inert_Field). phi_I > 0 inside the region the
!> propellant may occupy, < 0 beyond an inert body. At each node of this
!> rank's active blocks, node (i, j) of block b at x0 + (i0+i-1, j0+j-1) h as
!> in Morph_LS_Velocity_Extend, phi_I is the least of, in this order:
!>  * the signed distance from the casing, an open or closed front
!>    (Morph_LS_Distance) with the propellant on its left: nearest point by
!>    Morph_LS_Nearest_Brute, sign by Morph_LS_Signed_Value. A node whose
!>    nearest point is an open end of the casing (t = 0 on a segment without
!>    prev, t = 1 on one without next) is refused: the casing must cover the
!>    grid, so that no node lies beyond its ends;
!>  * for each plane k in order, (qx - px) ux + (qy - py) uy, with p the
!>    plane's point and u its normal, toward the propellant, made unit here:
!>    ux = nx / sqrt(nx*nx + ny*ny), uy likewise;
!> a value replaces the least so far only when strictly smaller. Without
!> casing and planes phi_I = huge(1.0_R8).
!>
!> THE FLUID BOUNDARY (Morph_LS_Psi). With phi the level set of the burning
!> faces and phi_p0 that of the initial propellant, psi_P = max(phi_p0, phi)
!> is the propellant not reached yet and psi = min(psi_P, phi_I) the fluid
!> region's level set.
!>
!> THE ORDER OF OPERATIONS is part of the contract, as in Morph_LS_HJ.
!> Nothing here talks to another rank; every node is computed on its own, so
!> the bits do not depend on the split among ranks or threads.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE or
!> MORPH_ERR_INPUT in the status, and leave phi_I untouched.
module Morph_LS_Inert
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_LS_Grid,     only: morph_ls_grid_t
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Nearest_Brute, Morph_LS_Signed_Value

  implicit none
  private

  public :: Morph_LS_Inert_Field, Morph_LS_Inert_Value, Morph_LS_Inert_Unit, Morph_LS_Psi

contains

  !> phi_I at the nodes of this rank's active blocks, phi_i(nbn, nbn, slot)
  !> as phi. Refused, phi_i untouched: a grid not initialised, a phi_i that is
  !> not the grid's on this rank, plane points without normals or the other
  !> way round, planes that are not (2, n) arrays of the same size
  !> (MORPH_ERR_SHAPE); a plane point or normal that is not finite, a normal
  !> of length zero, an empty casing, a node beyond an open end of the casing
  !> (MORPH_ERR_INPUT).
  subroutine Morph_LS_Inert_Field ( grid, phi_i, status, casing, plane_p, plane_n )
    type(morph_ls_grid_t),  intent(in)           :: grid
    real(R8),               intent(inout)        :: phi_i(:,:,:)
    type(morph_status_t),   intent(out)          :: status
    type(morph_ls_front_t), intent(in), optional :: casing
    real(R8),               intent(in), optional :: plane_p(:,:), plane_n(:,:)
    real(R8), allocatable :: w(:,:,:), u(:,:), pp(:,:)
    integer(I4) :: n, k, b, i0, j0, i, j, np, kp, kb, nbad
    real(R8)    :: qx, qy, px, py, v
    logical     :: hc, beyond
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    if ( .not. allocated(grid%blk) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'inert field: the grid is not initialised' )
      return
    endif
    n = grid%nbn
    if ( size(phi_i,1) /= n .or. size(phi_i,2) /= n .or. size(phi_i,3) /= size(grid%blk) ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'inert field: phi_I is ', size(phi_i,1), ' x ', size(phi_i,2), &
            ' x ', size(phi_i,3), ' (the grid: ', n, ' nodes per block side, ', size(grid%blk), ' blocks here)'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( present(plane_p) .neqv. present(plane_n) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'inert field: plane points and normals go together' )
      return
    endif
    np = 0
    if ( present(plane_p) ) then
      if ( size(plane_p,1) /= 2 .or. size(plane_n,1) /= 2 .or. size(plane_p,2) /= size(plane_n,2) ) then
        write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'inert field: plane points ', size(plane_p,1), ' x ', &
              size(plane_p,2), ' and normals ', size(plane_n,1), ' x ', size(plane_n,2), ', not (2, n) and (2, n)'
        call status%fail ( MORPH_ERR_SHAPE, msg )
        return
      endif
      np = size(plane_p,2)
      if ( .not. all(abs(plane_p) <= huge(1.0_R8)) .or. .not. all(abs(plane_n) <= huge(1.0_R8)) ) then
        call status%fail ( MORPH_ERR_INPUT, 'inert field: a plane point or normal that is not finite' )
        return
      endif
    endif
    allocate( u(2,np), pp(2,np) )
    if ( np > 0 ) then
      pp = plane_p
      call Morph_LS_Inert_Unit ( plane_n, u, kp )
      if ( kp > 0 ) then
        write(msg,'(A,I0,A)') 'inert field: plane ', kp, ' has a normal of length zero'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    endif
    hc = present(casing)
    if ( hc ) then
      if ( casing%ns == 0 ) then
        call status%fail ( MORPH_ERR_INPUT, 'inert field: the casing is empty' )
        return
      endif
    endif

    allocate( w(n, n, size(grid%blk)) )
    nbad = 0
    do k = 1, size(grid%blk)
      b  = grid%blk(k)
      i0 = mod(b-1, grid%nblk(1)) * n
      j0 = ((b-1)/grid%nblk(1)) * n
      !$omp parallel do private(i,j,qx,qy,px,py,v,kb,beyond) reduction(+:nbad)
      do j = 1, n
        do i = 1, n
          qx = grid%x0(1) + real(i0+i-1, R8)*grid%h
          qy = grid%x0(2) + real(j0+j-1, R8)*grid%h
          if ( hc ) then
            call Morph_LS_Inert_Value ( qx, qy, pp, u, v, kb, px, py, beyond, casing )
          else
            call Morph_LS_Inert_Value ( qx, qy, pp, u, v, kb, px, py, beyond )
          endif
          if ( beyond ) nbad = nbad + 1
          w(i,j,k) = v
        enddo
      enddo
      !$omp end parallel do
    enddo
    if ( nbad > 0 ) then
      write(msg,'(A,I0,A)') 'inert field: ', nbad, ' nodes beyond an open end of the casing (it must cover the grid)'
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    phi_i = w
  end subroutine Morph_LS_Inert_Field


  !> The unit normals u(2, n) of the planes: un = n / sqrt(nx*nx + ny*ny);
  !> bad = the first plane whose normal has no length to divide by (zero, or
  !> not finite: a NaN, an infinite component, squares that overflow), 0 if
  !> none; with bad /= 0, u is not to be used.
  pure subroutine Morph_LS_Inert_Unit ( plane_n, u, bad )
    real(R8),    intent(in)  :: plane_n(:,:)
    real(R8),    intent(out) :: u(:,:)
    integer(I4), intent(out) :: bad
    integer(I4) :: kp
    real(R8)    :: nrm
    bad = 0
    u   = 0.0_R8
    do kp = 1, size(plane_n,2)
      nrm = sqrt(plane_n(1,kp)*plane_n(1,kp) + plane_n(2,kp)*plane_n(2,kp))
      if ( .not. (nrm > 0.0_R8 .and. nrm <= huge(1.0_R8)) ) then
        bad = kp
        return
      endif
      u(1,kp) = plane_n(1,kp) / nrm
      u(2,kp) = plane_n(2,kp) / nrm
    enddo
  end subroutine Morph_LS_Inert_Unit


  !> phi_I at the point (qx, qy) (the rules of the header), with plane points
  !> pp(2, n) and unit normals u(2, n) (Morph_LS_Inert_Unit): the value v, the
  !> body that gives it, kb (0 none, 1 the casing, 1 + k plane k), its nearest
  !> point (px, py) on that body (the point itself when none), and beyond:
  !> the nearest casing point is an open end of the casing. The arguments are
  !> not checked here (Morph_LS_Inert_Field checks them).
  pure subroutine Morph_LS_Inert_Value ( qx, qy, pp, u, v, kb, px, py, beyond, casing )
    real(R8),               intent(in)           :: qx, qy, pp(:,:), u(:,:)
    real(R8),               intent(out)          :: v, px, py
    integer(I4),            intent(out)          :: kb
    logical,                intent(out)          :: beyond
    type(morph_ls_front_t), intent(in), optional :: casing
    integer(I4) :: s, kp
    real(R8)    :: t, cx, cy, d2, z
    v      = huge(1.0_R8)
    kb     = 0
    px     = qx
    py     = qy
    beyond = .false.
    if ( present(casing) ) then
      call Morph_LS_Nearest_Brute ( casing, qx, qy, s, t, cx, cy, d2 )
      if ( t == 0.0_R8 ) then
        if ( casing%prev(s) == 0 ) beyond = .true.
      endif
      if ( t == 1.0_R8 ) then
        if ( casing%next(s) == 0 ) beyond = .true.
      endif
      z = Morph_LS_Signed_Value ( casing, qx, qy, s, t, cx, cy, d2 )
      if ( z < v ) then
        v  = z
        kb = 1
        px = cx
        py = cy
      endif
    endif
    do kp = 1, size(pp,2)
      z = (qx - pp(1,kp))*u(1,kp) + (qy - pp(2,kp))*u(2,kp)
      if ( z < v ) then
        v  = z
        kb = 1 + kp
        px = qx - z*u(1,kp)
        py = qy - z*u(2,kp)
      endif
    enddo
  end subroutine Morph_LS_Inert_Value


  !> The fluid boundary at a node: min(max(phi_p0, phi), phi_i).
  elemental real(R8) function Morph_LS_Psi ( phi, phi_p0, phi_i ) result ( psi )
    real(R8), intent(in) :: phi, phi_p0, phi_i
    psi = min( max(phi_p0, phi), phi_i )
  end function Morph_LS_Psi

end module Morph_LS_Inert

!> The data of checks-touch-gone.svg: the fluid at the start and at the end of
!> a sub-step in which two ports join and an island of propellant burns out,
!> and what Morph_LS_Checks_Fluid finds.
!>
!> The unit test's grid (test/unit/test_morph_ls_checks.f90): 40 x 32 nodes,
!> 5 x 4 blocks of 8 x 8, h = 1/32, first node (-3/4, -5/8), every block
!> active, one rank, in the plane. psi, positive in the fluid, is the larger
!> of three ports' (no inert body): two round ports of radius R + t, their
!> centres 10.104h apart, and a ring port between the radii r - t and R + t
!> round an island of propellant; t the stroke, 0 at the start of the
!> sub-step and h at its end. The two round ports are 1.104h apart at the
!> start and overlap at the end; the island, of radius 0.95h at the start,
!> holds four nodes and is gone at the end.
!>
!> Writes checks.txt: ntouch, ngone, dvol and nback of the sub-step; the same
!> for the two round ports alone and for the ring port alone; psi_prev and psi
!> at every node; the zero level of each (Morph_LS_Contour): its vertices and
!> its segments with the segment after each (0 where none).
program checks_touch_gone
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange
  use Morph_LS_Grid
  use Morph_LS_Distance
  use Morph_LS_Checks
  implicit none
  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -0.75_R8, -0.625_R8 ]
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]
  integer(I4), parameter :: N1 = 40, N2 = 32
  real(R8),    parameter :: C1(2) = [ 6.3_R8, 15.4_R8 ], C2(2) = [ 16.4_R8, 15.7_R8 ]   ! in h from the first node
  real(R8),    parameter :: C3(2) = [ 31.35_R8, 15.4_R8 ]
  real(R8),    parameter :: RP = 4.5_R8, RO = 5.0_R8, RI = 0.95_R8                     ! in h
  type(morph_ls_grid_t)         :: grid
  type(morph_exchange_serial_t) :: ex
  type(morph_status_t)          :: st
  real(R8) :: f0(N1,N2), f1(N1,N2)
  integer(I4) :: u, b, i, j

  call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NBLK(1)*NBLK(2)) ], ex, st, x0=X0 )
  if ( .not. st%ok() ) error stop 'the grid refused'
  open(newunit=u, file='checks.txt', status='replace', action='write')
  call fields ( .true., .true., f0, f1 )
  call checks ( 'BOTH', f0, f1 )
  call fields ( .true., .false., f0, f1 )
  call checks ( 'PORTS', f0, f1 )
  call fields ( .false., .true., f0, f1 )
  call checks ( 'RING', f0, f1 )
  call fields ( .true., .true., f0, f1 )
  do j = 1, N2
    do i = 1, N1
      write(u,'(A,2(1X,I0),2(1X,ES24.16E3))') 'PSI', i, j, f0(i,j), f1(i,j)
    enddo
  enddo
  call level ( 'START', f0 )
  call level ( 'END', f1 )
  close(u)

contains

  !> psi at the start (t = 0) and at the end (t = h) of the sub-step: the
  !> round ports where ports, the ring port where ring.
  subroutine fields ( ports, ring, f0, f1 )
    logical,  intent(in)  :: ports, ring
    real(R8), intent(out) :: f0(N1,N2), f1(N1,N2)
    integer(I4) :: i, j
    real(R8)    :: p(2)
    do j = 1, N2
      do i = 1, N1
        p = [ real(i-1, R8), real(j-1, R8) ]
        f0(i,j) = psi ( ports, ring, p, 0.0_R8 )
        f1(i,j) = psi ( ports, ring, p, 1.0_R8 )
      enddo
    enddo
  end subroutine fields

  !> psi at the node p (in h from the first node) after the stroke t (in h).
  real(R8) function psi ( ports, ring, p, t )
    logical,  intent(in) :: ports, ring
    real(R8), intent(in) :: p(2), t
    real(R8) :: r3
    psi = -huge(1.0_R8)
    if ( ports ) psi = max( (RP + t) - norm2(p - C1), (RP + t) - norm2(p - C2) )
    if ( ring ) then
      r3  = norm2(p - C3)
      psi = max( psi, min( (RO + t) - r3, r3 - (RI - t) ) )
    endif
    psi = psi*H
  end function psi

  subroutine checks ( what, f0, f1 )
    character(len=*), intent(in) :: what
    real(R8),         intent(in) :: f0(N1,N2), f1(N1,N2)
    real(R8), allocatable :: p0(:,:,:), p1(:,:,:)
    integer(I4) :: ntouch, ngone, nback
    real(R8)    :: dvol
    allocate( p0(NBN, NBN, size(grid%blk)), p1(NBN, NBN, size(grid%blk)) )
    call Morph_LS_Grid_Scatter ( grid, f0, p0, st )
    if ( .not. st%ok() ) error stop 'the scatter refused'
    call Morph_LS_Grid_Scatter ( grid, f1, p1, st )
    if ( .not. st%ok() ) error stop 'the scatter refused'
    call Morph_LS_Checks_Fluid ( grid, ex, p0, p1, .false., ntouch, ngone, dvol, nback, st )
    if ( .not. st%ok() ) error stop 'the checks refused'
    write(u,'(A,1X,A,2(1X,I0),1X,ES24.16E3,1X,I0)') 'CHECKS', what, ntouch, ngone, dvol, nback
  end subroutine checks

  subroutine level ( what, f )
    character(len=*), intent(in) :: what
    real(R8),         intent(in) :: f(N1,N2)
    type(morph_ls_front_t) :: front
    real(R8), allocatable  :: p(:,:,:)
    integer(I4) :: k
    allocate( p(NBN, NBN, size(grid%blk)) )
    call Morph_LS_Grid_Scatter ( grid, f, p, st )
    if ( .not. st%ok() ) error stop 'the scatter refused'
    call Morph_LS_Contour ( grid, ex, p, front, st )
    if ( .not. st%ok() ) error stop 'the contour refused'
    write(u,'(A,1X,A,2(1X,I0))') 'LEVEL', what, front%nv, front%ns
    do k = 1, front%nv
      write(u,'(A,2(1X,ES24.16E3))') 'V', front%x(:,k)
    enddo
    do k = 1, front%ns
      write(u,'(A,3(1X,I0))') 'S', front%seg(:,k), front%next(k)
    enddo
  end subroutine level

end program checks_touch_gone

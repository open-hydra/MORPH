!> The data of checks-limit.svg: the limit of the counts of
!> Morph_LS_Checks_Fluid, the case of the unit test
!> test/unit/test_morph_ls_checks.f90 that it names "a touch and an end in one
!> group cancel (the limit)" (subroutine one_group).
!>
!> The test's grid: 40 x 32 nodes, 5 x 4 blocks of 8 x 8, h = 1/32, first
!> node (-3/4, -5/8), every block active, one rank, in the plane. psi as the
!> test writes it, node by node: a fluid square of 7 x 7 nodes (value 1)
!> holding one solid node, an island (-1); a solid L (-1) cut in its corner,
!> with a fluid square of 4 x 4 nodes beyond it; two nodes of 7 beside the
!> island, so that its saddle with the L's corner node is joined across the
!> fluid diagonal. In the sub-step the island's node turns to fluid (1) and
!> the L's corner node too (7): the island burns out, and the two fluid
!> regions join across the saddle of that node. The two nodes are diagonal
!> neighbours.
!>
!> Writes checks.txt: ntouch, ngone, dvol and nback of the sub-step;
!> psi_prev and psi at every node; the zero level of each (Morph_LS_Contour):
!> its vertices and its segments with the segment after each (0 where none).
program checks_limit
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
  type(morph_ls_grid_t)         :: grid
  type(morph_exchange_serial_t) :: ex
  type(morph_status_t)          :: st
  real(R8), allocatable :: p0(:,:,:), p1(:,:,:)
  real(R8)    :: f0(N1,N2), f1(N1,N2), dvol
  integer(I4) :: u, b, i, j, ntouch, ngone, nback

  ! the test's island_fields, then its limit case
  f0 = -1.0_R8
  f0(30:36, 20:26) = 1.0_R8
  f0(33,23) = -1.0_R8
  f0(34:37, 24:27) = -1.0_R8
  f0(35:38, 25:28) = 1.0_R8
  f0(34,23) = 7.0_R8
  f0(33,24) = 7.0_R8
  f1 = f0
  f1(33,23) = 1.0_R8
  f1(34,24) = 7.0_R8

  call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NBLK(1)*NBLK(2)) ], ex, st, x0=X0 )
  if ( .not. st%ok() ) error stop 'the grid refused'
  allocate( p0(NBN, NBN, size(grid%blk)), p1(NBN, NBN, size(grid%blk)) )
  call Morph_LS_Grid_Scatter ( grid, f0, p0, st )
  if ( .not. st%ok() ) error stop 'the scatter refused'
  call Morph_LS_Grid_Scatter ( grid, f1, p1, st )
  if ( .not. st%ok() ) error stop 'the scatter refused'
  call Morph_LS_Checks_Fluid ( grid, ex, p0, p1, .false., ntouch, ngone, dvol, nback, st )
  if ( .not. st%ok() ) error stop 'the checks refused'

  open(newunit=u, file='checks.txt', status='replace', action='write')
  write(u,'(A,2(1X,I0),1X,ES24.16E3,1X,I0)') 'CHECKS', ntouch, ngone, dvol, nback
  do j = 1, N2
    do i = 1, N1
      write(u,'(A,2(1X,I0),2(1X,ES24.16E3))') 'PSI', i, j, f0(i,j), f1(i,j)
    enddo
  enddo
  call level ( 'START', p0 )
  call level ( 'END', p1 )
  close(u)

contains

  subroutine level ( what, p )
    character(len=*), intent(in) :: what
    real(R8),         intent(in) :: p(:,:,:)
    type(morph_ls_front_t) :: front
    integer(I4) :: k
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

end program checks_limit

!> The data of wall-nodes-passing.svg: the half tooth of the unit test
!> test/unit/test_morph_ls_nodes.f90 (its subroutine tooth), burnt to step 9:
!> the passing of a node across the anchor at step 7, the union at step 9.
!>
!> Half a tooth of propellant beside the symmetry plane x = XT, on the test's
!> grid (40 x 32 nodes, 5 x 4 blocks of 8 x 8, h = 1/32, every block active,
!> one rank): its flat top y = YT from the plane to the edge at XT + WT, its
!> flank of normal (4/5, 3/5) down to a base 12h below the top. phi after the
!> stroke t is the larger of the two lines' distances plus t,
!> max(y - YT, 0.8 (|x - XT| - WT) + 0.6 (y - YT)) + t, the burnt tooth
!> exactly. A chain of 2 sides on the top and 12 of 5h/4 on the flank, its
!> anchor at the edge, its ends on the plane and on the base (the casing,
!> one polyline). Each step: phi of t = it ds on the grid, its zero level
!> (Morph_LS_Contour), the tree (Morph_AABB_Build) and the gather
!> (Morph_LS_Fill_Gather), then Morph_LS_Nodes_Step with the passing on, ds =
!> 0.3h, as the test calls them.
!>
!> Writes passing.txt: for steps 6 to 9, the step and t, the counts (added
!> to by each step: missing, capped, consumed, merged, passed, crossed,
!> uncrossed, lost, tips, walked, stopped), the two ends alive, every node (place, anchor, inert, u), and
!> the bicubic the nodes read (Morph_LS_Fill_Eval) on a lattice of h/20 about
!> the top: x, y, the value and why (0 where the stencil is gathered). Stops
!> at a refusal, and writes it.
program wall_nodes_passing
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange
  use Morph_LS_Grid
  use Morph_LS_Distance
  use Morph_AABB
  use Morph_LS_Fill
  use Morph_LS_Nodes
  implicit none
  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -0.75_R8, -0.625_R8 ]
  real(R8),    parameter :: DS      = 0.3_R8 * H
  real(R8),    parameter :: XT = -0.4921875_R8, YT = 0.234375_R8   ! the plane, 8.25h from X0, and the top
  real(R8),    parameter :: WT      = 97.0_R8 / 2048.0_R8           ! the top's width, 97h/64
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]
  integer(I4), parameter :: NSTEP   = 9, NFIRST = 6
  type(morph_ls_front_t)       :: front, bodies
  type(morph_aabb_t)           :: tree
  type(morph_ls_fill_gather_t) :: gath
  type(morph_ls_nodes_t)       :: nodes
  type(morph_ls_nodes_count_t) :: cnt
  type(morph_status_t)         :: st
  real(R8)    :: x(2,15)
  logical     :: anc(15)
  integer(I4) :: k, it, u

  do k = 0, 1
    x(:,k+1) = [ XT + WT*real(k, R8)/2.0_R8, YT ]
  enddo
  do k = 0, 12
    x(:,k+3) = [ XT + WT + 0.75_R8*H*real(k, R8), YT - H*real(k, R8) ]
  enddo
  anc = .false.
  anc(3) = .true.
  call Morph_LS_Nodes_Init ( nodes, x, [ 1, 16 ], [ .false. ], anc, H, st )
  if ( .not. st%ok() ) error stop 'the chain refused'
  call Morph_LS_Front_Init ( reshape([ XT, YT + 20.0_R8*H, XT, YT - 12.0_R8*H, XT + 60.0_R8*H, YT - 12.0_R8*H ], [2,3]), &
                             reshape([ 1, 2, 2, 3 ], [2,2]), bodies, st )
  if ( .not. st%ok() ) error stop 'the bodies refused'

  open(newunit=u, file='passing.txt', status='replace', action='write')
  do it = 1, NSTEP
    call build ( real(it, R8)*DS )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, casing=bodies )
    if ( .not. st%ok() ) then
      write(u,'(A,I0,1X,A)') 'REFUSED ', it, trim(st%message)
      exit
    endif
    if ( it >= NFIRST ) call dump ( it, real(it, R8)*DS )
  enddo
  close(u)

contains

  subroutine dump ( it, t )
    integer(I4), intent(in) :: it
    real(R8),    intent(in) :: t
    integer(I4) :: j, a, b, why
    real(R8)    :: px, py, v, gx, gy
    write(u,'(A,I0,1X,ES24.16E3)') 'STEP ', it, t
    write(u,'(A,11(1X,I0))') 'COUNT', cnt%missing, cnt%capped, cnt%consumed, cnt%merged, cnt%passed, &
                             cnt%crossed, cnt%uncrossed, cnt%lost, cnt%tips, cnt%walked, cnt%stopped
    write(u,'(A,2(1X,L1))') 'ALIVE', nodes%alive(1,1), nodes%alive(2,1)
    do j = 1, nodes%nn
      write(u,'(A,I0,2(1X,ES24.16E3),2(1X,L1),1X,ES24.16E3)') 'NODE ', j, nodes%x(:,j), nodes%anchor(j), &
            nodes%inert(j), nodes%u(j)
    enddo
    do b = 0, 60
      do a = 0, 50
        px = XT + H*(real(a, R8)/20.0_R8 - 0.5_R8)
        py = YT - t + H*(real(b, R8)/20.0_R8 - 2.4_R8)
        call Morph_LS_Fill_Eval ( gath, px, py, v, gx, gy, why )
        write(u,'(A,3(1X,ES24.16E3),1X,I0)') 'BIC', px, py, v, why
      enddo
    enddo
  end subroutine dump

  !> phi of the tooth after the stroke t on the whole grid, its zero level,
  !> the tree and the gather (the test's build, its kind 14).
  subroutine build ( t )
    real(R8), intent(in) :: t
    type(morph_ls_grid_t)         :: grid
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)          :: st
    real(R8), allocatable :: full(:,:), phi(:,:,:)
    integer(I4) :: i, j, b, n1, n2
    real(R8)    :: xx, yy
    n1 = NBN*NBLK(1)
    n2 = NBN*NBLK(2)
    allocate( full(n1,n2) )
    do j = 1, n2
      do i = 1, n1
        xx = X0(1) + real(i-1, R8)*H
        yy = X0(2) + real(j-1, R8)*H
        full(i,j) = max(yy - YT, 0.8_R8*(abs(xx - XT) - WT) + 0.6_R8*(yy - YT)) + t
      enddo
    enddo
    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NBLK(1)*NBLK(2)) ], ex, st, x0=X0 )
    if ( .not. st%ok() ) error stop 'the grid refused'
    allocate( phi(NBN, NBN, size(grid%blk)) )
    call Morph_LS_Grid_Scatter ( grid, full, phi, st )
    if ( .not. st%ok() ) error stop 'the scatter refused'
    call Morph_LS_Contour ( grid, ex, phi, front, st )
    if ( .not. st%ok() ) error stop 'the contour refused'
    call Morph_AABB_Build ( tree, front, st )
    if ( .not. st%ok() ) error stop 'the tree refused'
    call Morph_LS_Fill_Gather ( grid, ex, phi, gath, st )
    if ( .not. st%ok() ) error stop 'the gather refused'
  end subroutine build

end program wall_nodes_passing

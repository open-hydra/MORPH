!> The data of wall-nodes-crest.svg: the crest rule at a right-angled edge of
!> the solid, in one step of the wall nodes.
!>
!> The corner chain of the unit test test/unit/test_morph_ls_nodes.f90 (its
!> subroutine corner, as crest_corner calls it) on the test's grid (40 x 32
!> nodes, 5 x 4 blocks of 8 x 8, h = 1/32, every block active, one rank): up
!> the left edge x = XC from 16h below the corner (XC, YC), nodes 2h apart,
!> the anchor at the corner, along the top edge y = YC to 16h right of it,
!> the first node 1h from the corner, the others 2h apart; planes at its two
!> ends. phi after the stroke t is the larger of the two edges' distances,
!> max(y - (YC - t), (XC + t) - x): the solid {x > XC + t, y < YC - t}, its
!> corner moved along the bisector, sharp, as the larger of two lines burns
!> (the tooth of the test burns so too). t = ds = 0.3h, the test's stroke.
!> Its zero level (Morph_LS_Contour), the tree (Morph_AABB_Build) and the
!> gather (Morph_LS_Fill_Gather), then one Morph_LS_Nodes_Step, the passing
!> off as in crest_corner.
!>
!> Writes crest.txt: h and t; the counts of the step (missing, capped,
!> consumed, merged, passed, crossed, uncrossed, lost, tips, walked,
!> stopped); per node its place before
!> the step, its place after stage 1 (5 steps of the public kernel
!> Morph_LS_Nodes_Newton from its place, as stage 1 takes them where nothing
!> is capped or missing; the two open ends stay), its place after the step
!> and its anchor flag; the anchor's kp (K) and d0 after the step, its bends;
!> the bicubic the nodes read (Morph_LS_Fill_Eval) on a lattice of h/16
!> about the corner: x, y, the value and why (0 where the stencil is
!> gathered).
program wall_nodes_crest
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
  real(R8),    parameter :: XC = -0.2421875_R8, YC = 0.1171875_R8   ! the corner, off the grid lines
  real(R8),    parameter :: T       = 0.3_R8 * H                     ! the stroke, the test's ds
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]
  type(morph_ls_front_t)       :: front
  type(morph_aabb_t)           :: tree
  type(morph_ls_fill_gather_t) :: gath
  type(morph_ls_nodes_t)       :: nodes, old
  type(morph_ls_nodes_count_t) :: cnt
  type(morph_status_t)         :: st
  real(R8)    :: pp(2,2), pn(2,2), px, py, v, gx, gy
  real(R8), allocatable :: y(:,:)
  integer(I4) :: ja, j, u, a, b, why
  logical     :: miss

  call build ()
  call corner ( [ 16.0_R8, 14.0_R8, 12.0_R8, 10.0_R8, 8.0_R8, 6.0_R8, 4.0_R8, 2.0_R8 ], &
                [ 1.0_R8, 2.0_R8, 4.0_R8, 6.0_R8, 8.0_R8, 10.0_R8, 12.0_R8, 14.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
  old = nodes
  allocate( y(2, nodes%nn) )
  do j = 1, nodes%nn
    px = nodes%x(1,j)
    py = nodes%x(2,j)
    miss = .false.
    if ( j > 1 .and. j < nodes%nn ) call Morph_LS_Nodes_Newton ( gath, px, py, 5, miss )
    if ( miss ) error stop 'a stencil not gathered'
    y(:,j) = [ px, py ]
  enddo
  call Morph_LS_Nodes_Step ( nodes, gath, front, tree, T, .false., cnt, st, plane_p=pp, plane_n=pn )
  if ( .not. st%ok() ) error stop 'the step refused'

  open(newunit=u, file='crest.txt', status='replace', action='write')
  write(u,'(A,2(1X,ES24.16E3),1X,I0)') 'HT', H, T, ja
  write(u,'(A,11(1X,I0))') 'COUNT', cnt%missing, cnt%capped, cnt%consumed, cnt%merged, cnt%passed, &
                           cnt%crossed, cnt%uncrossed, cnt%lost, cnt%tips, cnt%walked, cnt%stopped
  do j = 1, nodes%nn
    write(u,'(A,I0,6(1X,ES24.16E3),1X,L1)') 'NODE ', j, old%x(:,j), y(:,j), nodes%x(:,j), nodes%anchor(j)
  enddo
  write(u,'(A,2(1X,ES24.16E3))') 'KP', nodes%kp(:,ja)
  write(u,'(A,4(1X,ES24.16E3))') 'D0', nodes%d0(:,ja)
  write(u,'(A,2(1X,L1))') 'BEND', nodes%bend_on(:,ja)
  do b = 0, 176
    do a = 0, 176
      px = XC + H*(real(a, R8)/16.0_R8 - 1.5_R8)
      py = YC + H*(real(b, R8)/16.0_R8 - 9.5_R8)
      call Morph_LS_Fill_Eval ( gath, px, py, v, gx, gy, why )
      write(u,'(A,3(1X,ES24.16E3),1X,I0)') 'BIC', px, py, v, why
    enddo
  enddo
  close(u)

contains

  !> The test's corner chain: up the left edge x = XC, its nodes da(k) h below
  !> the corner, the anchor ja at the corner, along the top edge y = YC, its
  !> nodes db(k) h right of it; a plane at each end.
  subroutine corner ( da, db, nodes, pp, pn, ja )
    real(R8),               intent(in)  :: da(:), db(:)
    type(morph_ls_nodes_t), intent(out) :: nodes
    real(R8),               intent(out) :: pp(2,2), pn(2,2)
    integer(I4),            intent(out) :: ja
    real(R8)    :: x(2, size(da) + 1 + size(db))
    logical     :: anc(size(da) + 1 + size(db))
    integer(I4) :: k, n
    type(morph_status_t) :: st
    ja = size(da) + 1
    n  = ja + size(db)
    do k = 1, size(da)
      x(:,k) = [ XC, YC - da(k)*H ]
    enddo
    x(:,ja) = [ XC, YC ]
    do k = 1, size(db)
      x(:,ja+k) = [ XC + db(k)*H, YC ]
    enddo
    anc = .false.
    anc(ja) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, n + 1 ], [ .false. ], anc, H, st )
    if ( .not. st%ok() ) error stop 'the chain refused'
    pp(:,1) = x(:,1)
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    pp(:,2) = x(:,n)
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
  end subroutine corner

  !> phi after the stroke T on the whole grid, its zero level, the tree and
  !> the gather.
  subroutine build ()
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
        full(i,j) = max(yy - (YC - T), (XC + T) - xx)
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

end program wall_nodes_crest

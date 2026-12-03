!> Unit test of the wall nodes (Morph_LS_Nodes): their start, one step on a
!> front, the passing of nodes across an anchor and the union of a span of one
!> side. Expected values are written from the geometry, not from the kernels.
!>   * A straight front phi = y - 1/64 (dyadic), open chains along it between
!>     two inert planes, nodes 1/16 apart: u and r0 at the start; a step with
!>     merge off and one under the threshold moves nothing; r0 set by hand
!>     makes the contact sides' ratio cross the band: one node passes from
!>     the span after the anchor to the one before, one the other way, three
!>     in one step until the giver has one side; a giver of one side unites
!>     its span instead (both ways). Places, u, anchors, r0 and the counts
!>     against the uniform spacings of the spans after the passing.
!>     Two anchors on one chain: the second sees the span the first left.
!>     The front moved by 1/64 (every node follows, the ends slide along
!>     their planes) and by 1/32 (beyond 3 ds: the first Newton capped, the
!>     inner nodes reach the front after the spread, in order, the ends
!>     consumed).
!>   * A circle phi = r - 1/4, a closed chain of 16 nodes with anchors at
!>     positions 0 and 4: the anchor at position 0 passes a node across the
!>     chain's wrap; with 1 and 4 threads the step gives the same bits.
!>   * The refusals of the start and of the step, each with its message, the
!>     nodes and the counts untouched.
!> Tolerances: TOL = 1e-13 on the straight front, the rounding of the
!> Catmull-Rom on linear data and of the spread's divisions (a few ulps of
!> quantities near 1); TOLC = 1e-12 on u of the circle's chain, the rounding
!> of the chords of a regular polygon (u from their sums at the start).
program test_morph_ls_nodes
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  !$ use omp_lib, only: omp_set_num_threads, omp_get_max_threads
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
  real(R8),    parameter :: YL      = 1.0_R8 / 64.0_R8          ! the straight front
  real(R8),    parameter :: SP      = 1.0_R8 / 16.0_R8          ! the nodes' spacing on it
  real(R8),    parameter :: XL      = -0.5_R8                   ! the first node, on the left plane
  real(R8),    parameter :: CX = -0.140625_R8, CY = -0.140625_R8, RC = 0.25_R8
  real(R8),    parameter :: DS      = 0.3_R8 * H
  real(R8),    parameter :: TOL     = 1.0e-13_R8
  real(R8),    parameter :: TOLC    = 1.0e-12_R8
  real(R8),    parameter :: QNAN    = transfer( 9221120237041090560_I8, 0.0_R8 )
  real(R8),    parameter :: PI      = 3.14159265358979323846_R8
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]

  type(morph_ls_front_t)       :: front
  type(morph_aabb_t)           :: tree
  type(morph_ls_fill_gather_t) :: gath
  integer(I4) :: nfail
  logical     :: omp

  nfail = 0
  omp = .false.
  !$ omp = .true.
  write(*,'(A)') '== Morph wall nodes =='

  call build ( 1 )
  call start ()
  call start_refusals ()
  call quiet ()
  call pass_forward ()
  call pass_backward ()
  call pass_several ()
  call unite_after ()
  call unite_before ()
  call two_anchors ()
  call step_refusals ()
  call build ( 3 )
  call moved ()
  call build ( 4 )
  call moved_far ()
  call build ( 2 )
  call closed_wrap ()
  if ( omp ) then
    call threads ()
  else
    write(*,'(A)') '   SKIP the threads: built without OpenMP'
  endif

  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' WALL NODE CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all wall node checks PASS'

contains

  subroutine check ( cond, what )
    logical,          intent(in) :: cond
    character(len=*), intent(in) :: what
    if ( cond ) then
      write(*,'(A,A,A)') '   ', what, ': PASS'
    else
      write(*,'(A,A)') '   FAIL ', what
      nfail = nfail + 1
    endif
  end subroutine check


  logical function says ( st, phrase )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: phrase
    says = index(st%message, phrase) > 0
  end function says


  logical function bits_eq ( a, b )
    real(R8), intent(in) :: a(:), b(:)
    bits_eq = size(a) == size(b)
    if ( bits_eq ) bits_eq = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function bits_eq


  !> phi on the whole grid (kind 1: the straight front, 2: the circle, 3 and
  !> 4: the straight front moved up by 1/64 and 1/32), its
  !> zero level, the tree and the gather; every block active, one rank.
  subroutine build ( kind )
    integer(I4), intent(in) :: kind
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
        if ( kind == 1 ) then
          full(i,j) = yy - YL
        else if ( kind == 3 ) then
          full(i,j) = yy - (YL + 1.0_R8/64.0_R8)
        else if ( kind == 4 ) then
          full(i,j) = yy - (YL + 1.0_R8/32.0_R8)
        else
          full(i,j) = sqrt((xx - CX)**2 + (yy - CY)**2) - RC
        endif
      enddo
    enddo
    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NBLK(1)*NBLK(2)) ], ex, st, x0=X0 )
    if ( .not. st%ok() ) call check ( .false., 'the grid: ' // trim(st%message) )
    allocate( phi(NBN, NBN, size(grid%blk)) )
    call Morph_LS_Grid_Scatter ( grid, full, phi, st )
    if ( .not. st%ok() ) call check ( .false., 'the scatter: ' // trim(st%message) )
    call Morph_LS_Contour ( grid, ex, phi, front, st )
    if ( .not. st%ok() ) call check ( .false., 'the contour: ' // trim(st%message) )
    call Morph_AABB_Build ( tree, front, st )
    if ( .not. st%ok() ) call check ( .false., 'the tree: ' // trim(st%message) )
    call Morph_LS_Fill_Gather ( grid, ex, phi, gath, st )
    if ( .not. st%ok() ) call check ( .false., 'the gather: ' // trim(st%message) )
  end subroutine build


  !> An open chain of n sides on the straight front, 1/16 apart from XL, one
  !> anchor at position ka; the planes at its two ends.
  subroutine line ( n, ka, nodes, pp, pn )
    integer(I4),            intent(in)  :: n, ka
    type(morph_ls_nodes_t), intent(out) :: nodes
    real(R8),               intent(out) :: pp(2,2), pn(2,2)
    real(R8)    :: x(2, n+1)
    logical     :: anc(n+1)
    integer(I4) :: k
    type(morph_status_t) :: st
    do k = 0, n
      x(1,k+1) = XL + real(k, R8)*SP
      x(2,k+1) = YL
    enddo
    anc = .false.
    anc(ka+1) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, n + 2 ], [ .false. ], anc, st )
    if ( .not. st%ok() ) call check ( .false., 'a test chain: ' // trim(st%message) )
    pp(:,1) = [ XL, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    pp(:,2) = [ XL + real(n, R8)*SP, 0.0_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
  end subroutine line


  !> The places of an open chain on the straight front: the span before the
  !> anchor at position ka (length la) and after it (length lb) uniform.
  logical function places ( nodes, ka, la, lb )
    type(morph_ls_nodes_t), intent(in) :: nodes
    integer(I4),            intent(in) :: ka
    real(R8),               intent(in) :: la, lb
    integer(I4) :: k, n
    real(R8)    :: xe
    n = nodes%nn - 1
    places = .true.
    do k = 0, n
      if ( k <= ka ) then
        xe = XL + la*real(k, R8)/real(ka, R8)
      else
        xe = XL + la + lb*real(k-ka, R8)/real(n-ka, R8)
      endif
      places = places .and. abs(nodes%x(1,k+1) - xe) <= TOL .and. abs(nodes%x(2,k+1) - YL) <= TOL
    enddo
  end function places


  logical function one_anchor ( nodes, ka )
    type(morph_ls_nodes_t), intent(in) :: nodes
    integer(I4),            intent(in) :: ka
    one_anchor = count(nodes%anchor) == 1
    if ( one_anchor ) one_anchor = nodes%anchor(ka+1)
  end function one_anchor


  subroutine start ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_status_t)   :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line ( 8, 4, nodes, pp, pn )
    call check ( bits_eq(nodes%u, [ 0.0_R8, 0.25_R8, 0.5_R8, 0.75_R8, 0.0_R8, 0.25_R8, 0.5_R8, 0.75_R8, 0.0_R8 ]), &
                 'start: u is the arc over the span''s length' )
    call check ( bits_eq(nodes%r0, [ 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8 ]), &
                 'start: r0 is the side before the anchor over the side after it, 0 elsewhere' )
    call check ( all(nodes%alive) .and. .not. any(nodes%inert), 'start: every end alive, no node inert' )
    call Morph_LS_Nodes_Init ( nodes, reshape([ XL, YL, XL + SP, YL, XL + 2.0_R8*SP, YL, XL + 4.0_R8*SP, YL ], [2,4]), &
                               [ 1, 5 ], [ .false. ], [ .false., .false., .true., .false. ], st )
    call check ( st%ok() .and. nodes%r0(3) == 0.5_R8, 'start: sides 1/16 before the anchor and 1/8 after it, r0 = 1/2' )
    call Morph_LS_Nodes_Init ( nodes, reshape([ XL, YL, XL + SP, YL, XL + SP, YL, XL + 2.0_R8*SP, YL ], [2,4]), &
                               [ 1, 5 ], [ .false. ], [ .false., .true., .false., .false. ], st )
    call check ( st%ok() .and. nodes%r0(2) == 0.0_R8, 'start: a side of length zero after the anchor, r0 = 0' )
  end subroutine start


  subroutine start_refusals ()
    type(morph_ls_nodes_t) :: nodes, ref
    type(morph_status_t)   :: st
    real(R8)    :: pp(2,2), pn(2,2), x(2,5), x3(3,5)
    logical     :: anc(5)
    call line ( 4, 2, ref, pp, pn )
    x   = ref%x
    anc = ref%anchor
    x3  = 0.0_R8
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x3, [ 1, 6 ], [ .false. ], anc, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. says(st, 'wall nodes: places 3 x 5') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: places not (2, n)' )
    nodes = ref
    x(2,3) = QNAN
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 6 ], [ .false. ], anc, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'not finite') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: a place not finite' )
    x = ref%x
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 6 ], [ logical :: ], anc, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'no chain') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: no chain' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 2, 6 ], [ .false. ], anc, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'the chains start at 2') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: chains that do not cover the nodes' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 2, 6 ], [ .false., .false. ], anc, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 1 nodes') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: an open chain of one node' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 3, 6 ], [ .true., .false. ], [ .false., .false., .false., .true., .false. ], st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 2 nodes') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: a closed chain of two nodes' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 6 ], [ .false. ], [ .false., .false., .false., .false., .true. ], st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'an anchor at an open end') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: an anchor at an open end' )
  end subroutine start_refusals


  !> Merge off with r0 far from the start; merge on with R/r0 inside the band.
  subroutine quiet ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.5_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 0 .and. cnt%merged == 0 .and. one_anchor(nodes, 4) &
                 .and. places(nodes, 4, 0.25_R8, 0.25_R8) .and. nodes%r0(5) == 0.5_R8, &
                 'merge off: R/r0 = 2 passes nothing, the places stay' )
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.625_R8                              ! R/r0 = 1.6 < 1/gA = 5/3, > gB = 0.6
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 0 .and. cnt%merged == 0 .and. one_anchor(nodes, 4) &
                 .and. places(nodes, 4, 0.25_R8, 0.25_R8) .and. nodes%r0(5) == 0.625_R8, &
                 'merge on, R/r0 = 1.6 inside the band (0.6, 5/3): nothing passes, r0 kept' )
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 1.4_R8                                ! R/r0 = 0.714 > gB = 0.6, < 3/4 and 4/5
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 0 .and. one_anchor(nodes, 4) .and. nodes%r0(5) == 1.4_R8, &
                 'merge on, R/r0 = 0.714 above gB = 0.6: nothing passes backward' )
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.0_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 0 .and. one_anchor(nodes, 4) .and. abs(nodes%r0(5) - 1.0_R8) <= TOL, &
                 'a reference of 0 is set to R = 1, nothing passes' )
  end subroutine quiet


  !> 4 + 4 sides, r0 = 1/2: R/r0 = 2 > 1/gA = 5/3, one node from B to A; then
  !> 5 + 3 sides, R = 0.6, R/r0 = 1.2 < 1/gA = 1.8: stop.
  subroutine pass_forward ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.5_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 1 .and. cnt%merged == 0, 'one node passes from the span after to the one before' )
    call check ( one_anchor(nodes, 5) .and. nodes%r0(5) == 0.0_R8 .and. abs(nodes%r0(6) - 0.6_R8) <= TOL, &
                 'the anchor moves to position 5, its reference the new ratio 0.6' )
    call check ( places(nodes, 5, 0.25_R8, 0.25_R8), 'the spans respread: 5 sides of 0.05, 3 of 1/12, the anchor stays' )
    call check ( abs(nodes%u(5) - 0.8_R8) <= TOL .and. nodes%u(6) == 0.0_R8 .and. abs(nodes%u(8) - 2.0_R8/3.0_R8) <= TOL, &
                 'u resampled: the old anchor 0.8 in the span before, the new anchor 0' )
  end subroutine pass_forward


  !> 4 + 4 sides, r0 = 2: R/r0 = 0.5 < gB = 0.6, one node from A to B.
  subroutine pass_backward ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 2.0_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 1 .and. cnt%merged == 0 .and. one_anchor(nodes, 3) &
                 .and. abs(nodes%r0(4) - 5.0_R8/3.0_R8) <= TOL .and. places(nodes, 3, 0.25_R8, 0.25_R8), &
                 'one node passes from the span before to the one after: 3 sides of 1/12, 5 of 0.05' )
    call check ( nodes%u(4) == 0.0_R8 .and. abs(nodes%u(5) - 0.2_R8) <= TOL .and. abs(nodes%u(3) - 2.0_R8/3.0_R8) <= TOL, &
                 'u resampled backward: the new anchor 0, the old one 0.2 in the span after' )
  end subroutine pass_backward


  !> 4 + 4 sides, r0 = 0.1: three nodes pass in one step (R/r0 10, 6, 10/3
  !> against 1/gA 5/3, 1.8, 7/3); at 7 + 1 sides R/r0 = 10/7 < 1/gA = 16/7:
  !> neither another passing nor a union.
  subroutine pass_several ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.1_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 3 .and. cnt%merged == 0 .and. one_anchor(nodes, 7) &
                 .and. abs(nodes%r0(8) - 1.0_R8/7.0_R8) <= TOL .and. places(nodes, 7, 0.25_R8, 0.25_R8), &
                 'three nodes pass in one step, the giver keeps one side' )
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.01_R8                               ! at 7 + 1 sides R/r0 = 100/7 > 16/7
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 6 .and. cnt%merged == 0 .and. one_anchor(nodes, 7), &
                 'after passings in a step the giver of one side does not unite in that step' )
  end subroutine pass_several


  !> 4 + 4 + 4 sides, anchors at 4 and 8, r0 = 1/2 and 25/32: the first
  !> passes one node (5 + 3); the second then has 3 + 4 sides, R = 4/3,
  !> R/r0 = 1.707 < 1/gA = 16/9 (and > 5/3, its value had it kept 4 sides).
  subroutine two_anchors ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: x(2,13), pp(2,2), pn(2,2)
    logical     :: anc(13)
    integer(I4) :: k
    do k = 0, 12
      x(1,k+1) = XL + real(k, R8)*SP
      x(2,k+1) = YL
    enddo
    anc = .false.
    anc(5) = .true.
    anc(9) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 14 ], [ .false. ], anc, st )
    pp(:,1) = [ XL, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    pp(:,2) = [ XL + 12.0_R8*SP, 0.0_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    nodes%r0(5) = 0.5_R8
    nodes%r0(9) = 0.78125_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 1 .and. count(nodes%anchor) == 2 .and. nodes%anchor(6) .and. nodes%anchor(9) &
                 .and. nodes%r0(9) == 0.78125_R8, 'two anchors: the second sees the 3 sides the first left, no passing' )
  end subroutine two_anchors


  !> The front moved up by 1/64 < 3 ds: every node on it, the ends slid along
  !> their planes and alive, nothing capped.
  subroutine moved ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: k
    logical     :: ok
    call line ( 8, 4, nodes, pp, pn )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    ok = st%ok() .and. cnt%capped == 0 .and. cnt%consumed == 0 .and. cnt%missing == 0 .and. all(nodes%alive)
    do k = 0, 8
      ok = ok .and. abs(nodes%x(1,k+1) - (XL + real(k, R8)*SP)) <= TOL .and. abs(nodes%x(2,k+1) - (YL + 1.0_R8/64.0_R8)) <= TOL
    enddo
    call check ( ok, 'front moved by 1/64: every node on it, the ends slid along their planes' )
  end subroutine moved


  !> The front moved up by 1/32 > 3 ds = 0.9/32: the first Newton capped at
  !> 3 ds (the anchor stays there), the inner nodes spread along the capped
  !> polyline and then on the front, in order, the ends consumed (|phi|
  !> above 1e-3 h after the slide capped at 3 ds).
  subroutine moved_far ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: k
    logical     :: ok
    call line ( 8, 4, nodes, pp, pn )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%capped == 7 .and. cnt%consumed == 2 .and. cnt%missing == 0 &
                 .and. .not. any(nodes%alive), 'front moved by 1/32: 7 nodes capped, both ends consumed' )
    ok = abs(nodes%x(2,5) - (YL + 3.0_R8*DS)) <= TOL .and. nodes%x(1,5) == XL + 4.0_R8*SP &
         .and. nodes%x(2,1) == YL .and. nodes%x(2,9) == YL
    do k = 1, 7
      ok = ok .and. nodes%x(1,k+1) > nodes%x(1,k)
      if ( k /= 4 ) ok = ok .and. abs(nodes%x(2,k+1) - (YL + 1.0_R8/32.0_R8)) <= TOL
    enddo
    call check ( ok, 'front moved by 1/32: the anchor capped, the inner nodes on the front in order, the ends in place' )
  end subroutine moved_far


  !> 4 + 1 sides, r0 = 1/4: R/r0 = 4 > 1/gA = 5/2 with a giver of one side:
  !> the anchor goes, u keeps the places.
  subroutine unite_after ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line ( 5, 4, nodes, pp, pn )
    nodes%r0(5) = 0.25_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. .not. any(nodes%anchor) &
                 .and. nodes%r0(5) == 0.0_R8, 'a giver of one side after the anchor: the anchor goes' )
    call check ( abs(nodes%u(2) - 0.2_R8) <= TOL .and. abs(nodes%u(4) - 0.6_R8) <= TOL .and. abs(nodes%u(5) - 0.8_R8) <= TOL, &
                 'the union keeps the places: u = k/5' )
  end subroutine unite_after


  !> 1 + 4 sides, r0 = 4: R/r0 = 1/4 < gB = 2/5 with a giver of one side.
  subroutine unite_before ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line ( 5, 1, nodes, pp, pn )
    nodes%r0(2) = 4.0_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. .not. any(nodes%anchor) &
                 .and. abs(nodes%u(2) - 0.2_R8) <= TOL .and. abs(nodes%u(3) - 0.4_R8) <= TOL &
                 .and. abs(nodes%u(5) - 0.8_R8) <= TOL, 'a giver of one side before the anchor: the anchor goes, u = k/5' )
  end subroutine unite_before


  subroutine step_refusals ()
    type(morph_ls_nodes_t) :: nodes, ref, none
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    type(morph_ls_front_t) :: empty, small
    type(morph_aabb_t)     :: notree, smalltree
    real(R8) :: pp(2,2), pn(2,2), bad(2,2)
    call line ( 8, 4, ref, pp, pn )
    cnt%passed = 7
    nodes = none
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_SHAPE .and. says(st, 'not initialised') .and. cnt%passed == 7, &
                 'step refused: nodes not started' )
    nodes = ref
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp )
    call check ( st%code == MORPH_ERR_SHAPE .and. says(st, 'go together') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: plane points without normals' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn(:,1:1) )
    call check ( st%code == MORPH_ERR_SHAPE .and. says(st, 'wall nodes: plane points 2 x 2') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: plane points and normals of different sizes' )
    bad = pp
    bad(1,2) = QNAN
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=bad, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'not finite') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: a plane point not finite' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, 0.0_R8, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: ds = 0' )
    call Morph_LS_Nodes_Step ( nodes, gath, empty, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'the front is empty') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: an empty front' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, notree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'the tree is not built') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: no tree' )
    call Morph_LS_Front_Init ( reshape([ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 1.0_R8, 1.0_R8 ], [2,3]), &
                               reshape([ 1, 2, 2, 3 ], [2,2]), small, st )
    call Morph_AABB_Build ( smalltree, small, st )
    call Morph_LS_Nodes_Step ( nodes, gath, front, smalltree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'not of this front') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: a tree of another front' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, casing=empty, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'the casing is empty') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: an empty casing' )
    bad = pn
    bad(:,2) = 0.0_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=bad )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'plane 2 has a normal of length zero') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: a normal of length zero' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'needs the casing or a plane') .and. bits_eq(nodes%u, ref%u) &
                 .and. cnt%passed == 7, 'step refused: an open chain without bodies, the counts untouched' )
  end subroutine step_refusals


  !> 16 nodes on the circle, anchors at positions 0 and 4 (spans of 4 and 12
  !> sides), r0 at position 0 set to 1/2: R ~ 1, R/r0 ~ 2 > 1/gA = 13/9 at the
  !> anchor that closes the chain: the node at position 1 becomes the anchor.
  subroutine closed_ring ( nodes )
    type(morph_ls_nodes_t), intent(out) :: nodes
    real(R8)    :: x(2,16)
    logical     :: anc(16)
    integer(I4) :: k
    type(morph_status_t) :: st
    do k = 0, 15
      x(1,k+1) = CX + RC*cos(2.0_R8*PI*real(k, R8)/16.0_R8)
      x(2,k+1) = CY + RC*sin(2.0_R8*PI*real(k, R8)/16.0_R8)
    enddo
    anc = .false.
    anc(1) = .true.
    anc(5) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 17 ], [ .true. ], anc, st )
    if ( .not. st%ok() ) call check ( .false., 'the ring: ' // trim(st%message) )
    nodes%r0(1) = 0.5_R8
  end subroutine closed_ring


  subroutine closed_wrap ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: ue(16)
    integer(I4) :: k
    call closed_ring ( nodes )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st )
    call check ( st%ok() .and. cnt%passed == 1 .and. cnt%merged == 0, 'closed chain: one node passes across the wrap' )
    call check ( count(nodes%anchor) == 2 .and. nodes%anchor(2) .and. nodes%anchor(5) .and. nodes%r0(1) == 0.0_R8 &
                 .and. nodes%r0(2) > 0.0_R8, 'closed chain: the anchor moves from position 0 to 1, its reference with it' )
    ue = 0.0_R8
    ue(3) = 1.0_R8/3.0_R8
    ue(4) = 2.0_R8/3.0_R8
    do k = 1, 11
      ue(5+k) = real(k, R8)/13.0_R8
    enddo
    ue(1) = 12.0_R8/13.0_R8
    call check ( all(abs(nodes%u - ue) <= TOLC), 'closed chain: u resampled, 3 sides and 13 sides' )
  end subroutine closed_wrap


  subroutine threads ()
    type(morph_ls_nodes_t) :: n1, n4
    type(morph_ls_nodes_count_t) :: c1, c4
    type(morph_status_t) :: st
    integer :: nt
    nt = 1
    !$ nt = omp_get_max_threads()
    call closed_ring ( n1 )
    call closed_ring ( n4 )
    !$ call omp_set_num_threads ( 1 )
    call Morph_LS_Nodes_Step ( n1, gath, front, tree, DS, .true., c1, st )
    !$ call omp_set_num_threads ( 4 )
    call Morph_LS_Nodes_Step ( n4, gath, front, tree, DS, .true., c4, st )
    !$ call omp_set_num_threads ( nt )
    call check ( bits_eq(reshape(n1%x, [32]), reshape(n4%x, [32])) .and. bits_eq(n1%u, n4%u) .and. bits_eq(n1%r0, n4%r0) &
                 .and. all(n1%anchor .eqv. n4%anchor) .and. c1%passed == c4%passed, &
                 'the step gives the same bits with 1 and 4 threads' )
  end subroutine threads

end program test_morph_ls_nodes

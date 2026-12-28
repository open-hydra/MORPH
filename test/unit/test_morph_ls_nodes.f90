!> Unit test of the wall nodes (Morph_LS_Nodes): their start, one step on a
!> front, the passing of nodes across an anchor and the union of a span of one
!> side. Expected values are written from the geometry, not from the kernels,
!> except where the rule leaves a place to Newton or to the spread: there
!> from those public kernels (named below).
!>   * A straight front phi = y - 1/64 (dyadic), open chains along it between
!>     two inert planes, nodes 1/16 apart: u and r0 at the start; a step with
!>     merge off and one under the threshold moves nothing; r0 set by hand
!>     makes the contact sides' ratio cross the band: one node passes from
!>     the span after the anchor to the one before, one the other way, three
!>     in one step until the giver has one side; a giver of one side unites
!>     its span instead (both ways). Places, u, anchors, r0 and the counts
!>     against the uniform spacings of the spans after the passing.
!>     Two anchors on one chain: the second sees the span the first left.
!>     Held nodes (hold): a held anchor neither passes nor unites where it
!>     would without hold (the bits and counts of the step with merge off; a
!>     reference of 0 kept); of two anchors that both pass without hold, no
!>     node crosses the held one and the other passes as without hold. A held
!>     node that is not an anchor: the passing that would go three nodes far
!>     stops on it after one and after two, both ways (the bits of the step
!>     whose reference passes one and two), and not again in the next step; one
!>     that no passing reaches changes no bit. A union whose giver ends on a
!>     held anchor, on a chain with sides of 1, 1/8 and 3 spacings: the last
!>     node passes too, u and places by hand, both ways, and the held anchor
!>     takes its reference anew; without hold, the same bits. Two anchors that
!>     reach one held node from its two sides: one stays there, the other
!>     unites with it.
!>     A union whose giver ends at an open end of its chain: five chains laid
!>     on one another, with sides of 1/8, 1 and 3 spacings. The end alive,
!>     the first of its chain or the last: the last node passes too; dead
!>     (set by hand, the chain's other end alive): the node keeps its place;
!>     two sides in all: the node goes halfway. A union between two anchors,
!>     an end of the chain dead away from the side that vanished: the last
!>     node passes too, and the anchor left takes its reference anew.
!>     The front moved by 1/64 (every node follows, the ends slide along
!>     their planes) and by 1/32 (beyond 3 ds: the first Newton capped, the
!>     anchor lost and taken to the front, the inner nodes on the front
!>     after the spread, in order, the ends on their inert planes left where
!>     they are, alive; a union beside such an end: the last node passes
!>     too).
!>     The crests (rule 8) there: d0 = (1, 0) and no bend at the start; the
!>     windows (one or two nodes) give lines along d0, det = 0: no crossing
!>     (uncrossed), kp = K; every window empty when every node is capped. A
!>     passing and the unions carry d0, the bends and kp (markers set by hand,
!>     their lines beyond every window): the new anchor takes the old one's
!>     d0, kp and bends (on, convex or not, place, normal), the old one keeps none; a
!>     union gives an anchor left the removed one's bend where it has none and
!>     leaves its own where it has one, the anchor across the span of one side
!>     takes the removed one's d0 and bend of that side over its own, the
!>     chain's first and last node take none. Two anchors 6h apart: every
!>     node between them within 3h of the other one, the windows empty,
!>     nothing counted. An inert anchor (set by hand): no crest, nothing
!>     counted, its place and kp kept.
!>   * Chains at the start only, the solid on their right: a concave and a
!>     convex bend (V, n), a turn next to a side of length zero (no bend), a
!>     chain that turns back (n the arriving direction, not convex), an anchor
!>     and its neighbour at one place (d0 none), a side turning by 0.4 degrees
!>     at each node (no bend; d0 the principal direction of the anchor and
!>     the 8 nodes within an arc of 8h, against atan2 of their sums), places
!>     1e160 apart whose squares overflow (d0 none on both sides, not NaN).
!>   * phi = (y - YC + t)(x - XC - t), bilinear (the bicubic exact): a convex
!>     corner of the solid moved along its bisector by t = 5h/8, a chain up its
!>     left edge to the anchor at the corner and along its top edge, planes at
!>     its ends. The anchor at the crossing of the edges (crossed); kp the
!>     Newton from the old corner on the saddle, each step halving the way:
!>     (XC + 31t/32, YC - 31t/32); the node 1h right of the corner, which the
!>     Newton (the public kernel) puts on the vertical line, and the others
!>     within 3h on their edges by the foot. kp set 4h down the vertical line:
!>     the crossing beyond the gate, uncrossed, the anchor at K. A first side
!>     beyond 8h (d0 at the start takes the first neighbour, 9h away): an
!>     empty window, nothing counted. At rest (t = 0, the bicubic and Newton
!>     exact): one node in a window and d0 set along (1, 2) give the line
!>     through it along d0, the anchor at (XC + 2.5h, YC); d0 zero, no line
!>     (uncrossed); d0 opposite to the window's principal direction (0, 1) is
!>     turned, d0 = (0, -1); d0 set along (1, 2) with a window 4h long: the
!>     least-squares line taken, d0 then (1, 0). A third plane across the
!>     bisector through (XC + h/2, YC - h/2) cuts the crossing: the node h/4
!>     along the top edge, spread nearer the anchor than its foot, keeps no
!>     foot (Newton, then the cut; expected from the public kernels of the
!>     spread and of Newton, the cut by hand). A third plane through the
!>     moved corner across the bisector: kp = K cut onto it. Moved by 3h/4:
!>     the anchor's Newton capped at 3 ds, still crossed. At the start: turns
!>     of 0.4 and 0.5 degrees about the threshold of 0.45; d0 along (-1, 1),
!>     where both candidates are as long.
!>   * The line y = YC turning at the anchor by the slope 1/128 (0.4476
!>     degrees: nearly parallel, refused), 1/126 (0.4547: crossed) and
!>     7.8541835e-3 (0.4500023 degrees, |det| between sin 0.45 degrees and
!>     0.45 degrees in radians: crossed).
!>   * A pillar 5h wide, phi = (y - YC)(x - XC)(x - XC - 5h), at rest, a chain
!>     up its left edge, along its top and down its right edge: the bend at
!>     its convex corner 5h after the anchor; the window after the anchor ends
!>     3h before the bend's line, so it is empty though a node 3.5h from K
!>     lies before the line. Anchors at both corners, kp set 2h down their
!>     edges: windows too short for least squares, lines along d0, both
!>     crossed; a node within 3h of both crossings goes onto the nearer
!>     anchor's line.
!>   * The corner at rest, its top edge turning by the slope 1/144 (0.398
!>     degrees: no bend) 4.5h from the anchor, the window after it spanning
!>     the turn: the anchor crossed; the nodes from 7.5h on (beyond 3h, the
!>     bicubic's stencil past the turn) by Newton exactly on the edge.
!>   * A step at rest, the corner's top 2.5h long to a concave bend, then a
!>     face rising by 1 in 10: the anchor crossed at the corner, the node up
!>     the face past the bend's line, within 3h, kept by Newton.
!>   * A circle phi = r - 1/4, a closed chain of 16 nodes with anchors at
!>     positions 0 and 4: the anchor at position 0 passes a node across the
!>     chain's wrap; the bits of its places, u and r0 after the step are
!>     printed (their 64-bit words folded), so the 1- and 8-thread outputs, which
!>     the suite compares byte for byte, compare them. Both anchors crossed
!>     (windows of one node: every vertex turns by 22.5 degrees, a bend at the
!>     first neighbour), d0 carried across the wrap. The anchor at position
!>     0 held: no passing across the wrap (the bits of merge off); the node
!>     after it held, and the last of the chain: a passing across the wrap
!>     stops there (the bits of a reference that passes one). A union across
!>     the wrap beside a held anchor: the last node passes too; beside free
!>     anchors at its list's first node and at its last, too (a closed chain
!>     has no end that could be finished).
!>   * Half a tooth beside a symmetry plane, burnt at a uniform rate in 16
!>     steps: its flat top 97h/64 wide, its flank's normal (4/5, 3/5), phi
!>     the larger of the distances from the two lines plus the stroke, the
!>     plane h/4 past a grid line, the bodies the plane and a base. The top's
!>     last node passes to the flank at step 9, as the edge nears the plane:
!>     from there the chain stays in order, no node inert (one left beside
!>     the plane would land on it on the gas side and fold the chain), the
!>     side beside the plane as long as the next.
!>   * The refusals of the start and of the step, each with its message, the
!>     nodes and the counts untouched (h not finite and positive; a gather of
!>     another spacing; one hold flag too many or too few; hold at an open
!>     end: the first node, the last, both ends of a chain after a closed one
!>     whose own first and last nodes are held).
!> Tolerances: TOL = 1e-13 on the straight front, the rounding of the
!> Catmull-Rom on linear data and of the spread's divisions (a few ulps of
!> quantities near 1), and on the corner, the rounding of the bicubic of a
!> bilinear phi, of Newton's divisions and of the lines' sums and crossing;
!> TOLC = 1e-12 on u of the circle's chain, the rounding of the chords of a
!> regular polygon (u from their sums at the start); TOLX = 1e-5 on its
!> places off the circle: the Catmull-Rom error of r - 1/4 at the nodes,
!> through Newton and the crossing of the anchors' neighbours' lines (the
!> rule's Python emulation computes at most 9.33e-6, 5.62e-6 at the
!> anchors); the two nodes on their sides' lines (the feet) lie 1.36e-3
!> inside the circle (the emulation), checked between 1e-3 and 2e-3.
program test_morph_ls_nodes
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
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
  real(R8),    parameter :: PINF    = transfer( 9218868437227405312_I8, 0.0_R8 )
  real(R8),    parameter :: XC = -0.2421875_R8, YC = 0.1171875_R8   ! the corner, off the grid lines
  real(R8),    parameter :: TC      = 5.0_R8 / 256.0_R8                ! its stroke, 5h/8
  real(R8),    parameter :: TC9     = 3.0_R8 / 128.0_R8                ! a stroke of 3h/4: the anchor capped
  real(R8),    parameter :: SL7 = 1.0_R8/128.0_R8, SL8 = 1.0_R8/126.0_R8  ! slopes turning by 0.4476 and 0.4547 degrees
  real(R8),    parameter :: SL9     = 7.8541835e-3_R8                  ! turning by 0.4500023 degrees
  real(R8),    parameter :: WP      = 5.0_R8 / 32.0_R8                 ! a pillar's width, 5h
  real(R8),    parameter :: SK      = 1.0_R8 / 144.0_R8                ! a top edge turning by 0.398 degrees
  real(R8),    parameter :: XK      = -0.10156250_R8                   ! there, XC + 4.5h
  real(R8),    parameter :: WS      = 5.0_R8 / 64.0_R8                 ! a step's top, 2.5h
  real(R8),    parameter :: XT = -0.4921875_R8, YT = 0.234375_R8       ! half a tooth: its plane, 8.25h from X0, and its top
  real(R8),    parameter :: WT      = 97.0_R8 / 2048.0_R8              ! its top's width, 97h/64
  real(R8),    parameter :: TOLX    = 1.0e-5_R8
  real(R8),    parameter :: PI      = 3.14159265358979323846_R8
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]

  type(morph_ls_front_t)       :: front
  type(morph_aabb_t)           :: tree
  type(morph_ls_fill_gather_t) :: gath
  integer(I4) :: nfail

  nfail = 0
  write(*,'(A)') '== Morph wall nodes =='

  call build ( 1 )
  call start ()
  call start_crest ()
  call start_refusals ()
  call quiet ()
  call pass_forward ()
  call pass_backward ()
  call pass_several ()
  call unite_after ()
  call unite_before ()
  call unite_carry_after ()
  call unite_carry_before ()
  call two_anchors ()
  call two_anchors_near ()
  call hold_pass ()
  call hold_unite ()
  call hold_beside ()
  call hold_reach ()
  call hold_last ()
  call hold_meet ()
  call unite_end ()
  call unite_between ()
  call crest_inert ()
  call step_refusals ()
  call build ( 3 )
  call moved ()
  call build ( 4 )
  call moved_far ()
  call unite_far ()
  call build ( 5 )
  call crest_corner ()
  call crest_kpcut ()
  call crest_gate ()
  call crest_empty ()
  call build ( 9 )
  call crest_capped ()
  call build ( 6 )
  call crest_short ()
  call crest_noline ()
  call crest_turned ()
  call crest_guard ()
  call build ( 7 )
  call crest_parallel ( 7 )
  call build ( 8 )
  call crest_parallel ( 8 )
  call build ( 10 )
  call crest_parallel ( 10 )
  call build ( 11 )
  call crest_pillar ()
  call crest_tie ()
  call build ( 12 )
  call crest_kink ()
  call build ( 13 )
  call crest_step ()
  call build ( 2 )
  call closed_wrap ()
  call hold_wrap ()
  call unite_ring ()
  call tooth ()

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


  !> Two sets of wall nodes equal bit for bit, every component.
  logical function same_nodes ( a, b )
    type(morph_ls_nodes_t), intent(in) :: a, b
    same_nodes = a%nn == b%nn .and. a%nch == b%nch .and. bits_eq([ a%h ], [ b%h ])
    if ( .not. same_nodes ) return
    same_nodes = bits_eq(reshape(a%x, [2*a%nn]), reshape(b%x, [2*b%nn])) .and. all(a%first == b%first) &
                 .and. all(a%closed .eqv. b%closed) .and. all(a%anchor .eqv. b%anchor) &
                 .and. all(a%inert .eqv. b%inert) .and. bits_eq(a%u, b%u) .and. bits_eq(a%r0, b%r0) &
                 .and. all(a%alive .eqv. b%alive) .and. bits_eq(reshape(a%d0, [4*a%nn]), reshape(b%d0, [4*b%nn])) &
                 .and. bits_eq(reshape(a%kp, [2*a%nn]), reshape(b%kp, [2*b%nn])) &
                 .and. all(a%bend_on .eqv. b%bend_on) .and. all(a%bend_cvx .eqv. b%bend_cvx) &
                 .and. bits_eq(reshape(a%bend_x, [4*a%nn]), reshape(b%bend_x, [4*b%nn])) &
                 .and. bits_eq(reshape(a%bend_n, [4*a%nn]), reshape(b%bend_n, [4*b%nn]))
  end function same_nodes


  logical function same_counts ( a, b )
    type(morph_ls_nodes_count_t), intent(in) :: a, b
    same_counts = a%missing == b%missing .and. a%capped == b%capped .and. a%consumed == b%consumed &
                  .and. a%merged == b%merged .and. a%passed == b%passed .and. a%crossed == b%crossed &
                  .and. a%uncrossed == b%uncrossed .and. a%lost == b%lost .and. a%tips == b%tips &
                  .and. a%walked == b%walked .and. a%stopped == b%stopped
  end function same_counts


  !> phi on the whole grid (kind 1: the straight front, 2: the circle, 3 and
  !> 4: the straight front moved up by 1/64 and 1/32, 5, 6 and 9: the product
  !> of the corner's edges moved by TC, at rest and moved by TC9, 7, 8 and 10:
  !> the line y = YC turning at x = XC by the slope SL7, SL8 and SL9, 11: the
  !> pillar of width WP, the product of its three edges, 12: the corner's top
  !> edge turning by the slope SK at XK, 13: a step, the corner's top WS long,
  !> then a face rising to the right by 1 in 10, the product of the three, 14:
  !> half a tooth after the stroke t), its zero level, the tree and the gather;
  !> every block active, one rank.
  subroutine build ( kind, t )
    integer(I4), intent(in)           :: kind
    real(R8),    intent(in), optional :: t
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
        else if ( kind == 5 ) then
          full(i,j) = (yy - (YC - TC))*(xx - (XC + TC))
        else if ( kind == 6 ) then
          full(i,j) = (yy - YC)*(xx - XC)
        else if ( kind == 9 ) then
          full(i,j) = (yy - (YC - TC9))*(xx - (XC + TC9))
        else if ( kind == 7 ) then
          full(i,j) = (yy - YC) - SL7*max(xx - XC, 0.0_R8)
        else if ( kind == 8 ) then
          full(i,j) = (yy - YC) - SL8*max(xx - XC, 0.0_R8)
        else if ( kind == 10 ) then
          full(i,j) = (yy - YC) - SL9*max(xx - XC, 0.0_R8)
        else if ( kind == 11 ) then
          full(i,j) = (yy - YC)*(xx - XC)*(xx - (XC + WP))
        else if ( kind == 12 ) then
          full(i,j) = (yy - YC - SK*max(xx - XK, 0.0_R8))*(xx - XC)
        else if ( kind == 13 ) then
          full(i,j) = (yy - YC)*(xx - XC)*((xx - (XC + WS)) - 0.1_R8*(yy - YC))
        else if ( kind == 14 ) then
          full(i,j) = max(yy - YT, 0.8_R8*(abs(xx - XT) - WT) + 0.6_R8*(yy - YT)) + t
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
    call line_at ( n, [ ka ], nodes, pp, pn )
  end subroutine line


  !> line with anchors at the positions ka.
  subroutine line_at ( n, ka, nodes, pp, pn )
    integer(I4),            intent(in)  :: n, ka(:)
    type(morph_ls_nodes_t), intent(out) :: nodes
    real(R8),               intent(out) :: pp(2,2), pn(2,2)
    integer(I4) :: k
    call chain_at ( [ (real(k, R8), k = 0, n) ], ka, nodes, pp, pn )
  end subroutine line_at


  !> line_at with the nodes at the distances s from XL, in units of 1/16.
  subroutine chain_at ( s, ka, nodes, pp, pn )
    real(R8),               intent(in)  :: s(0:)
    integer(I4),            intent(in)  :: ka(:)
    type(morph_ls_nodes_t), intent(out) :: nodes
    real(R8),               intent(out) :: pp(2,2), pn(2,2)
    real(R8)    :: x(2, size(s))
    logical     :: anc(size(s))
    integer(I4) :: k, n
    type(morph_status_t) :: st
    n = size(s) - 1
    do k = 0, n
      x(1,k+1) = XL + s(k)*SP
      x(2,k+1) = YL
    enddo
    anc = .false.
    anc(ka+1) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, n + 2 ], [ .false. ], anc, H, st )
    if ( .not. st%ok() ) call check ( .false., 'a test chain: ' // trim(st%message) )
    pp(:,1) = [ XL, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    pp(:,2) = [ XL + s(n)*SP, 0.0_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
  end subroutine chain_at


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


  !> Nodes never started: intent(out) deallocates their components.
  subroutine blank ( nodes )
    type(morph_ls_nodes_t), intent(out) :: nodes
    nodes%nn = 0
  end subroutine blank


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
                               [ 1, 5 ], [ .false. ], [ .false., .false., .true., .false. ], H, st )
    call check ( st%ok() .and. nodes%r0(3) == 0.5_R8, 'start: sides 1/16 before the anchor and 1/8 after it, r0 = 1/2' )
    call Morph_LS_Nodes_Init ( nodes, reshape([ XL, YL, XL + SP, YL, XL + SP, YL, XL + 2.0_R8*SP, YL ], [2,4]), &
                               [ 1, 5 ], [ .false. ], [ .false., .true., .false., .false. ], H, st )
    call check ( st%ok() .and. nodes%r0(2) == 0.0_R8, 'start: a side of length zero after the anchor, r0 = 0' )
  end subroutine start


  !> Rule 8 at the start, no step: d0 and the bends from the places.
  subroutine start_crest ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_status_t)   :: st
    real(R8)    :: pp(2,2), pn(2,2), x9(2,9), x6(2,6), x5(2,5), x4(2,4), r2, x13(2,13), x3(2,3)
    real(R8)    :: th, cx, cy, sxx, sxy, syy
    logical     :: anc13(13)
    integer(I4) :: k
    call line ( 8, 4, nodes, pp, pn )
    call check ( bits_eq(nodes%d0(:,5), [ 1.0_R8, 0.0_R8, 1.0_R8, 0.0_R8 ]) .and. .not. any(nodes%bend_on) &
                 .and. all(nodes%d0(:,[ 1, 2, 3, 4, 6, 7, 8, 9 ]) == 0.0_R8) &
                 .and. bits_eq(reshape(nodes%kp, [ 18 ]), reshape(nodes%x, [ 18 ])), &
                 'start: a straight chain, d0 = (1, 0) on both sides of the anchor, no bend, kp = x' )
    ! down, along, the anchor, along, down: the solid on the right is concave before the anchor, convex after it
    x9 = reshape([ -4.0_R8*H, 4.0_R8*H, -4.0_R8*H, 2.0_R8*H, -4.0_R8*H, 0.0_R8, -2.0_R8*H, 0.0_R8, 0.0_R8, 0.0_R8, &
                   2.0_R8*H, 0.0_R8, 4.0_R8*H, 0.0_R8, 4.0_R8*H, -2.0_R8*H, 4.0_R8*H, -4.0_R8*H ], [ 2, 9 ])
    call Morph_LS_Nodes_Init ( nodes, x9, [ 1, 10 ], [ .false. ], &
                               [ .false., .false., .false., .false., .true., .false., .false., .false., .false. ], H, st )
    r2 = 1.0_R8/sqrt(2.0_R8)
    call check ( st%ok() .and. all(nodes%bend_on(:,5)) .and. .not. nodes%bend_cvx(1,5) .and. nodes%bend_cvx(2,5) &
                 .and. bits_eq(nodes%bend_x(:,1,5), [ -4.0_R8*H, 0.0_R8 ]) &
                 .and. bits_eq(nodes%bend_n(:,1,5), [ -1.0_R8, 0.0_R8 ]) &
                 .and. bits_eq(nodes%bend_x(:,2,5), [ 4.0_R8*H, 0.0_R8 ]) &
                 .and. all(abs(nodes%bend_n(:,2,5) - [ r2, -r2 ]) <= TOL), &
                 'start: a concave bend before the anchor (n the arriving direction), a convex one after it (n the bisector)' )
    call check ( bits_eq(nodes%d0(:,5), [ 1.0_R8, 0.0_R8, 1.0_R8, 0.0_R8 ]), &
                 'start: d0 from the anchor to the bend, both included: (1, 0) on both sides' )
    ! a turn of 90 degrees at the two ends of a side of length zero
    x6 = reshape([ -2.0_R8*H, 0.0_R8, 0.0_R8, 0.0_R8, 2.0_R8*H, 0.0_R8, 2.0_R8*H, 0.0_R8, 2.0_R8*H, -2.0_R8*H, &
                   2.0_R8*H, -4.0_R8*H ], [ 2, 6 ])
    call Morph_LS_Nodes_Init ( nodes, x6, [ 1, 7 ], [ .false. ], [ .false., .true., .false., .false., .false., .false. ], H, st )
    call check ( st%ok() .and. .not. any(nodes%bend_on), 'start: a turn at the ends of a side of length zero is no bend' )
    ! the chain turns back after the anchor
    x5 = reshape([ -2.0_R8*H, 0.0_R8, 0.0_R8, 0.0_R8, 2.0_R8*H, 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, -2.0_R8*H ], [ 2, 5 ])
    call Morph_LS_Nodes_Init ( nodes, x5, [ 1, 6 ], [ .false. ], [ .false., .true., .false., .false., .false. ], H, st )
    call check ( st%ok() .and. nodes%bend_on(2,2) .and. .not. nodes%bend_cvx(2,2) .and. .not. nodes%bend_on(1,2) &
                 .and. bits_eq(nodes%bend_x(:,2,2), [ 2.0_R8*H, 0.0_R8 ]) &
                 .and. bits_eq(nodes%bend_n(:,2,2), [ 1.0_R8, 0.0_R8 ]), &
                 'start: a chain that turns back, a bend with n the arriving direction, not convex' )
    ! the anchor and its neighbour after it at one place, the next node 10h away
    x4 = reshape([ -2.0_R8*H, 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 10.0_R8*H, 0.0_R8 ], [ 2, 4 ])
    call Morph_LS_Nodes_Init ( nodes, x4, [ 1, 5 ], [ .false. ], [ .false., .true., .false., .false. ], H, st )
    call check ( st%ok() .and. bits_eq(nodes%d0(:,2), [ 1.0_R8, 0.0_R8, 0.0_R8, 0.0_R8 ]), &
                 'start: the anchor and its neighbour at one place, the next node beyond 8h: d0 none after the anchor' )
    ! turns of 0.4 degrees before the anchor and 0.5 after it, about the threshold of 0.45
    x5 = reshape([ -2.0_R8*H - 2.0_R8*H*cos(0.4_R8*PI/180.0_R8), -2.0_R8*H*sin(0.4_R8*PI/180.0_R8), -2.0_R8*H, 0.0_R8, &
                   0.0_R8, 0.0_R8, 2.0_R8*H, 0.0_R8, 2.0_R8*H + 2.0_R8*H*cos(0.5_R8*PI/180.0_R8), &
                   2.0_R8*H*sin(0.5_R8*PI/180.0_R8) ], [ 2, 5 ])
    call Morph_LS_Nodes_Init ( nodes, x5, [ 1, 6 ], [ .false. ], [ .false., .false., .true., .false., .false. ], H, st )
    call check ( st%ok() .and. .not. nodes%bend_on(1,3) .and. nodes%bend_on(2,3) &
                 .and. bits_eq(nodes%bend_x(:,2,3), [ 2.0_R8*H, 0.0_R8 ]), &
                 'start: a turn of 0.4 degrees is no bend, one of 0.5 degrees is' )
    ! along (-1, 1): the two candidates of the principal direction as long, the first, (sxy, lam - sxx), taken
    x5(:,1:3) = reshape([ 2.0_R8*H, -2.0_R8*H, 0.0_R8, 0.0_R8, -2.0_R8*H, 2.0_R8*H ], [ 2, 3 ])
    call Morph_LS_Nodes_Init ( nodes, x5(:,1:3), [ 1, 4 ], [ .false. ], [ .false., .true., .false. ], H, st )
    call check ( st%ok() .and. all(abs(nodes%d0(:,2) - [ -r2, r2, -r2, r2 ]) <= TOL), &
                 'start: d0 along (-1, 1) where both candidates are as long: (-1, 1)/sqrt(2), the first' )
    ! sides of 0.9h after the anchor, turning by 0.4 degrees at each node: no bend; the arc reaches 7.2h at the 8th
    ! node, 8.1h at the 9th: d0 after it the principal direction of the anchor and 8 nodes, here 0.5 atan2(2 sxy,
    ! sxx - syy) about their mean
    x13(:,1) = [ -0.9_R8*H, 0.0_R8 ]
    x13(:,2) = [ 0.0_R8, 0.0_R8 ]
    do k = 3, 13
      th = real(k - 3, R8)*0.4_R8*PI/180.0_R8
      x13(:,k) = x13(:,k-1) + 0.9_R8*H*[ cos(th), sin(th) ]
    enddo
    anc13 = .false.
    anc13(2) = .true.
    call Morph_LS_Nodes_Init ( nodes, x13, [ 1, 14 ], [ .false. ], anc13, H, st )
    cx  = sum(x13(1,2:10))/9.0_R8
    cy  = sum(x13(2,2:10))/9.0_R8
    sxx = sum((x13(1,2:10) - cx)**2)
    syy = sum((x13(2,2:10) - cy)**2)
    sxy = sum((x13(1,2:10) - cx)*(x13(2,2:10) - cy))
    th  = 0.5_R8*atan2(2.0_R8*sxy, sxx - syy)
    call check ( st%ok() .and. .not. any(nodes%bend_on) .and. abs(nodes%d0(3,2)*sin(th) - nodes%d0(4,2)*cos(th)) <= TOL &
                 .and. abs(nodes%d0(3,2)**2 + nodes%d0(4,2)**2 - 1.0_R8) <= TOL, &
                 'start: a side turning by 0.4 degrees at each node: no bend, d0 the principal direction of the ' // &
                 'anchor and the 8 nodes within an arc of 8h' )
    ! places 1e160 apart: the squares of the principal direction overflow
    x3 = reshape([ -1.0e160_R8, 0.0_R8, 0.0_R8, 0.0_R8, 1.0e160_R8, 0.0_R8 ], [ 2, 3 ])
    call Morph_LS_Nodes_Init ( nodes, x3, [ 1, 4 ], [ .false. ], [ .false., .true., .false. ], H, st )
    call check ( st%ok() .and. all(nodes%d0(:,2) == 0.0_R8), &
                 'start: places 1e160 apart, the squares overflow: d0 none on both sides, not NaN' )
  end subroutine start_crest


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
    call Morph_LS_Nodes_Init ( nodes, x3, [ 1, 6 ], [ .false. ], anc, H, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. says(st, 'wall nodes: places 3 x 5') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: places not (2, n)' )
    nodes = ref
    x(2,3) = QNAN
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 6 ], [ .false. ], anc, H, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'not finite') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: a place not finite' )
    x = ref%x
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 6 ], [ logical :: ], anc, H, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'no chain') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: no chain' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 2, 6 ], [ .false. ], anc, H, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'the chains start at 2') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: chains that do not cover the nodes' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 2, 6 ], [ .false., .false. ], anc, H, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 1 nodes') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: an open chain of one node' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 3, 6 ], [ .true., .false. ], [ .false., .false., .false., .true., .false. ], H, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 2 nodes') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: a closed chain of two nodes' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 6 ], [ .false. ], [ .false., .false., .false., .false., .true. ], H, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'an anchor at an open end') .and. bits_eq(nodes%u, ref%u), &
                 'start refused: an anchor at an open end' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 6 ], [ .false. ], anc, 0.0_R8, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'the spacing h') .and. bits_eq(nodes%u, ref%u) &
                 .and. nodes%h == H, 'start refused: h = 0' )
    nodes = ref
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 6 ], [ .false. ], anc, PINF, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'the spacing h') .and. bits_eq(nodes%u, ref%u) &
                 .and. nodes%h == H, 'start refused: h infinite' )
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
    nodes%bend_on(1,5)  = .true.                        ! a marker: its line beyond every window
    nodes%bend_cvx(1,5) = .true.
    nodes%bend_x(:,1,5) = [ XL - 1.0_R8, YL ]
    nodes%bend_n(:,1,5) = [ -1.0_R8, 0.0_R8 ]
    nodes%bend_on(2,5)  = .true.                        ! and one after it, not convex
    nodes%bend_x(:,2,5) = [ XL + 2.0_R8, YL ]
    nodes%bend_n(:,2,5) = [ 1.0_R8, 0.0_R8 ]
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 1 .and. cnt%merged == 0, 'one node passes from the span after to the one before' )
    call check ( bits_eq(nodes%d0(:,6), [ 1.0_R8, 0.0_R8, 1.0_R8, 0.0_R8 ]) .and. all(nodes%d0(:,5) == 0.0_R8) &
                 .and. bits_eq(nodes%kp(:,6), nodes%x(:,6)) .and. nodes%bend_on(1,6) .and. nodes%bend_cvx(1,6) &
                 .and. bits_eq(nodes%bend_x(:,1,6), [ XL - 1.0_R8, YL ]) .and. bits_eq(nodes%bend_n(:,1,6), [ -1.0_R8, 0.0_R8 ]) &
                 .and. nodes%bend_on(2,6) .and. .not. nodes%bend_cvx(2,6) &
                 .and. bits_eq(nodes%bend_x(:,2,6), [ XL + 2.0_R8, YL ]) .and. bits_eq(nodes%bend_n(:,2,6), [ 1.0_R8, 0.0_R8 ]) &
                 .and. .not. any(nodes%bend_on(:,5)) .and. .not. any(nodes%bend_cvx(:,5)) &
                 .and. all(nodes%bend_x(:,:,5) == 0.0_R8) .and. all(nodes%bend_n(:,:,5) == 0.0_R8), &
                 'the new anchor takes d0, kp (its K, its place) and the two bends (convex or not, place, normal), the old ' // &
                 'one keeps none' )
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
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 14 ], [ .false. ], anc, H, st )
    pp(:,1) = [ XL, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    pp(:,2) = [ XL + 12.0_R8*SP, 0.0_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    nodes%r0(5) = 0.5_R8
    nodes%r0(9) = 0.78125_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 1 .and. count(nodes%anchor) == 2 .and. nodes%anchor(6) .and. nodes%anchor(9) &
                 .and. nodes%r0(9) == 0.78125_R8, 'two anchors: the second sees the 3 sides the first left, no passing' )
    call check ( cnt%crossed == 0 .and. cnt%uncrossed == 2, &
                 'two anchors: windows of one or two nodes, the nodes near the other anchor left out, det = 0: uncrossed' )
  end subroutine two_anchors


  !> 12 sides, anchors at positions 4 and 7, 6h apart, merge off: the two
  !> nodes between them are 2h from one anchor and 4h from the other, so
  !> each window there is empty: nothing counted.
  subroutine two_anchors_near ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line_at ( 12, [ 4, 7 ], nodes, pp, pn )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 0 .and. cnt%uncrossed == 0, &
                 'two anchors 6h apart: every node between them within 3h of the other one, the windows there empty: ' // &
                 'nothing counted' )
  end subroutine two_anchors_near


  !> pass_forward's chain (4 + 4 sides, r0 = 1/2: one node passes) with its
  !> anchor held: no passing, the bits and counts of the step with merge off.
  subroutine hold_pass ()
    type(morph_ls_nodes_t) :: nodes, ref
    type(morph_ls_nodes_count_t) :: cnt, cref
    type(morph_status_t) :: st, sref
    real(R8) :: pp(2,2), pn(2,2)
    logical  :: hold(9)
    call line ( 8, 4, ref, pp, pn )
    ref%r0(5) = 0.5_R8
    nodes = ref
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .false., cref, sref, plane_p=pp, plane_n=pn )
    hold = .false.
    hold(5) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%passed == 0 .and. cnt%merged == 0 .and. one_anchor(nodes, 4) &
                 .and. nodes%r0(5) == 0.5_R8, 'a held anchor: no passing where it passes without hold, its r0 kept' )
    call check ( sref%ok() .and. same_nodes(nodes, ref) .and. same_counts(cnt, cref), &
                 'a held anchor: the bits and counts of the step with merge off' )
  end subroutine hold_pass


  !> unite_after's chain (4 + 1 sides, r0 = 1/4: a giver of one side, the
  !> anchor goes) with its anchor held: no union, the bits and counts of the
  !> step with merge off.
  subroutine hold_unite ()
    type(morph_ls_nodes_t) :: nodes, ref
    type(morph_ls_nodes_count_t) :: cnt, cref
    type(morph_status_t) :: st, sref
    real(R8) :: pp(2,2), pn(2,2)
    logical  :: hold(6)
    call line ( 5, 4, ref, pp, pn )
    ref%r0(5) = 0.25_R8
    nodes = ref
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .false., cref, sref, plane_p=pp, plane_n=pn )
    hold = .false.
    hold(5) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%merged == 0 .and. cnt%passed == 0 .and. one_anchor(nodes, 4) &
                 .and. nodes%r0(5) == 0.25_R8, 'a held anchor: no union where the giver has one side' )
    call check ( sref%ok() .and. same_nodes(nodes, ref) .and. same_counts(cnt, cref), &
                 'a held anchor at a union: the bits and counts of the step with merge off' )
  end subroutine hold_unite


  !> 4 + 4 + 4 sides, anchors at positions 4 and 8, both r0 = 1/2. Without
  !> hold each passes one node forward: the first R/r0 = 2 > 1/gA = 5/3;
  !> the second then sees 3 and 4 sides, R/r0 = 8/3 > 16/9. The second held:
  !> the first passes alone; the first held: the second sees 4 and 4 sides,
  !> R/r0 = 2 > 5/3, and passes alone.
  subroutine hold_beside ()
    type(morph_ls_nodes_t) :: start, nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    logical  :: hold(13)
    call line_at ( 12, [ 4, 8 ], start, pp, pn )
    start%r0(5) = 0.5_R8
    start%r0(9) = 0.5_R8
    nodes = start
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%passed == 2 .and. count(nodes%anchor) == 2 .and. nodes%anchor(6) &
                 .and. nodes%anchor(10), 'two anchors without hold: each passes one node forward' )
    hold = .false.
    hold(9) = .true.
    nodes = start
    cnt = morph_ls_nodes_count_t()               ! the counts add up across steps
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%passed == 1 .and. count(nodes%anchor) == 2 .and. nodes%anchor(6) &
                 .and. nodes%anchor(9) .and. nodes%r0(9) == 0.5_R8, &
                 'the second anchor held: the first passes as without hold, the second stays where it is' )
    hold = .false.
    hold(5) = .true.
    nodes = start
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%passed == 1 .and. count(nodes%anchor) == 2 .and. nodes%anchor(5) &
                 .and. nodes%anchor(10) .and. nodes%r0(5) == 0.5_R8, &
                 'the first anchor held: it stays where it is, the second passes one node forward' )
  end subroutine hold_beside


  !> 4 + 4 sides with a held node that is not an anchor. Where three nodes
  !> would pass (r0 = 0.1 as in pass_several; r0 = 10 backward: R/r0 0.1,
  !> 1/6, 0.3 against gB 3/5, 5/9, 3/7, then 0.7 > 7/16) the passing stops on
  !> it, after one node or two: the bits and counts of the step without hold
  !> whose r0 passes as many (1/2 and 1/5 forward; 2 and 5 backward). Held
  !> nodes no passing reaches (positions 1 and 7, one node passes): the step
  !> without hold. The next step: the anchor stays, r0 = 0.01 passes nothing.
  !> A held anchor with r0 = 0 keeps it (quiet's, without hold, takes R).
  subroutine hold_reach ()
    integer(I4),       parameter :: KH(4) = [ 5, 6, 3, 2 ]
    integer(I4),       parameter :: NP(4) = [ 1, 2, 1, 2 ]
    real(R8),          parameter :: RH(4) = [ 0.1_R8, 0.1_R8, 10.0_R8, 10.0_R8 ]
    real(R8),          parameter :: RF(4) = [ 0.5_R8, 0.2_R8, 2.0_R8, 5.0_R8 ]
    character(len=30), parameter :: AT(4) = [ character(len=30) :: 'one node forward', 'two nodes forward', &
                                              'one node backward', 'two nodes backward' ]
    type(morph_ls_nodes_t) :: nodes, ref
    type(morph_ls_nodes_count_t) :: cnt, cref
    type(morph_status_t) :: st, sref
    real(R8)    :: pp(2,2), pn(2,2)
    logical     :: hold(9)
    integer(I4) :: q
    do q = 1, 4
      call line ( 8, 4, ref, pp, pn )
      nodes = ref
      ref%r0(5)   = RF(q)
      nodes%r0(5) = RH(q)
      cref = morph_ls_nodes_count_t()
      cnt  = morph_ls_nodes_count_t()
      call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .true., cref, sref, plane_p=pp, plane_n=pn )
      hold = .false.
      hold(KH(q)+1) = .true.
      call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
      call check ( st%ok() .and. sref%ok() .and. cnt%passed == NP(q) .and. one_anchor(nodes, KH(q)) &
                   .and. same_nodes(nodes, ref) .and. same_counts(cnt, cref), &
                   'a held node that is not an anchor: the passing stops on it, ' // trim(AT(q)) )
    enddo
    call line ( 8, 4, ref, pp, pn )
    ref%r0(5) = 0.5_R8
    nodes = ref
    cref  = morph_ls_nodes_count_t()
    cnt   = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .true., cref, sref, plane_p=pp, plane_n=pn )
    hold = .false.
    hold([ 2, 8 ]) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. sref%ok() .and. cnt%passed == 1 .and. same_nodes(nodes, ref) .and. same_counts(cnt, cref), &
                 'held nodes that no passing reaches: the bits and counts of the step without hold' )
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.1_R8
    hold = .false.
    hold(6) = .true.
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    nodes%r0(6) = 0.01_R8
    ref  = nodes
    cref = cnt
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .false., cref, sref, plane_p=pp, plane_n=pn )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. sref%ok() .and. cnt%passed == 1 .and. one_anchor(nodes, 5) &
                 .and. same_nodes(nodes, ref) .and. same_counts(cnt, cref), &
                 'the step after: the anchor stays on the held node it reached (the bits of merge off)' )
    call line ( 8, 4, nodes, pp, pn )
    nodes%r0(5) = 0.0_R8
    hold = .false.
    hold(5) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. one_anchor(nodes, 4) .and. nodes%r0(5) == 0.0_R8, 'a held anchor keeps a reference of 0' )
  end subroutine hold_reach


  !> A union whose giver ends on a held anchor. Nodes at 0, 1, 2, 3, 3 + 1/8,
  !> 4 + 1/8, 7 + 1/8 spacings, anchors at positions 3 (held) and 4, r0 = 1 at
  !> 4: R = 1/8 < gB = 1/3, a giver of one side. The anchor at 4 goes and its
  !> node passes too: u of the span after it, 1/4, taken on three sides is 1/6
  !> and 1/2, of a length of 4 + 1/8 from the held node, whose reference is
  !> taken anew (r0 = 0). The mirror chain, anchors at 2 (goes: R = 8 > 1/gA
  !> = 3) and 3 (held): 1/2 and 5/6 of the length from the first node. Without
  !> hold: the bits and counts of the step with hold. With hold at the other
  !> end of the span that receives (an anchor at 6): those of the step
  !> without.
  subroutine hold_last ()
    type(morph_ls_nodes_t) :: start, nodes, ref, held
    type(morph_ls_nodes_count_t) :: cnt, cref, cheld
    type(morph_status_t) :: st, sref
    real(R8) :: pp(2,2), pn(2,2)
    logical  :: hold(7), hold8(8)
    call chain_at ( [ 0.0_R8, 1.0_R8, 2.0_R8, 3.0_R8, 3.125_R8, 4.125_R8, 7.125_R8 ], [ 3, 4 ], start, pp, pn )
    start%r0(5) = 1.0_R8
    nodes = start
    hold = .false.
    hold(4) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. one_anchor(nodes, 3) &
                 .and. start%r0(4) /= 0.0_R8 .and. nodes%r0(4) == 0.0_R8 .and. nodes%r0(5) == 0.0_R8, &
                 'a union beside a held anchor: the other anchor goes, the held one stays, its reference anew' )
    call check ( all(abs(nodes%u(5:6) - [ 1.0_R8/6.0_R8, 0.5_R8 ]) <= TOL) &
                 .and. all(abs(nodes%x(1,5:6) - (XL + SP*(3.0_R8 + 4.125_R8*[ 1.0_R8/6.0_R8, 0.5_R8 ]))) <= TOL) &
                 .and. all(abs(nodes%x(2,:) - YL) <= TOL) &
                 .and. all(abs(nodes%x(1,[ 1, 2, 3, 4, 7 ]) - start%x(1,[ 1, 2, 3, 4, 7 ])) <= TOL), &
                 'a union beside a held anchor: the last node passes too, the span after it on one side more' )
    held  = nodes
    cheld = cnt
    nodes = start
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. one_anchor(nodes, 3) &
                 .and. same_nodes(nodes, held) .and. same_counts(cnt, cheld), &
                 'the same union without hold: the bits and counts of the step with hold' )
    call chain_at ( [ 0.0_R8, 3.0_R8, 4.0_R8, 4.125_R8, 5.125_R8, 6.125_R8, 7.125_R8 ], [ 2, 3 ], start, pp, pn )
    start%r0(3) = 1.0_R8
    nodes = start
    hold = .false.
    hold(4) = .true.
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. one_anchor(nodes, 3) &
                 .and. all(abs(nodes%u(2:3) - [ 0.5_R8, 5.0_R8/6.0_R8 ]) <= TOL) &
                 .and. all(abs(nodes%x(1,2:3) - (XL + SP*4.125_R8*[ 0.5_R8, 5.0_R8/6.0_R8 ])) <= TOL) &
                 .and. all(abs(nodes%x(1,[ 1, 4, 5, 6, 7 ]) - start%x(1,[ 1, 4, 5, 6, 7 ])) <= TOL), &
                 'a union beside a held anchor, the giver after the one that goes: the last node passes too' )
    call chain_at ( [ 0.0_R8, 1.0_R8, 2.0_R8, 3.0_R8, 3.125_R8, 4.125_R8, 7.125_R8, 7.5_R8 ], [ 3, 4, 6 ], ref, pp, pn )
    ref%r0(5) = 1.0_R8
    nodes = ref
    cnt   = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .true., cref, sref, plane_p=pp, plane_n=pn )
    hold8 = .false.
    hold8(7) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold8 )
    call check ( st%ok() .and. sref%ok() .and. cnt%merged == 1 .and. same_nodes(nodes, ref) .and. same_counts(cnt, cref), &
                 'a union with the other end of the receiving span held: the bits and counts of the step without hold' )
  end subroutine hold_last


  !> 10 sides, anchors at positions 3 (r0 = 0.1) and 7 (r0 = 10), the node at
  !> 5 held. The first passes two nodes and stops on it; the second then has 2
  !> and 3 sides, R/r0 = 0.2 < gB = 3/8, passes one and has one side left
  !> (R/r0 = 8/15 > gB = 2/5). The next step, its r0 set to 20: R/r0 = 4/15, it
  !> unites with the held one: 5 sides of 3/5 spacing and 5 of 7/5.
  subroutine hold_meet ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    logical  :: hold(11)
    call line_at ( 10, [ 3, 7 ], nodes, pp, pn )
    nodes%r0(4) = 0.1_R8
    nodes%r0(8) = 10.0_R8
    hold = .false.
    hold(6) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%passed == 3 .and. cnt%merged == 0 .and. count(nodes%anchor) == 2 &
                 .and. nodes%anchor(6) .and. nodes%anchor(7) .and. abs(nodes%r0(6) - 0.3_R8) <= TOL &
                 .and. abs(nodes%r0(7) - 16.0_R8/3.0_R8) <= TOL, &
                 'two anchors about a held node: the first stops on it, the second stops one side before it' )
    nodes%r0(7) = 20.0_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold )
    call check ( st%ok() .and. cnt%passed == 3 .and. cnt%merged == 1 .and. one_anchor(nodes, 5) &
                 .and. places(nodes, 5, 3.0_R8*SP, 7.0_R8*SP), &
                 'two anchors about a held node, the next step: the second unites with the first, the sides after it even' )
  end subroutine hold_meet


  !> 8 sides, the anchor at position 4 inert (set by hand), kp set to a
  !> marker: no Newton, no crest, kp kept.
  subroutine crest_inert ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2), x5(2)
    call line ( 8, 4, nodes, pp, pn )
    x5 = nodes%x(:,5)
    nodes%inert(5) = .true.
    nodes%kp(:,5)  = [ XL + 0.25_R8, YL + 0.5_R8 ]
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 0 .and. cnt%uncrossed == 0 .and. bits_eq(nodes%x(:,5), x5) &
                 .and. bits_eq(nodes%kp(:,5), [ XL + 0.25_R8, YL + 0.5_R8 ]), &
                 'an inert anchor: no crest, nothing counted, its place and kp kept' )
  end subroutine crest_inert


  !> Unions whose giver ends at an open end. Five chains laid on one another
  !> on the straight front, between the same two planes. In units of 1/16 from
  !> the left one: nodes at 0, 1/8, 9/8, 33/8, the anchor at position 1, r0 =
  !> 1: R = 1/8 < gB = 1/3, a giver of one side at the chain's first end; the
  !> mirror, 0, 3, 4, 33/8, the anchor at position 2: R = 8 > 1/gA = 3, the
  !> giver at the last end. That end alive, the other one dead: the last node
  !> passes too, the receiving span's u, 1/4 (the mirror: 3/4), taken on three
  !> sides: 1/6 and 1/2 (1/2 and 5/6). That end dead, the other one alive:
  !> every node keeps its place. The shortest chain, 0, 4, 33/8, R = 32 > 1/gA
  !> = 4: the node halfway.
  subroutine unite_end ()
    real(R8),    parameter :: S(19) = [ 0.0_R8, 0.125_R8, 1.125_R8, 4.125_R8, 0.0_R8, 0.125_R8, 1.125_R8, 4.125_R8, &
                                        0.0_R8, 3.0_R8, 4.0_R8, 4.125_R8, 0.0_R8, 3.0_R8, 4.0_R8, 4.125_R8, &
                                        0.0_R8, 4.0_R8, 4.125_R8 ]
    integer(I4), parameter :: JA(5) = [ 2, 6, 11, 15, 18 ]
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: x(2,19), pp(2,2), pn(2,2)
    logical     :: anc(19)
    x(1,:) = XL + S*SP
    x(2,:) = YL
    anc = .false.
    anc(JA) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 5, 9, 13, 17, 20 ], [ .false., .false., .false., .false., .false. ], anc, H, st )
    if ( .not. st%ok() ) call check ( .false., 'five chains: ' // trim(st%message) )
    nodes%r0(JA) = 1.0_R8
    nodes%alive(:,1) = [ .false., .true. ]            ! at its first end, dead
    nodes%alive(:,2) = [ .true., .false. ]            ! at its first end, alive
    nodes%alive(:,3) = [ .true., .false. ]            ! at its last end, dead
    nodes%alive(:,4) = [ .false., .true. ]            ! at its last end, alive
    pp(:,1) = [ XL, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    pp(:,2) = [ XL + 4.125_R8*SP, 0.0_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 5 .and. cnt%passed == 0 .and. .not. any(nodes%anchor) &
                 .and. all(abs(nodes%x(2,:) - YL) <= TOL) .and. all(abs(nodes%x(1,[ 1, 4, 5, 8, 9, 12, 13, 16, 17, 19 ]) &
                 - (XL + SP*S([ 1, 4, 5, 8, 9, 12, 13, 16, 17, 19 ]))) <= TOL), &
                 'unions beside the open ends of five chains: every anchor goes, the ends stay' )
    call check ( at_u(nodes, [ 6, 7 ], [ 1.0_R8/6.0_R8, 0.5_R8 ]), &
                 'a union beside the chain''s first end, alive: the last node passes too' )
    call check ( at_u(nodes, [ 14, 15 ], [ 0.5_R8, 5.0_R8/6.0_R8 ]), &
                 'a union beside the chain''s last end, alive: the last node passes too' )
    call check ( at_u(nodes, [ 2, 3 ], [ 1.0_R8/33.0_R8, 3.0_R8/11.0_R8 ]), &
                 'a union beside the chain''s first end, dead: every node keeps its place' )
    call check ( at_u(nodes, [ 10, 11 ], [ 8.0_R8/11.0_R8, 32.0_R8/33.0_R8 ]), &
                 'a union beside the chain''s last end, dead: every node keeps its place' )
    call check ( at_u(nodes, [ 18 ], [ 0.5_R8 ]), 'a union in a chain of two sides, its ends alive: the node goes halfway' )
  end subroutine unite_end


  !> Unions away from the chain's ends. Nodes at 0, 1, 4, 5 in units of 1/16
  !> from XL, anchors at positions 1 and 2, the side between them the giver.
  !> The second anchor goes (r0 = 24, R/r0 = 1/8 < gB = 1/4), the chain's
  !> first end dead; then, on a new chain, the first one (r0 = 1/24, R/r0 = 8
  !> > 1/gA = 4), the last end dead. No end is beside the side that vanished:
  !> the last node passes too, halfway by arc between the anchor left and the
  !> chain's other end (3 and 2), and the anchor left takes its reference
  !> anew.
  subroutine unite_between ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call chain_at ( [ 0.0_R8, 1.0_R8, 4.0_R8, 5.0_R8 ], [ 1, 2 ], nodes, pp, pn )
    nodes%r0(2:3) = [ 1.0_R8/3.0_R8, 24.0_R8 ]
    nodes%alive(1,1) = .false.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. one_anchor(nodes, 1) .and. nodes%r0(2) == 0.0_R8 &
                 .and. abs(nodes%u(3) - 0.5_R8) <= TOL .and. abs(nodes%x(1,3) - (XL + 3.0_R8*SP)) <= TOL, &
                 'a union between two anchors, the chain''s first end dead: the last node passes too' )
    call chain_at ( [ 0.0_R8, 1.0_R8, 4.0_R8, 5.0_R8 ], [ 1, 2 ], nodes, pp, pn )
    nodes%r0(2:3) = [ 1.0_R8/24.0_R8, 3.0_R8 ]
    nodes%alive(2,1) = .false.
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. one_anchor(nodes, 2) .and. nodes%r0(3) == 0.0_R8 &
                 .and. abs(nodes%u(2) - 0.5_R8) <= TOL .and. abs(nodes%x(1,2) - (XL + 2.0_R8*SP)) <= TOL, &
                 'a union between two anchors, the chain''s last end dead: the last node passes too' )
  end subroutine unite_between


  !> The nodes j of unite_end's chains, after a union, have the arc
  !> coordinates u and lie there, on a length of 33/8 spacings from XL.
  logical function at_u ( nodes, j, u )
    type(morph_ls_nodes_t), intent(in) :: nodes
    integer(I4),            intent(in) :: j(:)
    real(R8),               intent(in) :: u(:)
    at_u = all(abs(nodes%u(j) - u) <= TOL) .and. all(abs(nodes%x(1,j) - (XL + 4.125_R8*SP*u)) <= TOL)
  end function at_u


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
    call check ( cnt%crossed == 0 .and. cnt%uncrossed == 1 .and. bits_eq(nodes%d0(:,5), [ 1.0_R8, 0.0_R8, 1.0_R8, 0.0_R8 ]) &
                 .and. bits_eq(nodes%kp(:,5), nodes%x(:,5)), &
                 'front moved by 1/64: windows of 2 nodes, lines along d0 = (1, 0), det = 0: uncrossed, d0 kept, kp = K' )
  end subroutine moved


  !> The front moved up by 1/32 > 3 ds = 0.9/32: the first Newton capped at
  !> 3 ds. The anchor, capped, is lost and goes to the tip of the front
  !> between its neighbours: on the straight front, the point above it. The
  !> inner nodes spread along the polyline and then go on the front, in
  !> order. The ends, on inert planes, do not reach the front within 3 ds:
  !> they stay where they are, alive.
  subroutine moved_far ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: k
    logical     :: ok
    call line ( 8, 4, nodes, pp, pn )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%capped == 7 .and. cnt%consumed == 0 .and. cnt%missing == 0 .and. cnt%lost == 1 &
                 .and. cnt%tips == 1 .and. cnt%walked == 0 .and. all(nodes%alive) .and. one_anchor(nodes, 4), &
                 'front moved by 1/32: 7 nodes capped, the anchor lost and taken to the front, both ends alive' )
    ok = abs(nodes%x(1,5) - (XL + 4.0_R8*SP)) <= TOL .and. nodes%x(1,1) == XL .and. nodes%x(1,9) == XL + 8.0_R8*SP &
         .and. nodes%x(2,1) == YL .and. nodes%x(2,9) == YL
    do k = 1, 7
      ok = ok .and. nodes%x(1,k+1) > nodes%x(1,k) .and. abs(nodes%x(2,k+1) - (YL + 1.0_R8/32.0_R8)) <= TOL
    enddo
    ok = ok .and. nodes%x(1,9) > nodes%x(1,8)
    call check ( ok, 'front moved by 1/32: the anchor and the inner nodes on the front in order, the ends in place' )
    call check ( cnt%crossed == 0 .and. cnt%uncrossed == 0 .and. bits_eq(nodes%kp(:,5), nodes%x(:,5)), &
                 'front moved by 1/32: no node on the level, the windows empty, nothing counted, kp = K' )
  end subroutine moved_far


  !> On moved_far's front, two of unite_end's chains: the anchor beside the
  !> first end (r0 = 4) and beside the last (r0 = 1/4). The ends, on inert
  !> planes, do not reach the front within 3 ds: they stay at their places,
  !> alive. Each anchor, capped, is lost and taken to the front, and then
  !> goes (merged), its side toward the end the giver; that end is alive, so
  !> the last node passes too: the receiving span's u, 1/4 (the mirror:
  !> 3/4), taken on three sides is 1/6 and 1/2 (1/2 and 5/6). The inner
  !> nodes end on the front, in order, the second chain the mirror image of
  !> the first.
  subroutine unite_far ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: x(2,8), pp(2,2), pn(2,2)
    logical  :: ok
    x(1,:) = XL + SP*[ 0.0_R8, 0.125_R8, 1.125_R8, 4.125_R8, 0.0_R8, 3.0_R8, 4.0_R8, 4.125_R8 ]
    x(2,:) = YL
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 5, 9 ], [ .false., .false. ], &
                               [ .false., .true., .false., .false., .false., .false., .true., .false. ], H, st )
    if ( .not. st%ok() ) call check ( .false., 'two chains: ' // trim(st%message) )
    nodes%r0([ 2, 7 ]) = [ 4.0_R8, 0.25_R8 ]
    pp(:,1) = [ XL, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    pp(:,2) = [ XL + 4.125_R8*SP, 0.0_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%capped == 4 .and. cnt%consumed == 0 .and. cnt%lost == 2 .and. cnt%tips == 2 &
                 .and. cnt%merged == 2 .and. cnt%passed == 0 .and. all(nodes%alive) .and. .not. any(nodes%anchor) &
                 .and. all(abs(nodes%u([ 2, 3, 6, 7 ]) - [ 1.0_R8/6.0_R8, 0.5_R8, 0.5_R8, 5.0_R8/6.0_R8 ]) <= TOL), &
                 'a union beside an end the front left behind, the first and the last: alive, the last node passes too' )
    ok = all(nodes%x(:,[ 1, 4, 5, 8 ]) == x(:,[ 1, 4, 5, 8 ])) &
         .and. all(abs(nodes%x(2,[ 2, 3, 6, 7 ]) - (YL + 1.0_R8/32.0_R8)) <= TOL) &
         .and. nodes%x(1,2) > nodes%x(1,1) .and. nodes%x(1,3) > nodes%x(1,2) .and. nodes%x(1,4) > nodes%x(1,3) &
         .and. all(abs((nodes%x(1,[ 7, 6 ]) - XL) + (nodes%x(1,[ 2, 3 ]) - XL) - 4.125_R8*SP) <= TOL)
    call check ( ok, 'the same unions: the ends in place, the inner nodes on the front in order, the two chains mirrored' )
  end subroutine unite_far


  !> An open chain round the corner (XC, YC) of builds 5 and 6: up the left
  !> edge x = XC from the bottom plane, its nodes da(k) h below the corner (da
  !> decreasing, the first the end), the anchor ja at the corner, along the
  !> top edge y = YC to the right plane, its nodes db(k) h right of the
  !> corner (the last the end). The solid {x > XC + t, y < YC - t} on its right.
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
      x(1,k) = XC
      x(2,k) = YC - da(k)*H
    enddo
    x(:,ja) = [ XC, YC ]
    do k = 1, size(db)
      x(1,ja+k) = XC + db(k)*H
      x(2,ja+k) = YC
    enddo
    anc = .false.
    anc(ja) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, n + 1 ], [ .false. ], anc, H, st )
    if ( .not. st%ok() ) call check ( .false., 'a corner chain: ' // trim(st%message) )
    pp(:,1) = x(:,1)
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    pp(:,2) = x(:,n)
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
  end subroutine corner


  !> The corner moved by TC (build 5), nodes 2h apart, the first one right of
  !> the corner 1h from it.
  subroutine crest_corner ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2), px, py
    integer(I4) :: ja, k
    logical     :: ok, miss
    call corner ( [ 16.0_R8, 14.0_R8, 12.0_R8, 10.0_R8, 8.0_R8, 6.0_R8, 4.0_R8, 2.0_R8 ], &
                  [ 1.0_R8, 2.0_R8, 4.0_R8, 6.0_R8, 8.0_R8, 10.0_R8, 12.0_R8, 14.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
    px = nodes%x(1,ja+1)
    py = nodes%x(2,ja+1)
    call Morph_LS_Nodes_Newton ( gath, px, py, 5, miss )
    call check ( .not. miss .and. abs(px - (XC + TC)) <= TOL .and. py > YC - TC + 0.25_R8*H, &
                 'corner moved by 5h/8: Newton puts the node 1h right of the corner on the vertical line, above it' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 1 .and. cnt%uncrossed == 0 .and. cnt%capped == 0 .and. cnt%missing == 0 &
                 .and. cnt%consumed == 0, 'corner moved by 5h/8: the anchor crossed; nothing capped, missing or consumed' )
    call check ( abs(nodes%x(1,ja) - (XC + TC)) <= TOL .and. abs(nodes%x(2,ja) - (YC - TC)) <= TOL, &
                 'corner: the anchor at the crossing of the edges, (XC + t, YC - t)' )
    call check ( abs(nodes%kp(1,ja) - (XC + (31.0_R8/32.0_R8)*TC)) <= TOL &
                 .and. abs(nodes%kp(2,ja) - (YC - (31.0_R8/32.0_R8)*TC)) <= TOL, &
                 'corner: kp = K, Newton from the old corner on the saddle, 31/32 of the way' )
    ok = .true.
    do k = 1, ja - 1
      ok = ok .and. abs(nodes%x(1,k) - (XC + TC)) <= TOL .and. nodes%x(2,k) < nodes%x(2,k+1)
    enddo
    do k = ja + 1, nodes%nn
      ok = ok .and. abs(nodes%x(2,k) - (YC - TC)) <= TOL .and. nodes%x(1,k) > nodes%x(1,k-1)
    enddo
    call check ( ok, 'corner: every node on its edge, in order; the node Newton put on the vertical line by the foot' )
  end subroutine crest_corner


  !> As crest_corner with a third plane through the moved corner, normal
  !> (1, -1): K, 31/32 of the way along the bisector, lies beyond it; kp is K
  !> cut onto it, the corner; the anchor crossed there.
  subroutine crest_kpcut ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2), p3(2,3), n3(2,3)
    integer(I4) :: ja
    call corner ( [ 16.0_R8, 14.0_R8, 12.0_R8, 10.0_R8, 8.0_R8, 6.0_R8, 4.0_R8, 2.0_R8 ], &
                  [ 1.0_R8, 2.0_R8, 4.0_R8, 6.0_R8, 8.0_R8, 10.0_R8, 12.0_R8, 14.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
    p3(:,1:2) = pp
    n3(:,1:2) = pn
    p3(:,3)   = [ XC + TC, YC - TC ]
    n3(:,3)   = [ 1.0_R8, -1.0_R8 ]
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=p3, plane_n=n3 )
    call check ( st%ok() .and. cnt%crossed == 1 .and. abs(nodes%kp(1,ja) - (XC + TC)) <= TOL &
                 .and. abs(nodes%kp(2,ja) - (YC - TC)) <= TOL .and. abs(nodes%x(1,ja) - (XC + TC)) <= TOL &
                 .and. abs(nodes%x(2,ja) - (YC - TC)) <= TOL, &
                 'corner, a plane through it across the bisector: kp = K cut onto the plane, the corner; the anchor crossed' )
  end subroutine crest_kpcut


  !> kp set 4h down the vertical line from the moved corner (phi = 0 there):
  !> the edges cross 4h from K, beyond the gate of 3h.
  subroutine crest_gate ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: ja
    call corner ( [ 16.0_R8, 14.0_R8, 12.0_R8, 10.0_R8, 8.0_R8, 6.0_R8, 4.0_R8, 2.0_R8 ], &
                  [ 1.0_R8, 2.0_R8, 4.0_R8, 6.0_R8, 8.0_R8, 10.0_R8, 12.0_R8, 14.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
    nodes%kp(:,ja) = [ XC + TC, YC - TC - 4.0_R8*H ]
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 0 .and. cnt%uncrossed == 1 &
                 .and. abs(nodes%x(1,ja) - (XC + TC)) <= TOL .and. abs(nodes%x(2,ja) - (YC - TC - 4.0_R8*H)) <= TOL &
                 .and. bits_eq(nodes%kp(:,ja), nodes%x(:,ja)), &
                 'corner, kp 4h down the edge: the crossing beyond the gate of 3h, uncrossed, the anchor at K' )
  end subroutine crest_gate


  !> The first side after the anchor 9h long: its node ends beyond 8h from K.
  subroutine crest_empty ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: ja
    call corner ( [ 16.0_R8, 14.0_R8, 12.0_R8, 10.0_R8, 8.0_R8, 6.0_R8, 4.0_R8, 2.0_R8 ], &
                  [ 9.0_R8, 11.0_R8, 13.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
    call check ( bits_eq(nodes%d0(3:4,ja), [ 1.0_R8, 0.0_R8 ]), 'start: d0 takes the first neighbour, 9h away' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 0 .and. cnt%uncrossed == 0 &
                 .and. abs(nodes%x(1,ja) - (XC + (31.0_R8/32.0_R8)*TC)) <= TOL &
                 .and. abs(nodes%x(2,ja) - (YC - (31.0_R8/32.0_R8)*TC)) <= TOL .and. bits_eq(nodes%kp(:,ja), nodes%x(:,ja)), &
                 'corner, the first side after the anchor 9h long: its window empty, nothing counted, the anchor at K' )
  end subroutine crest_empty


  !> The corner moved by TC9 = 3h/4 (build 9): Newton from the old corner
  !> would go 31/32 of the way, 1.03h > 3 ds = 0.9h along the bisector: the
  !> anchor alone capped, K 0.9h down the bisector; still crossed, at the
  !> corner.
  subroutine crest_capped ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2), r2
    integer(I4) :: ja
    call corner ( [ 16.0_R8, 14.0_R8, 12.0_R8, 10.0_R8, 8.0_R8, 6.0_R8, 4.0_R8, 2.0_R8 ], &
                  [ 1.0_R8, 2.0_R8, 4.0_R8, 6.0_R8, 8.0_R8, 10.0_R8, 12.0_R8, 14.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    r2 = 1.0_R8/sqrt(2.0_R8)
    call check ( st%ok() .and. cnt%capped == 1 .and. cnt%crossed == 1 .and. cnt%uncrossed == 0 &
                 .and. abs(nodes%x(1,ja) - (XC + TC9)) <= TOL .and. abs(nodes%x(2,ja) - (YC - TC9)) <= TOL &
                 .and. abs(nodes%kp(1,ja) - (XC + 3.0_R8*DS*r2)) <= TOL .and. abs(nodes%kp(2,ja) - (YC - 3.0_R8*DS*r2)) <= TOL, &
                 'corner moved by 3h/4: the anchor capped (kp = K 3 ds down the bisector), crossed at the corner' )
  end subroutine crest_capped


  !> The corner at rest (build 6), two nodes 4h and 6h below it in the window
  !> before the anchor (2h long, under 3h), d0 before it set along (1, 2):
  !> the line through their mean along d0 meets the top edge at
  !> (XC + 2.5h, YC), 2.5h from K.
  subroutine crest_short ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2), d1(2)
    integer(I4) :: ja
    call corner ( [ 16.0_R8, 10.0_R8, 6.0_R8, 4.0_R8 ], [ 1.5_R8, 3.5_R8, 5.5_R8, 7.5_R8, 9.5_R8, 16.0_R8 ], &
                  nodes, pp, pn, ja )
    d1 = [ 1.0_R8, 2.0_R8 ] / sqrt(5.0_R8)
    nodes%d0(1:2,ja) = d1
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 1 .and. cnt%uncrossed == 0 .and. abs(nodes%x(1,ja) - (XC + 2.5_R8*H)) <= TOL &
                 .and. abs(nodes%x(2,ja) - YC) <= TOL .and. bits_eq(nodes%d0(1:2,ja), d1), &
                 'corner at rest, a window 2h long, d0 set along (1, 2): the line along d0, the anchor at (XC + 2.5h, YC)' )
  end subroutine crest_short


  !> As crest_short with d0 before the anchor zero: no line on that side.
  subroutine crest_noline ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: ja
    call corner ( [ 16.0_R8, 10.0_R8, 6.0_R8, 4.0_R8 ], [ 1.5_R8, 3.5_R8, 5.5_R8, 7.5_R8, 9.5_R8, 16.0_R8 ], &
                  nodes, pp, pn, ja )
    nodes%d0(1:2,ja) = 0.0_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 0 .and. cnt%uncrossed == 1 .and. bits_eq(nodes%x(:,ja), [ XC, YC ]) &
                 .and. all(nodes%d0(1:2,ja) == 0.0_R8), &
                 'corner at rest, a window 2h long and d0 zero: no line, uncrossed, the anchor at K = (XC, YC)' )
  end subroutine crest_noline


  !> The corner at rest, windows of 3 nodes 4h long, d0 before the anchor set
  !> to (0.6, -0.8): the window's principal direction (0, 1) turned to it; d0
  !> after it set along (1, 2): the window's line taken, d0 then (1, 0).
  subroutine crest_turned ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: ja
    call corner ( [ 16.0_R8, 12.0_R8, 9.5_R8, 7.5_R8, 5.5_R8, 3.5_R8, 1.5_R8 ], &
                  [ 1.5_R8, 3.5_R8, 5.5_R8, 7.5_R8, 9.5_R8, 12.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
    nodes%d0(1:2,ja) = [ 0.6_R8, -0.8_R8 ]
    nodes%d0(3:4,ja) = [ 1.0_R8, 2.0_R8 ] / sqrt(5.0_R8)
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 1 .and. abs(nodes%d0(1,ja)) <= TOL .and. abs(nodes%d0(2,ja) + 1.0_R8) <= TOL &
                 .and. abs(nodes%x(1,ja) - XC) <= TOL .and. abs(nodes%x(2,ja) - YC) <= TOL, &
                 'corner at rest, d0 set opposite to the window''s direction (0, 1): turned, d0 = (0, -1), crossed' )
    call check ( abs(nodes%d0(3,ja) - 1.0_R8) <= TOL .and. abs(nodes%d0(4,ja)) <= TOL, &
                 'corner at rest, d0 after the anchor set along (1, 2), its window 4h long: the least-squares line, ' // &
                 'd0 = (1, 0)' )
  end subroutine crest_turned


  !> The corner at rest (build 6), a third plane across the bisector through
  !> (XC + h/2, YC - h/2), its body on the corner's side: the crossing cut
  !> onto it, Y = (XC + h/2, YC - h/2), off the edges' lines. The node h/4
  !> along the top edge, cut to (XC + 5h/8, YC - 3h/8), spread to Z = (XC +
  !> 0.690h, YC - 0.357h): 0.237h from Y, 0.357h from its foot P on y = YC:
  !> the foot refused; Newton (2 steps) from Z, then the cut: on the plane
  !> at (XC + 0.766h, YC - 0.234h), 0.112h from the cut of P. Expected: the
  !> spread and Newton by their public kernels from the places after the
  !> cut, the cut by hand.
  subroutine crest_guard ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2), p3(2,3), n3(2,3), y(2,16), z(2,16), sl, q(2), nh(2), s
    integer(I4) :: ja
    logical     :: miss
    call corner ( [ 16.0_R8, 12.0_R8, 9.5_R8, 7.5_R8, 5.5_R8, 3.5_R8, 1.5_R8 ], &
                  [ 0.25_R8, 2.0_R8, 4.0_R8, 6.0_R8, 8.0_R8, 10.0_R8, 12.0_R8, 16.0_R8 ], nodes, pp, pn, ja )
    p3(:,1:2) = pp
    n3(:,1:2) = pn
    p3(:,3)   = [ XC + 0.5_R8*H, YC - 0.5_R8*H ]
    n3(:,3)   = [ 1.0_R8, -1.0_R8 ]
    y         = nodes%x
    y(:,ja)   = [ XC + 0.5_R8*H, YC - 0.5_R8*H ]
    y(:,ja+1) = [ XC + 0.625_R8*H, YC - 0.375_R8*H ]
    z = y
    call Morph_LS_Nodes_Spread ( nodes, 1, ja - 1, 15, y, z, sl )
    q = z(:,ja+1)
    call Morph_LS_Nodes_Newton ( gath, q(1), q(2), 2, miss )
    nh = [ 1.0_R8, -1.0_R8 ] / sqrt(2.0_R8)
    s  = (q(1) - p3(1,3))*nh(1) + (q(2) - p3(2,3))*nh(2)
    q  = q - s*nh
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=p3, plane_n=n3 )
    call check ( st%ok() .and. cnt%crossed == 1 .and. abs(nodes%x(1,ja) - (XC + 0.5_R8*H)) <= TOL &
                 .and. abs(nodes%x(2,ja) - (YC - 0.5_R8*H)) <= TOL .and. .not. miss &
                 .and. all(abs(nodes%x(:,ja+1) - q) <= TOL), &
                 'corner, a plane cutting the crossing: the node h/4 along the top edge, nearer the anchor than its foot: ' // &
                 'the foot refused, Newton then the cut' )
  end subroutine crest_guard


  !> An open chain along y = YC to the anchor at (XC, YC), then along the
  !> slope sl (builds 7 and 8), nodes 1.5h, 3.5h ... from the anchor, planes
  !> at its ends.
  subroutine kinked ( sl, nodes, pp, pn, ja )
    real(R8),               intent(in)  :: sl
    type(morph_ls_nodes_t), intent(out) :: nodes
    real(R8),               intent(out) :: pp(2,2), pn(2,2)
    integer(I4),            intent(out) :: ja
    real(R8),    parameter :: D(7) = [ 1.5_R8, 3.5_R8, 5.5_R8, 7.5_R8, 9.5_R8, 12.0_R8, 16.0_R8 ]
    real(R8)    :: x(2,15)
    logical     :: anc(15)
    integer(I4) :: k
    type(morph_status_t) :: st
    ja = 8
    do k = 1, 7
      x(1,ja-k) = XC - D(k)*H
      x(2,ja-k) = YC
      x(1,ja+k) = XC + D(k)*H
      x(2,ja+k) = YC + sl*(D(k)*H)
    enddo
    x(:,ja) = [ XC, YC ]
    anc = .false.
    anc(ja) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 16 ], [ .false. ], anc, H, st )
    if ( .not. st%ok() ) call check ( .false., 'a kinked chain: ' // trim(st%message) )
    pp(:,1) = x(:,1)
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    pp(:,2) = x(:,15)
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
  end subroutine kinked


  !> The two sides' lines turn by 0.4476 degrees (kind 7, slope 1/128, |det|
  !> = 0.0078122 < sin 0.45 degrees = 0.0078539): refused, uncrossed; by
  !> 0.4547 (kind 8, slope 1/126, |det| = 0.0079363): crossed, at the kink;
  !> by 0.4500023 (kind 10, slope 0.0078541835, |det| = 0.00785394126, 4.0e-8
  !> above sin 0.45 degrees and below 0.45 degrees in radians, 0.0078539816):
  !> crossed, at the kink.
  subroutine crest_parallel ( kind )
    integer(I4), intent(in) :: kind
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: ja
    if ( kind == 7 ) then
      call kinked ( SL7, nodes, pp, pn, ja )
    else if ( kind == 8 ) then
      call kinked ( SL8, nodes, pp, pn, ja )
    else
      call kinked ( SL9, nodes, pp, pn, ja )
    endif
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    if ( kind == 7 ) then
      call check ( st%ok() .and. cnt%crossed == 0 .and. cnt%uncrossed == 1, &
                   'lines turning by 0.4476 degrees, under 0.45: nearly parallel, refused, uncrossed' )
    else if ( kind == 8 ) then
      call check ( st%ok() .and. cnt%crossed == 1 .and. cnt%uncrossed == 0 .and. abs(nodes%x(1,ja) - XC) <= TOL &
                   .and. abs(nodes%x(2,ja) - YC) <= TOL, &
                   'lines turning by 0.4547 degrees: crossed, the anchor at the kink' )
    else
      call check ( st%ok() .and. cnt%crossed == 1 .and. cnt%uncrossed == 0 .and. abs(nodes%x(1,ja) - XC) <= TOL &
                   .and. abs(nodes%x(2,ja) - YC) <= TOL, &
                   'lines turning by 0.4500023 degrees, |det| between sin 0.45 degrees and 0.45 degrees in radians: ' // &
                   'crossed, the anchor at the kink' )
    endif
  end subroutine crest_parallel


  !> The pillar at rest (build 11): a chain up its left edge to the anchor at
  !> (XC, YC), along its top to the convex corner at (XC + WP, YC), a bend of
  !> the side after the anchor, and down its right edge; nodes 1.5h, 3.5h ...
  !> from the anchor and from that corner. The window after the anchor ends
  !> 3h before the bend's line (normal (1, -1)/sqrt 2): beyond 0.76h from K,
  !> so it is empty though the node 3.5h from K lies before the line.
  subroutine crest_pillar ()
    real(R8),    parameter :: D(5) = [ 1.5_R8, 3.5_R8, 5.5_R8, 7.5_R8, 9.5_R8 ]
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: x(2,14), pp(2,2), pn(2,2)
    logical     :: anc(14)
    integer(I4) :: k
    do k = 1, 5
      x(:,6-k)  = [ XC, YC - D(k)*H ]
      x(:,9+k)  = [ XC + WP, YC - D(k)*H ]
    enddo
    x(:,6) = [ XC, YC ]
    x(:,7) = [ XC + 1.5_R8*H, YC ]
    x(:,8) = [ XC + 3.5_R8*H, YC ]
    x(:,9) = [ XC + WP, YC ]
    anc = .false.
    anc(6) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 15 ], [ .false. ], anc, H, st )
    pp(:,1) = x(:,1)
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    pp(:,2) = x(:,14)
    pn(:,2) = [ 0.0_R8, 1.0_R8 ]
    call check ( st%ok() .and. nodes%bend_on(2,6) .and. nodes%bend_cvx(2,6) .and. bits_eq(nodes%bend_x(:,2,6), x(:,9)), &
                 'pillar: a convex bend at the corner 5h after the anchor' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 0 .and. cnt%uncrossed == 0 .and. bits_eq(nodes%x(:,6), [ XC, YC ]), &
                 'pillar: the window after the anchor ends 3h before the convex bend''s line: empty, nothing counted' )
  end subroutine crest_pillar


  !> The pillar at rest, anchors at both its corners A (XC, YC) and B
  !> (XC + WP, YC), two nodes on its top 2.3h and 2.7h from A, kp of both set
  !> 2h down their edges: each window on the top holds both nodes (3.05h and
  !> 3.36h from each K), too short for least squares: A's line along its d0
  !> set to (1, -0.1) through their mean (XC + 2.5h, YC), crossing A's edge
  !> at (XC, YC + h/4); B's along (1, 0), at its corner. Both nodes within 3h
  !> of both crossings: each goes to the nearer anchor's line, the one 2.3h
  !> from A to A's, the one 2.7h from A to B's, y = YC. B's window leaves
  !> out the nodes near A's K, not near its crossing (both within 3h of it).
  subroutine crest_tie ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: x(2,14), pp(2,2), pn(2,2)
    logical     :: anc(14)
    x(:,1:5)   = reshape([ XC, YC - 12.0_R8*H, XC, YC - 9.5_R8*H, XC, YC - 7.5_R8*H, XC, YC - 5.5_R8*H, &
                           XC, YC - H ], [ 2, 5 ])
    x(:,6)     = [ XC, YC ]
    x(:,7)     = [ XC + 2.3_R8*H, YC ]
    x(:,8)     = [ XC + 2.7_R8*H, YC ]
    x(:,9)     = [ XC + WP, YC ]
    x(:,10:14) = reshape([ XC + WP, YC - H, XC + WP, YC - 5.5_R8*H, XC + WP, YC - 7.5_R8*H, XC + WP, YC - 9.5_R8*H, &
                           XC + WP, YC - 12.0_R8*H ], [ 2, 5 ])
    anc = .false.
    anc(6) = .true.
    anc(9) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 15 ], [ .false. ], anc, H, st )
    pp(:,1) = x(:,1)
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    pp(:,2) = x(:,14)
    pn(:,2) = [ 0.0_R8, 1.0_R8 ]
    nodes%kp(:,6)   = [ XC, YC - 2.0_R8*H ]
    nodes%kp(:,9)   = [ XC + WP, YC - 2.0_R8*H ]
    nodes%d0(3:4,6) = [ 1.0_R8, -0.1_R8 ] / sqrt(1.01_R8)
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 2 .and. cnt%uncrossed == 0 &
                 .and. abs(nodes%x(1,6) - XC) <= TOL .and. abs(nodes%x(2,6) - (YC + 0.25_R8*H)) <= TOL &
                 .and. abs(nodes%x(1,9) - (XC + WP)) <= TOL .and. abs(nodes%x(2,9) - YC) <= TOL, &
                 'pillar, two anchors, kp 2h down: both crossed, A at (XC, YC + h/4) on its d0''s line, B at its corner' )
    call check ( abs(0.1_R8*(nodes%x(1,7) - (XC + 2.5_R8*H)) + (nodes%x(2,7) - YC)) <= TOL &
                 .and. abs(nodes%x(2,8) - YC) <= TOL .and. nodes%x(2,7) > YC + 0.01_R8*H, &
                 'pillar, a node within 3h of two crossings: each on the nearer anchor''s line' )
  end subroutine crest_tie


  !> The corner at rest with its top edge turning by the slope SK = 1/144
  !> (0.398 degrees: no bend) at XK = XC + 4.5h (build 12), nodes 1.5h, 3.5h
  !> ... from the anchor: the window after it (3.5h, 5.5h, 7.5h) spans the
  !> turn, its least-squares line misses the edge beyond; the anchor crossed.
  !> The node 1.5h from it within 3h goes to that line; those beyond 3h by
  !> Newton, on the edge: from 7.5h on (the bicubic's stencil past XK) on
  !> y = YC + SK (x - XK), exact.
  subroutine crest_kink ()
    real(R8),    parameter :: D(8) = [ 1.5_R8, 3.5_R8, 5.5_R8, 7.5_R8, 9.5_R8, 11.5_R8, 13.5_R8, 15.5_R8 ]
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: pp(2,2), pn(2,2), x(2,16)
    logical     :: anc(16)
    integer(I4) :: ja, k
    logical     :: ok
    call corner ( [ 16.0_R8, 12.0_R8, 9.5_R8, 7.5_R8, 5.5_R8, 3.5_R8, 1.5_R8 ], D, nodes, pp, pn, ja )
    x   = nodes%x
    anc = nodes%anchor
    do k = 1, 8
      x(2,ja+k) = YC + SK*max(x(1,ja+k) - XK, 0.0_R8)
    enddo
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 17 ], [ .false. ], anc, H, st )
    pp(:,2) = x(:,16)
    call check ( st%ok() .and. .not. any(nodes%bend_on), 'kinked top edge: no bend at the start' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    ok = st%ok() .and. cnt%crossed == 1
    do k = 4, 8
      ok = ok .and. abs(nodes%x(2,ja+k) - (YC + SK*(nodes%x(1,ja+k) - XK))) <= TOL
    enddo
    call check ( ok, 'kinked top edge: the anchor crossed; the nodes from 7.5h on, beyond 3h, by Newton on the edge' )
  end subroutine crest_kink


  !> A step at rest (build 13): the corner's top WS = 2.5h long to a concave
  !> bend, then a face rising by 1 in 10 to the right; kp set 2.5h down the
  !> vertical edge: the window after it holds the node 2h along the top
  !> (3.2h from K), the anchor crossed at the corner, 2.5h from K. The node
  !> 1h up the face (2.79h from the corner) is past the bend's line, x = XC +
  !> WS: by Newton, not onto the top's line.
  subroutine crest_step ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: x(2,15), pp(2,2), pn(2,2), xf(2)
    logical     :: anc(15)
    integer(I4) :: k
    real(R8),    parameter :: DA(5) = [ 12.0_R8, 10.0_R8, 8.0_R8, 6.0_R8, 1.5_R8 ]
    real(R8),    parameter :: TF(6) = [ 1.0_R8, 2.5_R8, 4.5_R8, 6.5_R8, 8.5_R8, 10.5_R8 ]
    do k = 1, 5
      x(:,k) = [ XC, YC - DA(k)*H ]
    enddo
    x(:,6) = [ XC, YC ]
    x(:,7) = [ XC + H, YC ]
    x(:,8) = [ XC + 2.0_R8*H, YC ]
    x(:,9) = [ XC + WS, YC ]
    do k = 1, 6
      x(:,9+k) = [ XC + WS + 0.1_R8*TF(k)*H, YC + TF(k)*H ]
    enddo
    anc = .false.
    anc(6) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 16 ], [ .false. ], anc, H, st )
    pp(:,1) = x(:,1)
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    pp(:,2) = x(:,15)
    pn(:,2) = [ 0.0_R8, -1.0_R8 ]
    call check ( st%ok() .and. nodes%bend_on(2,6) .and. .not. nodes%bend_cvx(2,6) .and. bits_eq(nodes%bend_x(:,2,6), x(:,9)) &
                 .and. bits_eq(nodes%bend_n(:,2,6), [ 1.0_R8, 0.0_R8 ]), 'step: a concave bend 2.5h after the anchor' )
    nodes%kp(:,6) = [ XC, YC - 2.5_R8*H ]
    xf = x(:,10)
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .false., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%crossed == 1 .and. abs(nodes%x(1,6) - XC) <= TOL .and. abs(nodes%x(2,6) - YC) <= TOL &
                 .and. all(abs(nodes%x(:,10) - xf) <= TOL), &
                 'step: the anchor crossed at the corner; the node past the bend''s line, within 3h, kept by Newton' )
  end subroutine crest_step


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
    call check ( all(nodes%d0(:,6) == 0.0_R8) .and. .not. any(nodes%bend_on(:,6)), &
                 'union: the chain''s last node, across the span of one side, takes no d0 and no bend' )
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
    call check ( all(nodes%d0(:,1) == 0.0_R8) .and. .not. any(nodes%bend_on(:,1)), &
                 'union: the chain''s first node, across the span of one side, takes no d0 and no bend' )
  end subroutine unite_before


  !> Markers on the anchor j: d0 (0.6, 0.8, -0.8, 0.6), a bend before it (not
  !> convex) through (XL - 1, YL) with n = (-1, 0), one after it (convex)
  !> through (XL + 2, YL) with n = (1, 0): lines beyond every window on the
  !> straight front ((Y - V).n < -1 there).
  subroutine mark ( nodes, j )
    type(morph_ls_nodes_t), intent(inout) :: nodes
    integer(I4),            intent(in)    :: j
    nodes%d0(:,j)       = [ 0.6_R8, 0.8_R8, -0.8_R8, 0.6_R8 ]
    nodes%bend_on(:,j)  = .true.
    nodes%bend_cvx(:,j) = [ .false., .true. ]
    nodes%bend_x(:,1,j) = [ XL - 1.0_R8, YL ]
    nodes%bend_n(:,1,j) = [ -1.0_R8, 0.0_R8 ]
    nodes%bend_x(:,2,j) = [ XL + 2.0_R8, YL ]
    nodes%bend_n(:,2,j) = [ 1.0_R8, 0.0_R8 ]
  end subroutine mark


  !> 10 sides, anchors at positions 2, 6 and 7, r0 at 6 set to 1/4: R/r0 = 4 >
  !> 1/gA = 5/2 with a giver of one side, the anchor at 6 goes (the one at 2:
  !> R/r0 = 1 in (2/5, 2)). Markers on it, and a bend set before the anchor at
  !> 7: the anchor at 2 (A of 4 sides, no bend after it) takes its bend after;
  !> the anchor at 7 (B of one side) its d0 and bend before (over its own).
  !> Every window there empty or of one node: nothing crossed.
  subroutine unite_carry_after ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line_at ( 10, [ 2, 6, 7 ], nodes, pp, pn )
    call mark ( nodes, 7 )
    nodes%bend_on(1,8)  = .true.
    nodes%bend_x(:,1,8) = [ XL - 2.0_R8, YL ]
    nodes%bend_n(:,1,8) = [ -1.0_R8, 0.0_R8 ]
    nodes%r0(7) = 0.25_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. cnt%crossed == 0 .and. cnt%uncrossed == 0 &
                 .and. count(nodes%anchor) == 2 .and. nodes%anchor(3) .and. nodes%anchor(8), &
                 'union with the span of one side after the anchor at 6: it goes' )
    call check ( nodes%bend_on(2,3) .and. nodes%bend_cvx(2,3) .and. bits_eq(nodes%bend_x(:,2,3), [ XL + 2.0_R8, YL ]) &
                 .and. bits_eq(nodes%bend_n(:,2,3), [ 1.0_R8, 0.0_R8 ]), &
                 'union: the anchor at the far end of A, without a bend after it, takes the bend after the one removed' )
    call check ( nodes%bend_on(1,8) .and. .not. nodes%bend_cvx(1,8) .and. bits_eq(nodes%bend_x(:,1,8), [ XL - 1.0_R8, YL ]) &
                 .and. bits_eq(nodes%d0(1:2,8), [ 0.6_R8, 0.8_R8 ]), &
                 'union: the anchor across the span of one side takes the d0 and the bend before (over its own)' )
    call check ( bits_eq(nodes%d0(3:4,3), [ 1.0_R8, 0.0_R8 ]), 'union: the anchor at the far end of A keeps its d0 after' )
    call check ( all(nodes%d0(:,7) == 0.0_R8) .and. .not. any(nodes%bend_on(:,7)) .and. .not. any(nodes%bend_cvx(:,7)) &
                 .and. all(nodes%bend_x(:,:,7) == 0.0_R8) .and. all(nodes%bend_n(:,:,7) == 0.0_R8), &
                 'union: the anchor removed keeps no d0, no bend' )
    ! again, the anchor at 2 with a bend after it of its own (not convex, through (XL + 3, YL)): it keeps it
    call line_at ( 10, [ 2, 6, 7 ], nodes, pp, pn )
    call mark ( nodes, 7 )
    nodes%bend_on(2,3)  = .true.
    nodes%bend_x(:,2,3) = [ XL + 3.0_R8, YL ]
    nodes%bend_n(:,2,3) = [ 1.0_R8, 0.0_R8 ]
    nodes%r0(7) = 0.25_R8
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. nodes%bend_on(2,3) .and. .not. nodes%bend_cvx(2,3) &
                 .and. bits_eq(nodes%bend_x(:,2,3), [ XL + 3.0_R8, YL ]) .and. bits_eq(nodes%bend_n(:,2,3), [ 1.0_R8, 0.0_R8 ]), &
                 'union: the anchor at the far end of A, with a bend after it, keeps its own' )
  end subroutine unite_carry_after


  !> 10 sides, anchors at positions 3, 4 and 8, r0 at 4 set to 4: R/r0 = 1/4 <
  !> gB = 2/5 with a giver of one side, the anchor at 4 goes (the one at 3:
  !> R/r0 = 1 in (1/3, 8/3)). Markers on it, and a bend set after the anchor
  !> at 3: the anchor at 8 (B of 4 sides, no bend before it) takes its bend
  !> before; the anchor at 3 (A of one side) its d0 and bend after (over its
  !> own).
  subroutine unite_carry_before ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8) :: pp(2,2), pn(2,2)
    call line_at ( 10, [ 3, 4, 8 ], nodes, pp, pn )
    call mark ( nodes, 5 )
    nodes%bend_on(2,4)  = .true.
    nodes%bend_x(:,2,4) = [ XL + 3.0_R8, YL ]
    nodes%bend_n(:,2,4) = [ 1.0_R8, 0.0_R8 ]
    nodes%r0(5) = 4.0_R8
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. cnt%crossed == 0 .and. cnt%uncrossed == 0 &
                 .and. count(nodes%anchor) == 2 .and. nodes%anchor(4) .and. nodes%anchor(9), &
                 'union with the span of one side before the anchor at 4: it goes' )
    call check ( nodes%bend_on(1,9) .and. .not. nodes%bend_cvx(1,9) .and. bits_eq(nodes%bend_x(:,1,9), [ XL - 1.0_R8, YL ]) &
                 .and. bits_eq(nodes%bend_n(:,1,9), [ -1.0_R8, 0.0_R8 ]), &
                 'union: the anchor at the far end of B, without a bend before it, takes the bend before the one removed' )
    call check ( nodes%bend_on(2,4) .and. nodes%bend_cvx(2,4) .and. bits_eq(nodes%bend_x(:,2,4), [ XL + 2.0_R8, YL ]) &
                 .and. bits_eq(nodes%d0(3:4,4), [ -0.8_R8, 0.6_R8 ]), &
                 'union: the anchor across the span of one side takes the d0 and the bend after (over its own)' )
    call check ( bits_eq(nodes%d0(1:2,9), [ 1.0_R8, 0.0_R8 ]), 'union: the anchor at the far end of B keeps its d0 before' )
    call check ( all(nodes%d0(:,5) == 0.0_R8) .and. .not. any(nodes%bend_on(:,5)) .and. .not. any(nodes%bend_cvx(:,5)) &
                 .and. all(nodes%bend_x(:,:,5) == 0.0_R8) .and. all(nodes%bend_n(:,:,5) == 0.0_R8), &
                 'union: the anchor removed keeps no d0, no bend (before)' )
    ! again, the anchor at 8 with a bend before it of its own (not convex, through (XL - 3, YL)): it keeps it
    call line_at ( 10, [ 3, 4, 8 ], nodes, pp, pn )
    call mark ( nodes, 5 )
    nodes%bend_on(1,9)  = .true.
    nodes%bend_x(:,1,9) = [ XL - 3.0_R8, YL ]
    nodes%bend_n(:,1,9) = [ -1.0_R8, 0.0_R8 ]
    nodes%r0(5) = 4.0_R8
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%ok() .and. cnt%merged == 1 .and. nodes%bend_on(1,9) .and. .not. nodes%bend_cvx(1,9) &
                 .and. bits_eq(nodes%bend_x(:,1,9), [ XL - 3.0_R8, YL ]) .and. bits_eq(nodes%bend_n(:,1,9), [ -1.0_R8, 0.0_R8 ]), &
                 'union: the anchor at the far end of B, with a bend before it, keeps its own' )
  end subroutine unite_carry_before


  subroutine step_refusals ()
    type(morph_ls_nodes_t) :: nodes, ref
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    type(morph_ls_front_t) :: empty, small
    type(morph_aabb_t)     :: notree, smalltree
    type(morph_ls_nodes_t) :: two, two0
    real(R8) :: pp(2,2), pn(2,2), bad(2,2), x12(2,12)
    logical  :: hold8(8), hold9(9), hold10(10), hold12(12), ok
    call line ( 8, 4, ref, pp, pn )
    cnt%passed = 7
    call blank ( nodes )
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
    hold10 = .false.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold10 )
    call check ( st%code == MORPH_ERR_SHAPE .and. says(st, 'wall nodes: 10 hold flags for 9 nodes') &
                 .and. same_nodes(nodes, ref) .and. same_counts(cnt, morph_ls_nodes_count_t(passed=7)), &
                 'step refused: one hold flag too many' )
    hold8 = .false.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold8 )
    call check ( st%code == MORPH_ERR_SHAPE .and. says(st, 'wall nodes: 8 hold flags for 9 nodes') &
                 .and. same_nodes(nodes, ref) .and. same_counts(cnt, morph_ls_nodes_count_t(passed=7)), &
                 'step refused: one hold flag too few' )
    hold9 = .false.
    hold9(1) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold9 )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'wall nodes: hold at an open end of chain 1') &
                 .and. same_nodes(nodes, ref) .and. same_counts(cnt, morph_ls_nodes_count_t(passed=7)), &
                 'step refused: hold at the first node, an open end' )
    hold9 = .false.
    hold9([ 5, 9 ]) = .true.                       ! the anchor, held: accepted
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold9 )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'wall nodes: hold at an open end of chain 1') &
                 .and. same_nodes(nodes, ref) .and. same_counts(cnt, morph_ls_nodes_count_t(passed=7)), &
                 'step refused: hold at the last node, an open end' )
    x12(:,1:3)  = reshape( [ 0.0_R8, 0.0_R8, H, 0.0_R8, 0.0_R8, H ], [ 2, 3 ] )    ! a closed chain, then ref's
    x12(:,4:12) = ref%x
    call Morph_LS_Nodes_Init ( two, x12, [ 1, 4, 13 ], [ .true., .false. ], [ .false., .false., .false., ref%anchor ], H, st )
    two0   = two
    hold12 = .false.
    hold12([ 1, 3, 4 ]) = .true.
    call Morph_LS_Nodes_Step ( two, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold12 )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'wall nodes: hold at an open end of chain 2') &
         .and. same_nodes(two, two0) .and. same_counts(cnt, morph_ls_nodes_count_t(passed=7))
    hold12 = .false.
    hold12([ 1, 3, 12 ]) = .true.
    call Morph_LS_Nodes_Step ( two, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn, hold=hold12 )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'wall nodes: hold at an open end of chain 2') &
                 .and. same_nodes(two, two0) .and. same_counts(cnt, morph_ls_nodes_count_t(passed=7)), &
                 'step refused: hold at the first node of a second chain, at its last, after a closed chain held at its own' )
    bad = pp
    bad(1,2) = QNAN
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=bad, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'not finite') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: a plane point not finite' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, 0.0_R8, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. bits_eq(nodes%u, ref%u), &
                 'step refused: ds = 0' )
    nodes%h = 2.0_R8*H
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'a gather of spacing') .and. bits_eq(nodes%u, ref%u) &
                 .and. nodes%h == 2.0_R8*H .and. cnt%passed == 7, 'step refused: a gather of another spacing' )
    nodes%h = H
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
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 17 ], [ .true. ], anc, H, st )
    if ( .not. st%ok() ) call check ( .false., 'the ring: ' // trim(st%message) )
    nodes%r0(1) = 0.5_R8
  end subroutine closed_ring


  subroutine closed_wrap ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: ue(16), d0s(4), rr(16)
    integer(I4) :: k
    call closed_ring ( nodes )
    d0s = nodes%d0(:,1)
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st )
    call check ( st%ok() .and. cnt%passed == 1 .and. cnt%merged == 0, 'closed chain: one node passes across the wrap' )
    call check ( cnt%crossed == 2 .and. cnt%uncrossed == 0 .and. bits_eq(nodes%d0(:,2), d0s) .and. all(nodes%d0(:,1) == 0.0_R8), &
                 'closed chain: both anchors crossed (windows of one node, lines along d0), d0 carried across the wrap' )
    call check ( all(abs(nodes%x(:,2) - [ CX + RC, CY ]) <= TOLX) .and. all(abs(nodes%x(:,5) - [ CX, CY + RC ]) <= TOLX), &
                 'closed chain: the anchors at the crossings, on the circle within 1e-5 (the windows end at the bends)' )
    rr = sqrt((nodes%x(1,:) - CX)**2 + (nodes%x(2,:) - CY)**2) - RC
    call check ( rr(1) < -1.0e-3_R8 .and. rr(1) > -2.0e-3_R8 .and. rr(6) < -1.0e-3_R8 .and. rr(6) > -2.0e-3_R8 &
                 .and. all(abs(rr(2:5)) <= TOLX) .and. all(abs(rr(7:16)) <= TOLX), 'closed chain: the nodes 1 and 6 ' // &
                 'on their sides'' lines, 1e-3 to 2e-3 inside the circle; the others on it within 1e-5' )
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
    write(*,'(A,Z16.16)') '   closed chain: the bits of the places, u and r0 after the step, folded: ', &
          ieor(ieor(words(reshape(nodes%x, [32])), ishft(words(nodes%u), 1)), ishft(words(nodes%r0), 2))
  end subroutine closed_wrap


  !> closed_wrap's ring with the anchor at position 0 held (the anchor that
  !> passes across the wrap there, met at the chain's end): no passing; the
  !> anchor at position 4, free, passes nothing there either: the bits and
  !> counts of the step with merge off.
  subroutine hold_wrap ()
    type(morph_ls_nodes_t) :: nodes, ref
    type(morph_ls_nodes_count_t) :: cnt, cref
    type(morph_status_t) :: st, sref
    logical     :: hold(17), anc(16)                  ! 17: an index not brought back into the chain reads .false.
    real(R8)    :: x(2,16), a
    integer(I4) :: k
    call closed_ring ( ref )
    nodes = ref
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .false., cref, sref )
    hold = .false.
    hold(1) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, hold=hold(1:16) )
    call check ( st%ok() .and. cnt%passed == 0 .and. cnt%merged == 0 .and. count(nodes%anchor) == 2 &
                 .and. nodes%anchor(1) .and. nodes%anchor(5) .and. nodes%r0(1) == 0.5_R8, &
                 'closed chain: the anchor at the wrap held, no passing' )
    call check ( sref%ok() .and. same_nodes(nodes, ref) .and. same_counts(cnt, cref), &
                 'closed chain, the anchor at the wrap held: the bits and counts of the step with merge off' )
    ! the node after it held, r0 = 0.1 (three would pass): the step of r0 = 1/2, one node (closed_wrap)
    call closed_ring ( ref )
    nodes = ref
    nodes%r0(1) = 0.1_R8
    cref = morph_ls_nodes_count_t()
    cnt  = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .true., cref, sref )
    hold = .false.
    hold(2) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, hold=hold(1:16) )
    call check ( st%ok() .and. sref%ok() .and. cnt%passed == 1 .and. nodes%anchor(2) .and. same_nodes(nodes, ref) &
                 .and. same_counts(cnt, cref), 'closed chain: a passing forward across the wrap stops on a held node' )
    ! the chain's last node held, r0 = 10: the step of r0 = 3/2, one node backward (R/r0 2/3 < 11/15, then 10/11 > 25/33)
    call closed_ring ( ref )
    nodes = ref
    ref%r0(1)   = 1.5_R8
    nodes%r0(1) = 10.0_R8
    cref = morph_ls_nodes_count_t()
    cnt  = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( ref, gath, front, tree, DS, .true., cref, sref )
    hold = .false.
    hold(16) = .true.
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, hold=hold(1:16) )
    call check ( st%ok() .and. sref%ok() .and. cnt%passed == 1 .and. nodes%anchor(16) .and. same_nodes(nodes, ref) &
                 .and. same_counts(cnt, cref), 'closed chain: a passing backward across the wrap stops on the held last node' )
    ! anchors at 0 (held) and 15, 15 even sides on 15.9/16 of the circle and a last one 0.095 of each (r0 = 1 there,
    ! 1/gA = 32/15): a giver of one side that ends on the held node across the wrap, the last node passes too
    do k = 0, 15
      a = 2.0_R8*PI*(15.9_R8/16.0_R8)*real(k, R8)/15.0_R8
      x(:,k+1) = [ CX + RC*cos(a), CY + RC*sin(a) ]
    enddo
    anc = .false.
    anc([ 1, 16 ]) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 17 ], [ .true. ], anc, H, st )
    nodes%r0(16) = 1.0_R8
    hold = .false.
    hold(1) = .true.
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, hold=hold(1:16) )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. one_anchor(nodes, 0) &
                 .and. all(abs(nodes%u - [ (real(k, R8)/16.0_R8, k = 0, 15) ]) <= TOLC), &
                 'closed chain: a union across the wrap beside a held anchor, the last node passes too' )
  end subroutine hold_wrap


  !> Closed chains of 16 nodes on the circle, one side 1/10 of a sixteenth of
  !> the circle and 15 even ones, no hold. Anchors at positions 0 and 1 about
  !> the short side: the one at 1 goes (R/r0 < gB = 15/32), its giver ends at
  !> position 0. Anchors at 0, 14 and 15, the short side between the last two:
  !> the one at 14 goes (R/r0 > 1/gA = 15/7), its giver ends at position 15.
  !> A closed chain has no end that could be finished (its alive, set false
  !> here, is not read): the last node passes
  !> too, and the span's u is resampled on one side more, k/16 from position
  !> 0 (k/15 on the 15 sides from position 0 to 15); the anchor at the
  !> giver's far end takes its reference anew.
  subroutine unite_ring ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    real(R8)    :: x(2,16), a
    logical     :: anc(16)
    integer(I4) :: k
    do k = 0, 15
      a = 0.0_R8
      if ( k > 0 ) a = 2.0_R8*PI*(0.1_R8 + (15.9_R8/15.0_R8)*real(k - 1, R8))/16.0_R8
      x(:,k+1) = [ CX + RC*cos(a), CY + RC*sin(a) ]
    enddo
    anc = .false.
    anc([ 1, 2 ]) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 17 ], [ .true. ], anc, H, st )
    nodes%r0(2) = 1.0_R8
    nodes%alive(:,1) = .false.                          ! not read: a closed chain has no ends
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. one_anchor(nodes, 0) .and. nodes%r0(1) == 0.0_R8 &
                 .and. all(abs(nodes%u - [ (real(k, R8)/16.0_R8, k = 0, 15) ]) <= TOLC), &
                 'closed chain: a union beside a free anchor at the first node of its list, the last node passes too' )
    do k = 0, 15
      a = 2.0_R8*PI*(15.9_R8/15.0_R8)*real(k, R8)/16.0_R8
      if ( k == 15 ) a = 2.0_R8*PI*((15.9_R8/15.0_R8)*14.0_R8 + 0.1_R8)/16.0_R8
      x(:,k+1) = [ CX + RC*cos(a), CY + RC*sin(a) ]
    enddo
    anc = .false.
    anc([ 1, 15, 16 ]) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 17 ], [ .true. ], anc, H, st )
    nodes%r0(15) = 1.0_R8
    nodes%alive(:,1) = .false.
    cnt = morph_ls_nodes_count_t()
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%passed == 0 .and. count(nodes%anchor) == 2 .and. nodes%anchor(1) &
                 .and. nodes%anchor(16) .and. nodes%r0(16) == 0.0_R8 .and. nodes%u(16) == 0.0_R8 &
                 .and. all(abs(nodes%u(1:15) - [ (real(k, R8)/15.0_R8, k = 0, 14) ]) <= TOLC), &
                 'closed chain: a union beside a free anchor at the last node of its list, the last node passes too' )
  end subroutine unite_ring


  !> Half a tooth of propellant beside the symmetry plane x = XT, burnt at a
  !> uniform rate in steps of DS: the top y = YT from the plane to the edge at
  !> XT + WT, then the flank, its normal (4/5, 3/5), down to a base 12h below.
  !> 2 sides on the top, 12 of 5h/4 on the flank. The edge runs along the top
  !> by half the stroke: on the plane at 2 WT = 3.03h, between steps 10 and
  !> 11; from there the end runs down the plane by 5/3 of the stroke. One node
  !> passes (by step 8), then the giver has one side and at step 9, 0.03h
  !> long, the anchor goes with it. In steps 9 to 16: the last node passed
  !> too, so the sides next to the end are even (the rule's Python emulation:
  !> within 1.0051 of each other), every node of the chain below the one
  !> before it, none inert, on the front within 0.21h (the emulation: 0.2063h
  !> at the end, where the bicubic rounds the tip on the plane). Left at its
  !> place, the node would land on the plane on the gas side (inert) at the
  !> next step, above the end.
  subroutine tooth ()
    type(morph_ls_nodes_t) :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t) :: st
    type(morph_ls_front_t) :: bodies
    real(R8)    :: x(2,15), s1, s2, t, worst, far
    logical     :: anc(15), ok, order, free
    integer(I4) :: k, it
    do k = 0, 1
      x(:,k+1) = [ XT + WT*real(k, R8)/2.0_R8, YT ]
    enddo
    do k = 0, 12
      x(:,k+3) = [ XT + WT + 0.75_R8*H*real(k, R8), YT - H*real(k, R8) ]
    enddo
    anc = .false.
    anc(3) = .true.
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, 16 ], [ .false. ], anc, H, st )
    if ( .not. st%ok() ) call check ( .false., 'a tooth: ' // trim(st%message) )
    call Morph_LS_Front_Init ( reshape([ XT, YT + 20.0_R8*H, XT, YT - 12.0_R8*H, XT + 60.0_R8*H, YT - 12.0_R8*H ], [2,3]), &
                               reshape([ 1, 2, 2, 3 ], [2,2]), bodies, st )
    if ( .not. st%ok() ) call check ( .false., 'the tooth''s bodies: ' // trim(st%message) )
    ok    = .true.
    order = .true.
    free  = .true.
    worst = 1.0_R8
    far   = 0.0_R8
    do it = 1, 16
      t = real(it, R8)*DS
      call build ( 14, t )
      call Morph_LS_Nodes_Step ( nodes, gath, front, tree, DS, .true., cnt, st, casing=bodies )
      ok = ok .and. st%ok() .and. all(nodes%alive)
      if ( it == 8 ) call check ( ok .and. cnt%passed == 1 .and. cnt%merged == 0 .and. one_anchor(nodes, 1), &
                                  'tooth: the top gives one node to the flank and has one side left' )
      if ( it < 9 ) cycle
      ok    = ok .and. cnt%merged == 1 .and. .not. any(nodes%anchor)
      order = order .and. all(nodes%x(2,2:15) < nodes%x(2,1:14))
      free  = free .and. .not. any(nodes%inert)
      s1    = sqrt(sum((nodes%x(:,2) - nodes%x(:,1))**2))
      s2    = sqrt(sum((nodes%x(:,3) - nodes%x(:,2))**2))
      worst = max(worst, s1/s2, s2/s1)
      do k = 1, 15
        far = max(far, abs(max(nodes%x(2,k) - YT, 0.8_R8*(nodes%x(1,k) - XT - WT) + 0.6_R8*(nodes%x(2,k) - YT)) + t))
      enddo
    enddo
    call check ( ok .and. cnt%passed == 1, 'tooth: the top unites with the flank at step 9, the ends alive to the last step' )
    call check ( order .and. free, 'tooth: from the union on every node below the one before it, none inert' )
    call check ( worst <= 1.1_R8, 'tooth: from the union on the side beside the plane as long as the next, within a tenth' )
    call check ( far <= 0.21_R8*H, 'tooth: from the union on every node within 0.21h of the front' )
  end subroutine tooth


  !> The 64-bit words of a folded by shift and xor (a fingerprint of its bits).
  integer(I8) function words ( a )
    real(R8), intent(in) :: a(:)
    integer(I8) :: w(size(a))
    integer     :: k
    w = transfer(a, 0_I8, size(a))
    words = 0_I8
    do k = 1, size(a)
      words = ieor(ishft(words, 1), w(k))
    enddo
  end function words

end program test_morph_ls_nodes

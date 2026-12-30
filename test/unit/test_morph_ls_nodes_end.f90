!> Unit test of the end of a wall (Morph_LS_Nodes, rule 9): one step of the
!> wall nodes on fronts made of straight lines, where the places after the
!> step are written by hand from the geometry.
!>   phi = the largest of some signed distances from lines (n.p - c, |n| = 1):
!> linear, so that the bicubic and Newton are exact, but within two cells of
!> an edge where two lines meet. The tips have the half angle of the triangle
!> 7-24-25, 16.26 degrees: one recedes by 25/7 = 3.57 strokes per stroke,
!> beyond the 3 strokes of a Newton. Lengths in h; half a tooth stands on the
!> symmetry plane X = 0 and on a base at Y = -12, X and Y from a point that
!> lies 8.25h and 27.5h from the grid's first node; a whole one has its axis
!> on a grid line, where phi is exact across the edge. A straight front and a
!> span without anchors: after the step the nodes lie even (by their u)
!> between the new places of the span's ends.
!>   Every case but the refusals runs as it is and reflected, its chain
!> turned round: what happens at a chain's first end happens at its last.
!> Some run again turned about their origin, by the angle of the triangle
!> 3-4-5 (36.87 degrees) or by a right angle: no plane along a grid line.
!>   * The end on the symmetry plane beyond Newton: walked along the front to
!>     its crossing; the node whose Newton ends behind the plane lost; the
!>     same from an end whose stencil is not gathered (missing); on a round
!>     front (a circle of radius 8 h), then by Newton along the plane onto
!>     the bicubic's level.
!>   * The end stopped: a flat floor that burns through a base in the step
!>     (an inert plane; a casing with a vertex below one plane and a sloped
!>     side below the other), every node on the base, inert; a face that
!>     reaches the symmetry plane, its ends sliding on two inert bodies. The
!>     end stops where its way first leaves the propellant's side of a body
!>     (an inert plane before the base, a casing that folds back); on a
!>     trough's walls it is cut back to the corner, not stopped.
!>   * The end finished: the front leaves the plane for good (a face along it:
!>     the walk ends at the front's end), a round front (the walk comes round),
!>     a vertex where four segments meet on the way, no node left to walk
!>     from; it stays, dead, also in the next step, and an anchor that goes
!>     in the step it finishes in finds it finished; with a node kept before
!>     that vertex the walk starts from it and arrives. On an inert plane and
!>     on the casing the end that Newton does not find stays alive.
!>   * Anchors behind the plane: one or two free ones go with their sides; a
!>     held one takes the end's place, and the free one after it goes, its
!>     direction and its bend handed on; two on a face behind the plane, each
!>     to the end nearer to it; one behind the plane and one lost before it.
!>   * The whole tip: its anchor lost (capped) and put on the tip, with and
!>     without the crossing of rule 8; of two anchors at the corners of a flat
!>     top the first stays, or the held one, or both where both are held; two
!>     neighbours on the wrong sides of the tip (the front walked between them
!>     does not arrive: one node farther out); the anchor alone between the
!>     chain's two ends.
!>   * The walk on a closed front: a tip burnt on the floor of a bore (the
!>     gas inside four lines), the nodes before and after its anchor on one
!>     flank, the first 0.02 h beyond the second along the front: the walk
!>     forward from the one to the other goes round the bore, refused; from
!>     the next ones out the tip is found. A triangular island, the anchor at
!>     its apex, its two neighbours at the base's corners: the walk covers
!>     0.78 of the island, as the chain does, and is kept. The island inside
!>     the bore, the node after the anchor on the bore's wall: the walk does
!>     not arrive (another piece of the front), as on an open front. The
!>     island's chain closed through four lost nodes far in the gas, its
!>     share f set 0.012 of the island below and 0.013 above w - 1/2: the
!>     walk kept, then refused (the anchor stays lost).
!>   * Thin tips: the node 1h from a tip whose half angle has the sine 33/65
!>     stays on the chord; at 3/5 it does not (Newton on the bicubic, which
!>     the edge bends); at 7/25 a node 2.9h away stays, and one 3.5h away
!>     goes by Newton, the tip crossed.
!>   * A node over the bare base: nearer to it than to the front, onto the
!>     base; nearer to the front, onto the front.
!>   * A node lost in the middle of a straight span: left out of the
!>     polyline, it comes back by its u, and none is lost in the next step;
!>     capped 0.4h from the front it is not lost, 0.7h from it it is.
!>   * The refusals of the mirror flags.
!> Tolerances: TOL = 1e-13, as in test_morph_ls_nodes (a few ulps of
!> quantities near 1, through Newton on linear data and the spread's sums);
!> RTOL on the circle, OFFLO and TIPTOL where Newton reads the bicubic near
!> an edge: measured in this test's run, not derived.
program test_morph_ls_nodes_end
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
  real(R8),    parameter :: XT = -0.4921875_R8, YT = 0.234375_R8       ! the origin of half a tooth: (8.25, 27.5) h from X0
  real(R8),    parameter :: XS      = -0.125_R8                        ! the axis of a whole one, 20 h from X0
  real(R8),    parameter :: SA = 0.28_R8, CA = 0.96_R8                 ! 7-24-25: the half angle's sine and cosine
  real(R8),    parameter :: YB      = -12.0_R8                         ! the base (h)
  real(R8),    parameter :: TOL     = 1.0e-13_R8
  real(R8),    parameter :: OFFLO   = 1.0e-5_R8                         ! under Newton's 3.7e-4 h, 0.98 h from a tooth's axis
  real(R8),    parameter :: TIPTOL  = 2.0e-3_R8                         ! over 3.7e-4/SA = 1.33e-3 h, where those nodes' lines cross
  real(R8),    parameter :: RTOL    = 1.0e-3_R8                         ! the bicubic's level off a circle of radius 8 h (h)
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]

  !> A step: the front, one chain, the bodies; lengths in h from (xo, YT).
  type :: scene_t
    real(R8) :: xo = XT                           ! the origin
    real(R8) :: yo = YT                           ! its y
    logical  :: closed = .false.                  ! the chain closed
    real(R8),    allocatable :: bore(:,:)         ! (3,:) a bore's lines, each normal out of it: the gas inside them too
    real(R8) :: ds = 0.5_R8                       ! the stroke
    real(R8),    allocatable :: ln(:,:)           ! (3,:) the lines: n, and n.p = c
    real(R8) :: disc(3) = 0.0_R8                  ! or a round front: its centre and radius
    integer(I4) :: touch(2) = 0                   ! a node of the grid set to 0, the one before it along x to 0.3
    real(R8),    allocatable :: x(:,:)            ! (2,:) the places
    logical,     allocatable :: anc(:), hold(:), inert(:)
    real(R8),    allocatable :: u(:)              ! u set by hand
    real(R8),    allocatable :: r0(:)             ! the anchors' reference ratios set by hand
    real(R8),    allocatable :: p(:,:)            ! (4,:) the planes: point, normal
    logical,     allocatable :: mir(:)
    real(R8),    allocatable :: cas(:,:)          ! (2,:) the casing's vertices, the propellant on the left
    real(R8) :: rot(2) = [ 1.0_R8, 0.0_R8 ]       ! the scene turned about its origin: the angle's cosine and sine
    logical  :: mark = .false.                    ! a bend on each side of every anchor, far beyond the windows
  end type scene_t

  type(morph_ls_front_t)       :: front
  type(morph_aabb_t)           :: tree
  type(morph_ls_fill_gather_t) :: gath
  type(morph_ls_nodes_t)       :: nodes
  type(morph_ls_nodes_count_t) :: cnt
  type(morph_status_t)         :: st
  real(R8),    allocatable :: r(:,:)              ! the places after a step (h), the scene's way round
  logical,     allocatable :: anc(:), ine(:)
  logical     :: alive(2)
  integer(I4) :: nfail, side

  nfail = 0
  write(*,'(A)') '== Morph wall nodes, the end of a wall =='
  do side = 1, 2
    call walk ()
    call walk_far ()
    call walk_round ()
    call burnout ()
    call casing_sides ()
    call face ()
    call face_anchors ()
    call finished ()
    call no_node_left ()
    call stays ()
    call behind_free ()
    call behind_held ()
    call behind_and_lost ()
    call whole_tip ()
    call whole_top ()
    call crossed_over ()
    call round_walk ()
    call thin ()
    call over_the_base ()
    call lost_inside ()
  enddo
  side = 1
  call refusals ()
  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' WALL END CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all wall end checks PASS'

contains

  subroutine check ( cond, what )
    logical,          intent(in) :: cond
    character(len=*), intent(in) :: what
    character(len=*), parameter :: WHERE_(2) = [ 'first end', 'last end ' ]
    if ( cond ) then
      write(*,'(6A)') '   ', what, ' (', trim(WHERE_(side)), ')', ': PASS'
    else
      write(*,'(5A)') '   FAIL ', what, ' (', trim(WHERE_(side)), ')'
      nfail = nfail + 1
    endif
  end subroutine check


  !> A place of the scene (h from its origin) as it lies on the grid; on side
  !> 2 reflected about the grid line x = XS.
  function at ( s, p ) result ( q )
    type(scene_t), intent(in) :: s
    real(R8),      intent(in) :: p(2)
    real(R8) :: q(2)
    q = [ s%xo + (s%rot(1)*p(1) - s%rot(2)*p(2))*H, s%yo + (s%rot(2)*p(1) + s%rot(1)*p(2))*H ]
    if ( side == 2 ) q(1) = 2.0_R8*XS - q(1)
  end function at


  !> And back.
  function back ( s, q ) result ( p )
    type(scene_t), intent(in) :: s
    real(R8),      intent(in) :: q(2)
    real(R8) :: p(2)
    p = q
    if ( side == 2 ) p(1) = 2.0_R8*XS - q(1)
    p = [ (p(1) - s%xo)/H, (p(2) - s%yo)/H ]
    p = [ s%rot(1)*p(1) + s%rot(2)*p(2), s%rot(1)*p(2) - s%rot(2)*p(1) ]
  end function back


  !> A vector of the scene on the grid.
  function dir ( s, v ) result ( w )
    type(scene_t), intent(in) :: s
    real(R8),      intent(in) :: v(2)
    real(R8) :: w(2)
    w = [ s%rot(1)*v(1) - s%rot(2)*v(2), s%rot(2)*v(1) + s%rot(1)*v(2) ]
    if ( side == 2 ) w(1) = -w(1)
  end function dir


  !> The scene's front, tree and gather; every block active, one rank.
  subroutine build ( s )
    type(scene_t), intent(in)     :: s
    type(morph_ls_grid_t)         :: grid
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)          :: sb
    real(R8), allocatable :: full(:,:), phi(:,:,:)
    real(R8)    :: p(2)
    integer(I4) :: i, j, k, b, n1, n2, i2
    n1 = NBN*NBLK(1)
    n2 = NBN*NBLK(2)
    allocate( full(n1,n2) )
    do j = 1, n2
      do i = 1, n1
        p = back ( s, [ X0(1) + real(i-1, R8)*H, X0(2) + real(j-1, R8)*H ] )
        if ( s%disc(3) > 0.0_R8 ) then
          full(i,j) = H*(sqrt((p(1) - s%disc(1))**2 + (p(2) - s%disc(2))**2) - s%disc(3))
        else
          full(i,j) = H*maxval( [ (s%ln(1,k)*p(1) + s%ln(2,k)*p(2) - s%ln(3,k), k = 1, size(s%ln,2)) ] )
        endif
        if ( allocated(s%bore) ) full(i,j) = min( full(i,j), &
          -H*maxval( [ (s%bore(1,k)*p(1) + s%bore(2,k)*p(2) - s%bore(3,k), k = 1, size(s%bore,2)) ] ) )
      enddo
    enddo
    if ( s%touch(1) > 0 ) then
      i  = s%touch(1)
      i2 = i - 1
      if ( side == 2 ) then                        ! the column reflected about XS, the 21st
        i  = 42 - i
        i2 = i + 1
      endif
      full(i,s%touch(2))  = 0.0_R8
      full(i2,s%touch(2)) = 0.3_R8*H
    endif
    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NBLK(1)*NBLK(2)) ], ex, sb, x0=X0 )
    if ( .not. sb%ok() ) call check ( .false., 'the grid: ' // trim(sb%message) )
    allocate( phi(NBN, NBN, size(grid%blk)) )
    call Morph_LS_Grid_Scatter ( grid, full, phi, sb )
    if ( .not. sb%ok() ) call check ( .false., 'the scatter: ' // trim(sb%message) )
    call Morph_LS_Contour ( grid, ex, phi, front, sb )
    if ( .not. sb%ok() ) call check ( .false., 'the contour: ' // trim(sb%message) )
    call Morph_AABB_Build ( tree, front, sb )
    if ( .not. sb%ok() ) call check ( .false., 'the tree: ' // trim(sb%message) )
    call Morph_LS_Fill_Gather ( grid, ex, phi, gath, sb )
    if ( .not. sb%ok() ) call check ( .false., 'the gather: ' // trim(sb%message) )
  end subroutine build


  !> The scene's chain started (nodes), and its first step: cnt from zero, r,
  !> anc, ine and alive the scene's way round.
  subroutine step ( s )
    type(scene_t), intent(in) :: s
    real(R8)    :: x(2, size(s%x,2))
    logical     :: a(size(s%x,2))
    integer(I4) :: k, n
    n = size(s%x,2)
    a = .false.
    if ( allocated(s%anc) ) a = s%anc
    do k = 1, n
      x(:,turned(k,n)) = at(s, s%x(:,k))
    enddo
    if ( side == 2 ) a = a(n:1:-1)
    call build ( s )
    call Morph_LS_Nodes_Init ( nodes, x, [ 1, n + 1 ], [ s%closed ], a, H, st )
    if ( .not. st%ok() ) call check ( .false., 'a test chain: ' // trim(st%message) )
    if ( allocated(s%inert) ) then
      do k = 1, n
        nodes%inert(turned(k,n)) = s%inert(k)
      enddo
    endif
    if ( allocated(s%u) ) then
      do k = 1, n
        nodes%u(turned(k,n)) = s%u(k)
        if ( side == 2 .and. s%u(k) > 0.0_R8 ) nodes%u(turned(k,n)) = 1.0_R8 - s%u(k)
      enddo
    endif
    if ( allocated(s%r0) ) then                    ! the side before over the side after: turned round, its inverse
      do k = 1, n
        nodes%r0(turned(k,n)) = s%r0(k)
        if ( side == 2 .and. s%r0(k) > 0.0_R8 ) nodes%r0(turned(k,n)) = 1.0_R8/s%r0(k)
      enddo
    endif
    if ( s%mark ) then                             ! through the points 3 lengths away along n: every node inside
      do k = 1, n
        if ( .not. nodes%anchor(k) ) cycle
        nodes%bend_on(:,k)  = .true.
        nodes%bend_cvx(:,k) = [ .false., .true. ]
        nodes%bend_n(:,1,k) = [ -1.0_R8, 0.0_R8 ]
        nodes%bend_n(:,2,k) = [ 1.0_R8, 0.0_R8 ]
        nodes%bend_x(:,1,k) = nodes%x(:,k) + 3.0_R8*nodes%bend_n(:,1,k)
        nodes%bend_x(:,2,k) = nodes%x(:,k) + 3.0_R8*nodes%bend_n(:,2,k)
      enddo
    endif
    cnt = morph_ls_nodes_count_t()
    call again ( s )
  end subroutine step


  !> One more step of the nodes on the scene's front, the passings on.
  subroutine again ( s )
    type(scene_t), intent(in) :: s
    type(morph_ls_front_t) :: casing
    type(morph_status_t)   :: sc
    real(R8), allocatable :: pp(:,:), pn(:,:), v(:,:)
    logical,  allocatable :: hold(:)
    integer(I4) :: k, n, m
    n = size(s%x,2)
    allocate( pp(2,size(s%p,2)), pn(2,size(s%p,2)), hold(n) )
    do k = 1, size(s%p,2)
      pp(:,k) = at(s, s%p(1:2,k))
      pn(:,k) = dir(s, s%p(3:4,k))
    enddo
    hold = .false.
    if ( allocated(s%hold) ) hold = s%hold
    if ( side == 2 ) hold = hold(n:1:-1)
    if ( allocated(s%cas) ) then
      m = size(s%cas,2)
      allocate( v(2,m) )
      do k = 1, m
        v(:,turned(k,m)) = at(s, s%cas(:,k))
      enddo
      call Morph_LS_Front_Init ( v, reshape( [ (k, k + 1, k = 1, m - 1) ], [ 2, m - 1 ] ), casing, sc )
      if ( .not. sc%ok() ) call check ( .false., 'a test casing: ' // trim(sc%message) )
      call Morph_LS_Nodes_Step ( nodes, gath, front, tree, s%ds*H, .true., cnt, st, casing=casing, plane_p=pp, plane_n=pn, &
                                 plane_mirror=s%mir, hold=hold )
    else
      call Morph_LS_Nodes_Step ( nodes, gath, front, tree, s%ds*H, .true., cnt, st, plane_p=pp, plane_n=pn, &
                                 plane_mirror=s%mir, hold=hold )
    endif
    if ( allocated(r) ) deallocate( r, anc, ine )
    allocate( r(2,n), anc(n), ine(n) )
    do k = 1, n
      r(:,k) = back(s, nodes%x(:,turned(k,n)))
      anc(k) = nodes%anchor(turned(k,n))
      ine(k) = nodes%inert(turned(k,n))
    enddo
    alive = nodes%alive(:,1)
    if ( side == 2 ) alive = alive(2:1:-1)
  end subroutine again


  pure integer(I4) function turned ( k, n )
    integer(I4), intent(in) :: k, n
    turned = k
    if ( side == 2 ) turned = n + 1 - k
  end function turned


  !> The nodes ja to jb even between the places a and b.
  logical function even ( ja, jb, a, b )
    integer(I4), intent(in) :: ja, jb
    real(R8),    intent(in) :: a(2), b(2)
    integer(I4) :: k
    even = .true.
    do k = ja, jb
      even = even .and. near(k, a + (b - a)*(real(k - ja, R8)/real(jb - ja, R8)))
    enddo
  end function even


  !> The nodes ja to jb from the place a down to b, spaced as a flank's.
  logical function spaced ( ja, jb, a, b )
    integer(I4), intent(in) :: ja, jb
    real(R8),    intent(in) :: a(2), b(2)
    integer(I4) :: k
    spaced = .true.
    do k = 0, abs(jb - ja)
      spaced = spaced .and. near(ja + sign(k, jb - ja), a + (b - a)*part(k, abs(jb - ja)))
    enddo
  end function spaced


  !> The spacing of a flank's nodes from its top: the share of its length after
  !> k of its n sides, 0.3 of it in the first half of them. With an even number
  !> of sides the spacing changes on a node, and the interpolation of its u on
  !> other sides (rules 7 and 9) gives it again.
  pure real(R8) function part ( k, n )
    integer(I4), intent(in) :: k, n
    real(R8) :: t
    t = real(k, R8)/real(n, R8)
    part = merge( 0.6_R8*t, 1.4_R8*t - 0.4_R8, 2*k <= n )
  end function part


  !> The node k at the place p, within TOL of the grid's lengths.
  logical function near ( k, p )
    integer(I4), intent(in) :: k
    real(R8),    intent(in) :: p(2)
    near = all(abs(r(:,k) - p) <= TOL/H)
  end function near


  !> The counts: nothing else fired.
  logical function counted ( missing, capped, consumed, merged, passed, crossed, lost, tips, walked, stopped )
    integer(I4), intent(in), optional :: missing, capped, consumed, merged, passed, crossed, lost, tips, walked, stopped
    counted = is(cnt%missing, missing) .and. is(cnt%capped, capped) .and. is(cnt%consumed, consumed) &
              .and. is(cnt%merged, merged) .and. is(cnt%passed, passed) .and. is(cnt%crossed, crossed) &
              .and. is(cnt%lost, lost) .and. is(cnt%tips, tips) .and. is(cnt%walked, walked) .and. is(cnt%stopped, stopped) &
              .and. cnt%uncrossed == 0
  end function counted


  logical function is ( n, m )
    integer(I4), intent(in)           :: n
    integer(I4), intent(in), optional :: m
    is = n == 0
    if ( present(m) ) is = n == m
  end function is


  !> The line through (px, py) with the normal (nx, ny) toward the fluid.
  function line ( nx, ny, px, py ) result ( l )
    real(R8), intent(in) :: nx, ny, px, py
    real(R8) :: l(3)
    l = [ nx, ny, nx*px + ny*py ]
  end function line


  !> Half a tooth without its top: the flank from (w, 0) down to the base at
  !> bot, the front the same flank after the stroke t; the symmetry plane X = 0
  !> and the base, an inert plane. n sides on the flank.
  subroutine flank ( s, w, t, n, bot )
    type(scene_t), intent(out) :: s
    real(R8),      intent(in)  :: w, t, bot
    integer(I4),   intent(in)  :: n
    integer(I4) :: k
    s%ds  = t
    s%ln  = reshape( line(CA, SA, w - t*CA, -t*SA), [ 3, 1 ] )
    s%x   = reshape( [ (w - SA*bot*part(k, n)/CA, bot*part(k, n), k = 0, n) ], [ 2, n + 1 ] )
    s%p   = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 0.0_R8, bot, 0.0_R8, 1.0_R8 ], [ 4, 2 ] )
    s%mir = [ .true., .false. ]
  end subroutine flank


  !> The flank's tip recedes from Y = 0 to -t/SA in a step t = 1/2: 1.79 h,
  !> beyond 3 t. The two nodes next to the end, 0.75 and 1.5 h down the flank,
  !> end behind the plane (the flank there passes it up to t CA/SA = 1.71 h
  !> down): lost. The end found by the walk; every node between it and the
  !> base's contact ((12 SA - t)/CA, -12) in its place. The same with the
  !> base given before the symmetry plane, and with the scene turned by the
  !> angle of 3-4-5, where no plane lies along a grid line.
  subroutine walk ()
    type(scene_t) :: s
    integer(I4)   :: q
    do q = 2, 3
      call flank ( s, 0.0_R8, 0.5_R8, 10, YB )
      if ( q == 2 ) then
        s%p   = s%p(:,[ 2, 1 ])
        s%mir = [ .false., .true. ]
      else
        s%rot = [ 0.8_R8, 0.6_R8 ]
      endif
      call step ( s )
      call check ( st%ok() .and. counted(walked=1, lost=2) .and. all(alive) .and. .not. any(ine) &
                   .and. spaced(1, 11, [ 0.0_R8, -0.5_R8/SA ], [ (12.0_R8*SA - 0.5_R8)/CA, YB ]), &
                   'a tip on the symmetry plane, ' // trim(merge('that plane the second of the two', &
                   'turned by 36.87 degrees         ', q == 2)) // ': the same end, lost nodes and places' )
    enddo
    call flank ( s, 0.0_R8, 0.5_R8, 10, YB )
    call step ( s )
    call check ( st%ok() .and. counted(walked=1, lost=2) .and. all(alive), &
                 'a tip on the symmetry plane faster than 3 strokes: the end walked along the front, two nodes lost' )
    call check ( spaced(1, 11, [ 0.0_R8, -0.5_R8/SA ], [ (12.0_R8*SA - 0.5_R8)/CA, YB ]), &
                 'a tip on the symmetry plane: the end at the front''s crossing with the plane, the nodes in order after it' )
    call check ( .not. any(ine), 'a tip on the symmetry plane: no node inert' )
  end subroutine walk


  !> The same end 4 h from the front (its stencil not gathered), the others on
  !> the front, the base at Y = -24: the end at Y = -4/SA, 14.3 h along the
  !> plane. The same turned by the angle of 3-4-5.
  subroutine walk_far ()
    type(scene_t) :: s
    integer(I4)   :: k, q
    real(R8)      :: a(2), b(2)
    do q = 1, 2
    call flank ( s, 0.0_R8, 4.0_R8, 5, -24.0_R8 )
    if ( q == 2 ) s%rot = [ 0.8_R8, 0.6_R8 ]
    a = [ 0.0_R8, -4.0_R8/SA ]
    b = [ (24.0_R8*SA - 4.0_R8)/CA, -24.0_R8 ]
    do k = 2, 6
      s%x(:,k) = a + (b - a)*real(k - 1, R8)/5.0_R8
    enddo
    s%u  = [ (real(k, R8)/5.0_R8, k = 0, 5) ]
    s%u(6) = 0.0_R8
    s%ds = 1.0_R8
    call step ( s )
    call check ( st%ok() .and. counted(missing=1, walked=1) .and. all(alive) .and. even(1, 6, a, b), &
                 'an end on the symmetry plane with no gathered phi' // trim(merge('                         ', &
                 ', turned by 36.87 degrees', q == 1)) // ': walked from its neighbour to the crossing' )
    enddo
  end subroutine walk_far


  !> A round front of radius 8 h about (6, -8), at rest: it meets the
  !> symmetry plane X = 0 at Y = sqrt(28) - 8 = -2.71. The end 1.5 h above
  !> that, beyond the 3 strokes of 0.3 h: walked along the front's segments to
  !> the plane, then by Newton along the plane onto the level of the bicubic.
  subroutine walk_round ()
    type(scene_t) :: s
    integer(I4)   :: k
    real(R8)      :: c
    s%ds   = 0.3_R8
    s%disc = [ 6.0_R8, -8.0_R8, 8.0_R8 ]
    allocate( s%x(2,8) )
    s%x(:,1) = [ 0.0_R8, -1.2_R8 ]
    do k = 0, 6
      c = (acos(-0.75_R8) - 0.15_R8)*(1.0_R8 - real(k, R8)/6.0_R8)
      s%x(:,k+2) = [ 6.0_R8 + 8.0_R8*cos(c), -8.0_R8 + 8.0_R8*sin(c) ]
    enddo
    s%p   = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 14.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [ 4, 2 ] )
    s%mir = [ .true., .false. ]
    call step ( s )
    call check ( st%ok() .and. cnt%walked == 1 .and. cnt%consumed == 0 .and. all(alive) .and. abs(r(1,1)) <= TOL/H &
                 .and. abs(norm2(r(:,1) - [ 6.0_R8, -8.0_R8 ]) - 8.0_R8) <= RTOL, &
                 'a round front that meets the symmetry plane: the end walked to the crossing, then by Newton onto the level' )
  end subroutine walk_round


  !> A flat floor 0.2 h over the base, between two symmetry planes X = 0 and
  !> 10; the step 0.3: the front 0.1 h below the base, every node on it.
  subroutine burnout ()
    type(scene_t) :: s
    integer(I4)   :: k
    s%ds  = 0.3_R8
    s%ln  = reshape( line(0.0_R8, 1.0_R8, 0.0_R8, YB - 0.1_R8), [ 3, 1 ] )
    s%x   = reshape( [ (1.25_R8*real(k, R8), YB + 0.2_R8, k = 0, 8) ], [ 2, 9 ] )
    s%p   = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 10.0_R8, 0.0_R8, -1.0_R8, 0.0_R8, &
                       0.0_R8, YB, 0.0_R8, 1.0_R8 ], [ 4, 3 ] )
    s%mir = [ .true., .true., .false. ]
    call step ( s )
    call check ( st%ok() .and. counted(stopped=2) .and. all(alive) .and. all(ine) &
                 .and. even(1, 9, [ 0.0_R8, YB ], [ 10.0_R8, YB ]), &
                 'a floor that burns through an inert plane: the ends stop on it, every node there, inert' )
    s%p   = s%p(:,1:2)                             ! a casing: a vertex below X = 0, its last side at Y = -11.95 at X = 10
    s%mir = [ .true., .true. ]
    s%cas = reshape( [ -5.0_R8, YB, 0.0_R8, YB, 6.0_R8, YB, 14.0_R8, YB + 0.1_R8 ], [ 2, 4 ] )
    call step ( s )
    call check ( st%ok() .and. counted(stopped=2) .and. all(alive) .and. all(ine) .and. near(1, [ 0.0_R8, YB ]) &
                 .and. near(9, [ 10.0_R8, YB + 0.05_R8 ]), &
                 'a floor that burns through the casing: the ends stop at its vertex and on its slope' )
    call check ( all(abs(r(2,:) - YB - 0.0125_R8*max(r(1,:) - 6.0_R8, 0.0_R8)) <= TOL/H) &
                 .and. all(abs(r(1,:) - [ (1.25_R8*real(k, R8), k = 0, 8) ]) <= 1.0e-3_R8), &
                 'a floor that burns through the casing: every node on it' )
  end subroutine burnout


  !> burnout's floor and symmetry planes over other bodies.
  !>   A plane through (0, -11.9) that falls by 7 in 24 to the right, over the
  !> base: the first end stops on it, where its way leaves the propellant, not
  !> at its nearest point from where Newton ends; the last one on the base.
  !>   A casing whose side from (6, -12) to (10.5, -11.944) meets the plane X =
  !> 10 at Y = -12 + 0.056 4/4.5: the last end stops there. The lines of two
  !> other sides meet that plane higher, at Y = -11.85, beyond the sides' own
  !> ends; after the first one the casing folds back across the plane twice.
  !>   A trough, the ends on its walls: each slides past the corner and is
  !> cut back to it; nothing stopped it.
  subroutine casing_sides ()
    type(scene_t) :: s
    integer(I4)   :: k, q
    s%ds  = 0.3_R8
    s%ln  = reshape( line(0.0_R8, 1.0_R8, 0.0_R8, YB - 0.1_R8), [ 3, 1 ] )
    s%x   = reshape( [ (1.25_R8*real(k, R8), YB + 0.2_R8, k = 0, 8) ], [ 2, 9 ] )
    s%p   = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 10.0_R8, 0.0_R8, -1.0_R8, 0.0_R8, &
                       0.0_R8, YB + 0.1_R8, SA, CA, 0.0_R8, YB, 0.0_R8, 1.0_R8 ], [ 4, 4 ] )
    s%mir = [ .true., .true., .false., .false. ]
    call step ( s )
    call check ( st%ok() .and. cnt%stopped == 2 .and. all(alive) .and. near(1, [ 0.0_R8, YB + 0.1_R8 ]) &
                 .and. near(9, [ 10.0_R8, YB ]), 'two inert planes on an end''s way: it stops where it leaves the first' )
    s%p   = s%p(:,1:2)
    s%mir = [ .true., .true. ]
    s%cas = reshape( [ -5.0_R8, YB, 0.0_R8, YB, 5.0_R8, YB + 0.075_R8, 6.0_R8, YB, 10.5_R8, YB + 0.056_R8, 9.5_R8, YB - 0.02_R8, &
                       10.5_R8, YB - 0.06_R8, 11.0_R8, YB + 0.16_R8, 15.0_R8, YB + 0.2_R8 ], [ 2, 9 ] )
    do q = 1, 2
      if ( q == 2 ) s%rot = [ 0.8_R8, 0.6_R8 ]
      call step ( s )
      call check ( st%ok() .and. cnt%stopped == 2 .and. all(alive) .and. near(1, [ 0.0_R8, YB ]) &
                   .and. near(9, [ 10.0_R8, YB + 0.056_R8*(4.0_R8/4.5_R8) ]), 'a casing with sides whose lines an end''s way ' // &
                   'meets first, and a fold' // trim(merge('                         ', ', turned by 36.87 degrees', q == 1)) // &
                   ': it stops on the first side it leaves by' )
    enddo
    s%rot = [ 1.0_R8, 0.0_R8 ]
    deallocate( s%p, s%mir )
    allocate( s%p(4,0), s%mir(0) )
    s%cas = reshape( [ 0.0_R8, 5.0_R8, 0.0_R8, YB, 10.0_R8, YB, 10.0_R8, 5.0_R8 ], [ 2, 4 ] )
    call step ( s )
    call check ( st%ok() .and. counted() .and. all(alive) .and. all(ine) .and. even(1, 9, [ 0.0_R8, YB ], [ 10.0_R8, YB ]), &
                 'ends on the walls of a trough that burns through: past the corners and cut back to them, not stopped' )
  end subroutine casing_sides


  !> A face X = 9.8 that burns toward the symmetry plane X = 10, its ends on
  !> two inert bodies, Y = -12 and 0; the step 0.3: the front at X = 10.1.
  subroutine face ()
    type(scene_t) :: s
    integer(I4)   :: k, q
    s%ds  = 0.3_R8
    s%ln  = reshape( line(-1.0_R8, 0.0_R8, 10.1_R8, 0.0_R8), [ 3, 1 ] )
    s%x   = reshape( [ (9.8_R8, YB + 1.5_R8*real(k, R8), k = 0, 8) ], [ 2, 9 ] )
    do q = 1, 2
      if ( q == 1 ) then
        s%p   = reshape( [ 10.0_R8, 0.0_R8, -1.0_R8, 0.0_R8, 0.0_R8, YB, 0.0_R8, 1.0_R8, &
                           0.0_R8, 0.0_R8, 0.0_R8, -1.0_R8 ], [ 4, 3 ] )
        s%mir = [ .true., .false., .false. ]
      else                                         ! the base a casing
        s%p   = s%p(:,[ 1, 3 ])
        s%mir = [ .true., .false. ]
        s%cas = reshape( [ -2.0_R8, YB, 15.0_R8, YB ], [ 2, 2 ] )
      endif
      call step ( s )
      call check ( st%ok() .and. counted(stopped=2, lost=7) .and. all(alive) .and. ine(1) .and. ine(9) .and. .not. any(ine(2:8)) &
                   .and. even(1, 9, [ 10.0_R8, YB ], [ 10.0_R8, 0.0_R8 ]), &
                   'a face that reaches the symmetry plane, ' // trim(merge('two inert planes', 'a casing below  ', q == 1)) // &
                   ': the ends stop on it, every node there, none inert between them' )
    enddo
  end subroutine face


  !> A face X = -2.2 that burns to X = -1.9, past the symmetry plane X = -2,
  !> its ends on the inert planes Y = -12 and 0, nodes 0, 1, 3, 4.5, 6, 7.5, 9,
  !> 11.5 and 12 h up it, anchors at the third and the seventh. Every anchor
  !> is behind the plane: each goes with its side toward the end nearer to it,
  !> the first to the first end (3 h against 9), the second to the last. The
  !> span between them is even, so both stretches leave the nodes even. Then
  !> turned by a right angle: the plane along the other grid lines.
  subroutine face_anchors ()
    type(scene_t) :: s
    integer(I4)   :: k, q
    real(R8), parameter :: UP(9) = [ 0.0_R8, 1.0_R8, 3.0_R8, 4.5_R8, 6.0_R8, 7.5_R8, 9.0_R8, 11.5_R8, 12.0_R8 ]
    s%ds  = 0.3_R8
    s%ln  = reshape( line(-1.0_R8, 0.0_R8, -1.9_R8, 0.0_R8), [ 3, 1 ] )
    s%x   = reshape( [ (-2.2_R8, YB + UP(k), k = 1, 9) ], [ 2, 9 ] )
    s%anc = [ (k == 3 .or. k == 7, k = 1, 9) ]
    s%p   = reshape( [ -2.0_R8, 0.0_R8, -1.0_R8, 0.0_R8, 0.0_R8, YB, 0.0_R8, 1.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, -1.0_R8 ], [ 4, 3 ] )
    s%mir = [ .true., .false., .false. ]
    do q = 1, 2
      if ( q == 2 ) s%rot = [ 0.0_R8, 1.0_R8 ]
      call step ( s )
      call check ( st%ok() .and. counted(merged=2, stopped=2, lost=7) .and. all(alive) .and. .not. any(anc) &
                   .and. even(1, 9, [ -2.0_R8, YB ], [ -2.0_R8, 0.0_R8 ]), 'every anchor behind the symmetry plane' // &
                   trim(merge('                         ', ', turned by a right angle', q == 1)) // &
                   ': each goes toward the end nearer to it' )
    enddo
  end subroutine face_anchors


  !> Ends on the symmetry plane whose front does not come back to it.
  subroutine finished ()
    type(scene_t) :: s
    integer(I4)   :: k
    real(R8)      :: c, g(2)
    real(R8), parameter :: PI = 3.14159265358979323846_R8
    ! a face X = 4 along the plane: the walk goes up to the front's end
    s%ds  = 0.3_R8
    s%ln  = reshape( line(1.0_R8, 0.0_R8, 4.0_R8, 0.0_R8), [ 3, 1 ] )
    s%x   = reshape( [ 0.0_R8, 0.0_R8, (4.0_R8, YB*real(k, R8)/6.0_R8, k = 0, 6) ], [ 2, 8 ] )
    s%p   = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 0.0_R8, YB, 0.0_R8, 1.0_R8 ], [ 4, 2 ] )
    s%mir = [ .true., .false. ]
    call step ( s )
    call check ( st%ok() .and. counted(missing=1, consumed=1) .and. .not. alive(1) .and. alive(2) &
                 .and. near(1, [ 0.0_R8, 0.0_R8 ]) .and. even(2, 8, [ 4.0_R8, 0.0_R8 ], [ 4.0_R8, YB ]), &
                 'a face along the symmetry plane: the front ends before the plane, the end finished in its place' )
    call again ( s )
    call check ( st%ok() .and. counted(missing=1, consumed=1) .and. .not. alive(1) .and. near(1, [ 0.0_R8, 0.0_R8 ]), &
                 'an end finished stays so in the next step, not counted again' )
    ! the same face with an anchor at its corner, the side from the end 4 h long against 2 h after it, the reference 8:
    ! R/r0 = 1/4 < gB = 3/7, the anchor goes, the side toward the end its giver; the end finishes in this step, so every
    ! node keeps its place
    s%anc = [ (k == 2, k = 1, 8) ]
    s%r0  = [ (merge(8.0_R8, 0.0_R8, k == 2), k = 1, 8) ]
    call step ( s )
    call check ( st%ok() .and. cnt%consumed == 1 .and. cnt%merged == 1 .and. cnt%passed == 0 .and. .not. alive(1) .and. alive(2) &
                 .and. .not. any(anc) .and. near(1, [ 0.0_R8, 0.0_R8 ]) .and. even(2, 8, [ 4.0_R8, 0.0_R8 ], [ 4.0_R8, YB ]), &
                 'a union beside an end that finishes in the same step: every node keeps its place' )
    deallocate( s%anc, s%r0 )
    ! a round front, 2 h off the plane: the walk comes round; the last end on an inert plane that touches it
    s%disc = [ 10.0_R8, -10.0_R8, 8.0_R8 ]
    s%x(:,1) = [ 0.0_R8, -10.0_R8 ]
    do k = 0, 6
      c = PI*(1.0_R8 - real(k, R8)/6.0_R8)
      s%x(:,k+2) = [ 10.0_R8 + 8.0_R8*cos(c), -10.0_R8 + 8.0_R8*sin(c) ]
    enddo
    s%p(:,2) = [ 18.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ]
    call step ( s )
    call check ( st%ok() .and. cnt%consumed == 1 .and. cnt%walked == 0 .and. .not. alive(1) .and. alive(2) &
                 .and. near(1, [ 0.0_R8, -10.0_R8 ]), &
                 'a round front off the symmetry plane: the walk comes round, the end finished' )
    ! the flank of walk with a vertex where four segments meet between the first node kept and the crossing: the node
    ! of the grid at (0.75, -6.5), solid as those above and below it, set to 0, the one at (-0.25, -6.5) made fluid
    call flank ( s, 0.0_R8, 0.5_R8, 10, YB )
    s%x  = s%x(:,[ 1, 9, 10, 11 ])
    call step ( s )
    g = r(:,1)
    call check ( st%ok() .and. counted(walked=1) .and. all(alive) .and. near(1, [ 0.0_R8, -0.5_R8/SA ]), &
                 'a long walk, from a node 9 h below the plane''s old contact' )
    s%touch = [ 10, 22 ]
    call step ( s )
    call check ( st%ok() .and. cnt%consumed == 1 .and. cnt%walked == 0 .and. .not. alive(1) .and. near(1, [ 0.0_R8, 0.0_R8 ]) &
                 .and. g(2) < 0.0_R8, 'the same walk with a vertex of four segments on the way: it ends there, the end finished' )
    ! the first node kept 5.28 h down the flank, above that vertex, the next one below it: the walk starts from the first
    call flank ( s, 0.0_R8, 0.5_R8, 10, YB )
    s%x  = s%x(:,[ 1, 7, 10, 11 ])
    s%touch = [ 10, 22 ]
    call step ( s )
    call check ( st%ok() .and. cnt%walked == 1 .and. cnt%consumed == 0 .and. all(alive) .and. near(1, [ 0.0_R8, -0.5_R8/SA ]), &
                 'a vertex of four segments beyond the first node kept: the walk starts from that node, and arrives' )
  end subroutine finished


  !> The flank down to a base at Y = -4, in one step of 1.2 h: the tip 0.29 h
  !> below the base, every inner node behind the plane: no node to walk from,
  !> the end finished; the last end slides on the base and stops on the plane.
  subroutine no_node_left ()
    type(scene_t) :: s
    call flank ( s, 0.0_R8, 1.2_R8, 4, -4.0_R8 )
    call step ( s )
    call check ( st%ok() .and. cnt%lost == 3 .and. cnt%consumed == 1 .and. cnt%stopped == 1 .and. cnt%walked == 0 &
                 .and. .not. alive(1) .and. alive(2) .and. near(1, [ 0.0_R8, 0.0_R8 ]) .and. near(5, [ 0.0_R8, -4.0_R8 ]), &
                 'half a tooth burnt in one step: no node left to walk from, the end finished; the other stops on the plane' )
    s%inert = [ .false., .false., .false., .true., .false. ]
    call step ( s )
    call check ( st%ok() .and. cnt%lost == 2 .and. cnt%consumed == 1 .and. cnt%walked == 0 .and. .not. alive(1) &
                 .and. near(1, [ 0.0_R8, 0.0_R8 ]), 'the same with an inert node on the flank: not walked from, the end finished' )
  end subroutine no_node_left


  !> A floor that falls by 1 h in a step of 0.3 (beyond 3 strokes), its ends on
  !> the casing (a trough), and on two inert planes: they stay, alive; the
  !> inner nodes on the front.
  subroutine stays ()
    type(scene_t) :: s
    integer(I4)   :: k, q
    s%ds  = 0.3_R8
    s%ln  = reshape( line(0.0_R8, 1.0_R8, 0.0_R8, -5.0_R8), [ 3, 1 ] )
    s%x   = reshape( [ (1.25_R8*real(k, R8), -4.0_R8, k = 0, 8) ], [ 2, 9 ] )
    do q = 1, 2
      if ( q == 1 ) then
        s%cas = reshape( [ 0.0_R8, 5.0_R8, 0.0_R8, YB, 10.0_R8, YB, 10.0_R8, 5.0_R8 ], [ 2, 4 ] )
        allocate( s%p(4,0), s%mir(0) )
      else
        deallocate( s%cas )
        s%p   = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 10.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [ 4, 2 ] )
        s%mir = [ .false., .false. ]
      endif
      call step ( s )
      call check ( st%ok() .and. counted(capped=7) .and. all(alive) .and. near(1, [ 0.0_R8, -4.0_R8 ]) &
                   .and. near(9, [ 10.0_R8, -4.0_R8 ]) .and. all(abs(r(2,2:8) + 5.0_R8) <= TOL/H), &
                   'an end that Newton does not find on ' // trim(merge('the casing    ', 'an inert plane', q == 1)) // &
                   ' stays, alive' )
    enddo
  end subroutine stays


  !> Half a tooth with a flat top 0.5 h wide, burnt by 1 h: the top's edge
  !> passes the plane, the tip at Y = (0.5 CA - 1)/SA = -1.86 (Newton finds
  !> it), the contact on the base at X = 0.5 + (12 SA - 1)/CA. The top's nodes
  !> and the first two of the flank, 0.75 and 1.5 h down it, end behind the
  !> plane. The flank keeps its own spacing: its u, not the top's, stretch over
  !> the nodes of both. The anchors carry bends, far away: none is left.
  subroutine behind_free ()
    type(scene_t) :: s, f
    real(R8)      :: a(2), b(2)
    call flank ( f, 0.5_R8, 1.0_R8, 10, YB )
    a = [ 0.0_R8, (0.5_R8*CA - 1.0_R8)/SA ]
    b = [ 0.5_R8 + (12.0_R8*SA - 1.0_R8)/CA, YB ]
    s = f
    s%x   = reshape( [ 0.0_R8, 0.0_R8, 0.25_R8, 0.0_R8, reshape(f%x, [ 22 ]) ], [ 2, 13 ] )
    allocate( s%anc(13) )
    s%anc = .false.
    s%anc(3) = .true.
    s%mark   = .true.
    call step ( s )
    call check ( st%ok() .and. counted(merged=1, lost=4) .and. all(alive) .and. .not. any(anc) .and. spaced(1, 13, a, b) &
                 .and. bare(), &
                 'the anchor of a top that passed the symmetry plane goes, its side''s nodes to the flank, spaced as it' )
    s%anc(2) = .true.
    call step ( s )
    call check ( st%ok() .and. counted(merged=2, lost=4) .and. all(alive) .and. .not. any(anc) .and. spaced(1, 13, a, b) &
                 .and. bare(), 'two anchors behind the symmetry plane: both go' )
  end subroutine behind_free


  !> No node keeps what an anchor keeps: reference ratio, directions, bends.
  logical function bare ()
    bare = all(nodes%r0 == 0.0_R8) .and. all(nodes%d0 == 0.0_R8) .and. .not. any(nodes%bend_on) .and. .not. any(nodes%bend_cvx) &
           .and. all(nodes%bend_x == 0.0_R8) .and. all(nodes%bend_n == 0.0_R8)
  end function bare


  !> The same top with its edge held, and with the node before it held too or
  !> alone. The anchors carry bends, far away.
  subroutine behind_held ()
    type(scene_t) :: s, f
    integer(I4)   :: e, eb, j2
    real(R8)      :: a(2), b(2), d(2), v(2)
    call flank ( f, 0.5_R8, 1.0_R8, 10, YB )
    a = [ 0.0_R8, (0.5_R8*CA - 1.0_R8)/SA ]
    b = [ 0.5_R8 + (12.0_R8*SA - 1.0_R8)/CA, YB ]
    s = f
    s%x   = reshape( [ 0.0_R8, 0.0_R8, 0.25_R8, 0.0_R8, reshape(f%x, [ 22 ]) ], [ 2, 13 ] )
    allocate( s%anc(13), s%hold(13) )
    s%anc = .false.
    s%anc(3) = .true.
    s%hold = s%anc
    s%mark = .true.
    call step ( s )
    call check ( st%ok() .and. counted(lost=4) .and. all(alive) .and. count(anc) == 1 .and. anc(3) .and. near(1, a) &
                 .and. near(2, a) .and. spaced(3, 13, a, b), &
                 'a held anchor behind the symmetry plane takes the end''s place, the flank after it' )
    s%anc(2)  = .true.
    s%hold(2) = .true.
    call step ( s )
    call check ( st%ok() .and. counted(lost=4) .and. count(anc) == 2 .and. anc(2) .and. anc(3) .and. near(1, a) .and. near(2, a) &
                 .and. spaced(3, 13, a, b), 'two held anchors behind the symmetry plane: both at the end''s place' )
    s%hold(3) = .false.
    call step ( s )
    e = 3
    if ( side == 2 ) e = 1
    d = dir(s, [ SA, -CA ])
    d = sign(1.0_R8, sum(d*nodes%d0(e:e+1,turned(2,13))))*d         ! a direction, either way round
    call check ( st%ok() .and. counted(merged=1, lost=4) .and. count(anc) == 1 .and. anc(2) .and. near(1, a) &
                 .and. spaced(2, 13, a, b) .and. all(abs(nodes%d0(e:e+1,turned(2,13)) - d) <= TOL) &
                 .and. nodes%r0(turned(2,13)) == 0.0_R8, &
                 'of two anchors behind the plane the held one stays; the free one goes and hands on its flank''s direction' )
    eb = 2                                         ! the bend on the side that went: the free one's, 3 lengths from its old place
    if ( side == 2 ) eb = 1
    j2 = turned(2,13)
    v  = at(s, s%x(:,3)) + 3.0_R8*[ real(2*eb - 3, R8), 0.0_R8 ]
    call check ( nodes%bend_on(eb,j2) .and. ( nodes%bend_cvx(eb,j2) .eqv. eb == 2 ) .and. all(nodes%bend_x(:,eb,j2) == v) &
                 .and. all(nodes%bend_n(:,eb,j2) == [ real(2*eb - 3, R8), 0.0_R8 ]) .and. .not. any(nodes%bend_on(:,turned(3,13))) &
                 .and. all(nodes%d0(:,turned(3,13)) == 0.0_R8), &
                 'the free one hands on its bend beyond too, and keeps none' )
  end subroutine behind_held


  !> behind_free's tooth in strokes of 0.3 h, its front 1 h away: every node
  !> capped after 0.9 h. The top's node at X = 0.1, its edge (an anchor) and
  !> the flank's first node end behind the plane; the flank's second node, an
  !> anchor too, in front of it, not on the level: lost. The first goes with
  !> its side toward the end (rule 9 behind a plane comes first), and the
  !> flank's u between the two, 1/2, stretches over the four sides from the
  !> end: even. The second is put on the front between the end, walked to
  !> the crossing, and the flank's third node. References of 0: no passing.
  subroutine behind_and_lost ()
    type(scene_t) :: s, f
    integer(I4)   :: k
    real(R8)      :: a(2)
    call flank ( f, 0.5_R8, 1.0_R8, 10, YB )
    a = [ 0.0_R8, (0.5_R8*CA - 1.0_R8)/SA ]
    s = f
    s%ds  = 0.3_R8
    s%x   = reshape( [ 0.0_R8, 0.0_R8, 0.1_R8, 0.0_R8, reshape(f%x, [ 22 ]) ], [ 2, 13 ] )
    s%anc = [ (k == 3 .or. k == 5, k = 1, 13) ]
    s%r0  = [ (0.0_R8, k = 1, 13) ]
    call step ( s )
    call check ( st%ok() .and. cnt%merged == 1 .and. cnt%tips == 1 .and. cnt%walked == 1 .and. cnt%passed == 0 .and. all(alive) &
                 .and. count(anc) == 1 .and. anc(5) .and. near(1, a) .and. even(1, 5, a, r(:,5)) &
                 .and. abs(CA*r(1,5) + SA*r(2,5) - (0.5_R8*CA - 1.0_R8)) <= TOL/H .and. r(2,5) < a(2) .and. r(2,5) > -3.0_R8, &
                 'an anchor behind the symmetry plane and a lost one in front of it: the first goes toward the end, then the tip' )
  end subroutine behind_and_lost


  !> A whole tooth about X = 0: the flanks from (-w/2, 0) and (w/2, 0) down to
  !> the base at bot, the front the two after the stroke t. The places (d, i)
  !> at the distance d down the flank i = -1 (left) or 1.
  subroutine tooth ( s, w, t, bot )
    type(scene_t), intent(out) :: s
    real(R8),      intent(in)  :: w, t, bot
    s%xo  = XS
    s%ds  = t
    s%ln  = reshape( [ line(CA, SA, 0.5_R8*w - t*CA, -t*SA), line(-CA, SA, t*CA - 0.5_R8*w, -t*SA) ], [ 3, 2 ] )
    s%p   = reshape( [ 0.0_R8, bot, 0.0_R8, 1.0_R8 ], [ 4, 1 ] )
    s%mir = [ .false. ]
  end subroutine tooth


  pure function down ( w, d, i ) result ( p )
    real(R8),    intent(in) :: w, d
    integer(I4), intent(in) :: i
    real(R8) :: p(2)
    p = [ real(i, R8)*(0.5_R8*w + SA*d), -CA*d ]
  end function down


  !> A sharp tooth burnt by 1 h: its tip from Y = 0 to -1/SA = -3.57; the base
  !> met at X = (12 SA - 1)/CA on both sides. First with 8 sides per flank (the
  !> lines of rule 8 cross at the tip), then with two nodes per flank near it,
  !> 2 and 4 h down (no node in the windows): they stay on the chord. No node
  !> ends 3 to 3.57 h from a tip: there the bicubic reads beyond the edge.
  !> Last the anchor alone between the chain's two ends: the tip after the
  !> step lies 8.43 h above their chord.
  subroutine whole_tip ()
    type(scene_t) :: s
    integer(I4)   :: k
    real(R8)      :: p(2), b(2)
    p = [ 0.0_R8, -1.0_R8/SA ]
    b = [ (12.0_R8*SA - 1.0_R8)/CA, YB ]
    call tooth ( s, 0.0_R8, 1.0_R8, YB )
    s%x   = reshape( [ (down(0.0_R8, 12.5_R8*part(k, 8), -1), k = 8, 0, -1), (down(0.0_R8, 12.5_R8*part(k, 8), 1), k = 1, 8) ], &
                     [ 2, 17 ] )
    s%anc = [ (k == 9, k = 1, 17) ]
    call step ( s )
    call check ( st%ok() .and. cnt%tips == 1 .and. cnt%crossed == 1 .and. cnt%uncrossed == 0 .and. cnt%merged == 0 &
                 .and. cnt%consumed == 0 .and. count(anc) == 1 .and. anc(9), &
                 'a whole tip faster than 3 strokes: found, and crossed' )
    call check ( spaced(9, 1, p, [ -b(1), YB ]) .and. spaced(9, 17, p, b), &
                 'a whole tip: its anchor on it, the nodes in their places on both flanks' )
    s%x   = reshape( [ down(0.0_R8, 12.5_R8, -1), down(0.0_R8, 4.0_R8, -1), down(0.0_R8, 2.0_R8, -1), 0.0_R8, 0.0_R8, &
                       down(0.0_R8, 2.0_R8, 1), down(0.0_R8, 4.0_R8, 1), down(0.0_R8, 12.5_R8, 1) ], [ 2, 7 ] )
    s%anc = [ (k == 4, k = 1, 7) ]
    call step ( s )
    call check ( st%ok() .and. cnt%tips == 1 .and. cnt%crossed == 0 .and. cnt%uncrossed == 0 .and. cnt%merged == 0 &
                 .and. near(4, p) .and. near(1, [ -b(1), YB ]) .and. near(7, b), &
                 'a whole tip, its windows empty: the anchor on it, not crossed' )
    call check ( near(3, p + 0.16_R8*([ -b(1), YB ] - p)) .and. near(2, p + 0.32_R8*([ -b(1), YB ] - p)) &
                 .and. near(5, p + 0.16_R8*(b - p)) .and. near(6, p + 0.32_R8*(b - p)), &
                 'a whole tip not crossed: the nodes within 3 h of it stay on the chord' )
    s%x   = reshape( [ down(0.0_R8, 12.5_R8, -1), 0.0_R8, 0.0_R8, down(0.0_R8, 12.5_R8, 1) ], [ 2, 3 ] )
    s%anc = [ .false., .true., .false. ]
    call step ( s )
    call check ( st%ok() .and. cnt%tips == 1 .and. cnt%crossed == 0 .and. cnt%uncrossed == 0 .and. cnt%merged == 0 &
                 .and. near(2, p) .and. near(1, [ -b(1), YB ]) .and. near(3, b), &
                 'a whole tip between the chain''s ends alone: the highest of the front''s vertices from one to the other' )
  end subroutine whole_tip


  !> A flat top 0.5 h wide between two anchors, the flanks 10.5 h long, burnt
  !> by 1 h: gone, the tip at Y = (0.25 CA - 1)/SA = -2.71. The first anchor
  !> stays, or the one held; the other's side (the top's) goes to its flank.
  !> With both held, both at one place near the tip (K is a top's corner, off
  !> the axis).
  subroutine whole_top ()
    real(R8), parameter :: D = 10.5_R8
    type(scene_t) :: s
    integer(I4)   :: k, q, j
    real(R8)      :: p(2), b(2)
    character(len=*), parameter :: WHAT(4) = [ 'both free, the first stays  ', 'the first held, it stays    ', &
                                               'the second held, it stays   ', 'both held, both at one place' ]
    p = [ 0.0_R8, (0.25_R8*CA - 1.0_R8)/SA ]
    b = [ 0.25_R8 + (CA*D*SA - 1.0_R8)/CA, -CA*D ]
    call tooth ( s, 0.5_R8, 1.0_R8, -CA*D )
    s%x    = reshape( [ (down(0.5_R8, D*part(k, 8), -1), k = 8, 0, -1), (down(0.5_R8, D*part(k, 8), 1), k = 0, 8) ], [ 2, 18 ] )
    s%anc  = [ (k == 9 .or. k == 10, k = 1, 18) ]
    do q = 1, 4
      s%hold = [ (( k == 9 .and. (q == 2 .or. q == 4) ) .or. ( k == 10 .and. q >= 3 ), k = 1, 18) ]
      call step ( s )
      if ( q < 4 ) then
        j = 9                                      ! the first of the chain: the second of the scene turned round
        if ( q == 3 .or. ( q == 1 .and. side == 2 ) ) j = 10
        call check ( st%ok() .and. cnt%tips == 1 .and. cnt%merged == 1 .and. cnt%crossed == 1 .and. count(anc) == 1 .and. anc(j) &
                     .and. spaced(j, 1, p, [ -b(1), b(2) ]) .and. spaced(j, 18, p, b), &
                     'a top burnt away between its two anchors, ' // trim(WHAT(q)) // ', crossed on the tip, both flanks spaced' )
      else
        call check ( st%ok() .and. cnt%tips == 1 .and. cnt%merged == 0 .and. count(anc) == 2 .and. anc(9) .and. anc(10) &
                     .and. all(nodes%x(:,9) == nodes%x(:,10)) .and. norm2(r(:,9) - p) <= 0.2_R8, &
                     'a top burnt away between its two anchors, ' // trim(WHAT(q)) )
      endif
    enddo
  end subroutine whole_top


  !> whole_tip's second chain with the two nodes next to the anchor on the new
  !> front, 2 h from its tip, on the other's side: from the one before the
  !> anchor the front walked forward leaves the tip behind and ends; from the
  !> next ones out it arrives.
  subroutine crossed_over ()
    type(scene_t) :: s
    integer(I4)   :: k
    real(R8)      :: p(2), b(2)
    p = [ 0.0_R8, -1.0_R8/SA ]
    b = [ (12.0_R8*SA - 1.0_R8)/CA, YB ]
    call tooth ( s, 0.0_R8, 1.0_R8, YB )
    s%x   = reshape( [ down(0.0_R8, 12.5_R8, -1), down(0.0_R8, 4.0_R8, -1), p + down(0.0_R8, 2.0_R8, 1), 0.0_R8, 0.0_R8, &
                       p + down(0.0_R8, 2.0_R8, -1), down(0.0_R8, 4.0_R8, 1), down(0.0_R8, 12.5_R8, 1) ], [ 2, 7 ] )
    s%anc = [ (k == 4, k = 1, 7) ]
    s%u   = [ 0.0_R8, 0.68_R8, 0.84_R8, 0.0_R8, 0.16_R8, 0.32_R8, 0.0_R8 ]
    call step ( s )
    call check ( st%ok() .and. cnt%tips == 1 .and. near(4, p) .and. near(3, p + 0.16_R8*([ -b(1), YB ] - p)) &
                 .and. near(6, p + 0.32_R8*(b - p)), &
                 'two nodes on the wrong sides of a tip: found from the next ones, the two back in their order' )
  end subroutine crossed_over


  !> Rule 9's walk on a closed front, the origin 19 h above the grid's first
  !> row: whole_tip's tooth on the floor of a bore, the gas inside x = +-15,
  !> y = -16 and 7 at the start (+-16, -17 and 8 after the stroke), one
  !> closed chain round it, its anchor the tip; the nodes next to the anchor
  !> 2.02 h and 2 h down the second flank from the tip after the step, the
  !> first beyond the second along the front: today's walk went round the
  !> bore, to its top wall, 18.9 h away. Then a triangular island, its apex
  !> the tooth's, its base at y = -14 (-15 after the stroke), a chain of four
  !> nodes: the apex, the base's two corners and its middle; and the same
  !> island inside the bore, a node on the bore's side (x = 14, y = -8 at the
  !> start) after the anchor. Last the island's chain closed through (15, -17),
  !> (xt, 8), (-xt, 8), (-15, -17), lost: f = 0.2625 (xt = 1) and 0.2375
  !> (xt = 10), the walk's share of the island w = 0.7503 (this test's run).
  subroutine round_walk ()
    type(scene_t) :: s
    integer(I4)   :: k
    real(R8), parameter :: XT2(2) = [ 1.0_R8, 10.0_R8 ]
    real(R8)      :: p(2), g
    real(R8), allocatable :: bore(:,:)
    p    = [ 0.0_R8, -1.0_R8/SA ]
    bore = reshape( [ line(0.0_R8, -1.0_R8, 0.0_R8, -17.0_R8), line(1.0_R8, 0.0_R8, 16.0_R8, 0.0_R8), &
                      line(0.0_R8, 1.0_R8, 0.0_R8, 8.0_R8), line(-1.0_R8, 0.0_R8, -16.0_R8, 0.0_R8) ], [ 3, 4 ] )
    call tooth ( s, 0.0_R8, 1.0_R8, -18.5_R8 )
    s%yo     = X0(2) + 19.0_R8*H
    s%closed = .true.
    s%bore   = bore
    g = 16.0_R8*SA/CA
    s%x   = reshape( [ down(0.0_R8, 12.5_R8, -1), down(0.0_R8, 4.0_R8, -1), p + down(0.0_R8, 2.02_R8, 1), 0.0_R8, 0.0_R8, &
                       p + down(0.0_R8, 2.0_R8, 1), down(0.0_R8, 4.0_R8, 1), down(0.0_R8, 12.5_R8, 1), g, -16.0_R8, &
                       15.0_R8, -16.0_R8, 15.0_R8, 7.0_R8, -15.0_R8, 7.0_R8, -15.0_R8, -16.0_R8, -g, -16.0_R8 ], [ 2, 13 ] )
    s%anc = [ (k == 4, k = 1, 13) ]
    call step ( s )
    call check ( st%ok() .and. cnt%tips == 1 .and. count(anc) == 1 .and. anc(4) .and. near(4, p), &
                 'a tip on a closed front, its neighbours 0.02 h apart the wrong way: the walk round the bore refused' )
    call tooth ( s, 0.0_R8, 1.0_R8, -18.5_R8 )
    s%yo     = X0(2) + 19.0_R8*H
    s%closed = .true.
    s%ln     = reshape( [ s%ln, line(0.0_R8, -1.0_R8, 0.0_R8, -15.0_R8) ], [ 3, 3 ] )
    g = 14.0_R8*SA/CA
    s%x   = reshape( [ -g, -14.0_R8, 0.0_R8, 0.0_R8, g, -14.0_R8, 0.0_R8, -14.0_R8 ], [ 2, 4 ] )
    s%anc = [ .false., .true., .false., .false. ]
    call step ( s )
    call check ( st%ok() .and. cnt%tips == 1 .and. count(anc) == 1 .and. anc(2) .and. near(2, p), &
                 'an island, the anchor''s neighbours at the base''s corners: the walk over 0.78 of it kept' )
    s%bore = bore
    s%x    = reshape( [ -g, -14.0_R8, 0.0_R8, 0.0_R8, 14.0_R8, -8.0_R8, g, -14.0_R8, 0.0_R8, -14.0_R8 ], [ 2, 5 ] )
    s%anc  = [ .false., .true., .false., .false., .false. ]
    call step ( s )
    call check ( st%ok() .and. cnt%tips == 1 .and. count(anc) == 1 .and. anc(2) .and. near(2, p), &
                 'the island inside the bore, the node after the anchor on the bore: from the next ones out, the tip' )
    do k = 1, 2
      call tooth ( s, 0.0_R8, 1.0_R8, -18.5_R8 )
      s%yo     = X0(2) + 19.0_R8*H
      s%closed = .true.
      s%ln     = reshape( [ s%ln, line(0.0_R8, -1.0_R8, 0.0_R8, -15.0_R8) ], [ 3, 3 ] )
      s%x   = reshape( [ -g, -14.0_R8, 0.0_R8, 0.0_R8, g, -14.0_R8, 15.0_R8, -17.0_R8, XT2(k), 8.0_R8, -XT2(k), 8.0_R8, &
                         -15.0_R8, -17.0_R8 ], [ 2, 7 ] )
      s%anc = [ .false., .true., .false., .false., .false., .false., .false. ]
      call step ( s )
      if ( k == 1 ) then
        call check ( st%ok() .and. cnt%tips == 1 .and. count(anc) == 1 .and. anc(2) .and. near(2, p), &
                     'the island''s walk 0.012 below (f + 1/2) times it: kept' )
      else
        call check ( st%ok() .and. cnt%tips == 0 .and. count(anc) == 1 .and. anc(2) .and. .not. near(2, p), &
                     'the island''s walk 0.013 above (f + 1/2) times it: refused, the anchor stays lost' )
      endif
    enddo
  end subroutine round_walk


  !> Teeth at rest, sharp, a node per flank at the distance d from the tip and
  !> the next one 12 h away. Half angles of sine 33/65, 3/5 and 7/25; with d
  !> under 3 h the windows of rule 8 are empty, at 3.5 h (the fourth) each
  !> holds its node and the tip is crossed, where the lines through the two
  !> nodes meet.
  subroutine thin ()
    real(R8), parameter :: SN(4) = [ 33.0_R8/65.0_R8, 0.6_R8, SA, SA ], CS(4) = [ 56.0_R8/65.0_R8, 0.8_R8, CA, CA ]
    real(R8), parameter :: D(4)  = [ 1.0_R8, 1.0_R8, 2.9_R8, 3.5_R8 ]
    type(scene_t) :: s
    integer(I4)   :: k, q
    real(R8)      :: v(2), off
    do q = 1, 4
      call tooth ( s, 0.0_R8, 0.3_R8, -12.0_R8*CS(q) )
      v = [ SN(q), -CS(q) ]
      s%ln  = reshape( [ line(CS(q), SN(q), 0.0_R8, 0.0_R8), line(-CS(q), SN(q), 0.0_R8, 0.0_R8) ], [ 3, 2 ] )
      s%x   = reshape( [ -12.0_R8*v(1), 12.0_R8*v(2), -D(q)*v(1), D(q)*v(2), 0.0_R8, 0.0_R8, D(q)*v(1), D(q)*v(2), &
                         12.0_R8*v(1), 12.0_R8*v(2) ], [ 2, 5 ] )
      s%anc = [ (k == 3, k = 1, 5) ]
      call step ( s )
      off = max(abs(CS(q)*abs(r(1,2)) + SN(q)*r(2,2)), abs(CS(q)*abs(r(1,4)) + SN(q)*r(2,4)))
      if ( q == 2 ) then
        call check ( st%ok() .and. counted() .and. near(3, [ 0.0_R8, 0.0_R8 ]) .and. off > 1.0e-2_R8 .and. off < 0.2_R8, &
                     'a tip of half angle 36.9 degrees: the node 1 h from it goes by Newton, off the flank' )
      else if ( q == 4 ) then
        call check ( st%ok() .and. counted(crossed=1) .and. all(abs(r(:,3)) <= TIPTOL) .and. off > OFFLO .and. off < 0.2_R8, &
                     'a tip of half angle 16.3 degrees: the node 3.5 h from it goes by Newton, off the flank; the tip crossed' )
      else
        call check ( st%ok() .and. counted() .and. near(3, [ 0.0_R8, 0.0_R8 ]) .and. near(2, [ -D(q)*v(1), D(q)*v(2) ]) &
                     .and. near(4, D(q)*v), trim(merge('a tip of half angle 30.5 degrees: the node 1 h from it  ', &
                     'a tip of half angle 16.3 degrees: the node 2.9 h from it', q == 1)) // ' stays on the chord' )
      endif
    enddo
  end subroutine thin


  !> A front that rises from the base at X = 10 by 3 in 4, the base bare before
  !> it: three nodes on it and two, 0.3 and 0.7 of the way on the chord from
  !> (8, -12) to (11.6, -10.8), all five inert before the step (their places
  !> kept in steps 1 to 4). At 0.3 the base is 0.36 h away, the front 0.84 h;
  !> at 0.7 the other way round.
  subroutine over_the_base ()
    type(scene_t) :: s
    integer(I4)   :: k
    s%ds    = 0.3_R8
    s%ln    = reshape( line(-0.6_R8, 0.8_R8, 10.0_R8, YB), [ 3, 1 ] )
    s%x     = reshape( [ 0.0_R8, YB, 4.0_R8, YB, 8.0_R8, YB, 9.08_R8, YB + 0.36_R8, 10.52_R8, YB + 0.84_R8, 11.6_R8, YB + 1.2_R8, &
                         13.2_R8, YB + 2.4_R8, 18.0_R8, YB + 6.0_R8 ], [ 2, 8 ] )
    s%inert = [ (k <= 5, k = 1, 8) ]
    s%p     = reshape( [ 0.0_R8, YB, 0.0_R8, 1.0_R8, 18.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [ 4, 2 ] )
    s%mir   = [ .false., .false. ]
    call step ( s )
    call check ( st%ok() .and. counted() .and. all(alive) .and. near(4, [ 9.08_R8, YB ]) .and. all(ine(1:4)), &
                 'a node over the bare base, nearer to it than to the front: onto the base, inert' )
    call check ( near(5, [ 10.52_R8 + 0.36_R8*0.6_R8, YB + 0.84_R8 - 0.36_R8*0.8_R8 ]) .and. .not. any(ine(5:8)), &
                 'a node over the bare base, nearer to the front: onto the front, not inert' )
    call check ( all([ (near(k, s%x(:,k)), k = 1, 3) ]) .and. all([ (near(k, s%x(:,k)), k = 6, 8) ]), &
                 'a chain at rest over a bare base: the other nodes stay' )
    s%anc = [ (k == 4, k = 1, 8) ]
    call step ( s )
    call check ( st%ok() .and. near(4, s%x(:,4)) .and. .not. ine(4) .and. all(ine(1:3)), &
                 'an anchor over the bare base, nearer to it than to the front: it stays, not on the base, not inert' )
  end subroutine over_the_base


  !> A floor at rest, its middle node 7 h above it: capped, 6.1 h from the
  !> front, lost; by its u it comes back on the floor, the others stay. In
  !> the next step nothing is lost. The node 1.3 h above the floor, capped
  !> after 0.9 h: 0.4 h from the front, not lost; 1.6 h above it: 0.7 h, lost
  !> (beyond h/2).
  subroutine lost_inside ()
    type(scene_t) :: s
    integer(I4)   :: k
    s%ds     = 0.3_R8
    s%ln     = reshape( line(0.0_R8, 1.0_R8, 0.0_R8, -6.0_R8), [ 3, 1 ] )
    s%x      = reshape( [ (2.0_R8*real(k, R8), -6.0_R8, k = 0, 8) ], [ 2, 9 ] )
    s%x(2,5) = 1.0_R8
    s%u      = [ (real(modulo(k, 8), R8)/8.0_R8, k = 0, 8) ]
    s%p      = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 16.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [ 4, 2 ] )
    s%mir    = [ .true., .true. ]
    call step ( s )
    call check ( st%ok() .and. cnt%lost == 1 .and. all(alive) .and. even(1, 9, [ 0.0_R8, -6.0_R8 ], [ 16.0_R8, -6.0_R8 ]), &
                 'a node lost inside a span: left out of the polyline, back on the front by its u' )
    call again ( s )
    call check ( st%ok() .and. cnt%lost == 1 .and. even(1, 9, [ 0.0_R8, -6.0_R8 ], [ 16.0_R8, -6.0_R8 ]), &
                 'the step after a node was lost: none lost, the count kept' )
    s%x(2,5) = -4.7_R8
    call step ( s )
    call check ( st%ok() .and. cnt%capped == 1 .and. cnt%lost == 0, 'a node capped 0.4 h from the front is not lost' )
    s%x(2,5) = -4.4_R8
    call step ( s )
    call check ( st%ok() .and. cnt%capped == 1 .and. cnt%lost == 1 .and. even(1, 9, [ 0.0_R8, -6.0_R8 ], [ 16.0_R8, -6.0_R8 ]), &
                 'a node capped 0.7 h from the front is lost' )
  end subroutine lost_inside


  !> Mirror flags without planes, or not one per plane: refused, the nodes and
  !> the counts untouched.
  subroutine refusals ()
    type(scene_t) :: s
    type(morph_ls_nodes_t) :: ref
    real(R8) :: pp(2,2), pn(2,2)
    call flank ( s, 0.0_R8, 0.5_R8, 10, YB )
    call step ( s )
    ref = nodes
    cnt = morph_ls_nodes_count_t ( lost=7 )
    pp(:,1) = at(s, s%p(1:2,1))
    pp(:,2) = at(s, s%p(1:2,2))
    pn = s%p(3:4,:)
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, s%ds*H, .true., cnt, st, plane_mirror=[ .true., .false. ] )
    call check ( st%code == MORPH_ERR_SHAPE .and. index(st%message, 'wall nodes: mirror flags without planes') == 1 &
                 .and. all(nodes%x == ref%x) .and. all(nodes%u == ref%u) .and. cnt%lost == 7, &
                 'step refused: mirror flags without planes' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, s%ds*H, .true., cnt, st, plane_p=pp, plane_n=pn, &
                               plane_mirror=[ .true., .false., .true. ] )
    call check ( st%code == MORPH_ERR_SHAPE .and. index(st%message, 'wall nodes: 3 mirror flags for 2 planes') == 1 &
                 .and. all(nodes%x == ref%x) .and. all(nodes%u == ref%u) .and. cnt%lost == 7, &
                 'step refused: one mirror flag too many' )
    call Morph_LS_Nodes_Step ( nodes, gath, front, tree, s%ds*H, .true., cnt, st, plane_p=pp, plane_n=pn, plane_mirror=[ .true. ] )
    call check ( st%code == MORPH_ERR_SHAPE .and. index(st%message, 'wall nodes: 1 mirror flags for 2 planes') == 1 &
                 .and. all(nodes%x == ref%x) .and. all(nodes%u == ref%u) .and. cnt%lost == 7, &
                 'step refused: one mirror flag too few' )
  end subroutine refusals

end program test_morph_ls_nodes_end

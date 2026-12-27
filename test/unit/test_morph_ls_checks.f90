!> Unit test of the checks of a sub-step (Morph_LS_Checks). The fields are
!> written on the whole grid; the expected values come from the geometry or
!> from a labelling of the nodes done here, not from the kernels.
!>   * The walls that touch and the islands gone against a labelling by
!>     flood fill (the fluid nodes joined along their edges and across a
!>     joined saddle, the solid ones with the other diagonal), the regions of
!>     the start found again in those of the end: the fluid regions that
!>     joined and the islands born on one side, the islands gone and the
!>     fluid regions born on the other; and against the values of each case:
!>     two regions that join, a ring that closes, an island that burns out,
!>     a join and an island in one step, saddles joined and split both ways
!>     and at a centre of exactly 0, exact zeros and -0.0, a fluid node back
!>     to solid (counted), a region that reaches the edge of the grid in two
!>     places, nodes on the corner and the edges of the grid, a saddle in the
!>     north-east cell of a block (its corner c in the diagonal block).
!>   * Walls that move over the sides and the corners of blocks with no event:
!>     no touch, no end.
!>   * The groups: changed nodes that are one only through a neighbour in the
!>     block to the east, to the north and across each diagonal of a block's
!>     corner, or through a node whose own terms sum to 0; two groups where
!>     one unchanged fluid node lies between the changed ones (on each of its
!>     sides), at the two ends of a row (of the next row, and a block away),
!>     in two saddles side by side whose centres alone change; the limit, a
!>     touch and an end in one group, cancels.
!>   * The band: inactive blocks, a block just activated (a NaN in psi_prev)
!>     whose terms do not enter, the edge of the band where the extrapolated
!>     ghosts change sign (not read).
!>   * The volumes: dyadic straight fronts and saddles in the plane, exact to
!>     the bit (the saddles' areas from their triangles, by hand); in the
!>     meridian plane, from the axis, within the rounding of the products by
!>     2 pi and of the sums.
!>   * An exchange that fails at each call in turn: its status, the outputs
!>     0; on 2 simulated ranks one rank refusing: both refuse.
!>   * The swept volume of open and closed chains, in the plane and the
!>     meridian plane; the events; every refusal, each with its code.
!>   * The spans next to the held anchors, with sides along the axes and
!>     dyadic lengths (the sums and the quarter exact): a span at exactly a
!>     quarter of its reference length gives no event, the double below
!>     gives one; the span across a closed chain's start, its face; two
!>     chains (the faces counted across them); a span collapsed with no held
!>     end, a closed chain without anchors, its nodes held or not: none; a
!>     held node that is not an anchor bounds no span; every refusal.
!>   * The faces that became inert, on flags: a node alone, two inert
!>     neighbours, a side already inert, the side across a closed chain's
!>     start, a side of the second chain, a node no longer inert; every
!>     refusal.
!>   * The fins, on walls with dyadic places in h: a whole fin with parallel
!>     flanks (one pair, gap 6 h, half-angle 0); tapered at 2 degrees (its
!>     half-angle within the margin of 2 degrees, the event at fin_angle 2
!>     degrees), at 2.5 (none at 2 degrees, the event at 3); one flank upright
!>     and the other at 4 degrees (half-angle 2); half a fin against a mirror
!>     plane (gap 3 h, also with a normal of length 2), none against an inert
!>     one; a fin 4 h tall (a pair), 1.5 h tall and an overlap of 1.5 h
!>     (none); a slab, a closed rectangle whose first side is in a long one
!>     (two pairs, a run across the chain's start); a slot (faces across the
!>     fluid) and a port (none); a port between a fin's flanks (none); the
!>     way to a mirror plane through a vertex of the wall (blocked); flanks
!>     of two sides bent inward within FIN_STRAIGHT, on an open and on a
!>     closed chain (a pair: the way skips their own sides); a crack ending
!>     the chain, its last side between the flanks (it blocks them; two
!>     other pairs); a repeated node (a side of zero length, skipped); two
!>     chains, the second's last run against a mirror plane, and its event;
!>     a comb of 17 teeth (17 pairs in order, gaps 3 to 19 h, the arrays
!>     doubled twice, no pair across the gas); flanks whose least distance
!>     is inside one of them (31/sqrt(66.25) h); a closed teardrop whose
!>     one corner comes before its last side (the runs start there). The
!>     event at its begin less h/2 to the bit and not below; a plane pair;
!>     the largest displacement along each run (also across a closed chain's
!>     start); the half-angle against fin_angle and the margin; two pairs
!>     (count 2, the face of the first); every refusal of both routines.
!>   * 2 to 4 simulated ranks: the bits of one rank.
!> Built without OpenMP, the simulated ranks are skipped, and the output says
!> so.
module test_checks_failing_exchange
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,  only: morph_exchange_serial_t
  implicit none
  private

  !> One rank; the call of a kind whose count reaches fail(kind) fails (kind
  !> 1 allgather, 2 swap, 3 ordered sum; 0 for none). calls(kind): the calls
  !> so far.
  type, public, extends(morph_exchange_serial_t) :: failing_exchange_t
    integer(I4) :: fail(3)  = 0
    integer(I4) :: calls(3) = 0
  contains
    procedure :: allgather   => f_allgather
    procedure :: swap        => f_swap
    procedure :: ordered_sum => f_ordered_sum
  end type failing_exchange_t

contains

  subroutine f_allgather ( self, mine, all, counts, status )
    class(failing_exchange_t), intent(inout) :: self
    real(R8),                  intent(in)    :: mine(:)
    real(R8),                  intent(out)   :: all(:)
    integer(I4),               intent(in)    :: counts(0:)
    type(morph_status_t),      intent(out)   :: status
    self%calls(1) = self%calls(1) + 1
    call self%morph_exchange_serial_t%allgather ( mine, all, counts, status )
    if ( self%calls(1) == self%fail(1) ) call status%fail ( MORPH_ERR_EXCHANGE, 'failing exchange: allgather' )
  end subroutine f_allgather

  subroutine f_swap ( self, scount, sbuf, rcount, rbuf, status )
    class(failing_exchange_t), intent(inout) :: self
    integer(I4),               intent(in)    :: scount(0:)
    real(R8),                  intent(in)    :: sbuf(:)
    integer(I4),               intent(in)    :: rcount(0:)
    real(R8),                  intent(out)   :: rbuf(:)
    type(morph_status_t),      intent(out)   :: status
    self%calls(2) = self%calls(2) + 1
    call self%morph_exchange_serial_t%swap ( scount, sbuf, rcount, rbuf, status )
    if ( self%calls(2) == self%fail(2) ) call status%fail ( MORPH_ERR_EXCHANGE, 'failing exchange: swap' )
  end subroutine f_swap

  subroutine f_ordered_sum ( self, nblk, owner, partial, total, status )
    class(failing_exchange_t), intent(inout) :: self
    integer(I4),               intent(in)    :: nblk
    integer(I4),               intent(in)    :: owner(:)
    real(R8),                  intent(in)    :: partial(:)
    real(R8),                  intent(out)   :: total
    type(morph_status_t),      intent(out)   :: status
    self%calls(3) = self%calls(3) + 1
    call self%morph_exchange_serial_t%ordered_sum ( nblk, owner, partial, total, status )
    if ( self%calls(3) == self%fail(3) ) call status%fail ( MORPH_ERR_EXCHANGE, 'failing exchange: ordered sum' )
  end subroutine f_ordered_sum

end module test_checks_failing_exchange


program test_morph_ls_checks
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  !$ use omp_lib, only: omp_get_thread_num
  use Morph_Types_m
  use Morph_Events
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Grid
  use Morph_LS_Checks
  use test_checks_failing_exchange

  implicit none

  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -0.75_R8, -0.625_R8 ]   ! with H dyadic, every node coordinate is exact
  real(R8),    parameter :: X0M(2)  = [ -0.75_R8, 0.0_R8 ]      ! the meridian plane: the second axis from r = 0
  real(R8),    parameter :: QNAN    = transfer( 9221120237041090560_I8, 0.0_R8 )
  real(R8),    parameter :: PINF    = transfer( 9218868437227405312_I8, 0.0_R8 )
  real(R8),    parameter :: TWOPI   = 6.283185307179586_R8
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]
  integer(I4), parameter :: NB      = 20
  integer(I4), parameter :: N1      = 40, N2 = 32

  integer(I4) :: nfail
  logical     :: omp

  nfail = 0
  omp = .false.
  !$ omp = .true.
  write(*,'(A)') '== Morph checks of a sub-step =='

  call topology ()
  call no_event ()
  call one_group ()
  call band ()
  call volumes ()
  call swept_volume ()
  call events_of_step ()
  call spans_of_step ()
  call spans_more ()
  call inert_of_step ()
  call fin_pairs_of_wall ()
  call fins_of_step ()
  call refusals_fluid ()
  call refusals_swept ()
  call refusals_spans ()
  call refusals_inert ()
  call refusals_fin_pairs ()
  call refusals_fins ()
  call refusals_events ()
  call failing_exchange ()
  if ( omp ) then
    call ranks_refuse ()
    call ranks ( 2 )
    call ranks ( 3 )
    call ranks ( 4 )
  else
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  endif

  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' CHECKS CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all checks of the sub-step PASS'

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


  function itoa ( i ) result ( s )
    integer(I4), intent(in) :: i
    character(len=:), allocatable :: s
    character(len=16) :: b
    write(b,'(I0)') i
    s = trim(b)
  end function itoa


  logical function says ( st, phrase )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: phrase
    says = index(st%message, phrase) > 0
  end function says


  logical function same1 ( a, b )
    real(R8), intent(in) :: a, b
    same1 = transfer(a, 0_I8) == transfer(b, 0_I8)
  end function same1


  !> The node i, j fluid (value v) in f, for the nodes of a box.
  subroutine fill ( f, i1, i2, j1, j2, v )
    real(R8),    intent(inout) :: f(:,:)
    integer(I4), intent(in)    :: i1, i2, j1, j2
    real(R8),    intent(in)    :: v
    f(i1:i2, j1:j2) = v
  end subroutine fill


  !> A one-rank grid with the active blocks act and the first node x0.
  subroutine one_grid ( grid, act, x0 )
    type(morph_ls_grid_t), intent(out) :: grid
    logical,               intent(in)  :: act(NB)
    real(R8),              intent(in)  :: x0(2)
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t) :: st
    integer(I4) :: b
    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=act, x0=x0 )
    if ( .not. st%ok() ) call check ( .false., 'the test grid: ' // trim(st%message) )
  end subroutine one_grid


  !> The slots of a whole field on grid.
  function slots ( grid, full ) result ( p )
    type(morph_ls_grid_t), intent(in) :: grid
    real(R8),              intent(in) :: full(:,:)
    real(R8), allocatable :: p(:,:,:)
    type(morph_status_t) :: st
    allocate( p(NBN, NBN, size(grid%blk)) )
    p = 0.0_R8
    call Morph_LS_Grid_Scatter ( grid, full, p, st )
    if ( .not. st%ok() ) call check ( .false., 'scatter: ' // trim(st%message) )
  end function slots


  !> The checks of f0 -> f1 on one rank, active blocks act (all by default),
  !> first node org (X0 by default); nanb, a block whose slot of psi_prev is
  !> all NaN.
  subroutine fluid ( f0, f1, axisym, ntouch, ngone, dvol, nback, st, act, org, nanb )
    real(R8),              intent(in)  :: f0(:,:), f1(:,:)
    logical,               intent(in)  :: axisym
    integer(I4),           intent(out) :: ntouch, ngone, nback
    real(R8),              intent(out) :: dvol
    type(morph_status_t),  intent(out) :: st
    logical,     optional, intent(in)  :: act(NB)
    real(R8),    optional, intent(in)  :: org(2)
    integer(I4), optional, intent(in)  :: nanb
    type(morph_ls_grid_t) :: g
    type(morph_exchange_serial_t) :: ex
    real(R8), allocatable :: p0(:,:,:), p1(:,:,:)
    logical  :: a(NB)
    real(R8) :: xo(2)
    a = .true.
    if ( present(act) ) a = act
    xo = X0
    if ( present(org) ) xo = org
    call one_grid ( g, a, xo )
    p0 = slots ( g, f0 )
    p1 = slots ( g, f1 )
    if ( present(nanb) ) p0(:,:,g%slot(nanb)) = QNAN
    call Morph_LS_Checks_Fluid ( g, ex, p0, p1, axisym, ntouch, ngone, dvol, nback, st )
  end subroutine fluid


  !> The regions of a whole field (the module header's rule, written apart):
  !> root(i, j) the same for the nodes of one region, fluid nodes joined along
  !> an edge with both ends fluid and across a saddle's fluid diagonal where
  !> the centre is > 0, solid nodes along an edge with both ends solid and
  !> across a saddle's solid diagonal where the centre is <= 0.
  subroutine regions ( f, root )
    real(R8),    intent(in)  :: f(:,:)
    integer(I4), intent(out) :: root(N1,N2)
    integer(I4) :: par(N1*N2), i, j
    logical :: fl(N1, N2), sad, joined
    fl = f > 0.0_R8
    do i = 1, N1*N2
      par(i) = i
    enddo
    do j = 1, N2
      do i = 1, N1
        if ( i < N1 ) then
          if ( fl(i,j) .eqv. fl(i+1,j) ) call unite ( par, id(i,j), id(i+1,j) )
        endif
        if ( j < N2 ) then
          if ( fl(i,j) .eqv. fl(i,j+1) ) call unite ( par, id(i,j), id(i,j+1) )
        endif
      enddo
    enddo
    do j = 1, N2-1
      do i = 1, N1-1
        sad = ( fl(i,j) .eqv. fl(i+1,j+1) ) .and. ( fl(i+1,j) .eqv. fl(i,j+1) ) .and. ( fl(i,j) .neqv. fl(i+1,j) )
        if ( .not. sad ) cycle
        joined = (((f(i,j) + f(i+1,j)) + f(i+1,j+1)) + f(i,j+1)) / 4.0_R8 > 0.0_R8
        if ( joined .eqv. fl(i,j) ) then            ! a and c the joined pair
          call unite ( par, id(i,j), id(i+1,j+1) )
        else
          call unite ( par, id(i+1,j), id(i,j+1) )
        endif
      enddo
    enddo
    do j = 1, N2
      do i = 1, N1
        root(i,j) = find ( par, id(i,j) )
      enddo
    enddo
  end subroutine regions


  !> The fluid regions of a field less its islands: solid regions that hold
  !> no node on the edge of the grid.
  integer(I4) function chi_label ( f ) result ( chi )
    real(R8), intent(in) :: f(:,:)
    integer(I4) :: root(N1,N2)
    logical :: rootf(N1*N2), isle(N1*N2)
    call regions ( f, root )
    call kinds ( f, root, rootf, isle )
    chi = count( rootf ) - count( isle )
  end function chi_label


  !> Per root of regions: a fluid region; an island.
  subroutine kinds ( f, root, rootf, isle )
    real(R8),    intent(in)  :: f(:,:)
    integer(I4), intent(in)  :: root(N1,N2)
    logical,     intent(out) :: rootf(N1*N2), isle(N1*N2)
    integer(I4) :: i, j
    rootf = .false.
    isle  = .false.
    do j = 1, N2
      do i = 1, N1
        if ( f(i,j) > 0.0_R8 ) then
          rootf(root(i,j)) = .true.
        else
          isle(root(i,j)) = .true.
        endif
      enddo
    enddo
    do j = 1, N2
      do i = 1, N1
        if ( i > 1 .and. i < N1 .and. j > 1 .and. j < N2 ) cycle
        if ( .not. f(i,j) > 0.0_R8 ) isle(root(i,j)) = .false.
      enddo
    enddo
  end subroutine kinds


  !> What a step with no node back to solid did to the shape, by the
  !> labelling: the walls that touched, the fluid regions of the start less
  !> one in each of those of the end, plus the islands born (one more than
  !> before in a solid region of the start); what went, the islands of the
  !> start with no node left solid and the fluid regions of the end with no
  !> node of the start.
  subroutine moves_label ( f0, f1, touch, gone )
    real(R8),    intent(in)  :: f0(:,:), f1(:,:)
    integer(I4), intent(out) :: touch, gone
    integer(I4) :: r0(N1,N2), r1(N1,N2), old(N1*N2), new(N1*N2), i, j, k
    logical :: g0(N1*N2), i0(N1*N2), g1(N1*N2), i1(N1*N2), met0(N1*N2), met1(N1*N2)
    call regions ( f0, r0 )
    call regions ( f1, r1 )
    call kinds ( f0, r0, g0, i0 )
    call kinds ( f1, r1, g1, i1 )
    old  = 0                                           ! per fluid region of the end: the regions of the start in it
    new  = 0                                           ! per solid region of the start: the islands of the end in it
    met0 = .false.
    met1 = .false.
    do j = 1, N2
      do i = 1, N1
        if ( f0(i,j) > 0.0_R8 ) then                   ! fluid at the start: fluid at the end
          if ( .not. met0(r0(i,j)) ) old(r1(i,j)) = old(r1(i,j)) + 1
          met0(r0(i,j)) = .true.
        else if ( .not. f1(i,j) > 0.0_R8 ) then        ! solid in both
          met0(r0(i,j)) = .true.
          if ( .not. met1(r1(i,j)) .and. i1(r1(i,j)) ) new(r0(i,j)) = new(r0(i,j)) + 1
          met1(r1(i,j)) = .true.
        endif
      enddo
    enddo
    touch = 0
    gone  = 0
    do k = 1, N1*N2
      if ( g1(k) ) then
        touch = touch + max(old(k) - 1, 0)
        if ( old(k) == 0 ) gone = gone + 1
      endif
      if ( i0(k) ) then
        touch = touch + max(new(k) - 1, 0)
        if ( .not. met0(k) ) gone = gone + 1
      else if ( .not. g0(k) ) then
        touch = touch + new(k)                         ! a solid region of the start on the edge of the grid (0: no region)
      endif
    enddo
  end subroutine moves_label


  integer(I4) function id ( a, b )
    integer(I4), intent(in) :: a, b
    id = a + (b-1)*N1
  end function id


  integer(I4) function find ( par, x ) result ( y )
    integer(I4), intent(in) :: par(:), x
    y = x
    do while ( par(y) /= y )
      y = par(y)
    enddo
  end function find


  subroutine unite ( par, x, y )
    integer(I4), intent(inout) :: par(:)
    integer(I4), intent(in)    :: x, y
    integer(I4) :: rx, ry
    rx = find ( par, x )
    ry = find ( par, y )
    if ( rx /= ry ) par(max(rx, ry)) = min(rx, ry)
  end subroutine unite


  !> One topology case: the walls that touch, the islands gone and nback
  !> against the values expected; the difference of the two against the count
  !> of regions and islands before and after and, where no node goes back,
  !> each against the labelling (as_label: what it gives where that differs).
  subroutine topo_case ( name, f0, f1, touch, gone, back, as_label )
    character(len=*),  intent(in) :: name
    real(R8),          intent(in) :: f0(:,:), f1(:,:)
    integer(I4),       intent(in) :: touch, gone, back
    integer(I4), optional, intent(in) :: as_label(2)
    integer(I4) :: ntouch, ngone, nback, lab, lt, lg, want(2)
    real(R8)    :: dvol
    logical     :: ok
    type(morph_status_t) :: st
    call fluid ( f0, f1, .false., ntouch, ngone, dvol, nback, st )
    lab  = chi_label(f1) - chi_label(f0)
    ok   = st%ok() .and. ntouch == touch .and. ngone == gone .and. nback == back .and. ngone - ntouch == lab
    want = [ touch, gone ]
    if ( present(as_label) ) want = as_label
    lt = want(1)
    lg = want(2)
    if ( back == 0 ) call moves_label ( f0, f1, lt, lg )
    ok = ok .and. lt == want(1) .and. lg == want(2)
    call check ( ok, name // ': touch ' // itoa(touch) // ', gone ' // itoa(gone) // ', back ' // itoa(back) )
    if ( .not. ok ) write(*,'(5(A,I0))') '        got touch ', ntouch, ', gone ', ngone, ', back ', nback, &
                                         '; labelling ', lt, ' and ', lg
  end subroutine topo_case


  subroutine merge_fields ( f0, f1 )
    real(R8), intent(out) :: f0(N1, N2), f1(N1, N2)
    f0 = -1.0_R8
    call fill ( f0, 5, 8, 10, 14, 1.0_R8 )
    call fill ( f0, 10, 13, 10, 14, 1.0_R8 )
    f1 = f0
    f1(9,12) = 1.0_R8                                 ! the bridge, on the first node of the next block
  end subroutine merge_fields


  subroutine island_fields ( f0, f1 )
    real(R8), intent(out) :: f0(N1, N2), f1(N1, N2)
    f0 = -1.0_R8
    call fill ( f0, 30, 36, 20, 26, 1.0_R8 )
    f0(33,23) = -1.0_R8
    f1 = f0
    f1(33,23) = 1.0_R8
  end subroutine island_fields


  !> A saddle in cell (i, j): a, c = va, b = vb, d = vd, every other node -1.
  subroutine saddle_field ( f, i, j, va, vb, vc, vd )
    real(R8),    intent(inout) :: f(:,:)
    integer(I4), intent(in)    :: i, j
    real(R8),    intent(in)    :: va, vb, vc, vd
    f(i,j)     = va
    f(i+1,j)   = vb
    f(i+1,j+1) = vc
    f(i,j+1)   = vd
  end subroutine saddle_field


  subroutine topology ()
    real(R8) :: f0(N1,N2), f1(N1,N2), g0(N1,N2), g1(N1,N2)

    call merge_fields ( f0, f1 )
    call topo_case ( 'two regions that join (an edge across two blocks)', f0, f1, 1, 0, 0 )

    f0 = -1.0_R8
    call fill ( f0, 20, 26, 4, 10, 1.0_R8 )
    call fill ( f0, 21, 25, 5, 9, -1.0_R8 )
    f0(23,4) = -1.0_R8                                ! a C
    f1 = f0
    f1(23,4) = 1.0_R8                                 ! a ring round an island
    call topo_case ( 'a ring that closes round an island', f0, f1, 1, 0, 0 )

    call island_fields ( f0, f1 )
    call topo_case ( 'an island that burns out', f0, f1, 0, 1, 0 )

    f0 = -1.0_R8
    call fill ( f0, 30, 33, 3, 8, 1.0_R8 )
    call fill ( f0, 30, 33, 10, 13, 1.0_R8 )
    f1 = f0
    f1(31,9) = 1.0_R8                                 ! the bridge, on the first row of the next block
    call topo_case ( 'two regions that join across the north side of a block', f0, f1, 1, 0, 0 )

    f0 = -1.0_R8
    f1 = f0
    f1(20,12) = 7.0_R8                                ! centre 1 in each of its cells: none a saddle
    call topo_case ( 'a node of 7 among nodes of -1: one region', f0, f1, 0, 1, 0 )

    call merge_fields ( f0, f1 )
    call island_fields ( g0, g1 )
    where ( g0 > 0.0_R8 ) f0 = g0
    where ( g1 > 0.0_R8 ) f1 = g1
    call topo_case ( 'a join and an island burnt out in one step: both seen', f0, f1, 1, 1, 0 )

    f0 = -1.0_R8
    call saddle_field ( f0, 8, 8, 1.0_R8, -3.0_R8, 1.0_R8, -1.0_R8 )   ! centre -0.5: split
    f1 = f0
    f1(9,9) = 3.5_R8                                                    ! c, in the diagonal block: centre 0.125
    call topo_case ( 'a saddle of a and c that joins, in the north-east cell of a block (its c changes)', f0, f1, 1, 0, 0 )

    f0 = -1.0_R8
    call saddle_field ( f0, 20, 20, -1.0_R8, 1.0_R8, -3.0_R8, 1.0_R8 )  ! b, d fluid, centre -0.5: split
    f1 = f0
    f1(21,21) = -0.5_R8                                                 ! centre 0.125: joined
    call topo_case ( 'a saddle of b and d that joins', f0, f1, 1, 0, 0 )

    f0 = -1.0_R8
    call saddle_field ( f0, 12, 28, 1.0_R8, -1.0_R8, 1.0_R8, -1.0_R8 )  ! centre exactly 0: split
    f1 = f0
    f1(12,29) = -0.5_R8
    call topo_case ( 'a saddle whose centre is exactly 0 is split; at 0.125 joined', f0, f1, 1, 0, 0 )

    f0 = -1.0_R8
    f0(14,4) = 1.0_R8
    f0(15,4) = 0.0_R8
    f0(16,4) = 1.0_R8
    f1 = f0
    f1(15,4) = 2.0_R8**(-40)
    call topo_case ( 'a node at +0.0 is solid; a positive one joins its two neighbours', f0, f1, 1, 0, 0 )
    f0(15,4) = -0.0_R8
    call topo_case ( 'a node at -0.0 is solid', f0, f1, 1, 0, 0 )

    f0 = -1.0_R8
    f0(30,4) = 1.0_R8
    f1 = f0
    f1(30,4) = 0.0_R8
    call topo_case ( 'a fluid node back to 0 (solid): counted in nback', f0, f1, 1, 0, 1 )

    f0 = -1.0_R8
    call fill ( f0, 3, 6, 3, 8, 1.0_R8 )
    f1 = f0
    call fill ( f1, 1, 2, 3, 3, 1.0_R8 )
    call fill ( f1, 1, 2, 8, 8, 1.0_R8 )
    call topo_case ( 'a region that reaches the edge of the grid in two places (the solid between them on the edge)', &
                     f0, f1, 0, 0, 0 )

    f0 = -1.0_R8
    f1 = f0
    f1(1,1)   = 1.0_R8
    f1(1,16)  = 1.0_R8
    f1(N1,N2) = 1.0_R8
    call topo_case ( 'a fluid node on two corners and an edge of the grid', f0, f1, 0, 3, 0 )
  end subroutine topology


  !> A node p that lets the fluid into the solid beside q, the node that
  !> joins two regions (q0 and q1 fluid, its two neighbours along one axis):
  !> one group, one touch. Were p and q two groups, the touch would count 2
  !> and p a region gone.
  subroutine two_nodes ( name, q, q0, q1, p, as_one, m )
    character(len=*),      intent(in) :: name
    integer(I4),           intent(in) :: q(2), q0(2), q1(2), p(2)
    logical,               intent(in) :: as_one
    integer(I4), optional, intent(in) :: m(2)
    real(R8) :: f0(N1,N2), f1(N1,N2)
    f0 = -1.0_R8
    f0(q0(1),q0(2)) = 1.0_R8
    f0(q1(1),q1(2)) = 1.0_R8
    f1 = f0
    f1(q(1),q(2)) = 7.0_R8                             ! a centre above 0 in every cell of q: joined across a diagonal too
    f1(p(1),p(2)) = 1.0_R8
    if ( present(m) ) f1(m(1),m(2)) = 1.0_R8
    if ( as_one ) then
      call topo_case ( name, f0, f1, 1, 0, 0 )
    else
      call topo_case ( name, f0, f1, 1, 1, 0 )
    endif
  end subroutine two_nodes


  !> The node q that joins two regions and the node p = q + 2 d that was an
  !> island in one of them, the node between them fluid before and after: two
  !> groups. A change given to the node between would make them one.
  subroutine apart ( name, q, d )
    character(len=*), intent(in) :: name
    integer(I4),      intent(in) :: q(2), d(2)
    real(R8)    :: f0(N1,N2), f1(N1,N2)
    integer(I4) :: e(2), k(2), a, b
    e  = [ abs(d(2)), abs(d(1)) ]
    f0 = -1.0_R8
    do a = -3, 4
      do b = -2, 2
        k = q + a*d + b*e
        if ( a /= 0 ) f0(k(1),k(2)) = 1.0_R8
      enddo
    enddo
    k = q + 2*d
    f0(k(1),k(2)) = -1.0_R8
    f1 = f0
    f1(q(1),q(2)) = 1.0_R8
    f1(k(1),k(2)) = 1.0_R8
    call topo_case ( name, f0, f1, 1, 1, 0 )
  end subroutine apart


  !> A wall that moves by a node or two with no event: each node that turns
  !> beside fluid gives 0 with its edges and cells, some of them seen from
  !> the block below, to the left or across the corner.
  subroutine no_event ()
    real(R8)    :: f0(N1,N2)
    integer(I4) :: i, j
    f0 = reshape( [ ((8.5_R8 - real(j, R8), i = 1, N1), j = 1, N2) ], [N1, N2] )
    call topo_case ( 'a wall that moves over the north side of a row of blocks', f0, f0 + 1.0_R8, 0, 0, 0 )
    f0 = reshape( [ ((8.5_R8 - real(i, R8), i = 1, N1), j = 1, N2) ], [N1, N2] )
    call topo_case ( 'a wall that moves over the east side of a column of blocks', f0, f0 + 1.0_R8, 0, 0, 0 )
    f0 = reshape( [ ((16.5_R8 - real(i+j, R8), i = 1, N1), j = 1, N2) ], [N1, N2] )
    call topo_case ( 'a slanted wall that moves over the corners of blocks', f0, f0 + 2.0_R8, 0, 0, 0 )
    f0 = reshape( [ ((8.5_R8 - real(i-j, R8), i = 1, N1), j = 1, N2) ], [N1, N2] )
    call topo_case ( 'a wall slanted the other way that moves over the corners of blocks', f0, f0 + 2.0_R8, 0, 0, 0 )
  end subroutine no_event


  subroutine one_group ()
    real(R8) :: f0(N1,N2), f1(N1,N2)

    call two_nodes ( 'one group across the east side of a block',  [8,12], [8,11], [8,13], [9,12], .true. )
    call two_nodes ( 'one group across the north side of a block', [12,8], [11,8], [13,8], [12,9], .true. )
    call two_nodes ( 'one group across a block''s north-east corner', [8,8], [7,8], [8,7], [9,9], .true. )
    call two_nodes ( 'one group across a block''s north-west corner', [9,8], [10,8], [9,7], [8,9], .true. )
    call two_nodes ( 'one group through a node whose own terms sum to 0', [20,12], [20,11], [20,13], [22,12], .true., &
                     m=[21,12] )
    call two_nodes ( 'the last node of a row and the first of the next are two groups', [N1,12], [N1,11], [N1,13], &
                     [1,13], .false. )
    call two_nodes ( 'the last node of a row and the first of the row a block above are two groups', [N1,12], [N1,11], &
                     [N1,13], [1,20], .false. )
    call two_nodes ( 'the first node of a row and the last of its block in that row are two groups', [1,12], [1,11], &
                     [1,13], [8,12], .false. )
    call apart ( 'a wall opened and an island gone, one fluid node between them (the island to the right)', [13,12], [1,0] )
    call apart ( 'a wall opened and an island gone, one fluid node between them (to the left)', [13,12], [-1,0] )
    call apart ( 'a wall opened and an island gone, one fluid node between them (above)', [12,13], [0,1] )
    call apart ( 'a wall opened and an island gone, one fluid node between them (below)', [12,13], [0,-1] )

    ! the limit: the last node (33, 23) of an island and the node (34, 24) that lets its ring into the region beyond,
    ! one diagonal apart, change together
    call island_fields ( f0, f1 )
    call fill ( f0, 34, 37, 24, 27, -1.0_R8 )
    call fill ( f0, 35, 38, 25, 28, 1.0_R8 )
    f0(34,23) = 7.0_R8
    f0(33,24) = 7.0_R8
    f1 = f0
    f1(33,23) = 1.0_R8
    f1(34,24) = 7.0_R8                                 ! joined to (35, 25) across the saddle
    call topo_case ( 'a touch and an end in one group cancel (the limit)', f0, f1, 0, 0, 0, as_label=[1,1] )

    ! two saddles in cells side by side whose centres alone change, the first joined by it, the second split: two groups.
    ! The labelling sees one region's node change hands, no touch and no end
    f0 = -1.0_R8
    f0(20,20) = 1.0_R8
    f0(21,20) = -3.0_R8
    f0(22,20) = 5.0_R8
    f0(21,21) = 1.0_R8
    f1 = f0
    f1(20,20) = 5.0_R8
    f1(22,20) = 1.0_R8
    call topo_case ( 'two saddles side by side whose centres alone change, one joined and one split: two groups', &
                     f0, f1, 1, 1, 0, as_label=[0,0] )
  end subroutine one_group


  subroutine band ()
    real(R8) :: f0(N1,N2), f1(N1,N2), g0(N1,N2)
    logical  :: act(NB)
    integer(I4) :: nt, ng, nback, nt2, ng2, nback2
    real(R8)    :: dvol, dvol2
    type(morph_status_t) :: st, st2

    act = .true.
    act(5)  = .false.
    act(16) = .false.
    act(20) = .false.
    call merge_fields ( f0, f1 )
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st, act=act )
    call check ( st%ok() .and. nt == 1 .and. ng == 0 .and. nback == 0, &
                 'two regions that join with three blocks inactive: one touch' )

    ! block 13 (i 17..24, j 17..24) just activated: psi_prev NaN there; psi has an island of fluid in it
    f1(19:21, 19:21) = 1.0_R8
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st, nanb=13 )
    g0 = f0
    g0(17:24, 17:24) = f1(17:24, 17:24)
    call fluid ( g0, f1, .false., nt2, ng2, dvol2, nback2, st2 )
    call check ( st%ok() .and. st2%ok() .and. nt == 1 .and. ng == 0 .and. nback == 0 .and. nt2 == 1 .and. ng2 == 0 .and. &
                 same1(dvol, dvol2), 'a block just activated (psi_prev NaN): its terms do not enter' )
    f0 = -1.0_R8
    call fill ( f0, 9, 32, 9, 32, 1.0_R8 )            ! block 13 and its four neighbours fluid
    call fluid ( f0, f0, .false., nt, ng, dvol, nback, st, nanb=13 )
    call check ( st%ok() .and. nt == 0 .and. ng == 0 .and. nback == 0 .and. same1(dvol, 0.0_R8), &
                 'a block just activated inside the fluid: the edges into it do not enter (no touch, none gone)' )

    ! the edge of the band: block 4 (i 25..32, j 1..8) fluid next to block 5 inactive; the ghosts beyond i = 32
    ! extrapolate 2 psi(32) - psi(31): -1 at the start, +1 at the end (rows 1..7), while no node changes sign
    act = .true.
    act(5) = .false.
    act(9) = .false.
    f0 = -1.0_R8
    call fill ( f0, 25, 32, 1, 8, 1.0_R8 )
    f0(31, 1:6)  = 3.0_R8                           ! every cell round these nodes fluid in both fields
    f0(26:30, 7) = 3.0_R8
    f1 = f0
    f1(31, 1:6)  = 1.0_R8
    f1(26:30, 7) = 1.0_R8
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st, act=act )
    call check ( st%ok() .and. nt == 0 .and. ng == 0 .and. nback == 0 .and. same1(dvol, 0.0_R8), &
                 'the edge of the band, east and north: ghosts that change sign are not read (no touch, none gone, dvol 0)' )

    ! block 7 (i 9..16, j 9..16) inactive, its west and south neighbours active: the north-east cell of block 1,
    ! corners (8,8) (8,9) (9,9) (9,8), is not read. A box of fluid round it, its node (8,8) solid, -1 then -3: on
    ! the whole grid that cell's fluid goes from 7/8 h*h to 23/32 h*h (a triangle of legs h/2, then 3h/4, cut off)
    act = .true.
    act(7) = .false.
    f0 = -1.0_R8
    call fill ( f0, 5, 12, 5, 12, 1.0_R8 )
    f0(8,8) = -1.0_R8
    f1 = f0
    f1(8,8) = -3.0_R8
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st, act=act )
    call fluid ( f0, f1, .false., nt2, ng2, dvol2, nback2, st2 )
    call check ( st%ok() .and. st2%ok() .and. nt == 0 .and. ng == 0 .and. nt2 == 0 .and. ng2 == 0 .and. nback == 0 .and. &
                 same1(dvol, dvol2 + 5.0_R8*(H*H)/32.0_R8), &
                 'a block inactive only diagonally: the corner cell is not read (dvol = the whole grid''s + 5/32 h*h)' )
  end subroutine band


  subroutine volumes ()
    real(R8) :: f0(N1,N2), f1(N1,N2), x, y, a0, a1, b0, b1, ex, tol, r
    integer(I4) :: i, j, nt, ng, nback
    real(R8)    :: dvol
    type(morph_status_t) :: st

    a0 = 5.0_R8/128.0_R8
    a1 = -15.0_R8/128.0_R8
    do j = 1, N2
      do i = 1, N1
        x = X0(1) + real(i-1, R8)*H
        f0(i,j) = x - a0
        f1(i,j) = x - a1
      enddo
    enddo
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st )
    ex = (a0 - a1)*(real(N2-1, R8)*H)
    call check ( st%ok() .and. nt == 0 .and. ng == 0 .and. nback == 0 .and. same1(dvol, ex), &
                 'plane: a straight front from x = 5/128 to -15/128, the strip''s area to the bit' )

    do j = 1, N2
      do i = 1, N1
        x = X0(1) + real(i-1, R8)*H
        y = X0(2) + real(j-1, R8)*H
        f0(i,j) = (x - a0) + y/2.0_R8
        f1(i,j) = (x - a1) + y/2.0_R8
      enddo
    enddo
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st )
    call check ( st%ok() .and. nt == 0 .and. ng == 0 .and. same1(dvol, ex), &
                 'plane: an oblique front moved along x, the same area to the bit' )

    ! saddles, by hand (module header: the triangles; h*h/32 per cut corner of legs h/4, ...)
    call one_saddle ( 'joined (a = c = 3, b = d = -1)', 3.0_R8, -1.0_R8, 3.0_R8, -1.0_R8, 21.0_R8/8.0_R8, 1 )
    call one_saddle ( 'split (a = c = 1, b = d = -3)', 1.0_R8, -3.0_R8, 1.0_R8, -3.0_R8, 9.0_R8/16.0_R8, 2 )
    call one_saddle ( 'split at a centre of exactly 0 (a = c = 3, b = d = -3)', 3.0_R8, -3.0_R8, 3.0_R8, -3.0_R8, &
                      25.0_R8/16.0_R8, 2 )
    call one_saddle ( 'joined (b = d = 3, a = c = -1)', -1.0_R8, 3.0_R8, -1.0_R8, 3.0_R8, 21.0_R8/8.0_R8, 1 )
    call one_saddle ( 'split (b = d = 1, a = c = -3)', -3.0_R8, 1.0_R8, -3.0_R8, 1.0_R8, 9.0_R8/16.0_R8, 2 )
    call one_saddle ( 'split, not symmetric (a = c = 1, b = -3, d = -1)', 1.0_R8, -3.0_R8, 1.0_R8, -1.0_R8, &
                      3.0_R8/4.0_R8, 2 )
    call one_saddle ( 'split, not symmetric (b = d = 1, a = -3, c = -1)', -3.0_R8, 1.0_R8, -1.0_R8, 1.0_R8, &
                      3.0_R8/4.0_R8, 2 )
    call one_saddle ( 'joined, not symmetric (a = c = 3, b = -1, d = -3)', 3.0_R8, -1.0_R8, 3.0_R8, -3.0_R8, &
                      75.0_R8/32.0_R8, 1 )
    call one_saddle ( 'joined, not symmetric (b = d = 3, a = -1, c = -3)', -1.0_R8, 3.0_R8, -3.0_R8, 3.0_R8, &
                      75.0_R8/32.0_R8, 1 )
    call one_node ( 'a node of 7 among nodes of -1', -1.0_R8, 7.0_R8, 49.0_R8/32.0_R8, 1, 0 )
    call one_node ( 'a node of 3 among nodes of -1', -1.0_R8, 3.0_R8, 9.0_R8/8.0_R8, 1, 0 )
    call one_node ( 'a node of -7 among nodes of 1 (back to solid)', 1.0_R8, -7.0_R8, -49.0_R8/32.0_R8, -1, 1 )

    ! a saddle whose centre has the sign of its sum in the contract's order: (((1 - 1) + 2**-53) - 2**-54) > 0,
    ! joined, where ((1 + 2**-53) - 1) - 2**-54 < 0 (1 + 2**-53 rounds to 1). Joined, the fluid of its cell and
    ! of a's three other cells is about 3/4 + 1/8 + 1/8 + 1/4 = 1.25 h*h, split about 0.75 h*h (the cells of c,
    ! 2**-53, hold under 1e-15 h*h): the threshold h*h between them
    f0 = -1.0_R8
    f1 = f0
    call saddle_field ( f1, 26, 20, 1.0_R8, -1.0_R8, 2.0_R8**(-53), -(2.0_R8**(-54)) )
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st )
    call check ( st%ok() .and. nt == 0 .and. ng == 1 .and. chi_label(f1) == 1 .and. dvol > H*H, &
                 'plane: a saddle joined by the order of the sum of its centre (one region, its fluid above h*h)' )

    ! the meridian plane from the axis: a front across it, and one along it (the cells at r = 0)
    do j = 1, N2
      do i = 1, N1
        x = X0M(1) + real(i-1, R8)*H
        f0(i,j) = x - a0
        f1(i,j) = x - a1
      enddo
    enddo
    call fluid ( f0, f1, .true., nt, ng, dvol, nback, st, org=X0M )
    r   = real(N2-1, R8)*H
    ex  = TWOPI*((a0 - a1)*((r*r)/2.0_R8))
    tol = real((N1-1)*(N2-1) + 2, R8)*epsilon(1.0_R8)*abs(ex)    ! 2 pi per cell and the sums: one rounding each
    call check ( st%ok() .and. nt == 0 .and. ng == 0 .and. abs(dvol - ex) <= tol, &
                 'meridian plane: a front across the axis (its cells at r = 0 too), 2 pi (a0 - a1) R*R/2 within the rounding' )
    b0 = 13.0_R8/128.0_R8
    b1 = 33.0_R8/128.0_R8
    do j = 1, N2
      do i = 1, N1
        y = X0M(2) + real(j-1, R8)*H
        f0(i,j) = b0 - y
        f1(i,j) = b1 - y
      enddo
    enddo
    call fluid ( f0, f1, .true., nt, ng, dvol, nback, st, org=X0M )
    ex  = TWOPI*((real(N1-1, R8)*H)*((b1*b1 - b0*b0)/2.0_R8))
    tol = real((N1-1)*(N2-1) + 2, R8)*epsilon(1.0_R8)*abs(ex)
    call check ( st%ok() .and. nt == 0 .and. ng == 0 .and. nback == 0 .and. abs(dvol - ex) <= tol, &
                 'meridian plane: a bore from r = 13/128 to 33/128, 2 pi L (b1*b1 - b0*b0)/2 within the rounding' )
  end subroutine volumes


  !> A saddle in cell (12, 12) of an otherwise solid field: its area (in h*h)
  !> and chi from a solid field.
  subroutine one_saddle ( name, va, vb, vc, vd, area, chi )
    character(len=*), intent(in) :: name
    real(R8),         intent(in) :: va, vb, vc, vd, area
    integer(I4),      intent(in) :: chi
    real(R8) :: f0(N1,N2), f1(N1,N2), dvol
    integer(I4) :: nt, ng, nback
    type(morph_status_t) :: st
    f0 = -1.0_R8
    f1 = f0
    call saddle_field ( f1, 12, 12, va, vb, vc, vd )
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st )
    call check ( st%ok() .and. same1(dvol, area*(H*H)) .and. nt == 0 .and. ng == chi .and. chi_label(f1) == chi, &
                 'plane: a saddle ' // name // ', its fluid area to the bit, chi ' // itoa(chi) )
  end subroutine one_saddle


  !> One node of value v in a field of background value bg: the change of
  !> the fluid area (in h*h, the four triangles of the cells round it) and
  !> of chi from the background, and nback.
  subroutine one_node ( name, bg, v, area, chi, back )
    character(len=*), intent(in) :: name
    real(R8),         intent(in) :: bg, v, area
    integer(I4),      intent(in) :: chi, back
    real(R8) :: f0(N1,N2), f1(N1,N2), dvol
    integer(I4) :: nt, ng, nback
    type(morph_status_t) :: st
    f0 = bg
    f1 = f0
    f1(20,12) = v
    call fluid ( f0, f1, .false., nt, ng, dvol, nback, st )
    call check ( st%ok() .and. same1(dvol, area*(H*H)) .and. ng - nt == chi .and. min(nt, ng) == 0 .and. nback == back .and. &
                 chi_label(f1) - chi_label(f0) == chi, &
                 'plane: ' // name // ', the change of the fluid area to the bit, of chi ' // itoa(chi) )
  end subroutine one_node


  subroutine swept_volume ()
    real(R8) :: xp(2,3), x(2,3), q0(2,4), q1(2,4), xx(2,7), xxp(2,7), xs(2,2), sw, ex
    integer(I4) :: k
    type(morph_status_t) :: st

    xp = reshape( [ 0.0_R8, 0.5_R8,  0.25_R8, 0.5_R8,  0.5_R8, 0.5_R8 ], [2,3] )
    x  = xp
    x(2,:) = 0.625_R8
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.125_R8, 0.125_R8], .false., sw, st )
    call check ( st%ok() .and. same1(sw, 0.0625_R8), 'swept: an open chain of two sides moved by 1/8, plane' )
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.125_R8, 0.125_R8], .true., sw, st )
    ex = 0.125_R8*((TWOPI*(0.5_R8*0.25_R8) + TWOPI*(0.625_R8*0.25_R8))/2.0_R8)
    ex = ex + 0.125_R8*((TWOPI*(0.5_R8*0.25_R8) + TWOPI*(0.625_R8*0.25_R8))/2.0_R8)
    call check ( st%ok() .and. same1(sw, ex), 'swept: the same chain in the meridian plane, 2 pi rbar L per side' )

    q0 = reshape( [ 0.0_R8, 0.0_R8,  0.5_R8, 0.0_R8,  0.5_R8, 0.5_R8,  0.0_R8, 0.5_R8 ], [2,4] )
    q1 = 1.5_R8*q0
    call Morph_LS_Checks_Swept ( q0, q1, [1, 5], [.true.], [.true., .false., .true., .true.], &
                                 [0.25_R8, 1.0_R8, 0.0625_R8, 0.125_R8], .false., sw, st )
    call check ( st%ok() .and. same1(sw, 0.2734375_R8), &
                 'swept: a closed square (its last side too), a side not burning skipped' )

    ! two chains: an open one on the axis (r = 0: no volume) and the closed square above it
    xxp(:,1:3) = reshape( [ 0.0_R8, 0.0_R8,  0.25_R8, 0.0_R8,  0.5_R8, 0.0_R8 ], [2,3] )
    xxp(:,4:7) = q0 + 1.0_R8
    xx = xxp
    call Morph_LS_Checks_Swept ( xxp, xx, [1, 4, 8], [.false., .true.], [ (.true., k = 1, 6) ], &
                                 [ (0.5_R8, k = 1, 6) ], .true., sw, st )
    ex = 0.0_R8
    ex = ex + 0.0_R8
    ex = ex + 0.0_R8
    ex = ex + 0.5_R8*((TWOPI*(1.0_R8*0.5_R8) + TWOPI*(1.0_R8*0.5_R8))/2.0_R8)
    ex = ex + 0.5_R8*((TWOPI*(1.25_R8*0.5_R8) + TWOPI*(1.25_R8*0.5_R8))/2.0_R8)
    ex = ex + 0.5_R8*((TWOPI*(1.5_R8*0.5_R8) + TWOPI*(1.5_R8*0.5_R8))/2.0_R8)
    ex = ex + 0.5_R8*((TWOPI*(1.25_R8*0.5_R8) + TWOPI*(1.25_R8*0.5_R8))/2.0_R8)
    call check ( st%ok() .and. same1(sw, ex), &
                 'swept: two chains in order, the sides on the axis give 0 in the meridian plane' )

    xs(:,1) = [ 0.0_R8, 1.0_R8 ]
    xs(:,2) = [ 0.75_R8, 2.0_R8 ]                     ! a side of length 1.25, its mean radius 1.5
    call Morph_LS_Checks_Swept ( xs, xs, [1, 3], [.false.], [.true.], [0.5_R8], .true., sw, st )
    ex = 0.5_R8*((TWOPI*(1.5_R8*1.25_R8) + TWOPI*(1.5_R8*1.25_R8))/2.0_R8)
    call check ( st%ok() .and. same1(sw, ex), 'swept: a slanted side in the meridian plane, at its mean radius' )
  end subroutine swept_volume


  subroutine events_of_step ()
    type(morph_event_list_t) :: ev
    type(morph_status_t) :: st
    logical :: ap(2,2), al(2,2)
    integer(I4) :: ef(2,2)

    ef = reshape( [ 11, 12, 21, 22 ], [2,2] )
    ap = .true.
    al = .true.
    call Morph_LS_Checks_Events ( 2, 0, ap, al, ef, 0.375_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%code == MORPH_EV_FRONTS_MERGE .and. ev%ev(1)%count == 2 &
                 .and. ev%ev(1)%stops .and. same1(ev%ev(1)%stroke, 0.375_R8) .and. ev%ev(1)%face == 0, &
                 'events: two walls that touch give one FRONTS_MERGE of count 2, with the stroke' )
    call ev%clear()
    call Morph_LS_Checks_Events ( 0, 3, ap, al, ef, 0.5_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(1)%count == 3 &
                 .and. ev%ev(1)%face == 0 .and. same1(ev%ev(1)%stroke, 0.5_R8), &
                 'events: three islands gone give one PATCH_CONSUMED of count 3 with face 0' )
    call ev%clear()
    al(2,1) = .false.
    al(:,2) = .false.
    call Morph_LS_Checks_Events ( 0, 0, ap, al, ef, 0.25_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(1)%count == 3 &
                 .and. ev%ev(1)%face == 12 .and. same1(ev%ev(1)%stroke, 0.25_R8), &
                 'events: three ends dead, one PATCH_CONSUMED of count 3 at the face of the first (chain 1, its end)' )
    ap(1,1) = .false.
    al(1,1) = .false.
    call Morph_LS_Checks_Events ( 1, 2, ap, al, ef, 0.125_R8, ev, st )
    call check ( st%ok() .and. ev%n == 4 .and. ev%ev(2)%code == MORPH_EV_FRONTS_MERGE .and. ev%ev(2)%count == 1 .and. &
                 ev%ev(3)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(3)%count == 2 .and. ev%ev(3)%face == 0 .and. &
                 ev%ev(4)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(4)%count == 3 .and. ev%ev(4)%face == 12, &
                 'events: the three in one step, after those already there: the touch, the islands (face 0), the ends &
                 &(their face); an end dead before the step not counted' )
    call ev%clear()
    ap = .true.
    al = .true.
    call Morph_LS_Checks_Events ( 0, 0, ap, al, ef, 0.125_R8, ev, st )
    call check ( st%ok() .and. ev%n == 0, 'events: no touch, no island gone and no end dead give none' )
    al(1,2) = .false.
    call Morph_LS_Checks_Events ( 0, 0, ap, al, ef, 0.125_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%face == 21 .and. ev%ev(1)%count == 1, &
                 'events: the start of chain 2 dead, its face' )
  end subroutine events_of_step


  subroutine refusals_fluid ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g, g0
    type(morph_status_t)  :: st
    real(R8), allocatable :: p0(:,:,:), p1(:,:,:), bad(:,:,:)
    real(R8) :: f0(N1,N2), f1(N1,N2), dvol
    integer(I4) :: nt, ng, nback, k, shp(3,3), b
    logical :: ok, act(NB)

    call merge_fields ( f0, f1 )
    act = .true.
    call one_grid ( g, act, X0 )
    p0 = slots ( g, f0 )
    p1 = slots ( g, f1 )

    call Morph_LS_Grid_Init ( g0, 2, [3,3], H, [ (0, b = 1, 9) ], ex, st )
    ok = .not. st%ok()
    call Morph_LS_Checks_Fluid ( g0, ex, p0, p1, .false., nt, ng, dvol, nback, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, 'not initialised') .and. zero4(nt, ng, nback, dvol), &
                 'refused: a grid whose Init was refused, the outputs 0' )

    shp = reshape( [NBN-1,NBN,NB, NBN,NBN-1,NB, NBN,NBN,NB-1], [3,3] )
    ok = .true.
    do k = 1, 3
      if ( allocated(bad) ) deallocate( bad )
      allocate( bad(shp(1,k), shp(2,k), shp(3,k)) )
      bad = 1.0_R8
      call Morph_LS_Checks_Fluid ( g, ex, p0, bad, .false., nt, ng, dvol, nback, st )
      if ( .not. ( st%code == MORPH_ERR_SHAPE .and. says(st, 'psi is') .and. zero4(nt, ng, nback, dvol) ) ) ok = .false.
      call Morph_LS_Checks_Fluid ( g, ex, bad, p1, .false., nt, ng, dvol, nback, st )
      if ( .not. ( st%code == MORPH_ERR_SHAPE .and. says(st, 'psi_prev is') .and. zero4(nt, ng, nback, dvol) ) ) ok = .false.
    enddo
    call check ( ok, 'refused: psi or psi_prev short of a node or a slot along each axis (MORPH_ERR_SHAPE)' )

    g%nranks = 2
    call Morph_LS_Checks_Fluid ( g, ex, p0, p1, .false., nt, ng, dvol, nback, st )
    ok = st%code == MORPH_ERR_EXCHANGE .and. says(st, 'the exchange is rank 0 of 1') .and. zero4(nt, ng, nback, dvol)
    g%nranks = 1
    g%me = 1
    call Morph_LS_Checks_Fluid ( g, ex, p0, p1, .false., nt, ng, dvol, nback, st )
    call check ( ok .and. st%code == MORPH_ERR_EXCHANGE .and. zero4(nt, ng, nback, dvol), &
                 'refused: an exchange of another number of ranks or another rank' )
    g%me = 0

    bad = p1
    bad(3,4,5) = QNAN
    call Morph_LS_Checks_Fluid ( g, ex, p0, bad, .false., nt, ng, dvol, nback, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'psi that is not finite') .and. zero4(nt, ng, nback, dvol)
    bad(3,4,5) = -PINF
    call Morph_LS_Checks_Fluid ( g, ex, p0, bad, .false., nt, ng, dvol, nback, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'psi that is not finite') .and. zero4(nt, ng, nback, dvol), &
                 'refused: psi with a NaN or an infinity' )

    bad = p0
    bad(2,2,7) = PINF
    call Morph_LS_Checks_Fluid ( g, ex, bad, p1, .false., nt, ng, dvol, nback, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'psi_prev infinite') .and. zero4(nt, ng, nback, dvol)
    bad = p0
    bad(:,:,7) = QNAN
    bad(8,8,7) = 1.0_R8
    call Morph_LS_Checks_Fluid ( g, ex, bad, p1, .false., nt, ng, dvol, nback, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'psi_prev infinite') .and. zero4(nt, ng, nback, dvol), &
                 'refused: psi_prev with an infinity, or a slot of NaN with one finite value' )

    call one_grid ( g, act, [ X0M(1), -H ] )
    call Morph_LS_Checks_Fluid ( g, ex, p0, p1, .true., nt, ng, dvol, nback, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'below the axis') .and. zero4(nt, ng, nback, dvol)
    call Morph_LS_Checks_Fluid ( g, ex, p0, p1, .false., nt, ng, dvol, nback, st )
    call check ( ok .and. st%ok() .and. nt == 1 .and. ng == 0, &
                 'refused: in the meridian plane a grid from r = -h; in the plane the same grid is not' )
  end subroutine refusals_fluid


  logical function zero4 ( nt, ng, nback, dvol )
    integer(I4), intent(in) :: nt, ng, nback
    real(R8),    intent(in) :: dvol
    zero4 = nt == 0 .and. ng == 0 .and. nback == 0 .and. same1(dvol, 0.0_R8)
  end function zero4


  !> An open chain of 5 nodes on the first axis, x_ref 1/2 apart, the anchor
  !> at node 3 held; a closed one of 6 round a 4 x 1 rectangle, its anchors at
  !> 2 and 5.
  subroutine spans_of_step ()
    type(morph_event_list_t) :: ev
    type(morph_status_t) :: st
    real(R8) :: xr(2,5), x(2,5), qr(2,6), q(2,6), wr(2,9), w(2,9)
    logical  :: an(5), ho(5), aq(6), hq(6), aw(9), hw(9)

    xr = reshape( [ 0.0_R8, 0.0_R8,  0.5_R8, 0.0_R8,  1.0_R8, 0.0_R8,  1.5_R8, 0.0_R8,  2.0_R8, 0.0_R8 ], [2,5] )
    an = [ .false., .false., .true., .false., .false. ]
    ho = an
    x  = xr
    x(1,1:3) = [ 0.0_R8, 0.125_R8, 0.25_R8 ]          ! l = 1/4 of lr = 1, exactly
    x(1,4:5) = [ 1.25_R8, 2.25_R8 ]
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.5_R8, ev, st )
    call check ( st%ok() .and. ev%n == 0, 'spans: a span at exactly a quarter of its reference length gives no event' )
    x(1,1) = 2.0_R8**(-55)                            ! l = 1/4 - 2**-55, the double below 1/4
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.5_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%code == MORPH_EV_SPAN_BLOCKEDGE .and. ev%ev(1)%count == 1 &
                 .and. ev%ev(1)%face == 1 .and. ev%ev(1)%stops .and. same1(ev%ev(1)%stroke, 0.5_R8), &
                 'spans: the double below a quarter gives one SPAN_BLOCKEDGE, at the face of its first side' )
    call ev%clear()
    ho = .false.
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.5_R8, ev, st )
    call check ( st%ok() .and. ev%n == 0, 'spans: the same span collapsed with no held end gives none' )
    ho = an
    x(1,4:5) = [ 0.3125_R8, 0.375_R8 ]                ! both spans below a quarter: count 2, the first one's face
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.75_R8, ev, st )
    call check ( st%ok() .and. ev%n == 2 .and. ev%ev(2)%code == MORPH_EV_SPAN_BLOCKEDGE .and. ev%ev(2)%count == 2 &
                 .and. ev%ev(2)%face == 1 .and. same1(ev%ev(2)%stroke, 0.75_R8), &
                 'spans: both spans of the held anchor collapsed, one event of count 2, appended' )
    call ev%clear()

    qr = reshape( [ 0.0_R8, 0.0_R8,  2.0_R8, 0.0_R8,  4.0_R8, 0.0_R8,  4.0_R8, 1.0_R8,  2.0_R8, 1.0_R8, &
                    0.0_R8, 1.0_R8 ], [2,6] )
    aq = [ .false., .true., .false., .false., .true., .false. ]
    hq = [ .false., .false., .false., .false., .true., .false. ]
    q  = qr
    q(:,6) = [ 1.9375_R8, 1.0_R8 ]                    ! the span 5, 6, 1, 2: l = 1/16 + 1 + 1/16 < 5/4
    q(:,1) = [ 1.9375_R8, 0.0_R8 ]
    call Morph_LS_Checks_Spans ( q, qr, [1, 7], [.true.], aq, hq, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 5, &
                 'spans: the span across a closed chain''s start, its face the side from the held anchor' )
    call ev%clear()
    hq = [ .false., .true., .false., .false., .false., .false. ]
    call Morph_LS_Checks_Spans ( q, qr, [1, 7], [.true.], aq, hq, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 5, &
                 'spans: the same span held at its other end' )
    call ev%clear()
    aq = .false.
    hq = .false.
    call Morph_LS_Checks_Spans ( q, qr, [1, 7], [.true.], aq, hq, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 0, 'spans: a closed chain without anchors has no span' )
    hq = .true.
    q  = 0.125_R8*qr                                  ! round at 1/8 of its reference length, every node held
    call Morph_LS_Checks_Spans ( q, qr, [1, 7], [.true.], aq, hq, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 0, 'spans: a closed chain without anchors, shrunk, every node held: no span' )
    q  = qr
    q(:,6) = [ 1.9375_R8, 1.0_R8 ]
    q(:,1) = [ 1.9375_R8, 0.0_R8 ]

    ! two chains: the open one of 3 nodes (2 sides), then the closed one: its span from 5 is face 2 + 5
    wr(:,1:3) = reshape( [ 0.0_R8, 4.0_R8,  1.0_R8, 4.0_R8,  2.0_R8, 4.0_R8 ], [2,3] )
    wr(:,4:9) = qr
    w = wr
    w(:,4:9) = q
    aw = [ .false., .false., .false., .false., .true., .false., .false., .true., .false. ]
    hw = [ .false., .false., .false., .false., .false., .false., .false., .true., .false. ]
    call Morph_LS_Checks_Spans ( w, wr, [1, 4, 10], [.false., .true.], aw, hw, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 7, &
                 'spans: two chains, the face counted across the first one''s sides' )
    call ev%clear()
  end subroutine spans_of_step


  !> The walk's edges: chains before the one with the event (a closed one
  !> without anchors, a closed one with them), both spans of a closed chain
  !> collapsed (the first from the chain's first anchor), the last span of an
  !> open chain (its last side counted, the chain not closed by it), a span of
  !> one side, each span against its own reference length, a closed chain
  !> whose first node is an anchor.
  subroutine spans_more ()
    type(morph_event_list_t) :: ev
    type(morph_status_t) :: st
    real(R8) :: xr(2,5), x(2,5), qr(2,6), q(2,6), cr(2,4), tr(2,15), t(2,15)
    logical  :: an(5), ho(5), aq(6), hq(6), at(15), ht(15), ok

    xr = reshape( [ 0.0_R8, 0.0_R8,  0.5_R8, 0.0_R8,  1.0_R8, 0.0_R8,  1.5_R8, 0.0_R8,  2.0_R8, 0.0_R8 ], [2,5] )
    qr = reshape( [ 0.0_R8, 0.0_R8,  2.0_R8, 0.0_R8,  4.0_R8, 0.0_R8,  4.0_R8, 1.0_R8,  2.0_R8, 1.0_R8, &
                    0.0_R8, 1.0_R8 ], [2,6] )
    cr = reshape( [ 10.0_R8, 0.0_R8,  11.0_R8, 0.0_R8,  11.0_R8, 1.0_R8,  10.0_R8, 1.0_R8 ], [2,4] )

    ! a closed chain without anchors (4 sides), a closed one with anchors at its reference (6 sides, nothing
    ! collapsed), an open one whose first span is collapsed: face 4 + 6 + 1
    an = [ .false., .false., .true., .false., .false. ]
    x  = xr
    x(1,1:3) = [ 2.0_R8**(-55), 0.125_R8, 0.25_R8 ]
    aq = [ .false., .true., .false., .false., .true., .false. ]
    hq = [ .false., .false., .false., .false., .true., .false. ]
    tr(:,1:4) = cr
    tr(:,5:10) = qr
    tr(:,11:15) = xr
    t(:,1:4) = cr
    t(:,5:10) = qr
    t(:,11:15) = x
    at = [ .false., .false., .false., .false., aq, an ]
    ht = [ .false., .false., .false., .false., hq, an ]
    call Morph_LS_Checks_Spans ( t, tr, [1, 5, 11, 16], [.true., .true., .false.], at, ht, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 11, &
                 'spans: after a closed chain without anchors and a closed one with them, the face counts their sides' )
    call ev%clear()

    q = qr                                            ! the spans 2..5 and 5..2 both at l = 9/8 < 5/4
    q(:,1) = [ 1.9375_R8, 0.0_R8 ]
    q(:,3) = [ 2.0625_R8, 0.0_R8 ]
    q(:,4) = [ 2.0625_R8, 1.0_R8 ]
    q(:,6) = [ 1.9375_R8, 1.0_R8 ]
    hq = [ .false., .true., .false., .false., .false., .false. ]
    call Morph_LS_Checks_Spans ( q, qr, [1, 7], [.true.], aq, hq, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 2 .and. ev%ev(1)%face == 2, &
                 'spans: both spans of a closed chain collapsed, the face of the first from its first anchor' )
    call ev%clear()

    x = xr
    x(1,4) = 1.03125_R8                               ! the span 3..5: sides 1/32 and 31/32, l = lr = 1
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, an, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 0, 'spans: the last span of an open chain counts its last side' )
    x(1,5) = 1.0625_R8                                ! now l = 1/16: collapsed, face 3
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, an, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 3, &
                 'spans: the last span of an open chain collapsed, the chain not closed by it' )
    call ev%clear()

    x = xr
    x(1,4) = 1.0625_R8                                ! anchors 3 and 4: the span 3..4 of one side, 1/16 of its 1/2
    an = [ .false., .false., .true., .true., .false. ]
    ho = [ .false., .false., .false., .true., .false. ]
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 3, &
                 'spans: a span of one side between two anchors' )
    call ev%clear()

    x = xr
    x(1,5) = 1.6875_R8                                ! the span 4..5 at 3/8 of its own 1/2 (below 1/4 of 2, both spans')
    an = [ .false., .false., .false., .true., .false. ]
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, an, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 0, 'spans: each span against its own reference length' )

    q = qr                                            ! anchors 1 and 2: the span 1..2 of one side, 1/32 of its 2
    q(:,1) = [ 1.9375_R8, 0.0_R8 ]
    aq = [ .true., .true., .false., .false., .false., .false. ]
    hq = [ .true., .false., .false., .false., .false., .false. ]
    call Morph_LS_Checks_Spans ( q, qr, [1, 7], [.true.], aq, hq, 1.0_R8, ev, st )
    call check ( st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 1, &
                 'spans: a closed chain whose first node is an anchor, its first span from there' )
    call ev%clear()

    ! the span 1..3 at 1/8 of its reference length, the node 2 inside it held and not an anchor: it bounds no span
    x  = xr
    x(1,1:3) = [ 0.0_R8, 0.0625_R8, 0.125_R8 ]
    an = [ .false., .false., .true., .false., .false. ]
    ho = [ .false., .true., .false., .false., .false. ]
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 1.0_R8, ev, st )
    ok = st%ok() .and. ev%n == 0
    call ev%clear()
    ho = [ .false., .true., .true., .true., .false. ]
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 1.0_R8, ev, st )
    call check ( ok .and. st%ok() .and. ev%n == 1 .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 1, &
                 'spans: a held node that is not an anchor bounds no span: no event of its own, the held anchor''s one' )
    call ev%clear()
  end subroutine spans_more


  !> Chain 1 open, nodes 1..4 (sides 1..3); chain 2 closed, nodes 5..9
  !> (sides 4..8, side 8 from node 9 to node 5); the stroke 0.5.
  subroutine inert_case ( p, q, n, face, what )
    logical,          intent(in) :: p(9), q(9)
    integer(I4),      intent(in) :: n, face
    character(len=*), intent(in) :: what
    type(morph_event_list_t) :: ev
    type(morph_status_t) :: st
    logical :: ok
    call Morph_LS_Checks_Inert ( p, q, [1, 5, 10], [.false., .true.], 0.5_R8, ev, st )
    ok = st%ok() .and. ev%n == min(n, 1)
    if ( ok .and. n > 0 ) ok = ev%ev(1)%code == MORPH_EV_FACE_INERT .and. ev%ev(1)%stops .and. &
                              ev%ev(1)%count == n .and. ev%ev(1)%face == face .and. ev%ev(1)%stroke == 0.5_R8
    call check ( ok, 'inert: ' // what )
  end subroutine inert_case


  subroutine inert_of_step ()
    logical, parameter :: F = .false., T = .true.
    call inert_case ( [F,F,F,F,F,F,F,F,F], [T,F,F,F,F,F,F,F,F], 0, 0, &
                      'one node alone, at an open end, makes no side inert' )
    call inert_case ( [F,F,F,F,F,F,F,F,F], [T,T,F,F,F,F,F,F,F], 1, 1, &
                      'two neighbours: FACE_INERT that stops, count 1, face 1, the stroke' )
    call inert_case ( [T,T,F,F,F,F,F,F,F], [T,T,T,F,T,F,F,F,T], 2, 2, &
                      'side 1 already inert not counted; sides 2 and 8 (across the closed chain''s start): count 2, face 2' )
    call inert_case ( [T,T,T,F,T,F,F,F,T], [T,T,T,F,T,F,F,F,T], 0, 0, 'nothing new, no event' )
    call inert_case ( [T,T,T,F,T,F,F,F,T], [T,F,T,T,T,F,F,F,T], 1, 3, &
                      'node 2 no longer inert gives nothing; side 3 inert anew: count 1, face 3' )
    call inert_case ( [F,F,F,F,F,F,F,F,F], [F,F,F,F,F,T,T,F,F], 1, 5, &
                      'a side of the second chain: face 5, the sides counted across the chains' )
  end subroutine inert_of_step


  subroutine refusals_inert ()
    type(morph_event_list_t) :: ev
    type(morph_status_t) :: st
    logical :: p(5), q(5), ok

    p = .false.
    q = .true.
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call Morph_LS_Checks_Inert ( p, q, [1, 6], [.false.], 0.0_R8, ev, st )
    ok = st%ok() .and. ev%n == 2
    call ev%clear()
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call check ( ok, 'inert refused: the input the refusals change gives an event' )
    call Morph_LS_Checks_Inert ( p(1:4), q, [1, 6], [.false.], 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_SHAPE .and. ev%n == 1 .and. says(st, '4 flags at the start')
    call Morph_LS_Checks_Inert ( p, q, [1, 3, 6], [.false.], 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1 .and. says(st, 'chain starts'), &
                 'inert refused: flags of two sizes, first not nch + 1 (MORPH_ERR_SHAPE), the events untouched' )
    call Morph_LS_Checks_Inert ( p, q, [1], [ logical :: ], 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'no chain') .and. ev%n == 1
    call Morph_LS_Checks_Inert ( p, q, [2, 6], [.false.], 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'the chains start at 2') .and. ev%n == 1
    call Morph_LS_Checks_Inert ( p, q, [1, 5], [.false.], 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'end before 5') .and. ev%n == 1
    call Morph_LS_Checks_Inert ( p, q, [1, 2, 6], [.false., .false.], 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 1 nodes') .and. ev%n == 1
    call Morph_LS_Checks_Inert ( p, q, [1, 3, 6], [.true., .false.], 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 2 nodes') .and. ev%n == 1, &
                 'inert refused: no chain, chains from 2 or ending early, an open chain of 1 node, a closed one of 2' )
    call Morph_LS_Checks_Inert ( p, q, [1, 6], [.false.], QNAN, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. ev%n == 1
    call Morph_LS_Checks_Inert ( p, q, [1, 6], [.false.], -PINF, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. ev%n == 1, &
                 'inert refused: a stroke NaN or infinite (MORPH_ERR_INPUT), the events untouched' )
  end subroutine refusals_inert


  !> The pairs of a wall of places p (in h, two per node), its chains.
  subroutine fin_wall ( p, first, closed, pa, pb, gap, half, st, pp, pn, mir )
    real(R8),                 intent(in)  :: p(:)
    integer(I4),              intent(in)  :: first(:)
    logical,                  intent(in)  :: closed(:)
    integer(I4), allocatable, intent(out) :: pa(:,:), pb(:,:)
    real(R8),    allocatable, intent(out) :: gap(:), half(:)
    type(morph_status_t),     intent(out) :: st
    real(R8), optional,       intent(in)  :: pp(:,:), pn(:,:)
    logical,  optional,       intent(in)  :: mir(:)
    real(R8) :: none(2,0)
    if ( present(pp) ) then
      call Morph_LS_Checks_Fin_Pairs ( H*reshape(p, [2, size(p)/2]), first, closed, pp, pn, mir, H, pa, pb, gap, half, st )
    else
      call Morph_LS_Checks_Fin_Pairs ( H*reshape(p, [2, size(p)/2]), first, closed, none, none, [ logical :: ], H, &
                                       pa, pb, gap, half, st )
    endif
  end subroutine fin_wall


  !> The places (in h) of a whole fin: bases from -10 and to 10 at y = 0,
  !> its top from (-3, ht) to (3, ht), its flanks down to x = -+(3 + ht t),
  !> in two sides each; tl and tr the tangents of the left and right flank.
  function fin_places ( ht, tl, tr ) result ( p )
    real(R8), intent(in) :: ht, tl, tr
    real(R8) :: p(18)
    p = [ -10.0_R8, 0.0_R8, -3.0_R8 - ht*tl, 0.0_R8, -3.0_R8 - (ht/2.0_R8)*tl, ht/2.0_R8, -3.0_R8, ht, 0.0_R8, ht, &
          3.0_R8, ht, 3.0_R8 + (ht/2.0_R8)*tr, ht/2.0_R8, 3.0_R8 + ht*tr, 0.0_R8, 10.0_R8, 0.0_R8 ]
  end function fin_places


  !> One FIN_CONSUMED (n > 0, count n, face, the stroke 0.75) or none.
  logical function fin_event ( ev, n, face ) result ( ok )
    type(morph_event_list_t), intent(in) :: ev
    integer(I4),              intent(in) :: n, face
    character(len=MORPH_MSGLEN) :: want
    ok = ev%n == min(n, 1)
    if ( ok .and. n > 0 ) ok = ev%ev(1)%code == MORPH_EV_FIN_CONSUMED .and. ev%ev(1)%stops .and. &
                              ev%ev(1)%count == n .and. ev%ev(1)%face == face .and. ev%ev(1)%stroke == 0.75_R8
    write(want,'(A,I0,A)') 'fin: ', n, ' piece(s) of propellant between faces parallel within the fin angle, within ' // &
          'half a cell of vanishing at once'
    if ( ok .and. n > 0 ) ok = ev%ev(1)%message == want
  end function fin_event


  subroutine fin_pairs_of_wall ()
    real(R8), parameter :: A2 = 0.03490658503988659_R8, A25 = 0.04363323129985824_R8, A3 = 0.05235987755982989_R8
    real(R8), parameter :: A4 = 0.06981317007977318_R8, MARGIN = 2.0_R8**(-30)
    integer(I4), allocatable :: pa(:,:), pb(:,:)
    real(R8),    allocatable :: gap(:), half(:), p(:)
    type(morph_status_t)     :: st
    type(morph_event_list_t) :: ev
    real(R8) :: d(8), pp(2,1), pn(2,1), pw(2,5), t, rr, dd
    integer(I4) :: k
    logical  :: ok

    call fin_wall ( fin_places ( 8.0_R8, 0.0_R8, 0.0_R8 ), [1, 10], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = all( pa(:,1) == [2, 2] ) .and. all( pb(:,1) == [6, 2] ) .and. gap(1) == 6.0_R8*H .and. half(1) == 0.0_R8
    call check ( ok, 'fin pairs: a whole fin with parallel flanks: one pair, its flanks (sides 2-3, 6-7), gap 6 h, ' // &
                 'half-angle 0' )
    d = 2.5_R8*H
    call fin_wall ( fin_places ( 8.0_R8, tan(A2), tan(A2) ), [1, 10], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = all( pa(:,1) == [2, 2] ) .and. all( pb(:,1) == [6, 2] ) .and. abs(half(1) - A2) <= MARGIN .and. &
                   abs(gap(1) - 6.0_R8*H) <= 1.0e-15_R8
    if ( ok ) call Morph_LS_Checks_Fins ( pa, pb, gap, half, [1, 10], [.false.], d, A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 2 ), 'fin pairs: tapered at 2 degrees: its half-angle ' // &
                 'within the margin of 2 degrees, gap 6 h (the top''s corners); FIN_CONSUMED at fin_angle 2 degrees' )
    call ev%clear()
    call fin_wall ( fin_places ( 8.0_R8, tan(A25), tan(A25) ), [1, 10], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) call Morph_LS_Checks_Fins ( pa, pb, gap, half, [1, 10], [.false.], d, A2, H, 0.75_R8, ev, st )
    ok = ok .and. st%ok() .and. fin_event ( ev, 0, 0 )
    if ( ok ) call Morph_LS_Checks_Fins ( pa, pb, gap, half, [1, 10], [.false.], d, A3, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 2 ), 'fin pairs: tapered at 2.5 degrees: none at fin_angle ' // &
                 '2 degrees, FIN_CONSUMED at 3' )
    call ev%clear()
    call fin_wall ( fin_places ( 8.0_R8, 0.0_R8, tan(A4) ), [1, 10], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = abs(half(1) - A2) <= MARGIN
    if ( ok ) call Morph_LS_Checks_Fins ( pa, pb, gap, half, [1, 10], [.false.], d, A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 2 ), 'fin pairs: one flank upright, the other at 4 ' // &
                 'degrees: half-angle 2 degrees within the margin, FIN_CONSUMED at fin_angle 2 degrees' )
    call ev%clear()
    pp(:,1) = [ 0.0_R8, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    p = [ 0.0_R8, 8.0_R8, 1.5_R8, 8.0_R8, 3.0_R8, 8.0_R8, 3.0_R8, 4.0_R8, 3.0_R8, 0.0_R8, 6.5_R8, 0.0_R8, 10.0_R8, 0.0_R8 ]
    call fin_wall ( p, [1, 8], [.false.], pa, pb, gap, half, st, pp, pn, [ .true. ] )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = all( pa(:,1) == [3, 2] ) .and. all( pb(:,1) == [0, 0] ) .and. gap(1) == 3.0_R8*H .and. half(1) == 0.0_R8
    pn(:,1) = [ 2.0_R8, 0.0_R8 ]
    call fin_wall ( p, [1, 8], [.false.], pa, pb, gap, half, st, pp, pn, [ .true. ] )
    ok = ok .and. st%ok() .and. size(gap) == 1
    if ( ok ) ok = gap(1) == 3.0_R8*H
    pn(:,1) = [ 0.0_R8, 0.0_R8 ]
    call fin_wall ( p, [1, 8], [.false.], pa, pb, gap, half, st, pp, pn, [ .true. ] )
    ok = ok .and. st%ok() .and. size(gap) == 0
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    call fin_wall ( p, [1, 8], [.false.], pa, pb, gap, half, st, pp, pn, [ .false. ] )
    call check ( ok .and. st%ok() .and. size(gap) == 0, 'fin pairs: half a fin against a mirror plane: its flank, ' // &
                 'gap 3 h, half-angle 0 (also with a normal of length 2); against an inert plane, or one of normal 0, none' )
    call fin_wall ( [ -10.0_R8, 0.0_R8, -3.0_R8, 0.0_R8, -3.0_R8, 4.0_R8, 3.0_R8, 4.0_R8, 3.0_R8, 0.0_R8, 10.0_R8, 0.0_R8 ], &
                    [1, 7], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = all( pa(:,1) == [2, 1] ) .and. all( pb(:,1) == [4, 1] ) .and. gap(1) == 6.0_R8*H
    call fin_wall ( [ -10.0_R8, 0.0_R8, -3.0_R8, 0.0_R8, -3.0_R8, 1.5_R8, 3.0_R8, 1.5_R8, 3.0_R8, 0.0_R8, 10.0_R8, 0.0_R8 ], &
                    [1, 7], [.false.], pa, pb, gap, half, st )
    ok = ok .and. st%ok() .and. size(gap) == 0
    call fin_wall ( [ -10.0_R8, 0.0_R8, -3.0_R8, 0.0_R8, -3.0_R8, 4.0_R8, 3.0_R8, 6.5_R8, 3.0_R8, 2.5_R8, 10.0_R8, 2.5_R8 ], &
                    [1, 7], [.false.], pa, pb, gap, half, st )
    call check ( ok .and. st%ok() .and. size(gap) == 0, 'fin pairs: a fin 4 h tall, a pair; 1.5 h tall (runs under ' // &
                 '2 h), none; flanks that overlap by 1.5 h, none' )
    call fin_wall ( [ 8.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 6.0_R8, 8.0_R8, 6.0_R8, 16.0_R8, 6.0_R8, 16.0_R8, 0.0_R8 ], &
                    [1, 7], [.true.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 2
    if ( ok ) ok = all( pa(:,1) == [2, 1] ) .and. all( pb(:,1) == [5, 1] ) .and. gap(1) == 16.0_R8*H .and. &
                   all( pa(:,2) == [3, 2] ) .and. all( pb(:,2) == [6, 2] ) .and. gap(2) == 6.0_R8*H
    call check ( ok, 'fin pairs: a slab, a closed rectangle 16 h by 6 h, its first side in a long one: the short sides ' // &
                 '(gap 16 h), then the long ones, the second across the chain''s start (sides 6 and 1, gap 6 h)' )
    call fin_wall ( [ -10.0_R8, 8.0_R8, -3.0_R8, 8.0_R8, -3.0_R8, 0.0_R8, 3.0_R8, 0.0_R8, 3.0_R8, 8.0_R8, 10.0_R8, 8.0_R8 ], &
                    [1, 7], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 0
    deallocate( p )
    allocate( p(32) )
    do k = 0, 15
      p(2*k+1:2*k+2) = 8.0_R8*[ cos(2.0_R8*TWOPI*real(k, R8)/32.0_R8), sin(2.0_R8*TWOPI*real(k, R8)/32.0_R8) ]
    enddo
    call fin_wall ( p, [1, 17], [.true.], pa, pb, gap, half, st )
    call check ( ok .and. st%ok() .and. size(gap) == 0, 'fin pairs: a slot (its faces across the fluid) and a port of ' // &
                 '16 sides 3.1 h long (the fluid inside): none' )
    call fin_wall ( [ fin_places ( 8.0_R8, 0.0_R8, 0.0_R8 ), -1.0_R8, 3.0_R8, 1.0_R8, 3.0_R8, 1.0_R8, 5.0_R8, -1.0_R8, 5.0_R8 ], &
                    [1, 10, 14], [.false., .true.], pa, pb, gap, half, st )
    call check ( st%ok() .and. size(gap) == 0, 'fin pairs: a square port between the flanks of a fin: none (the way ' // &
                 'between them crosses it)' )
    pw = reshape([ 0.32552121113578325_R8, -0.91654377107943508_R8, -0.076795504152092978_R8, -0.053772790907910567_R8, &
                   0.39356684667930952_R8, -0.26299855161930591_R8, 0.4133650555872605_R8, -0.282796760527257_R8, &
                   0.43316326449521153_R8, -0.30259496943520808_R8 ], [2,5])
    pp(:,1) = [ 0.57058571731975627_R8, 0.39952842046208786_R8 ]
    pn(:,1) = [ -0.8191520442889918_R8, -0.57357643635104605_R8 ]
    call Morph_LS_Checks_Fin_Pairs ( pw, [1, 6], [.false.], pp, pn, [ .true. ], H, pa, pb, gap, half, st )
    ok = st%ok()
    if ( ok ) ok = .not. any( pa(1,:) == 1 .and. pb(1,:) == 0 )
    call check ( ok, 'fin pairs: the way from a run to a mirror plane through a vertex of the wall (a whole tooth of 10 ' // &
                 'degrees turned by 35, its sides there at u = 1 + 1.1e-15 and -1.2e-15): blocked, no pair with the plane' )
    call fin_wall ( [ -10.0_R8, 0.0_R8, -3.0_R8, 0.0_R8, -2.99_R8, 3.0_R8, -3.0_R8, 8.0_R8, 3.0_R8, 8.0_R8, 2.99_R8, 3.0_R8, &
                      3.0_R8, 0.0_R8, 10.0_R8, 0.0_R8 ], [1, 9], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = all( pa(:,1) == [2, 2] ) .and. all( pb(:,1) == [5, 2] ) .and. gap(1) == 6.0_R8*H .and. half(1) == 0.0_R8
    call check ( ok, 'fin pairs: flanks of two sides each, bent inward by 0.31 degrees: one pair (sides 2-3, 5-6), gap 6 h ' // &
                 '(the way from one chord to the other crosses their own sides, skipped)' )
    call fin_wall ( [ 8.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.01_R8, 2.0_R8, 0.0_R8, 6.0_R8, 8.0_R8, 6.0_R8, 16.0_R8, 6.0_R8, &
                      15.99_R8, 2.0_R8, 16.0_R8, 0.0_R8 ], [1, 9], [.true.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 2
    if ( ok ) ok = all( pa(:,1) == [2, 2] ) .and. all( pb(:,1) == [6, 2] ) .and. gap(1) == 16.0_R8*H .and. &
                   all( pa(:,2) == [4, 2] ) .and. all( pb(:,2) == [8, 2] ) .and. gap(2) == 6.0_R8*H
    call check ( ok, 'fin pairs: the slab with its short sides in two sides bent inward by 0.43 degrees: the pairs of the ' // &
                 'straight slab (sides 2-3 and 6-7, gap 16 h; 4-5 and 8-1, gap 6 h)' )
    call fin_wall ( [ -3.0_R8, 0.0_R8, -3.0_R8, 8.0_R8, 3.0_R8, 8.0_R8, 3.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 6.0_R8 ], &
                    [1, 7], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 2
    if ( ok ) ok = all( pa(:,1) == [2, 1] ) .and. all( pb(:,1) == [4, 1] ) .and. gap(1) == 8.0_R8*H .and. &
                   all( pa(:,2) == [3, 1] ) .and. all( pb(:,2) == [5, 1] ) .and. gap(2) == 3.0_R8*H
    call check ( ok, 'fin pairs: a crack 6 h deep ends the chain between the flanks: the flanks (the chain''s first run) ' // &
                 'blocked by its last side; the top with the base (gap 8 h), the second flank with the crack (gap 3 h)' )
    p = fin_places ( 8.0_R8, 0.0_R8, 0.0_R8 )
    call fin_wall ( [ p(1:4), p(3:18) ], [1, 11], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = all( pa(:,1) == [3, 2] ) .and. all( pb(:,1) == [7, 2] ) .and. gap(1) == 6.0_R8*H .and. half(1) == 0.0_R8
    call check ( ok, 'fin pairs: the whole fin with its first corner repeated (side 2 of zero length): its pair, sides ' // &
                 '3-4 and 7-8, gap 6 h' )
    pp(:,1) = [ 30.0_R8*H, 0.0_R8 ]
    pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    call fin_wall ( [ fin_places ( 8.0_R8, 0.0_R8, 0.0_R8 ), 30.0_R8, 8.0_R8, 31.5_R8, 8.0_R8, 33.0_R8, 8.0_R8, 33.0_R8, &
                      4.0_R8, 33.0_R8, 0.0_R8 ], [1, 10, 15], [.false., .false.], pa, pb, gap, half, st, pp, pn, [ .true. ] )
    ok = st%ok() .and. size(gap) == 2
    if ( ok ) ok = all( pa(:,1) == [2, 2] ) .and. all( pb(:,1) == [6, 2] ) .and. gap(1) == 6.0_R8*H .and. &
                   all( pa(:,2) == [11, 2] ) .and. all( pb(:,2) == [0, 0] ) .and. gap(2) == 3.0_R8*H .and. half(2) == 0.0_R8
    call check ( ok, 'fin pairs: two chains, a whole fin and half a fin whose last run, the flank, faces the mirror ' // &
                 'plane x = 30 h: the fin''s pair, then the flank''s (sides 11-12, gap 3 h); none across the chains' )
    if ( ok ) then
      call ev%clear()
      deallocate( p )
      allocate( p(12) )
      p = 0.0_R8
      p(11:12) = 3.0_R8*H
      call Morph_LS_Checks_Fins ( pa, pb, gap, half, [1, 10, 15], [.false., .false.], p, A2, H, 0.75_R8, ev, st )
      ok = st%ok() .and. fin_event ( ev, 1, 11 )
    endif
    call check ( ok, 'fins: the two chains, 3 h on the second''s flank alone: FIN_CONSUMED, its face side 11' )
    call ev%clear()
    deallocate( p )
    allocate( p(140) )
    p(1:2) = [ -2.0_R8, 0.0_R8 ]
    t = 0.0_R8
    do k = 1, 17
      p(8*k-5:8*k+2) = [ t, 0.0_R8, t, 4.0_R8, t + 2.0_R8 + k, 4.0_R8, t + 2.0_R8 + k, 0.0_R8 ]
      t = t + 4.0_R8 + k
    enddo
    p(139:140) = [ t, 0.0_R8 ]
    call fin_wall ( p, [1, 71], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 17
    if ( ok ) ok = all( pa(1,:) == [( 4*k - 2, k = 1, 17 )] ) .and. all( pb(1,:) == [( 4*k, k = 1, 17 )] ) .and. &
                   all( pa(2,:) == 1 ) .and. all( pb(2,:) == 1 ) .and. all( gap == [( (2.0_R8 + k)*H, k = 1, 17 )] ) .and. &
                   all( half == 0.0_R8 )
    call check ( ok, 'fin pairs: a comb of 17 teeth 4 h tall, 3 to 19 h wide, slots of 2 h: 17 pairs, each tooth''s ' // &
                 'flanks in order, its width the gap; no flanks of two teeth across the gas' )
    call fin_wall ( [ -10.0_R8, 2.0_R8, 0.0_R8, 2.0_R8, 0.0_R8, 8.0_R8, 5.0_R8, 8.0_R8, 3.5_R8, 0.0_R8, 14.0_R8, 0.0_R8 ], &
                    [1, 7], [.false.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) == 1
    if ( ok ) ok = all( pa(:,1) == [2, 1] ) .and. all( pb(:,1) == [4, 1] ) .and. &
                   abs(gap(1) - 31.0_R8*H/sqrt(66.25_R8)) <= 8.0_R8*epsilon(1.0_R8)*gap(1) .and. &
                   abs(half(1) - 0.5_R8*atan(1.5_R8/8.0_R8)) <= MARGIN
    call check ( ok, 'fin pairs: a flank 6 h tall against one 8.1 h long, tilted, that reaches past its foot: the gap ' // &
                 'from that foot to inside the other, 31/sqrt(66.25) h, not from an end' )
    deallocate( p )
    allocate( p(808) )
    rr = 0.5_R8/sin(TWOPI*0.245_R8/360.0_R8)
    dd = rr/sin(TWOPI*8.0_R8/360.0_R8)
    do k = 0, 400
      t = TWOPI*(98.0_R8 - 0.49_R8*real(k, R8))/360.0_R8
      p(2*k+3:2*k+4) = [ dd + rr*cos(t), rr*sin(t) ]
    enddo
    p(1:2) = 0.5_R8*p(3:4)
    p(805:806) = 0.5_R8*p(803:804)
    p(807:808) = 0.0_R8
    call fin_wall ( p, [1, 405], [.true.], pa, pb, gap, half, st )
    ok = st%ok() .and. size(gap) > 0
    if ( ok ) ok = any( pa(1,:) == 404 .and. pa(2,:) == 3 .and. pb(1,:) == 401 .and. pb(2,:) == 3 )
    call check ( ok, 'fin pairs: a closed teardrop, an arc of 400 sides 1 h long turning 0.49 degrees each and a tip ' // &
                 'of 16 degrees, its one corner before its last side: the straight run across the chain''s start is ' // &
                 'one (side 404, 3 sides), paired with the other straight (401, 3 sides)' )
  end subroutine fin_pairs_of_wall


  subroutine fins_of_step ()
    real(R8), parameter :: A2 = 0.03490658503988659_R8, A25 = 0.04363323129985824_R8, A3 = 0.05235987755982989_R8
    real(R8), parameter :: MARGIN = 2.0_R8**(-30)
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8) :: d(8), d6(6)
    logical  :: ok

    d = nearest( 2.5_R8*H, -1.0_R8 )
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [0.0_R8], [1, 10], [.false.], &
                                d, A2, H, 0.75_R8, ev, st )
    ok = st%ok() .and. fin_event ( ev, 0, 0 )
    d = 2.5_R8*H
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [0.0_R8], [1, 10], [.false.], &
                                d, A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 2 ), 'fins: the pair of a fin 6 h wide: none an ulp below ' // &
                 '3 h - h/2, at it FIN_CONSUMED that stops, count 1, face 2 (its A''s first side), the stroke' )
    call ev%clear()
    d = nearest( 2.5_R8*H, -1.0_R8 )
    call Morph_LS_Checks_Fins ( reshape([3, 2], [2,1]), reshape([0, 0], [2,1]), [3.0_R8*H], [0.0_R8], [1, 8], [.false.], &
                                d(1:6), A2, H, 0.75_R8, ev, st )
    ok = st%ok() .and. fin_event ( ev, 0, 0 )
    d = 2.5_R8*H
    call Morph_LS_Checks_Fins ( reshape([3, 2], [2,1]), reshape([0, 0], [2,1]), [3.0_R8*H], [0.0_R8], [1, 8], [.false.], &
                                d(1:6), A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 3 ), 'fins: a run against a plane, gap 3 h: its begin is ' // &
                 'the gap (none an ulp below 3 h - h/2, the event at it)' )
    call ev%clear()
    d = 0.0_R8
    d(3) = 2.5_R8*H
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [0.0_R8], [1, 10], [.false.], &
                                d, A2, H, 0.75_R8, ev, st )
    ok = st%ok() .and. fin_event ( ev, 0, 0 )
    d(7) = 2.5_R8*H
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [0.0_R8], [1, 10], [.false.], &
                                d, A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 2 ), 'fins: the mean of the largest displacement along each ' // &
                 'run: 2.5 h on one side of A alone, none; and on one side of B, the event' )
    call ev%clear()
    d = 10.0_R8*H
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [A25], [1, 10], [.false.], &
                                d, A2, H, 0.75_R8, ev, st )
    ok = st%ok() .and. fin_event ( ev, 0, 0 )
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [A25], [1, 10], [.false.], &
                                d, A3, H, 0.75_R8, ev, st )
    ok = ok .and. st%ok() .and. fin_event ( ev, 1, 2 )
    call ev%clear()
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [A2 + 0.5_R8*MARGIN], [1, 10], &
                                [.false.], d, A2, H, 0.75_R8, ev, st )
    ok = ok .and. st%ok() .and. fin_event ( ev, 1, 2 )
    call ev%clear()
    call Morph_LS_Checks_Fins ( reshape([2, 2], [2,1]), reshape([6, 2], [2,1]), [6.0_R8*H], [A2 + 2.0_R8*MARGIN], [1, 10], &
                                [.false.], d, A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 0, 0 ), 'fins: a half-angle of 2.5 degrees, none at fin_angle 2 ' // &
                 'degrees and the event at 3; 2 degrees and half the margin, the event at 2; and twice the margin, none' )
    call ev%clear()
    d6 = 7.5_R8*H
    call Morph_LS_Checks_Fins ( reshape([2, 1, 3, 2], [2,2]), reshape([5, 1, 6, 2], [2,2]), [16.0_R8*H, 6.0_R8*H], &
                                [0.0_R8, 0.0_R8], [1, 7], [.true.], d6, A2, H, 0.75_R8, ev, st )
    ok = st%ok() .and. fin_event ( ev, 2, 2 )
    call ev%clear()
    d6 = 2.5_R8*H
    call Morph_LS_Checks_Fins ( reshape([2, 1, 3, 2], [2,2]), reshape([5, 1, 6, 2], [2,2]), [16.0_R8*H, 6.0_R8*H], &
                                [0.0_R8, 0.0_R8], [1, 7], [.true.], d6, A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 3 ), 'fins: the slab''s two pairs at 7.5 h, count 2, face 2; ' // &
                 'at 2.5 h the long sides alone, count 1, face 3' )
    call ev%clear()
    d6 = 0.0_R8
    d6(1) = nearest( 5.0_R8*H, -1.0_R8 )
    call Morph_LS_Checks_Fins ( reshape([2, 1, 3, 2], [2,2]), reshape([5, 1, 6, 2], [2,2]), [16.0_R8*H, 6.0_R8*H], &
                                [0.0_R8, 0.0_R8], [1, 7], [.true.], d6, A2, H, 0.75_R8, ev, st )
    ok = st%ok() .and. fin_event ( ev, 0, 0 )
    d6(1) = 5.0_R8*H
    call Morph_LS_Checks_Fins ( reshape([2, 1, 3, 2], [2,2]), reshape([5, 1, 6, 2], [2,2]), [16.0_R8*H, 6.0_R8*H], &
                                [0.0_R8, 0.0_R8], [1, 7], [.true.], d6, A2, H, 0.75_R8, ev, st )
    call check ( ok .and. st%ok() .and. fin_event ( ev, 1, 3 ), 'fins: the slab, 5 h on side 1 alone (the run of sides ' // &
                 '6 and 1 across the chain''s start): none an ulp below, the event at it' )
  end subroutine fins_of_step


  subroutine refusals_fin_pairs ()
    integer(I4), allocatable :: pa(:,:), pb(:,:)
    real(R8),    allocatable :: gap(:), half(:)
    type(morph_status_t)     :: st
    real(R8) :: x(2,9), pp(2,1), pn(2,1), none(2,0)
    logical  :: ok

    x  = H*reshape(fin_places ( 8.0_R8, 0.0_R8, 0.0_R8 ), [2,9])
    pp = 0.0_R8
    pn = reshape([ 1.0_R8, 0.0_R8 ], [2,1])
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .false. ], H, pa, pb, gap, half, st )
    call check ( st%ok() .and. size(gap) == 1, 'fin pairs refused: the input the refusals change gives a pair' )
    call Morph_LS_Checks_Fin_Pairs ( reshape([ x, x(:,1:4) ], [3,6]), [1, 7], [.false.], pp, pn, [ .false. ], H, pa, pb, &
                                     gap, half, st )
    ok = st%code == MORPH_ERR_SHAPE .and. says(st, 'fin pairs: places 3 x 6') .and. size(gap) == 0 .and. size(pa,2) == 0
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 5, 10], [.false.], pp, pn, [ .false. ], H, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, '3 chain starts') .and. size(gap) == 0
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, reshape([ pn, pn ], [2,2]), [ .false. ], H, pa, pb, gap, &
                                     half, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, 'normals 2 x 2') .and. size(gap) == 0
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .true., .true. ], H, pa, pb, gap, half, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, '2 mirror flags') .and. size(gap) == 0, &
                 'fin pairs refused: places not (2, nn), first not nch + 1, normals not one per point, mirror flags ' // &
                 'not one per plane (MORPH_ERR_SHAPE), no pair' )
    call Morph_LS_Checks_Fin_Pairs ( x, [1], [ logical :: ], none, none, [ logical :: ], H, pa, pb, gap, half, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'fin pairs: no chain')
    call Morph_LS_Checks_Fin_Pairs ( x, [2, 10], [.false.], none, none, [ logical :: ], H, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fin pairs: the chains start at 2') .and. size(gap) == 0
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 9], [.false.], none, none, [ logical :: ], H, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'end before 9') .and. size(gap) == 0
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 9, 10], [.false., .false.], none, none, [ logical :: ], H, pa, pb, gap, half, &
                                     st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fin pairs: chain 2 has 1 nodes') .and. size(gap) == 0
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 2, 10], [.false., .false.], none, none, [ logical :: ], H, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fin pairs: chain 1 has 1 nodes')
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 3, 10], [.true., .false.], none, none, [ logical :: ], H, pa, pb, gap, half, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 2 nodes') .and. size(gap) == 0, &
                 'fin pairs refused: no chain, chains from 2 or ending early, an open chain of 1 node (first, last), a ' // &
                 'closed one of 2; the fin in the chains read, no pair' )
    x(2,5) = QNAN
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .false. ], H, pa, pb, gap, half, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'fin pairs: a place, or a plane''s point')
    x(2,5) = 8.0_R8*H
    pp(1,1) = PINF
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .false. ], H, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'not finite') .and. size(gap) == 0
    pp(1,1) = 0.0_R8
    pn(2,1) = QNAN
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .false. ], H, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'not finite')
    pn(2,1) = 0.0_R8
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .true. ], 0.0_R8, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fin pairs: the spacing h') .and. size(gap) == 0
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .true. ], QNAN, pa, pb, gap, half, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'spacing h')
    call Morph_LS_Checks_Fin_Pairs ( x, [1, 10], [.false.], pp, pn, [ .true. ], PINF, pa, pb, gap, half, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'spacing h') .and. size(gap) == 0, &
                 'fin pairs refused: a place, a plane''s point, a normal not finite; h 0, a NaN, infinite (MORPH_ERR_INPUT); ' // &
                 'the fin beside an inert plane, no pair' )
  end subroutine refusals_fin_pairs


  subroutine refusals_fins ()
    real(R8), parameter :: A2 = 0.03490658503988659_R8
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    integer(I4) :: pa(2,1), pb(2,1)
    real(R8)    :: d(8)
    logical     :: ok

    pa(:,1) = [ 2, 2 ]
    pb(:,1) = [ 6, 2 ]
    d = 2.5_R8*H
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, 0.0_R8, ev, st )
    ok = st%ok() .and. ev%n == 2
    call ev%clear()
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call check ( ok, 'fins refused: the input the refusals change gives an event' )
    call Morph_LS_Checks_Fins ( reshape([ pa, 1 ], [3,1]), pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, &
                                0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_SHAPE .and. says(st, 'fins: runs A 3 x 1') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, reshape([ pb, pb ], [2,2]), [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, &
                                0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, 'B 2 x 2') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [ real(R8) :: ], [1, 10], [.false.], d, A2, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, '0 half-angles') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 5, 10], [.false.], d, A2, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, '3 chain starts') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d(1:7), A2, H, 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, 'fins: 7 displacements for 8 sides') .and. ev%n == 1, &
                 'fins refused: runs not (2, np) both, half-angles not np, first not nch + 1, displacements not one ' // &
                 'per side (MORPH_ERR_SHAPE), the events untouched' )
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1], [ logical :: ], d, A2, H, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'fins: no chain') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [2, 11], [.false.], d, A2, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fins: the chains start at 2') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 2, 10], [.false., .false.], d, A2, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fins: chain 1 has 1 nodes') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 3, 10], [.true., .false.], d, A2, H, 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 2 nodes') .and. ev%n == 1, &
                 'fins refused: no chain, chains from node 2, an open chain of 1 node, a closed one of 2 (MORPH_ERR_INPUT)' )
    call Morph_LS_Checks_Fins ( reshape([ 8, 2 ], [2,1]), pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, &
                                0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'fins: pair 1 has a run') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( reshape([ 9, 1 ], [2,1]), pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, &
                                0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'pair 1 has a run') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, reshape([ 0, 1 ], [2,1]), [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, &
                                0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'pair 1 has a run') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, reshape([ 6, 0 ], [2,1]), [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, &
                                0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'pair 1 has a run') .and. ev%n == 1, &
                 'fins refused: a run past its open chain''s last side, one from no side, a B of no first side, one of ' // &
                 'no side (MORPH_ERR_INPUT)' )
    call Morph_LS_Checks_Fins ( pa, pb, [-H], [0.0_R8], [1, 10], [.false.], d, A2, H, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'fins: a gap, a half-angle or a displacement') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [QNAN], [1, 10], [.false.], d, A2, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'negative or not finite') .and. ev%n == 1
    d(8) = -H
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'negative or not finite') .and. ev%n == 1
    d(8) = 2.5_R8*H
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, -1.0e-300_R8, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fins: the fin angle') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, nearest(MORPH_LS_FIN_FACE, 1.0_R8), &
                                H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fin angle') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, QNAN, H, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fin angle') .and. ev%n == 1
    d = 3.0_R8*H
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, 0.0_R8, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fins: the spacing h') .and. ev%n == 1
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, A2, H, QNAN, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'fins: the stroke') .and. ev%n == 1, &
                 'fins refused: a gap below 0, a half-angle NaN, a displacement below 0; fin_angle below 0, above pi/4, ' // &
                 'a NaN; h 0; a stroke NaN (MORPH_ERR_INPUT), the events untouched' )
    call Morph_LS_Checks_Fins ( pa, pb, [6.0_R8*H], [0.0_R8], [1, 10], [.false.], d, 0.7853981633974483_R8, H, &
                                0.0_R8, ev, st )
    call check ( st%ok() .and. abs(MORPH_LS_FIN_FACE - atan(1.0_R8)) <= epsilon(1.0_R8), 'fins: a fin angle of ' // &
                 'pi/4 taken; MORPH_LS_FIN_FACE, the largest, is pi/4' )
  end subroutine refusals_fins


  subroutine refusals_swept ()
    real(R8) :: xp(2,3), x(2,3), sw, x3(3,3)
    type(morph_status_t) :: st
    logical :: ok

    xp = reshape( [ 0.0_R8, 0.5_R8,  0.25_R8, 0.5_R8,  0.5_R8, 0.5_R8 ], [2,3] )
    x  = xp
    x3 = 0.0_R8
    call Morph_LS_Checks_Swept ( xp, x3, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = st%code == MORPH_ERR_SHAPE .and. same1(sw, 0.0_R8)
    call Morph_LS_Checks_Swept ( x3, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE
    call Morph_LS_Checks_Swept ( xp(:,1:2), x, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., &
                                 sw, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE
    call Morph_LS_Checks_Swept ( xp, x, [1, 2, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, 'chain starts'), &
                 'swept refused: places of 3 rows, of other shapes, first not nch + 1 (MORPH_ERR_SHAPE)' )

    call Morph_LS_Checks_Swept ( xp, x, [1], [ logical :: ], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'no chain')
    call Morph_LS_Checks_Swept ( xp, x, [2, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'the chains start at 2')
    call Morph_LS_Checks_Swept ( xp, x, [1, 3], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'end before 3')
    call Morph_LS_Checks_Swept ( xp, x, [1, 2, 4], [.false., .false.], [.true.], [0.1_R8], .false., sw, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 1 nodes')
    call Morph_LS_Checks_Swept ( xp(:,1:2), x(:,1:2), [1, 3], [.true.], [.true., .true.], [0.1_R8, 0.1_R8], &
                                 .false., sw, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 2 nodes'), &
                 'swept refused: no chain, chains from 2 or ending early, an open chain of 1 node, a closed one of 2' )

    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = st%code == MORPH_ERR_SHAPE .and. says(st, '1 burning flags')
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8], .false., sw, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. says(st, '1 displacements'), &
                 'swept refused: burning or disp not one per side' )

    x(1,2) = QNAN
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'not finite')
    x = xp
    xp(2,3) = PINF
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'not finite')
    xp = x
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, -0.1_R8], .false., sw, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'negative or not finite')
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, PINF], .false., sw, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'negative or not finite')
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [QNAN, 0.1_R8], .false., sw, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'negative or not finite'), &
                 'swept refused: a place not finite (end, start), a displacement negative, infinite or NaN' )

    x(2,2) = -0.25_R8
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .true., sw, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'below the axis')
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .false., sw, st )
    ok = ok .and. st%ok()
    x = xp
    xp(2,1) = -0.25_R8
    call Morph_LS_Checks_Swept ( xp, x, [1, 4], [.false.], [.true., .true.], [0.1_R8, 0.1_R8], .true., sw, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'below the axis') .and. same1(sw, 0.0_R8), &
                 'swept refused: in the meridian plane a node below the axis (end, start); in the plane not' )
  end subroutine refusals_swept


  !> Each input below, were its refusal skipped, would give an event (the
  !> span 1..3 at 1/8 of its reference length 1/2, its anchor 3 held), and no
  !> later refusal rejects it: a refusal that does not return shows.
  subroutine refusals_spans ()
    type(morph_event_list_t) :: ev
    type(morph_status_t) :: st
    real(R8) :: xr(2,5), x(2,5), x0(2,5), x3(3,5), tr(2,8), t(2,8)
    logical  :: an(5), ho(5), ht(8), ok

    xr = reshape( [ 0.0_R8, 0.0_R8,  0.5_R8, 0.0_R8,  1.0_R8, 0.0_R8,  1.5_R8, 0.0_R8,  2.0_R8, 0.0_R8 ], [2,5] )
    x0 = xr
    x0(1,1:3) = [ 0.0_R8, 0.0625_R8, 0.125_R8 ]
    x  = x0
    x3 = 0.0_R8
    an = [ .false., .false., .true., .false., .false. ]
    ho = an
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = st%ok() .and. ev%n == 2
    call ev%clear()
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call check ( ok, 'spans refused: the input the refusals change gives an event' )

    call Morph_LS_Checks_Spans ( x3, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_SHAPE .and. ev%n == 1
    call Morph_LS_Checks_Spans ( x, x3, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1
    call Morph_LS_Checks_Spans ( x, xr(:,1:4), [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1
    call Morph_LS_Checks_Spans ( x, xr, [1, 3, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1 .and. says(st, 'chain starts')
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an(1:4), ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1 .and. says(st, '4 anchor')
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, [ ho, .false. ], 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1 .and. says(st, '6 hold flags'), &
                 'spans refused: places of 3 rows, reference places of other shapes, first not nch + 1, anchor or hold &
                 &not one per node (MORPH_ERR_SHAPE), the events untouched' )

    call Morph_LS_Checks_Spans ( x, xr, [1], [ logical :: ], an, ho, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'no chain') .and. ev%n == 1
    call Morph_LS_Checks_Spans ( x, xr, [2, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'the chains start at 2') .and. ev%n == 1
    call Morph_LS_Checks_Spans ( x, xr, [1, 5], [.false.], an, ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'end before 5') .and. ev%n == 1
    call Morph_LS_Checks_Spans ( x, xr, [1, 2, 6], [.false., .false.], an, ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 1 nodes') .and. ev%n == 1
    an = [ .false., .false., .false., .true., .false. ]   ! chain 2 (3..5) its anchor inside, the span 3..4 at 1/8
    ho = an
    x(1,4) = 0.1875_R8
    call Morph_LS_Checks_Spans ( x, xr, [1, 3, 6], [.true., .false.], an, ho, 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'chain 1 has 2 nodes') .and. ev%n == 1, &
                 'spans refused: no chain, chains from 2 or ending early, an open chain of 1 node, a closed one of 2' )
    x  = x0
    an = [ .false., .false., .true., .false., .false. ]
    ho = an

    an(1) = .true.
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'an anchor at an open end of chain 1') .and. ev%n == 1
    an(1) = .false.
    an(5) = .true.
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'an anchor at an open end of chain 1') &
                 .and. ev%n == 1, 'spans refused: an anchor at an open chain''s first node, at its last' )
    an(5) = .false.

    x(2,4) = QNAN
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'not finite') .and. ev%n == 1
    x = x0
    xr(1,2) = -PINF
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'not finite') .and. ev%n == 1
    xr(1,2) = 0.5_R8
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, QNAN, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. ev%n == 1
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, PINF, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. ev%n == 1, &
                 'spans refused: a place not finite (now, at the reference), a stroke NaN or infinite' )

    ho(1) = .true.
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'hold at an open end of chain 1') .and. ev%n == 1
    ho(1) = .false.
    ho(5) = .true.
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'hold at an open end of chain 1') .and. ev%n == 1, &
                 'spans refused: hold at an open chain''s first node, at its last' )
    ho(5) = .false.
    tr(:,1:3) = reshape( [ 5.0_R8, 0.0_R8,  6.0_R8, 0.0_R8,  5.0_R8, 1.0_R8 ], [2,3] )   ! a closed chain held at its
    tr(:,4:8) = xr                                                                       ! ends, then the open one
    t         = tr
    t(:,4:8)  = x
    ht = [ .true., .false., .true., ho ]
    ht(4) = .true.
    call Morph_LS_Checks_Spans ( t, tr, [1, 4, 9], [.true., .false.], [ .false., .false., .false., an ], ht, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'hold at an open end of chain 2') .and. ev%n == 1
    ht(4) = .false.
    ht(8) = .true.
    call Morph_LS_Checks_Spans ( t, tr, [1, 4, 9], [.true., .false.], [ .false., .false., .false., an ], ht, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'hold at an open end of chain 2') .and. ev%n == 1
    ht(8) = .false.
    call Morph_LS_Checks_Spans ( t, tr, [1, 4, 9], [.true., .false.], [ .false., .false., .false., an ], ht, 0.0_R8, ev, st )
    call check ( ok .and. st%ok() .and. ev%n == 2, 'spans refused: hold at the ends of an open chain after a closed one, ' // &
                 'the closed one''s first and last nodes held: not refused' )
    call ev%clear()
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call Morph_LS_Checks_Spans ( x, xr, [1, 6], [.false.], an, ho, -PINF, ev, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. ev%n == 1, 'spans refused: a stroke of -Inf' )
    an = .false.                                      ! any anchor here would be an open end of chain 2 (4..2)
    ho = .false.
    call Morph_LS_Checks_Spans ( x, xr, [1, 4, 3, 6], [.false., .false., .false.], an, ho, 0.0_R8, ev, st )
    call check ( st%code == MORPH_ERR_INPUT .and. says(st, 'chain 2 has 0 nodes') .and. ev%n == 1, &
                 'spans refused: chain starts that decrease, the length read as 0' )
  end subroutine refusals_spans


  subroutine refusals_events ()
    type(morph_event_list_t) :: ev
    type(morph_status_t) :: st
    logical :: ap(2,2), al(2,2), a3(3,2), a1(2,1)
    integer(I4) :: ef(2,2), e3(3,2), e1(2,1)
    logical :: ok

    ap = .true.
    al = .true.
    ef = 1
    a3 = .true.
    e3 = 1
    a1 = .true.
    e1 = 1
    call ev%add ( MORPH_EV_THIN, 'already there' )
    call Morph_LS_Checks_Events ( 1, 1, a3, al, ef, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_SHAPE .and. ev%n == 1
    call Morph_LS_Checks_Events ( 1, 1, ap, a3, ef, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1
    call Morph_LS_Checks_Events ( 1, 1, ap, a1, ef, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1
    call Morph_LS_Checks_Events ( 1, 1, ap, al, e3, 0.0_R8, ev, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1
    call Morph_LS_Checks_Events ( 1, 1, ap, al, e1, 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. ev%n == 1 .and. says(st, 'faces'), &
                 'events refused: ends or faces of other shapes, the events untouched' )
    ap(2,2) = .false.
    call Morph_LS_Checks_Events ( 1, 1, ap, al, ef, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, 'is alive at its end') .and. ev%n == 1
    ap = .true.
    call Morph_LS_Checks_Events ( 1, 1, ap, al, ef, QNAN, ev, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. ev%n == 1
    call Morph_LS_Checks_Events ( 1, 1, ap, al, ef, -PINF, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, 'stroke') .and. ev%n == 1, &
                 'events refused: an end alive again, a stroke NaN or infinite, the events untouched' )
    call Morph_LS_Checks_Events ( -1, 2, ap, al, ef, 0.0_R8, ev, st )
    ok = st%code == MORPH_ERR_INPUT .and. says(st, ' -1 walls that touched and 2 islands gone') .and. ev%n == 1
    call Morph_LS_Checks_Events ( 2, -1, ap, al, ef, 0.0_R8, ev, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. says(st, ' 2 walls that touched and -1 islands gone') &
                 .and. ev%n == 1, &
                 'events refused: fewer than 0 touches, fewer than 0 islands gone, the events untouched' )
  end subroutine refusals_events


  subroutine failing_exchange ()
    real(R8) :: f0(N1,N2), f1(N1,N2)
    call merge_fields ( f0, f1 )
    call each_call_fails ( 'two regions that join', f0, f1, [4, 2, 2], 1 )
    call each_call_fails ( 'no node that changes (no gather of changed nodes)', f0, f0, [3, 2, 2], 0 )
  end subroutine failing_exchange


  !> One rank: the calls counted (allgathers, swaps, ordered sums: expect),
  !> then each made to fail in turn: the exchange's status, the outputs 0;
  !> one call past the last: the outputs of one rank, touch walls touching.
  subroutine each_call_fails ( name, f0, f1, expect, touch )
    character(len=*), intent(in) :: name
    real(R8),         intent(in) :: f0(N1,N2), f1(N1,N2)
    integer(I4),      intent(in) :: expect(3), touch
    type(failing_exchange_t) :: ex
    type(morph_ls_grid_t)    :: g
    type(morph_status_t)     :: st
    real(R8) :: dvol, dvr
    real(R8), allocatable :: p0(:,:,:), p1(:,:,:)
    integer(I4) :: b, k, kind, calls(3), nt, ng, nback, ntr, ngr, nbr
    logical :: ok
    character(len=12) :: what(3)

    call Morph_LS_Grid_Init ( g, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, x0=X0 )
    p0 = slots ( g, f0 )
    p1 = slots ( g, f1 )
    ex%calls = 0
    call Morph_LS_Checks_Fluid ( g, ex, p0, p1, .false., ntr, ngr, dvr, nbr, st )
    calls = ex%calls
    ok = st%ok() .and. all( calls == expect ) .and. ntr == touch .and. ngr == 0
    what = [ character(len=12) :: 'allgather', 'swap', 'ordered sum' ]
    do kind = 1, 3
      do k = 1, calls(kind)
        ex%calls = 0
        ex%fail  = 0
        ex%fail(kind) = k
        call Morph_LS_Checks_Fluid ( g, ex, p0, p1, .false., nt, ng, dvol, nback, st )
        if ( .not. ( st%code == MORPH_ERR_EXCHANGE .and. says(st, trim(what(kind))) .and. &
                     zero4(nt, ng, nback, dvol) ) ) ok = .false.
      enddo
    enddo
    ex%calls = 0
    ex%fail  = calls + 1
    call Morph_LS_Checks_Fluid ( g, ex, p0, p1, .false., nt, ng, dvol, nback, st )
    call check ( ok .and. st%ok() .and. nt == ntr .and. ng == ngr .and. nback == nbr .and. same1(dvol, dvr), &
                 'an exchange that fails at each call in turn, ' // name // ': ' // itoa(expect(1)) // ' allgathers, ' // &
                 itoa(expect(2)) // ' swaps, ' // itoa(expect(3)) // ' ordered sums; its status, the outputs 0; one call &
                 &past the last: the outputs of one rank' )
  end subroutine each_call_fails


  !> 2 simulated ranks, one of them refusing (rank 1 a NaN in psi, then rank 0
  !> psi_prev one slot too few): both refuse, the refusing rank with its own
  !> message, the other with its code and the rank that refused; the outputs
  !> 0 on both.
  subroutine ranks_refuse ()
    type(morph_sim_world_t), target :: world
    type(morph_status_t) :: st
    real(R8) :: f0(N1,N2), f1(N1,N2)
    integer(I4) :: own(NB), b, codes(0:1,2)
    logical  :: msgs(0:1,2), zer(0:1,2)

    call merge_fields ( f0, f1 )
    do b = 1, NB
      own(b) = mod(3*b, 2)
    enddo
    codes = -1
    msgs  = .false.
    zer   = .false.
    call world%init ( 2, st )
    !$omp parallel num_threads(2)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t) :: gr
      type(morph_status_t)  :: s
      real(R8), allocatable :: p0(:,:,:), p1(:,:,:)
      integer(I4) :: tt, nt, ng, nback
      real(R8)    :: dvol
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call Morph_LS_Grid_Init ( gr, NBN, NBLK, H, own, ex, s, x0=X0 )
      allocate( p0(NBN, NBN, size(gr%blk)), p1(NBN, NBN, size(gr%blk)) )
      call Morph_LS_Grid_Scatter ( gr, f0, p0, s )
      call Morph_LS_Grid_Scatter ( gr, f1, p1, s )
      if ( tt == 1 ) p1(2,2,1) = QNAN
      call Morph_LS_Checks_Fluid ( gr, ex, p0, p1, .false., nt, ng, dvol, nback, s )
      codes(tt,1) = s%code
      zer(tt,1)   = zero4(nt, ng, nback, dvol)
      if ( tt == 1 ) then
        msgs(tt,1) = says(s, 'psi that is not finite')
      else
        msgs(tt,1) = says(s, 'refused on rank 1')
      endif
      call Morph_LS_Grid_Scatter ( gr, f1, p1, s )
      if ( tt == 0 ) then
        call Morph_LS_Checks_Fluid ( gr, ex, p0(:,:,2:), p1, .false., nt, ng, dvol, nback, s )
      else
        call Morph_LS_Checks_Fluid ( gr, ex, p0, p1, .false., nt, ng, dvol, nback, s )
      endif
      codes(tt,2) = s%code
      zer(tt,2)   = zero4(nt, ng, nback, dvol)
      if ( tt == 0 ) then
        msgs(tt,2) = says(s, 'psi_prev is')
      else
        msgs(tt,2) = says(s, 'refused on rank 0')
      endif
    end block
    !$omp end parallel
    call check ( st%ok() .and. all( codes(:,1) == MORPH_ERR_INPUT ) .and. all( msgs(:,1) ) .and. all( zer(:,1) ), &
                 '2 simulated ranks, rank 1 gives a NaN in psi: both refuse (its message there, its code and rank &
                 &here), the outputs 0' )
    call check ( all( codes(:,2) == MORPH_ERR_SHAPE ) .and. all( msgs(:,2) ) .and. all( zer(:,2) ), &
                 '2 simulated ranks, rank 0 gives psi_prev one slot too few: both refuse, the outputs 0' )
  end subroutine ranks_refuse


  !> n simulated ranks, three blocks inactive, a join, an island burnt out
  !> and a saddle in a block's north-east cell at once, then a straight front
  !> in the meridian plane, then changed nodes in one block alone (the other
  !> ranks have none): every rank has the bits of one rank.
  subroutine ranks ( n )
    integer(I4), intent(in) :: n
    type(morph_sim_world_t), target :: world
    type(morph_status_t) :: st, st1, st2
    real(R8) :: f0(N1,N2), f1(N1,N2), g0(N1,N2), g1(N1,N2), m0(N1,N2), m1(N1,N2), x, dv1, dv2
    logical  :: act(NB), oks(0:n-1)
    real(R8) :: dv3
    integer(I4) :: own(NB), b, i, j, nt1, ng1, nb1, nt2, ng2, nb2, nt3, ng3, nb3
    type(morph_status_t) :: st3

    act = .true.
    act(5)  = .false.
    act(16) = .false.
    act(20) = .false.
    do b = 1, NB
      own(b) = mod(5*b, n)
    enddo
    call merge_fields ( f0, f1 )
    call island_fields ( g0, g1 )
    where ( g0 > 0.0_R8 ) f0 = g0
    where ( g1 > 0.0_R8 ) f1 = g1
    call saddle_field ( f0, 8, 8, 1.0_R8, -3.0_R8, 1.0_R8, -1.0_R8 )
    call saddle_field ( f1, 8, 8, 1.0_R8, -0.5_R8, 1.0_R8, -1.0_R8 )
    do j = 1, N2
      do i = 1, N1
        x = X0M(1) + real(i-1, R8)*H
        m0(i,j) = x - 5.0_R8/128.0_R8
        m1(i,j) = x + 15.0_R8/128.0_R8
      enddo
    enddo
    call fluid ( f0, f1, .false., nt1, ng1, dv1, nb1, st1, act=act )
    call fluid ( m0, m1, .true., nt2, ng2, dv2, nb2, st2, act=act, org=X0M )
    call fluid ( g0, g1, .false., nt3, ng3, dv3, nb3, st3, act=act )
    call world%init ( n, st )
    oks = .false.
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t) :: gr, gm
      type(morph_status_t)  :: s
      real(R8), allocatable :: p0(:,:,:), p1(:,:,:)
      integer(I4) :: tt, nt, ng, nback
      real(R8)    :: dvol
      logical     :: ok
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call Morph_LS_Grid_Init ( gr, NBN, NBLK, H, own, ex, s, active=act, x0=X0 )
      ok = s%ok()
      if ( ok ) then
        allocate( p0(NBN, NBN, size(gr%blk)), p1(NBN, NBN, size(gr%blk)) )
        call Morph_LS_Grid_Scatter ( gr, f0, p0, s )
        call Morph_LS_Grid_Scatter ( gr, f1, p1, s )
        call Morph_LS_Checks_Fluid ( gr, ex, p0, p1, .false., nt, ng, dvol, nback, s )
        ok = s%ok() .and. nt == nt1 .and. ng == ng1 .and. nback == nb1 .and. same1(dvol, dv1)
        deallocate( p0, p1 )
      endif
      call Morph_LS_Grid_Init ( gm, NBN, NBLK, H, own, ex, s, active=act, x0=X0M )
      ok = ok .and. s%ok()
      if ( s%ok() ) then
        allocate( p0(NBN, NBN, size(gm%blk)), p1(NBN, NBN, size(gm%blk)) )
        call Morph_LS_Grid_Scatter ( gm, m0, p0, s )
        call Morph_LS_Grid_Scatter ( gm, m1, p1, s )
        call Morph_LS_Checks_Fluid ( gm, ex, p0, p1, .true., nt, ng, dvol, nback, s )
        ok = ok .and. s%ok() .and. nt == nt2 .and. ng == ng2 .and. nback == nb2 .and. same1(dvol, dv2)
        call Morph_LS_Grid_Scatter ( gr, g0, p0, s )
        call Morph_LS_Grid_Scatter ( gr, g1, p1, s )
        call Morph_LS_Checks_Fluid ( gr, ex, p0, p1, .false., nt, ng, dvol, nback, s )
        ok = ok .and. s%ok() .and. nt == nt3 .and. ng == ng3 .and. nback == nb3 .and. same1(dvol, dv3)
      endif
      oks(tt) = ok
    end block
    !$omp end parallel
    call check ( st%ok() .and. st1%ok() .and. st2%ok() .and. st3%ok() .and. nt1 == 2 .and. ng1 == 1 .and. &
                 nt3 == 0 .and. ng3 == 1 .and. all( oks ), itoa(n) // &
                 ' simulated ranks: the touches, the islands gone, dvol and nback with the bits of one rank' )
  end subroutine ranks

end program test_morph_ls_checks

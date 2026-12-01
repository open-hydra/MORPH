!> Unit test: the front of a 2-D level-set field and the distance from it
!> (Morph_LS_Distance), the tree of boxes over its segments (Morph_AABB), and
!> the zero level of phi on the grid of blocks (Morph_LS_Contour).
!>
!> Every comparison is bit for bit (the 64 bits of each value):
!>   * the kernels, on values that make every operation exact: the point of
!>     the zero level on a grid edge at either end (+0.0 and -0.0 there; the
!>     end's own bits where the formula does not give them) and inside; the
!>     nearest point on a segment before its start (the start
!>     itself, t = +0.0 also from a parameter -0.0), past its end (the end
!>     itself, where a + 1 e is not the end), inside; d2; the sort of pairs,
!>     stable;
!>   * a front from vertices and segments: lengths, tangents and
!>     pseudo-normals (unit left normals summed in segment order) of a closed
!>     loop, an open chain whose ends join one segment in and two out and two
!>     in and one out, and a vertex of two segments in and two out whose
!>     normals sum to other bits in the other order; the segments before and
!>     after; the break flags; refusals (shapes, an index
!>     out of range, a vertex that is not finite, a segment of length zero),
!>     the front empty. A front from end points: segments of length zero
!>     dropped, vertices in order of first appearance, -0.0 and +0.0 one
!>     vertex with the bits of the first; refusals;
!>   * the first node of the grid: kept, the origin when absent, refused when
!>     not finite;
!>   * the zero level on one rank against an oracle written here on the whole
!>     grid (THE ZERO LEVEL; the crossings from the public kernel; x0 and h
!>     dyadic, so every node coordinate is exact): a circle on every block
!>     and on a ring of blocks, two circles, saddles of the four kinds (two
!>     more with the centre value 0 exactly, one whose centre is > 0 only in
!>     the order of the sum), a row and a diamond of zeros (+0.0 and -0.0), a
!>     zero node at a cell of corners 0, 1, -3, 1 (phi = 0 solid: two
!>     segments through the node; fluid would give one across the cell), a
!>     front that leaves the grid (bottom and left, top and right), a front
!>     in the first block alone and one in the last block alone, no zero
!>     level (an empty front), blocks of 3, 5 and 8 nodes; the zero level at
!>     the edge of the band refused, the oracle's first cell named (once in
!>     the cell whose corner c alone is in an inactive block); a zero level
!>     just beyond the east or the north edge of the band, between its last
!>     active node and the next, neither seen nor refused (only the corners
!>     in active blocks decide).
!>     Refusals: a value that is not finite on an active block, shapes, a
!>     grid not initialised, an exchange that is not the grid's; an exchange
!>     that fails at each of the collectives (4 allgathers, 1 swap), the front
!>     empty, and one call past the last of each kind that succeeds;
!>   * 2 to 4 simulated ranks: the front of one rank on every rank, with
!>     cells at the corner of four blocks of four ranks cut by the zero level
!>     and a rank without active blocks; a refusal on one rank taken by all,
!>     every front empty; two refusing ranks, each with its own message and
!>     code, the others with the first one's;
!>   * the nearest point: Morph_LS_Nearest_Brute is the least d2, then the
!>     least index (an oracle here calling the public kernel); the tree gives
!>     the brute force's segment, t, point and d2 on the zero levels above,
!>     on segments at random that cross, on random walks of 1, 2, 4, 5 and
!>     199 segments (a leaf holds 4) and on two parallel lines with queries
!>     halfway between them (a tie at every such query); queries at random,
!>     at every vertex and midpoint, far away; an empty front gives s = 0,
!>     the query itself and d2 = huge;
!>   * the signed distance: |value| is sqrt(d2), +0.0 on the front; on closed
!>     fronts (circles, a star of 5 sharp points) its sign
!>     is the even-odd rule's (inside, phi > 0) at every query farther than
!>     1e-9 from the front (the computed nearest point is within 2.5 eps
!>     max|x| of the segment, max|x| < 2 here: below 1.2e-15), both branches
!>     (a point inside a segment, a vertex) taken; huge for an empty front.
!> Built without OpenMP, the simulated ranks are skipped, and the output says
!> so. The output must be the same at 1 and 8 threads.
module test_distance_failing_exchange
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,  only: morph_exchange_serial_t
  implicit none
  private

  !> One rank; the call of a kind whose count reaches fail(kind) fails (kind
  !> 1 allgather, 2 swap; 0 for none). calls(kind): the calls so far.
  type, public, extends(morph_exchange_serial_t) :: failing_exchange_t
    integer(I4) :: fail(2)  = 0
    integer(I4) :: calls(2) = 0
  contains
    procedure :: allgather => f_allgather
    procedure :: swap      => f_swap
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

end module test_distance_failing_exchange


program test_morph_ls_distance
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
  !$ use omp_lib, only: omp_get_thread_num
  use Morph_Types_m
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Grid
  use Morph_LS_Distance
  use Morph_AABB
  use test_distance_failing_exchange

  implicit none

  real(R8), parameter :: H     = 1.0_R8 / 32.0_R8
  real(R8), parameter :: X0(2) = [ -1.25_R8, -0.625_R8 ]   ! with H dyadic, every node coordinate is exact
  real(R8), parameter :: FAR   = 1.0e-9_R8                  ! the sign is judged farther than this from the front
  real(R8), parameter :: PI    = 3.141592653589793_R8
  real(R8), parameter :: G1 = 0.6180339887498949_R8, G2 = 0.7548776662466927_R8   ! for points at random
  real(R8), parameter :: G3 = 0.5698402909980532_R8, G4 = 0.8191725133961645_R8

  integer(I4) :: nfail
  logical     :: omp

  nfail = 0
  omp = .false.
  !$ omp = .true.
  write(*,'(A)') '== Morph level-set front, nearest point and zero level =='

  call kernels ()
  call fronts_given ()
  call fronts_from_points ()
  call grid_origin ()
  call contour_one_rank ()
  call contour_refusals ()
  call contour_failing_exchange ()
  call nearest_points ()
  call signed_distances ()
  if ( omp ) then
    call contour_ranks ()
    call contour_refusals_ranks ()
    call contour_two_refusals_ranks ()
  else
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  endif

  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' FRONT CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all front checks PASS'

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


  logical function same1 ( a, b )
    real(R8), intent(in) :: a, b
    same1 = transfer(a, 0_I8) == transfer(b, 0_I8)
  end function same1


  logical function same_v ( a, b )
    real(R8), intent(in) :: a(:), b(:)
    same_v = size(a) == size(b)
    if ( same_v ) same_v = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same_v


  logical function same_m ( a, b )
    real(R8), intent(in) :: a(:,:), b(:,:)
    same_m = size(a,1) == size(b,1) .and. size(a,2) == size(b,2)
    if ( same_m ) same_m = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same_m


  !> Two fronts with the same bits everywhere (an empty refused front has no
  !> arrays).
  logical function same_front ( a, b )
    type(morph_ls_front_t), intent(in) :: a, b
    same_front = a%nv == b%nv .and. a%ns == b%ns .and. ( allocated(a%x) .eqv. allocated(b%x) )
    if ( .not. same_front .or. .not. allocated(a%x) ) return
    same_front = same_m( a%x, b%x ) .and. all( a%seg == b%seg ) .and. all( a%prev == b%prev ) .and. &
                 all( a%next == b%next ) .and. all( a%brk .eqv. b%brk ) .and. same_v( a%slen, b%slen ) .and. &
                 same_m( a%tu, b%tu ) .and. same_m( a%pn, b%pn )
  end function same_front


  !> The front of a refusal: nothing in it.
  logical function empty ( f )
    type(morph_ls_front_t), intent(in) :: f
    empty = f%nv == 0 .and. f%ns == 0 .and. .not. allocated(f%x) .and. .not. allocated(f%seg)
  end function empty


  real(R8) function frac ( x )
    real(R8), intent(in) :: x
    frac = x - real(floor(x), R8)
  end function frac


  ! ---------------------------------------------------------------------------
  ! the kernels
  ! ---------------------------------------------------------------------------

  subroutine kernels ()
    real(R8)    :: t, px, py, d2, c, mz, k1(5), k2(5)
    integer(I4) :: perm(5), p0(0), p1(1)
    logical     :: ok

    mz = sign(0.0_R8, -1.0_R8)
    ok = same1( Morph_LS_Edge_Cross(0.0_R8, -2.0_R8, 0.5_R8, 0.5_R8 + H, H), 0.5_R8 ) .and. &
         same1( Morph_LS_Edge_Cross(mz, 2.0_R8, 0.5_R8, 0.5_R8 + H, H), 0.5_R8 ) .and. &
         same1( Morph_LS_Edge_Cross(3.0_R8, 0.0_R8, 0.5_R8, 0.5_R8 + H, H), 0.5_R8 + H ) .and. &
         same1( Morph_LS_Edge_Cross(3.0_R8, mz, 0.5_R8, 0.5_R8 + H, H), 0.5_R8 + H ) .and. &
         same1( Morph_LS_Edge_Cross(1.0_R8, -3.0_R8, 0.5_R8, 0.5_R8 + H, H), 0.5_R8 + H/4.0_R8 ) .and. &
         same1( Morph_LS_Edge_Cross(-3.0_R8, 1.0_R8, 0.5_R8, 0.5_R8 + H, H), 0.5_R8 + 0.75_R8*H )
    call check ( ok, 'edge crossing: p itself at phi_p = +0.0 or -0.0, q itself at phi_q = +0.0 or -0.0, &
                 &p + h phi_p/(phi_p - phi_q) inside' )
    ok = same1( Morph_LS_Edge_Cross(mz, 2.0_R8, mz, H, H), mz ) .and. &
         .not. same1( mz + (H*mz)/(mz - 2.0_R8), mz ) .and. &
         same1( Morph_LS_Edge_Cross(3.0_R8, 0.0_R8, 0.2_R8, 0.3_R8, 0.1_R8), 0.3_R8 ) .and. &
         .not. same1( 0.2_R8 + (0.1_R8*3.0_R8)/(3.0_R8 - 0.0_R8), 0.3_R8 )
    call check ( ok, 'edge crossing: the end itself, bits included, where the formula does not give it &
                 &(p at -0.0; q with h = 0.1)' )
    c = Morph_LS_Edge_Cross(0.3_R8, -0.7_R8, 0.1_R8, 0.1_R8 + 0.03_R8, 0.03_R8)
    call check ( same1( c, 0.1_R8 + (0.03_R8*0.3_R8)/(0.3_R8 - (-0.7_R8)) ) .and. &
                 .not. same1( c, (0.1_R8 + 0.03_R8) + (0.03_R8*(-0.7_R8))/(0.3_R8 - (-0.7_R8)) ), &
                 'edge crossing inside: the bits of p + (h phi_p)/(phi_p - phi_q), from p (from q they differ &
                 &here)' )

    ! a = (0, 0), b = (4, 0)
    call Morph_LS_Seg_Closest ( 1.0_R8, 3.0_R8, 0.0_R8, 0.0_R8, 4.0_R8, 0.0_R8, t, px, py, d2 )
    ok = same1( t, 0.25_R8 ) .and. same1( px, 1.0_R8 ) .and. same1( py, 0.0_R8 ) .and. same1( d2, 9.0_R8 )
    call Morph_LS_Seg_Closest ( -1.0_R8, 2.0_R8, 0.0_R8, 0.0_R8, 4.0_R8, 0.0_R8, t, px, py, d2 )
    ok = ok .and. same1( t, 0.0_R8 ) .and. same1( px, 0.0_R8 ) .and. same1( py, 0.0_R8 ) .and. same1( d2, 5.0_R8 )
    call Morph_LS_Seg_Closest ( 5.0_R8, -1.0_R8, 0.0_R8, 0.0_R8, 4.0_R8, 0.0_R8, t, px, py, d2 )
    ok = ok .and. same1( t, 1.0_R8 ) .and. same1( px, 4.0_R8 ) .and. same1( py, 0.0_R8 ) .and. same1( d2, 2.0_R8 )
    call check ( ok, 'nearest point on a segment: inside (t = 1/4), before the start, past the end, d2' )

    ! q at the end b of a = (0.3, 0.3) -> b = (0.9, 0.3): the parameter is 1
    ! exactly, and the point is b itself where a + (b - a) is not b
    call Morph_LS_Seg_Closest ( 0.9_R8, 0.3_R8, 0.3_R8, 0.3_R8, 0.9_R8, 0.3_R8, t, px, py, d2 )
    c = 0.3_R8 + (0.9_R8 - 0.3_R8)
    call check ( .not. same1( c, 0.9_R8 ) .and. same1( t, 1.0_R8 ) .and. same1( px, 0.9_R8 ) .and. &
                 same1( py, 0.3_R8 ) .and. same1( d2, 0.0_R8 ), &
                 'nearest point at the end of a segment: the end itself, not a + 1 (b - a)' )
    ! q at the start a of a segment going down and left: w.e = -0.0, t = +0.0
    call Morph_LS_Seg_Closest ( 1.0_R8, 1.0_R8, 1.0_R8, 1.0_R8, 0.5_R8, 0.25_R8, t, px, py, d2 )
    call check ( same1( t, 0.0_R8 ) .and. same1( px, 1.0_R8 ) .and. same1( py, 1.0_R8 ) .and. same1( d2, 0.0_R8 ), &
                 'nearest point at the start of a segment, parameter -0.0: t = +0.0, the start itself' )

    k1 = [ 2.0_R8, 1.0_R8, 2.0_R8, 1.0_R8, 0.0_R8 ]
    k2 = [ 5.0_R8, 7.0_R8, 3.0_R8, 7.0_R8, 9.0_R8 ]
    call Morph_LS_Sort_Pairs ( k1, k2, perm )
    call Morph_LS_Sort_Pairs ( k1(1:0), k2(1:0), p0 )
    call Morph_LS_Sort_Pairs ( k1(1:1), k2(1:1), p1 )
    call check ( all( perm == [5, 2, 4, 3, 1] ) .and. size(p0) == 0 .and. all( p1 == [1] ), &
                 'sort of pairs: lexicographic, equal pairs in their order; 0 and 1 pair' )
  end subroutine kernels


  ! ---------------------------------------------------------------------------
  ! fronts
  ! ---------------------------------------------------------------------------

  !> A front of three parts: a rectangle 4 x 3 counter-clockwise (vertices
  !> 1-4, segments 1-4), a vertex with two segments in and two out (vertex
  !> 5, arms 6-9, segments 5-8 along (3, 4), (4, 3), (3, -4), (-4, 3): their
  !> unit normals sum to other bits in the other order), an open chain
  !> (vertices 10-12, segments 9, 10) whose end 12 has one segment in and two
  !> out (to 13, 14: segments 11, 12) and whose start 10 two in and one out
  !> (from 15, 16: segments 13, 14). Every length is an integer, so it is
  !> exact.
  subroutine hand_front ( x, seg )
    real(R8),    allocatable, intent(out) :: x(:,:)
    integer(I4), allocatable, intent(out) :: seg(:,:)
    x = reshape( [ 0.0_R8, 0.0_R8,   4.0_R8, 0.0_R8,   4.0_R8, 3.0_R8,   0.0_R8, 3.0_R8, &
                   10.0_R8, 0.0_R8,  13.0_R8, 4.0_R8,  6.0_R8, -3.0_R8,  13.0_R8, -4.0_R8,  14.0_R8, -3.0_R8, &
                   0.0_R8, 20.0_R8,  4.0_R8, 23.0_R8,  4.0_R8, 31.0_R8, &
                   9.0_R8, 43.0_R8,  -4.0_R8, 46.0_R8,  -7.0_R8, -4.0_R8,  -20.0_R8, -1.0_R8 ], [2, 16] )
    seg = reshape( [ 1,2,  2,3,  3,4,  4,1,   5,6,  7,5,  5,8,  9,5,   10,11,  11,12,  12,13,  12,14, &
                     15,10,  16,10 ], [2, 14] )
  end subroutine hand_front


  subroutine fronts_given ()
    type(morph_ls_front_t) :: f
    type(morph_status_t)   :: st
    real(R8),    allocatable :: x(:,:), xb(:,:), tu(:,:), pn(:,:), ln(:)
    integer(I4), allocatable :: seg(:,:), sb(:,:)
    logical,     allocatable :: brk(:)
    real(R8)    :: ex, ey
    integer(I4) :: k, v
    logical     :: ok, okl, okp, okn, okb

    call hand_front ( x, seg )
    allocate( tu(2,14), pn(2,16), ln(14) )
    pn = 0.0_R8
    do k = 1, 14                       ! the lengths are integers; then divisions and sums only
      ex = x(1,seg(2,k)) - x(1,seg(1,k))
      ey = x(2,seg(2,k)) - x(2,seg(1,k))
      ln(k) = sqrt(ex*ex + ey*ey)
      tu(:,k) = [ ex/ln(k), ey/ln(k) ]
      do v = 1, 2
        pn(1,seg(v,k)) = pn(1,seg(v,k)) + (-tu(2,k))
        pn(2,seg(v,k)) = pn(2,seg(v,k)) + tu(1,k)
      enddo
    enddo
    brk = [ (k == 5, k = 1, 16) ]
    call Morph_LS_Front_Init ( x, seg, f, st, brk )
    ! a refused front has no arrays, and .and. may evaluate both sides: the
    ! arrays are read only when the front was accepted
    ok = st%ok() .and. f%nv == 16 .and. f%ns == 14
    if ( ok ) ok = same_m( f%x, x ) .and. all( f%seg == seg )
    okl = ok
    okp = ok
    okn = ok
    okb = ok
    if ( ok ) then
      okl = same_v( f%slen, ln ) .and. all( ln == [4, 3, 4, 3, 5, 5, 5, 5, 5, 8, 13, 17, 25, 29] ) .and. &
            same_m( f%tu, tu )
      okp = same_m( f%pn, pn )
      okn = all( f%next == [2, 3, 4, 1, 0, 0, 0, 0, 10, 0, 0, 0, 0, 0] ) .and. &
            all( f%prev == [4, 1, 2, 3, 0, 0, 0, 0, 0, 9, 0, 0, 0, 0] )
      okb = all( f%brk .eqv. brk )
    endif
    call check ( okl, 'a front given: lengths and unit tangents' )
    call check ( okp, 'a front given: pseudo-normals, the unit left normals summed in segment order' )
    call check ( okn, &
                 'a front given: the segments before and after, 0 at the free ends and where a vertex has two &
                 &in and two out, one in and two out, two in and one out' )
    call check ( okb, 'a front given: the break flags kept' )
    call Morph_LS_Front_Init ( x, seg, f, st )
    ok = st%ok() .and. f%nv == 16
    if ( ok ) ok = .not. any( f%brk )
    call check ( ok, 'a front given without break flags: none' )

    ! refusals
    call Morph_LS_Front_Init ( reshape( [ (1.0_R8*k, k = 1, 9) ], [3, 3] ), seg(:,1:1), f, st )
    ok = st%code == MORPH_ERR_SHAPE .and. empty( f )
    call Morph_LS_Front_Init ( x, reshape( [1, 2, 3], [3, 1] ), f, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. empty( f )
    call Morph_LS_Front_Init ( x, seg, f, st, brk(1:11) )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. empty( f )
    call check ( ok, 'a front given: vertices or segments not (2, n), break flags not one per vertex: refused, &
                 &empty' )
    xb = x
    xb(2,7) = ieee_value(0.0_R8, ieee_quiet_nan)
    call Morph_LS_Front_Init ( xb, seg, f, st )
    ok = st%code == MORPH_ERR_INPUT .and. empty( f )
    xb = x
    xb(1,3) = ieee_value(0.0_R8, ieee_positive_inf)
    call Morph_LS_Front_Init ( xb, seg, f, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. empty( f ), &
                 'a front given: a vertex NaN or infinite: refused, empty' )
    sb = seg
    sb(1,4) = 0
    call Morph_LS_Front_Init ( x, sb, f, st )
    ok = st%code == MORPH_ERR_INPUT .and. index(st%message, 'segment 4 joins vertices 0 and 1 of 16') > 0 .and. empty( f )
    sb = seg
    sb(2,10) = 17
    call Morph_LS_Front_Init ( x, sb, f, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. empty( f ), &
                 'a front given: a vertex index 0 or nv + 1: refused, empty' )
    sb = seg
    sb(2,2) = 2
    call Morph_LS_Front_Init ( x, sb, f, st )
    ok = st%code == MORPH_ERR_INPUT .and. index(st%message, 'segment 2 has length zero') > 0 .and. empty( f )
    xb = x
    xb(:,12) = xb(:,11)
    call Morph_LS_Front_Init ( xb, seg, f, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'segment 10 has length zero') > 0 &
                 .and. empty( f ), 'a front given: a segment from a vertex to itself or to another at the same &
                 &point: refused, empty' )
  end subroutine fronts_given


  subroutine fronts_from_points ()
    type(morph_ls_front_t) :: f
    type(morph_status_t)   :: st
    real(R8) :: p(2,5), q(2,5), pb(2,5)
    real(R8) :: mz
    logical  :: ok

    mz = sign(0.0_R8, -1.0_R8)
    ! 1 (1,0)->(1,1); 2 (1,1)->(1,1) of length zero; 3 (1,1)->(+0,1);
    ! 4 (-0,1)->(-0,2); 5 (+0,2)->(1,0)
    p = reshape( [ 1.0_R8, 0.0_R8,  1.0_R8, 1.0_R8,  1.0_R8, 1.0_R8,  mz, 1.0_R8,      0.0_R8, 2.0_R8 ], [2, 5] )
    q = reshape( [ 1.0_R8, 1.0_R8,  1.0_R8, 1.0_R8,  0.0_R8, 1.0_R8,  mz, 2.0_R8,      1.0_R8, 0.0_R8 ], [2, 5] )
    call Morph_LS_Front_From_Points ( p, q, f, st )
    ok = st%ok() .and. f%nv == 4 .and. f%ns == 4
    if ( ok ) ok = same_m( f%x, reshape( [ 1.0_R8, 0.0_R8,  1.0_R8, 1.0_R8,  0.0_R8, 1.0_R8,  mz, 2.0_R8 ], &
                                         [2, 4] ) ) .and. &
                   all( f%seg == reshape( [ 1,2,  2,3,  3,4,  4,1 ], [2, 4] ) ) .and. &
                   all( f%next == [2, 3, 4, 1] ) .and. all( f%prev == [4, 1, 2, 3] ) .and. .not. any( f%brk )
    call check ( ok, 'a front from end points: the segment of length zero dropped, the vertices in order of &
                 &first appearance, -0.0 and +0.0 one vertex with the first one''s bits' )
    call Morph_LS_Front_From_Points ( reshape( [ real(R8) :: ], [2, 0] ), reshape( [ real(R8) :: ], [2, 0] ), f, st )
    call check ( st%ok() .and. f%nv == 0 .and. f%ns == 0, 'a front from no end points: empty, accepted' )
    call Morph_LS_Front_From_Points ( p(:,2:2), q(:,2:2), f, st )
    call check ( st%ok() .and. f%nv == 0 .and. f%ns == 0, 'a front from one segment of length zero: empty' )

    call Morph_LS_Front_From_Points ( p, q(:,1:4), f, st )
    ok = st%code == MORPH_ERR_SHAPE .and. empty( f )
    call Morph_LS_Front_From_Points ( reshape( [ 1.0_R8 ], [1, 1] ), q(1:1,1:1), f, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. empty( f )
    pb = p
    pb(1,5) = ieee_value(0.0_R8, ieee_quiet_nan)
    call Morph_LS_Front_From_Points ( pb, q, f, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. empty( f ), &
                 'a front from end points of other counts, not (2, n) or NaN: refused, empty' )
  end subroutine fronts_from_points


  subroutine grid_origin ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g
    type(morph_status_t)  :: st
    logical :: ok

    call Morph_LS_Grid_Init ( g, 5, [2,2], H, [0, 0, 0, 0], ex, st )
    ok = st%ok() .and. same1( g%x0(1), 0.0_R8 ) .and. same1( g%x0(2), 0.0_R8 )
    call Morph_LS_Grid_Init ( g, 5, [2,2], H, [0, 0, 0, 0], ex, st, x0=X0 )
    call check ( ok .and. st%ok() .and. same1( g%x0(1), X0(1) ) .and. same1( g%x0(2), X0(2) ), &
                 'the first node of the grid: kept; the origin when absent' )
    call Morph_LS_Grid_Init ( g, 5, [2,2], H, [0, 0, 0, 0], ex, st, x0=[ ieee_value(0.0_R8, ieee_quiet_nan), 0.0_R8 ] )
    ok = st%code == MORPH_ERR_INPUT .and. .not. allocated(g%blk)
    call Morph_LS_Grid_Init ( g, 5, [2,2], H, [0, 0, 0, 0], ex, st, &
                              x0=[ 0.0_R8, ieee_value(0.0_R8, ieee_positive_inf) ] )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. .not. allocated(g%blk), &
                 'the first node of the grid NaN or infinite: refused, the grid not initialised' )
  end subroutine grid_origin


  ! ---------------------------------------------------------------------------
  ! the zero level
  ! ---------------------------------------------------------------------------

  !> The whole grid's phi, node (i, j) at X0 + (i-1, j-1) H: 1 a circle
  !> (positive inside), 2 two circles, 3 to 6 saddles at a point inside cell
  !> (11, 11), of the four kinds of THE ZERO LEVEL in that order, 7 zero on row
  !> 21 (-0.0 at two nodes), 8 zero on the 12 nodes of a diamond (-0.0 at
  !> one), 9 a circle round the first node (it leaves the grid), 10 phi = 1,
  !> 11 phi = -1, 12 a straight line through cell (15, 15), 13 a circle round
  !> the last node (it leaves the grid at the top and the right), 14 and 15
  !> saddles whose centre value is 0 exactly (a, c > 0, then b, d > 0), 16
  !> phi = 1 but at the corners of cell (11, 11): 1, -1, 2^-53, -2^-54, a
  !> saddle whose centre is > 0 in the order (((a+b)+c)+d) and 0 in the order
  !> ((a+c)+(b+d)), 17 phi = 1 but -3 at nodes (12, 12) and (22, 12), +0.0 at
  !> (11, 11) and -0.0 at (21, 11): cells whose corners are 0, 1, -3, 1, where
  !> phi = 0 solid gives two segments through the zero node and phi = 0
  !> fluid one segment across the cell, 18 and 19 the straight lines
  !> x = x0 + 19.5 h and y = y0 + 19.5 h (zero between nodes 20 and 21), 20
  !> and 21 circles of radius 2.5 h round the first and the last node (the
  !> front in the first block alone, then in the last alone).
  function field ( kind, nx, ny ) result ( f )
    integer(I4), intent(in) :: kind, nx, ny
    real(R8), allocatable   :: f(:,:)
    real(R8)    :: x, y, xc, yc, r0, lx, ly, sx, sy, mz
    integer(I4) :: i, j

    allocate( f(nx,ny) )
    mz = sign(0.0_R8, -1.0_R8)
    lx = H*real(nx-1, R8)
    ly = H*real(ny-1, R8)
    xc = X0(1) + 0.53_R8*lx
    yc = X0(2) + 0.47_R8*ly
    r0 = 0.31_R8*min(lx, ly)
    sx = X0(1) + 10.37_R8*H
    sy = X0(2) + 10.41_R8*H
    do j = 1, ny
      do i = 1, nx
        x = X0(1) + H*real(i-1, R8)
        y = X0(2) + H*real(j-1, R8)
        select case ( kind )
        case ( 1 ); f(i,j) = r0 - hypot(x - xc, y - yc)
        case ( 2 ); f(i,j) = max( 0.18_R8*min(lx, ly) - hypot(x - (X0(1) + 0.3_R8*lx), y - yc), &
                                  0.18_R8*min(lx, ly) - hypot(x - (X0(1) + 0.72_R8*lx), y - yc) )
        case ( 3 ); f(i,j) =  (x - sx)*(y - sy) + 0.02_R8*H*H
        case ( 4 ); f(i,j) =  (x - sx)*(y - sy) - 0.1_R8*H*H
        case ( 5 ); f(i,j) = -(x - sx)*(y - sy) + 0.02_R8*H*H
        case ( 6 ); f(i,j) = -(x - sx)*(y - sy) - 0.1_R8*H*H
        case ( 7 ); f(i,j) = y - (X0(2) + 20.0_R8*H)
        case ( 8 ); f(i,j) = abs(x - (X0(1) + 30.0_R8*H)) + abs(y - (X0(2) + 20.0_R8*H)) - 3.0_R8*H
        case ( 9 ); f(i,j) = 0.5_R8*min(lx, ly) - hypot(x - X0(1), y - X0(2))
        case ( 10 ); f(i,j) = 1.0_R8
        case ( 12 ); f(i,j) = (x - (X0(1) + 14.5_R8*H)) + 0.3_R8*(y - (X0(2) + 14.5_R8*H))
        case ( 13 ); f(i,j) = 0.5_R8*min(lx, ly) - hypot(x - (X0(1) + lx), y - (X0(2) + ly))
        case ( 14 ); f(i,j) =  (x - (X0(1) + 10.5_R8*H))*(y - (X0(2) + 10.5_R8*H))
        case ( 15 ); f(i,j) = -(x - (X0(1) + 10.5_R8*H))*(y - (X0(2) + 10.5_R8*H))
        case ( 16, 17 ); f(i,j) = 1.0_R8
        case ( 18 ); f(i,j) = x - (X0(1) + 19.5_R8*H)
        case ( 19 ); f(i,j) = y - (X0(2) + 19.5_R8*H)
        case ( 20 ); f(i,j) = 2.5_R8*H - hypot(x - X0(1), y - X0(2))
        case ( 21 ); f(i,j) = 2.5_R8*H - hypot(x - (X0(1) + lx), y - (X0(2) + ly))
        case default; f(i,j) = -1.0_R8
        end select
      enddo
    enddo
    if ( kind == 7 ) then
      f(4,21)  = mz
      f(30,21) = mz
    else if ( kind == 8 ) then
      f(31,24) = mz
    else if ( kind == 17 ) then
      f(12,12) = -3.0_R8
      f(22,12) = -3.0_R8
      f(11,11) = 0.0_R8
      f(21,11) = mz
    else if ( kind == 16 ) then
      f(12,11) = -1.0_R8
      f(12,12) = 2.0_R8**(-53)
      f(11,12) = -2.0_R8**(-54)
    endif
  end function field


  !> The active blocks: 1 all; 2 a ring along the circle of field 1 (the
  !> blocks whose centre is within 2.4 block sides of it); 3 the left half,
  !> whose edge the circle crosses; 4 all but block (4, 4); 5 the lower half.
  function pattern ( kind, nbn, nblk ) result ( act )
    integer(I4), intent(in) :: kind, nbn, nblk(2)
    logical :: act(nblk(1)*nblk(2))
    real(R8)    :: lx, ly, x, y
    integer(I4) :: b, ib, jb
    lx = H*real(nbn*nblk(1)-1, R8)
    ly = H*real(nbn*nblk(2)-1, R8)
    do b = 1, nblk(1)*nblk(2)
      ib = mod(b-1, nblk(1)) + 1
      jb = (b-1)/nblk(1) + 1
      select case ( kind )
      case ( 1 ); act(b) = .true.
      case ( 2 )
        x = X0(1) + H*(real((ib-1)*nbn, R8) + 0.5_R8*real(nbn-1, R8))
        y = X0(2) + H*(real((jb-1)*nbn, R8) + 0.5_R8*real(nbn-1, R8))
        act(b) = abs( hypot(x - (X0(1) + 0.53_R8*lx), y - (X0(2) + 0.47_R8*ly)) - 0.31_R8*min(lx, ly) ) &
                 < 2.4_R8*H*real(nbn, R8)
      case ( 3 ); act(b) = ib <= nblk(1)/2
      case ( 5 ); act(b) = jb <= 4
      case default; act(b) = .not. ( ib == 4 .and. jb == 4 )
      end select
    enddo
  end function pattern


  !> THE ZERO LEVEL of Morph_LS_Distance, written on the whole grid f(nx, ny)
  !> with blocks of nbn x nbn and the active blocks act: the end points of the
  !> segments, p(:,k) to q(:,k), in order of block, cell and pair (those of
  !> length zero kept: Morph_LS_Front_From_Points drops them); edge, the first
  !> cell in that order where the zero level reaches the edge of the band
  !> ([0, 0] if none); br, the saddle cells by kind (a, c > 0 with the centre
  !> > 0, then <= 0; b, d > 0 with the centre <= 0, then > 0).
  subroutine oracle_contour ( nbn, nblk, act, f, p, q, edge, br )
    integer(I4),           intent(in)  :: nbn, nblk(2)
    logical,               intent(in)  :: act(:)
    real(R8),              intent(in)  :: f(:,:)
    real(R8), allocatable, intent(out) :: p(:,:), q(:,:)
    integer(I4),           intent(out) :: edge(2), br(4)
    real(R8), allocatable :: pp(:,:), qq(:,:)
    real(R8)    :: v(4), xs(2), ys(2), pt(2,0:3), cen
    integer(I4) :: nx, ny, b, ib, jb, li, lj, i, j, k, m, np, npair, ci(4), cj(4), pairs(2,2)
    logical     :: inb(4), pos(4)

    nx = size(f,1)
    ny = size(f,2)
    allocate( pp(2, 2*nx*ny), qq(2, 2*nx*ny) )
    m = 0
    edge = 0
    br = 0
    do b = 1, nblk(1)*nblk(2)
      if ( .not. act(b) ) cycle
      ib = mod(b-1, nblk(1)) + 1
      jb = (b-1)/nblk(1) + 1
      do lj = 1, nbn
        do li = 1, nbn
          i = (ib-1)*nbn + li
          j = (jb-1)*nbn + lj
          if ( i == nx .or. j == ny ) cycle             ! no cell beyond the last node
          ci = [ i, i+1, i+1, i ]
          cj = [ j, j, j+1, j+1 ]
          do k = 1, 4
            v(k)   = f(ci(k), cj(k))
            inb(k) = act( (ci(k)-1)/nbn + 1 + ((cj(k)-1)/nbn)*nblk(1) )
          enddo
          pos = v > 0.0_R8
          if ( .not. all(inb) ) then
            if ( any(inb .and. pos) .and. any(inb .and. .not. pos) .and. edge(1) == 0 ) edge = [ i, j ]
            cycle
          endif
          if ( all(pos) .or. .not. any(pos) ) cycle
          xs = [ X0(1) + H*real(i-1, R8), X0(1) + H*real(i, R8) ]
          ys = [ X0(2) + H*real(j-1, R8), X0(2) + H*real(j, R8) ]
          ! edge k runs from corner k+1 to corner mod(k+1,4)+1; on the grid,
          ! from its node of lower index
          if ( pos(1) .neqv. pos(2) ) pt(:,0) = [ Morph_LS_Edge_Cross(v(1), v(2), xs(1), xs(2), H), ys(1) ]
          if ( pos(2) .neqv. pos(3) ) pt(:,1) = [ xs(2), Morph_LS_Edge_Cross(v(2), v(3), ys(1), ys(2), H) ]
          if ( pos(3) .neqv. pos(4) ) pt(:,2) = [ Morph_LS_Edge_Cross(v(4), v(3), xs(1), xs(2), H), ys(2) ]
          if ( pos(4) .neqv. pos(1) ) pt(:,3) = [ xs(1), Morph_LS_Edge_Cross(v(1), v(4), ys(1), ys(2), H) ]
          npair = 2
          if ( pos(1) .and. pos(3) .and. .not. ( pos(2) .or. pos(4) ) ) then
            cen = (((v(1) + v(2)) + v(3)) + v(4)) / 4.0_R8
            if ( cen > 0.0_R8 ) then
              pairs = reshape( [ 0,1,  2,3 ], [2,2] )
              br(1) = br(1) + 1
            else
              pairs = reshape( [ 0,3,  2,1 ], [2,2] )
              br(2) = br(2) + 1
            endif
          else if ( pos(2) .and. pos(4) .and. .not. ( pos(1) .or. pos(3) ) ) then
            cen = (((v(1) + v(2)) + v(3)) + v(4)) / 4.0_R8
            if ( cen <= 0.0_R8 ) then
              pairs = reshape( [ 1,0,  3,2 ], [2,2] )
              br(3) = br(3) + 1
            else
              pairs = reshape( [ 1,2,  3,0 ], [2,2] )
              br(4) = br(4) + 1
            endif
          else
            npair = 1                                   ! from the edge that leaves phi > 0 to the one that returns
            do k = 0, 3
              if ( pos(k+1) .and. .not. pos(mod(k+1,4)+1) ) pairs(1,1) = k
              if ( .not. pos(k+1) .and. pos(mod(k+1,4)+1) ) pairs(2,1) = k
            enddo
          endif
          do np = 1, npair
            m = m + 1
            pp(:,m) = pt(:,pairs(1,np))
            qq(:,m) = pt(:,pairs(2,np))
          enddo
        enddo
      enddo
    enddo
    p = pp(:,1:m)
    q = qq(:,1:m)
  end subroutine oracle_contour


  !> This rank's slots of the whole grid f.
  function slots_of ( g, f ) result ( p )
    type(morph_ls_grid_t), intent(in) :: g
    real(R8),              intent(in) :: f(:,:)
    real(R8), allocatable :: p(:,:,:)
    type(morph_status_t)  :: st
    allocate( p(g%nbn, g%nbn, size(g%blk)) )
    call Morph_LS_Grid_Scatter ( g, f, p, st )
  end function slots_of


  !> The zero level of f on one rank (a serial exchange).
  subroutine one_rank ( nbn, nblk, act, f, front, st )
    integer(I4),            intent(in)  :: nbn, nblk(2)
    logical,                intent(in)  :: act(:)
    real(R8),               intent(in)  :: f(:,:)
    type(morph_ls_front_t), intent(out) :: front
    type(morph_status_t),   intent(out) :: st
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g
    integer(I4) :: b
    call Morph_LS_Grid_Init ( g, nbn, nblk, H, [ (0, b = 1, size(act)) ], ex, st, active=act, x0=X0 )
    if ( .not. st%ok() ) return
    call Morph_LS_Contour ( g, ex, slots_of(g, f), front, st )
  end subroutine one_rank


  subroutine contour_case ( kind, pat, nbn, nblk, name, branch )
    integer(I4),           intent(in) :: kind, pat, nbn, nblk(2)
    character(len=*),      intent(in) :: name
    integer(I4), optional, intent(in) :: branch
    type(morph_ls_front_t) :: front, ref
    type(morph_status_t)   :: st, sr
    real(R8), allocatable :: f(:,:), p(:,:), q(:,:)
    logical,  allocatable :: act(:)
    integer(I4) :: edge(2), br(4)
    character(len=:), allocatable :: cell
    logical :: ok

    f   = field ( kind, nbn*nblk(1), nbn*nblk(2) )
    act = pattern ( pat, nbn, nblk )
    call oracle_contour ( nbn, nblk, act, f, p, q, edge, br )
    call one_rank ( nbn, nblk, act, f, front, st )
    if ( edge(1) > 0 ) then
      cell = 'at cell ' // itoa(edge(1)) // ', ' // itoa(edge(2)) // ' of the whole grid'
      call check ( st%code == MORPH_ERR_INPUT .and. index(st%message, cell) > 0 .and. empty( front ), &
                   name // ': refused ' // cell )
      return
    endif
    call Morph_LS_Front_From_Points ( p, q, ref, sr )
    ok = st%ok() .and. sr%ok() .and. same_front( front, ref )
    if ( present(branch) ) ok = ok .and. br(branch) > 0
    call check ( ok, name // ': the oracle''s ' // itoa(ref%ns) // ' segments, ' // itoa(ref%nv) // ' vertices' )
  end subroutine contour_case


  subroutine contour_one_rank ()
    call contour_case ( 1, 1, 5, [8,7],   'zero level, a circle on every block of 5' )
    call contour_case ( 1, 1, 3, [13,12], 'zero level, a circle on every block of 3' )
    call contour_case ( 1, 1, 8, [5,5],   'zero level, a circle on every block of 8' )
    call contour_case ( 1, 2, 5, [8,7],   'zero level, a circle on a ring of blocks of 5' )
    call contour_case ( 1, 2, 3, [13,12], 'zero level, a circle on a ring of blocks of 3' )
    call contour_case ( 1, 2, 8, [5,5],   'zero level, a circle on a ring of blocks of 8' )
    call contour_case ( 2, 1, 5, [8,7],   'zero level, two circles' )
    call contour_case ( 3, 1, 5, [8,7],   'zero level, a saddle with a, c > 0, centre > 0', 1 )
    call contour_case ( 4, 1, 5, [8,7],   'zero level, a saddle with a, c > 0, centre <= 0', 2 )
    call contour_case ( 6, 1, 5, [8,7],   'zero level, a saddle with b, d > 0, centre <= 0', 3 )
    call contour_case ( 5, 1, 5, [8,7],   'zero level, a saddle with b, d > 0, centre > 0', 4 )
    call contour_case ( 7, 1, 5, [8,7],   'zero level, a row of zeros, +0.0 and -0.0' )
    call contour_case ( 17, 1, 5, [8,7],  'zero level, a zero node (+0.0, -0.0) at a cell of corners 0, 1, &
                        &-3, 1: solid, two segments through it' )
    call contour_case ( 8, 1, 5, [8,7],   'zero level, a diamond of zero nodes, +0.0 and -0.0' )
    call contour_case ( 14, 1, 5, [8,7],  'zero level, a saddle with a, c > 0, centre = 0 exactly', 2 )
    call contour_case ( 15, 1, 5, [8,7],  'zero level, a saddle with b, d > 0, centre = 0 exactly', 3 )
    call contour_case ( 16, 1, 5, [8,7],  'zero level, a saddle whose centre is > 0 only in the order &
                        &(((a+b)+c)+d)', 1 )
    call contour_case ( 9, 1, 5, [8,7],   'zero level, a front that leaves the grid' )
    call contour_case ( 13, 1, 5, [8,7],  'zero level, a front that leaves the grid at the top and the right' )
    call contour_case ( 10, 1, 5, [8,7],  'zero level, phi > 0 everywhere (empty)' )
    call contour_case ( 11, 1, 5, [8,7],  'zero level, phi < 0 everywhere (empty)' )
    call contour_case ( 1, 3, 5, [8,7],   'zero level, a circle across the edge of the band' )
    call contour_case ( 1, 3, 8, [5,5],   'zero level, a circle across the edge of a band of blocks of 8' )
    call contour_case ( 12, 4, 5, [8,7],  'zero level, a line through the cell whose corner c is in an &
                        &inactive block' )
    call contour_case ( 18, 3, 5, [8,7],  'zero level just beyond the east edge of the band, between its &
                        &last active node and the next: not seen, not refused' )
    call contour_case ( 19, 5, 5, [8,7],  'zero level just beyond the north edge of the band, between its &
                        &last active node and the next: not seen, not refused' )
    call contour_case ( 20, 1, 5, [8,7],  'zero level in the first block alone' )
    call contour_case ( 21, 1, 5, [8,7],  'zero level in the last block alone' )
  end subroutine contour_one_rank


  subroutine contour_refusals ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t)  :: g, g0
    type(morph_ls_front_t) :: front
    type(morph_status_t)   :: st
    real(R8), allocatable :: f(:,:), phi(:,:,:), bad(:,:,:)
    integer(I4) :: b, k, shp(3,3)
    logical     :: ok

    f = field ( 1, 40, 35 )
    call Morph_LS_Grid_Init ( g, 5, [8,7], H, [ (0, b = 1, 56) ], ex, st, x0=X0 )
    phi = slots_of ( g, f )

    bad = phi
    bad(2,3,9) = ieee_value(0.0_R8, ieee_quiet_nan)
    call Morph_LS_Contour ( g, ex, bad, front, st )
    ok = st%code == MORPH_ERR_INPUT .and. index(st%message, 'not finite') > 0 .and. empty( front )
    bad = phi
    bad(5,5,56) = -ieee_value(0.0_R8, ieee_positive_inf)
    call Morph_LS_Contour ( g, ex, bad, front, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. empty( front ), &
                 'zero level with a NaN or an infinity on an active block: refused, empty' )

    shp = reshape( [4,5,56, 5,4,56, 5,5,55], [3,3] )
    ok = .true.
    do k = 1, 3
      if ( allocated(bad) ) deallocate( bad )
      allocate( bad(shp(1,k), shp(2,k), shp(3,k)) )
      bad = 1.0_R8
      call Morph_LS_Contour ( g, ex, bad, front, st )
      if ( .not. ( st%code == MORPH_ERR_SHAPE .and. empty( front ) ) ) ok = .false.
      if ( k == 3 .and. index(st%message, 'phi is 5 x 5 x 55') == 0 ) ok = .false.
    enddo
    call check ( ok, 'zero level of a phi of 4 x 5 x 56, 5 x 4 x 56, 5 x 5 x 55 for 5 x 5 x 56: refused, empty' )

    g%nranks = 2
    call Morph_LS_Contour ( g, ex, phi, front, st )
    ok = st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'the exchange is rank 0 of 1') > 0 .and. empty( front )
    g%nranks = 1
    g%me = 1
    call Morph_LS_Contour ( g, ex, phi, front, st )
    call check ( ok .and. st%code == MORPH_ERR_EXCHANGE .and. empty( front ), &
                 'zero level with an exchange of another number of ranks or another rank: refused, empty' )

    call Morph_LS_Grid_Init ( g0, 2, [3,3], H, [ (0, b = 1, 9) ], ex, st )
    ok = .not. st%ok()
    call Morph_LS_Contour ( g0, ex, phi, front, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. index(st%message, 'not initialised') > 0 .and. &
                 empty( front ), 'zero level on a grid whose Init was refused: refused, empty' )
  end subroutine contour_refusals


  !> One rank, a circle on every block of 5: the calls counted, then each
  !> made to fail in turn; one past the last of each kind succeeds.
  subroutine contour_failing_exchange ()
    type(failing_exchange_t) :: ex
    type(morph_ls_grid_t)    :: g
    type(morph_ls_front_t)   :: front, ref
    type(morph_status_t)     :: st
    real(R8), allocatable :: f(:,:), phi(:,:,:)
    integer(I4) :: b, k, calls(2)
    logical     :: ok

    f = field ( 1, 40, 35 )
    call Morph_LS_Grid_Init ( g, 5, [8,7], H, [ (0, b = 1, 56) ], ex, st, x0=X0 )
    phi = slots_of ( g, f )
    ex%calls = 0
    call Morph_LS_Contour ( g, ex, phi, ref, st )
    calls = ex%calls
    ok = st%ok() .and. all( calls == [4, 1] )
    do k = 1, calls(1)
      ex%calls = 0
      ex%fail  = [ k, 0 ]
      call Morph_LS_Contour ( g, ex, phi, front, st )
      if ( .not. ( st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'allgather') > 0 .and. empty( front ) ) ) &
        ok = .false.
    enddo
    do k = 1, calls(2)
      ex%calls = 0
      ex%fail  = [ 0, k ]
      call Morph_LS_Contour ( g, ex, phi, front, st )
      if ( .not. ( st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'swap') > 0 .and. empty( front ) ) ) &
        ok = .false.
    enddo
    ex%calls = 0
    ex%fail  = calls + 1
    call Morph_LS_Contour ( g, ex, phi, front, st )
    call check ( ok .and. st%ok() .and. same_front( front, ref ), 'zero level with an exchange that fails at each &
                 &of its ' // itoa(calls(1)) // ' allgathers and ' // itoa(calls(2)) // ' swap: the status, the &
                 &front empty; one call past the last: the same front' )
  end subroutine contour_failing_exchange


  ! ---------------------------------------------------------------------------
  ! the zero level on simulated ranks
  ! ---------------------------------------------------------------------------

  !> Block b on rank mod(m*b, n).
  function owners ( n, nb, m ) result ( own )
    integer(I4), intent(in) :: n, nb, m
    integer(I4) :: own(nb), b
    do b = 1, nb
      own(b) = mod(m*b, n)
    enddo
  end function owners


  !> Four ranks, the blocks of every 2 x 2 on all four.
  function owners_four ( nblk ) result ( own )
    integer(I4), intent(in) :: nblk(2)
    integer(I4) :: own(nblk(1)*nblk(2)), b
    do b = 1, nblk(1)*nblk(2)
      own(b) = mod(mod(b-1, nblk(1)), 2) + 2*mod((b-1)/nblk(1), 2)
    enddo
  end function owners_four


  !> n ranks, rank n-1 owning only inactive blocks.
  function owners_no_active ( n, act ) result ( own )
    integer(I4), intent(in) :: n
    logical,     intent(in) :: act(:)
    integer(I4) :: own(size(act)), b
    do b = 1, size(act)
      own(b) = n-1
      if ( act(b) ) own(b) = mod(b, n-1)
    enddo
  end function owners_no_active


  !> The cells at the corner of four active blocks on four ranks that the
  !> zero level cuts (corners of both signs).
  integer(I4) function corner_cuts ( nbn, nblk, act, owner, f ) result ( c )
    integer(I4), intent(in) :: nbn, nblk(2), owner(:)
    logical,     intent(in) :: act(:)
    real(R8),    intent(in) :: f(:,:)
    integer(I4) :: ib, jb, b, k, l, blks(4), i, j
    logical :: distinct, pos(4)
    c = 0
    do jb = 1, nblk(2)-1
      do ib = 1, nblk(1)-1
        b = ib + (jb-1)*nblk(1)
        blks = [ b, b+1, b+1+nblk(1), b+nblk(1) ]
        if ( .not. all( act(blks) ) ) cycle
        distinct = .true.
        do k = 1, 3
          do l = k+1, 4
            if ( owner(blks(k)) == owner(blks(l)) ) distinct = .false.
          enddo
        enddo
        if ( .not. distinct ) cycle
        i = ib*nbn
        j = jb*nbn
        pos = [ f(i,j), f(i+1,j), f(i+1,j+1), f(i,j+1) ] > 0.0_R8
        if ( any(pos) .and. .not. all(pos) ) c = c + 1
      enddo
    enddo
  end function corner_cuts


  subroutine ranks_case ( n, kind, pat, nbn, nblk, owner, name, need_corners )
    integer(I4),      intent(in) :: n, kind, pat, nbn, nblk(2), owner(:)
    character(len=*), intent(in) :: name
    logical,          intent(in) :: need_corners
    type(morph_sim_world_t), target :: world
    type(morph_ls_front_t) :: one, fr(0:n-1)
    type(morph_status_t)   :: st, st1
    real(R8), allocatable :: f(:,:)
    logical,  allocatable :: act(:)
    integer(I4) :: codes(0:n-1), t, nc
    logical :: ok

    f   = field ( kind, nbn*nblk(1), nbn*nblk(2) )
    act = pattern ( pat, nbn, nblk )
    call one_rank ( nbn, nblk, act, f, one, st1 )
    codes = -1
    call world%init ( n, st )
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t) :: g
      type(morph_status_t)  :: s
      integer(I4) :: tt
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call Morph_LS_Grid_Init ( g, nbn, nblk, H, owner, ex, s, active=act, x0=X0 )
      call Morph_LS_Contour ( g, ex, slots_of(g, f), fr(tt), s )
      codes(tt) = s%code
    end block
    !$omp end parallel
    ok = st%ok() .and. st1%ok() .and. all( codes == MORPH_OK )
    do t = 0, n-1
      ok = ok .and. same_front( fr(t), one )
    enddo
    nc = corner_cuts ( nbn, nblk, act, owner, f )
    if ( need_corners ) ok = ok .and. nc > 0
    call check ( ok, name // ': the front of one rank on every rank (' // itoa(one%ns) // ' segments, ' // &
                 itoa(nc) // ' cells cut at the corner of four ranks)' )
  end subroutine ranks_case


  subroutine contour_ranks ()
    call ranks_case ( 2, 1, 1, 5, [8,7], owners(2, 56, 1), 'zero level, 2 ranks, every block of 5', .false. )
    call ranks_case ( 4, 1, 1, 5, [8,7], owners_four([8,7]), &
                      'zero level, 4 ranks, every 2 x 2 blocks of 5 on all four', .true. )
    call ranks_case ( 4, 1, 1, 3, [13,12], owners_four([13,12]), &
                      'zero level, 4 ranks, every 2 x 2 blocks of 3 on all four', .true. )
    call ranks_case ( 3, 1, 2, 8, [5,5], owners(3, 25, 1), 'zero level, 3 ranks, a ring of blocks of 8', .false. )
    call ranks_case ( 3, 2, 1, 5, [8,7], owners(3, 56, 2), 'zero level, 3 ranks, two circles', .false. )
    call ranks_case ( 4, 7, 1, 5, [8,7], owners(4, 56, 3), 'zero level, 4 ranks, a row of zeros', .false. )
    call ranks_case ( 4, 6, 1, 5, [8,7], owners_four([8,7]), 'zero level, 4 ranks, a saddle', .false. )
    call ranks_case ( 3, 1, 2, 5, [8,7], owners_no_active(3, pattern(2, 5, [8,7])), &
                      'zero level, 3 ranks, a ring, rank 2 without active blocks', .false. )
    call ranks_case ( 2, 10, 1, 5, [8,7], owners(2, 56, 1), 'zero level, 2 ranks, phi > 0 everywhere', .false. )
  end subroutine contour_ranks


  !> 2 simulated ranks: rank 1 gives a NaN; rank 0 alone holds the edge of
  !> the band that the zero level crosses; rank 0 gives a phi of one slot
  !> too few.
  subroutine contour_refusals_ranks ()
    type(morph_sim_world_t), target :: world
    type(morph_status_t)  :: st
    real(R8), allocatable :: f(:,:)
    logical,  allocatable :: act(:), half(:)
    integer(I4), allocatable :: own2(:)
    integer(I4) :: codes(0:1,3), b
    logical     :: msgs(0:1,3), emp(0:1,3)

    f    = field ( 1, 40, 35 )
    act  = pattern ( 1, 5, [8,7] )
    half = pattern ( 3, 5, [8,7] )
    allocate( own2(56) )
    do b = 1, 56
      own2(b) = 1
      if ( mod(b-1, 8) + 1 == 4 ) own2(b) = 0          ! the last active column: rank 0
    enddo
    codes = -1
    msgs  = .false.
    emp   = .false.
    call world%init ( 2, st )
    !$omp parallel num_threads(2)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t)  :: g
      type(morph_ls_front_t) :: front
      type(morph_status_t)   :: s
      real(R8), allocatable :: phi(:,:,:)
      integer(I4) :: t
      t = 0
      !$ t = omp_get_thread_num()
      ex%me = t
      ex%world => world
      call Morph_LS_Grid_Init ( g, 5, [8,7], H, owners(2, 56, 1), ex, s, active=act, x0=X0 )
      phi = slots_of ( g, f )
      if ( t == 1 ) phi(3,3,2) = ieee_value(0.0_R8, ieee_quiet_nan)
      call Morph_LS_Contour ( g, ex, phi, front, s )
      codes(t,1) = s%code
      emp(t,1)   = empty( front )
      if ( t == 1 ) then
        msgs(t,1) = index(s%message, 'not finite') > 0
      else
        msgs(t,1) = index(s%message, 'refused on rank 1') > 0
      endif

      call Morph_LS_Grid_Init ( g, 5, [8,7], H, own2, ex, s, active=half, x0=X0 )
      call Morph_LS_Contour ( g, ex, slots_of(g, f), front, s )
      codes(t,2) = s%code
      emp(t,2)   = empty( front )
      if ( t == 0 ) then
        msgs(t,2) = index(s%message, 'edge of the band at cell') > 0
      else
        msgs(t,2) = index(s%message, 'refused on rank 0') > 0
      endif

      call Morph_LS_Grid_Init ( g, 5, [8,7], H, owners(2, 56, 1), ex, s, active=act, x0=X0 )
      phi = slots_of ( g, f )
      if ( t == 0 ) phi = phi(:,:,2:)
      call Morph_LS_Contour ( g, ex, phi, front, s )
      codes(t,3) = s%code
      emp(t,3)   = empty( front )
      if ( t == 0 ) then
        msgs(t,3) = index(s%message, 'phi is 5 x 5 x 27') > 0
      else
        msgs(t,3) = index(s%message, 'refused on rank 0') > 0
      endif
    end block
    !$omp end parallel
    call check ( st%ok() .and. all( codes(:,1) == MORPH_ERR_INPUT ) .and. all( msgs(:,1) ) .and. all( emp(:,1) ), &
                 'zero level, 2 ranks, rank 1 gives a NaN: both refuse (its message there, its code here), empty' )
    call check ( all( codes(:,2) == MORPH_ERR_INPUT ) .and. all( msgs(:,2) ) .and. all( emp(:,2) ), &
                 'zero level, 2 ranks, the edge of the band crossed on rank 0 only: both refuse, empty' )
    call check ( all( codes(:,3) == MORPH_ERR_SHAPE ) .and. all( msgs(:,3) ) .and. all( emp(:,3) ), &
                 'zero level, 2 ranks, rank 0 gives one slot too few: both refuse, empty' )
  end subroutine contour_refusals_ranks


  !> 3 simulated ranks: rank 1 gives a phi of one slot too few, rank 2 a
  !> NaN. Each refusing rank has its own message and code; rank 0 takes the
  !> first refusing rank's code.
  subroutine contour_two_refusals_ranks ()
    type(morph_sim_world_t), target :: world
    type(morph_status_t)  :: st
    real(R8), allocatable :: f(:,:)
    integer(I4) :: codes(0:2)
    logical     :: msgs(0:2), emp(0:2)

    f = field ( 1, 40, 35 )
    codes = -1
    msgs  = .false.
    emp   = .false.
    call world%init ( 3, st )
    !$omp parallel num_threads(3)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t)  :: g
      type(morph_ls_front_t) :: front
      type(morph_status_t)   :: s
      real(R8), allocatable :: phi(:,:,:)
      integer(I4) :: t
      t = 0
      !$ t = omp_get_thread_num()
      ex%me = t
      ex%world => world
      call Morph_LS_Grid_Init ( g, 5, [8,7], H, owners(3, 56, 1), ex, s, x0=X0 )
      phi = slots_of ( g, f )
      if ( t == 1 ) phi = phi(:,:,2:)
      if ( t == 2 ) phi(1,1,1) = ieee_value(0.0_R8, ieee_quiet_nan)
      call Morph_LS_Contour ( g, ex, phi, front, s )
      codes(t) = s%code
      emp(t)   = empty( front )
      select case ( t )
      case ( 0 ); msgs(t) = index(s%message, 'refused on rank 1 (status 4)') > 0
      case ( 1 ); msgs(t) = index(s%message, 'phi is 5 x 5 x 18') > 0
      case default; msgs(t) = index(s%message, 'not finite') > 0
      end select
    end block
    !$omp end parallel
    call check ( st%ok() .and. all( codes == [MORPH_ERR_SHAPE, MORPH_ERR_SHAPE, MORPH_ERR_INPUT] ) .and. &
                 all( msgs ) .and. all( emp ), 'zero level, 3 ranks, rank 1 one slot too few and rank 2 a NaN: &
                 &each its own message and code, rank 0 the first one''s, empty' )
  end subroutine contour_two_refusals_ranks


  ! ---------------------------------------------------------------------------
  ! the nearest point and the signed distance
  ! ---------------------------------------------------------------------------

  !> Queries for a front: nr at random over its bounding box widened by w,
  !> every vertex, every midpoint, 40 far away.
  subroutine queries ( f, nr, w, qx, qy )
    type(morph_ls_front_t), intent(in)  :: f
    integer(I4),            intent(in)  :: nr
    real(R8),               intent(in)  :: w
    real(R8), allocatable,  intent(out) :: qx(:), qy(:)
    real(R8)    :: lo(2), hi(2)
    integer(I4) :: k, m
    lo = [ 0.0_R8, 0.0_R8 ]
    hi = [ 1.0_R8, 1.0_R8 ]
    if ( f%nv > 0 ) then
      lo = minval(f%x, dim=2) - w
      hi = maxval(f%x, dim=2) + w
    endif
    allocate( qx(nr + f%nv + f%ns + 40), qy(nr + f%nv + f%ns + 40) )
    do k = 1, nr
      qx(k) = lo(1) + (hi(1) - lo(1))*frac(real(k, R8)*G1)
      qy(k) = lo(2) + (hi(2) - lo(2))*frac(real(k, R8)*G2)
    enddo
    m = nr
    do k = 1, f%nv
      qx(m+k) = f%x(1,k)
      qy(m+k) = f%x(2,k)
    enddo
    m = m + f%nv
    do k = 1, f%ns
      qx(m+k) = 0.5_R8*(f%x(1,f%seg(1,k)) + f%x(1,f%seg(2,k)))
      qy(m+k) = 0.5_R8*(f%x(2,f%seg(1,k)) + f%x(2,f%seg(2,k)))
    enddo
    m = m + f%ns
    do k = 1, 40
      qx(m+k) = lo(1) - 1.0_R8
      qy(m+k) = lo(2) + (hi(2) - lo(2))*real(k-1, R8)/39.0_R8
    enddo
  end subroutine queries


  !> THE NEAREST POINT of Morph_LS_Distance over every segment in index
  !> order through the public kernel; ties: the segments at the least d2.
  subroutine oracle_nearest ( f, qx, qy, s, t, px, py, d2, ties )
    type(morph_ls_front_t), intent(in)  :: f
    real(R8),               intent(in)  :: qx, qy
    integer(I4),            intent(out) :: s, ties
    real(R8),               intent(out) :: t, px, py, d2
    real(R8), allocatable :: tk(:), xk(:), yk(:), dk(:)
    integer(I4) :: k
    s  = 0
    t  = 0.0_R8
    px = qx
    py = qy
    d2 = huge(1.0_R8)
    ties = 0
    if ( f%ns == 0 ) return
    allocate( tk(f%ns), xk(f%ns), yk(f%ns), dk(f%ns) )
    do k = 1, f%ns
      call Morph_LS_Seg_Closest ( qx, qy, f%x(1,f%seg(1,k)), f%x(2,f%seg(1,k)), f%x(1,f%seg(2,k)), &
                                  f%x(2,f%seg(2,k)), tk(k), xk(k), yk(k), dk(k) )
    enddo
    d2 = minval(dk)
    s  = findloc(dk, d2, dim=1)            ! the first: the least index
    t  = tk(s)
    px = xk(s)
    py = yk(s)
    ties = count( dk == d2 )
  end subroutine oracle_nearest


  !> The brute force against the oracle, the tree against the brute force,
  !> at the queries of f plus (ex, ey).
  subroutine nearest_case ( f, w, name, ex, ey, need_ties )
    type(morph_ls_front_t), intent(in) :: f
    real(R8),               intent(in) :: w
    character(len=*),       intent(in) :: name
    real(R8),     optional, intent(in) :: ex(:), ey(:)
    logical,      optional, intent(in) :: need_ties
    type(morph_aabb_t)   :: tree
    type(morph_status_t) :: st
    real(R8), allocatable :: qx(:), qy(:)
    real(R8)    :: t0, x0_, y0_, d0, t1, x1, y1, d1, t2, x2, y2, d2
    integer(I4) :: k, s0, s1, s2, nt, ties
    logical     :: okb, okt

    call queries ( f, 1500, w, qx, qy )
    if ( present(ex) ) then
      qx = [ qx, ex ]
      qy = [ qy, ey ]
    endif
    call Morph_AABB_Build ( tree, f, st )
    okb = st%ok()
    okt = st%ok()
    ties = 0
    do k = 1, size(qx)
      call oracle_nearest ( f, qx(k), qy(k), s0, t0, x0_, y0_, d0, nt )
      if ( nt > 1 ) ties = ties + 1
      call Morph_LS_Nearest_Brute ( f, qx(k), qy(k), s1, t1, x1, y1, d1 )
      call Morph_AABB_Nearest ( tree, f, qx(k), qy(k), s2, t2, x2, y2, d2 )
      if ( .not. ( s1 == s0 .and. same1(t1, t0) .and. same1(x1, x0_) .and. same1(y1, y0_) .and. same1(d1, d0) ) ) &
        okb = .false.
      if ( .not. ( s2 == s1 .and. same1(t2, t1) .and. same1(x2, x1) .and. same1(y2, y1) .and. same1(d2, d1) ) ) &
        okt = .false.
    enddo
    if ( present(need_ties) ) then
      if ( need_ties ) okb = okb .and. ties > 0
    endif
    call check ( okb, name // ': brute force = the least d2, then the least index (' // itoa(size(qx)) // &
                 ' queries, ' // itoa(ties) // ' with ties)' )
    call check ( okt, name // ': the tree gives the brute force''s bits' )
  end subroutine nearest_case


  !> n segments at random in the unit square, each with its own two
  !> vertices, of lengths 0.02 to 0.2: many cross.
  subroutine random_segments ( n, f )
    integer(I4),            intent(in)  :: n
    type(morph_ls_front_t), intent(out) :: f
    type(morph_status_t) :: st
    real(R8),    allocatable :: x(:,:)
    integer(I4), allocatable :: seg(:,:)
    real(R8)    :: cx, cy, th, ln
    integer(I4) :: k
    allocate( x(2,2*n), seg(2,n) )
    do k = 1, n
      cx = frac(real(k, R8)*G1)
      cy = frac(real(k, R8)*G2)
      th = 2.0_R8*PI*frac(real(k, R8)*G3)
      ln = 0.02_R8 + 0.18_R8*frac(real(k, R8)*G4)
      x(:,2*k-1) = [ cx - 0.5_R8*ln*cos(th), cy - 0.5_R8*ln*sin(th) ]
      x(:,2*k)   = [ cx + 0.5_R8*ln*cos(th), cy + 0.5_R8*ln*sin(th) ]
      seg(:,k)   = [ 2*k-1, 2*k ]
    enddo
    call Morph_LS_Front_Init ( x, seg, f, st )
  end subroutine random_segments


  !> A walk of n vertices at random, steps of 0.05: n - 1 segments, each
  !> sharing its vertices with the ones before and after.
  subroutine random_walk ( n, f )
    integer(I4),            intent(in)  :: n
    type(morph_ls_front_t), intent(out) :: f
    type(morph_status_t) :: st
    real(R8),    allocatable :: x(:,:)
    integer(I4), allocatable :: seg(:,:)
    real(R8)    :: th
    integer(I4) :: k
    allocate( x(2,n), seg(2,n-1) )
    x(:,1) = [ 0.5_R8, 0.5_R8 ]
    do k = 2, n
      th = 2.0_R8*PI*frac(real(k, R8)*G3)
      x(:,k) = x(:,k-1) + 0.05_R8*[ cos(th), sin(th) ]
      seg(:,k-1) = [ k-1, k ]
    enddo
    call Morph_LS_Front_Init ( x, seg, f, st )
  end subroutine random_walk


  !> Two lines of 64 segments from x = -1 to 1: y = +1/4 (segments 1 to
  !> 64), y = -1/4 (65 to 128).
  subroutine parallel_lines ( f )
    type(morph_ls_front_t), intent(out) :: f
    type(morph_status_t) :: st
    real(R8)    :: x(2,130)
    integer(I4) :: seg(2,128), k
    do k = 1, 65
      x(:,k)    = [ -1.0_R8 + real(k-1, R8)/32.0_R8,  0.25_R8 ]
      x(:,65+k) = [ -1.0_R8 + real(k-1, R8)/32.0_R8, -0.25_R8 ]
    enddo
    do k = 1, 64
      seg(:,k)    = [ k, k+1 ]
      seg(:,64+k) = [ 65+k, 66+k ]
    enddo
    call Morph_LS_Front_Init ( x, seg, f, st )
  end subroutine parallel_lines


  !> The zero level of field kind on blocks of nbn, pattern pat, one rank.
  subroutine contour_front ( kind, pat, nbn, nblk, f )
    integer(I4),            intent(in)  :: kind, pat, nbn, nblk(2)
    type(morph_ls_front_t), intent(out) :: f
    type(morph_status_t) :: st
    call one_rank ( nbn, nblk, pattern(pat, nbn, nblk), field(kind, nbn*nblk(1), nbn*nblk(2)), f, st )
  end subroutine contour_front


  subroutine nearest_points ()
    type(morph_ls_front_t) :: f
    type(morph_aabb_t)     :: tree
    type(morph_status_t)   :: st
    real(R8), allocatable  :: lx(:), ly(:)
    real(R8)    :: t, px, py, d2
    integer(I4) :: s, k, s2
    real(R8)    :: t2, px2, py2, d22

    call contour_front ( 1, 1, 5, [8,7], f )
    call nearest_case ( f, 3.0_R8*H, 'nearest point, the circle', need_ties=.true. )
    call contour_front ( 2, 1, 5, [8,7], f )
    call nearest_case ( f, 3.0_R8*H, 'nearest point, two circles' )
    call contour_front ( 3, 1, 5, [8,7], f )
    call nearest_case ( f, 3.0_R8*H, 'nearest point, a saddle' )
    call contour_front ( 8, 1, 5, [8,7], f )
    call nearest_case ( f, 3.0_R8*H, 'nearest point, a diamond of zero nodes' )
    call contour_front ( 9, 1, 5, [8,7], f )
    call nearest_case ( f, 3.0_R8*H, 'nearest point, a front that leaves the grid' )
    call random_segments ( 300, f )
    call nearest_case ( f, 0.2_R8, 'nearest point, 300 segments at random that cross' )
    do k = 2, 6
      if ( k == 4 ) cycle
      call random_walk ( k, f )
      call nearest_case ( f, 0.2_R8, 'nearest point, a walk of ' // itoa(k-1) // ' segment(s)' )
    enddo
    call random_walk ( 200, f )
    call nearest_case ( f, 0.2_R8, 'nearest point, a walk of 199 segments' )
    call parallel_lines ( f )
    allocate( lx(400), ly(400) )
    do k = 1, 400
      lx(k) = -1.2_R8 + 2.4_R8*frac(real(k, R8)*G1)
      ly(k) = 0.0_R8
    enddo
    call nearest_case ( f, 0.2_R8, 'nearest point, two parallel lines, 400 queries between them', lx, ly, &
                        need_ties=.true. )

    call Morph_LS_Front_From_Points ( reshape( [ real(R8) :: ], [2, 0] ), reshape( [ real(R8) :: ], [2, 0] ), f, st )
    call Morph_AABB_Build ( tree, f, st )
    call Morph_LS_Nearest_Brute ( f, 0.3_R8, 0.7_R8, s, t, px, py, d2 )
    call Morph_AABB_Nearest ( tree, f, 0.3_R8, 0.7_R8, s2, t2, px2, py2, d22 )
    call check ( st%ok() .and. s == 0 .and. s2 == 0 .and. same1( t, 0.0_R8 ) .and. same1( t2, 0.0_R8 ) .and. &
                 same1( px, 0.3_R8 ) .and. same1( py, 0.7_R8 ) .and. same1( px2, 0.3_R8 ) .and. &
                 same1( py2, 0.7_R8 ) .and. same1( d2, huge(1.0_R8) ) .and. same1( d22, huge(1.0_R8) ) .and. &
                 same1( Morph_LS_Signed_Value(f, 0.3_R8, 0.7_R8, s, t, px, py, d2), huge(1.0_R8) ), &
                 'nearest point on an empty front: s = 0, the query itself, d2 and the signed value huge' )
  end subroutine nearest_points


  !> The even-odd rule: a horizontal ray from q to +x crosses the front an
  !> odd number of times.
  logical function inside ( f, qx, qy )
    type(morph_ls_front_t), intent(in) :: f
    real(R8),               intent(in) :: qx, qy
    real(R8)    :: ax, ay, bx, by
    integer(I4) :: k
    inside = .false.
    do k = 1, f%ns
      ax = f%x(1,f%seg(1,k))
      ay = f%x(2,f%seg(1,k))
      bx = f%x(1,f%seg(2,k))
      by = f%x(2,f%seg(2,k))
      if ( (ay > qy) .neqv. (by > qy) ) then
        if ( qx < ax + (qy - ay)*(bx - ax)/(by - ay) ) inside = .not. inside
      endif
    enddo
  end function inside


  !> On a closed front f, positive inside: |value| = sqrt(d2) at every query,
  !> the sign of the even-odd rule farther than FAR from the front.
  subroutine signed_case ( f, name )
    type(morph_ls_front_t), intent(in) :: f
    character(len=*),       intent(in) :: name
    type(morph_aabb_t)   :: tree
    type(morph_status_t) :: st
    real(R8), allocatable :: qx(:), qy(:)
    real(R8)    :: t, px, py, d2, val
    integer(I4) :: k, s, nwrong, nnear, nvert, nin, non
    logical     :: okabs, okon, closed

    closed = f%ns > 0                        ! no arrays in an empty front
    if ( closed ) closed = all( f%prev > 0 ) .and. all( f%next > 0 )
    call queries ( f, 3000, 10.0_R8*H, qx, qy )
    call Morph_AABB_Build ( tree, f, st )
    okabs  = st%ok()
    okon   = .true.
    non    = 0
    nwrong = 0
    nnear  = 0
    nvert  = 0
    nin    = 0
    do k = 1, size(qx)
      call Morph_AABB_Nearest ( tree, f, qx(k), qy(k), s, t, px, py, d2 )
      val = Morph_LS_Signed_Value ( f, qx(k), qy(k), s, t, px, py, d2 )
      if ( .not. same1( abs(val), sqrt(d2) ) ) okabs = .false.
      if ( d2 == 0.0_R8 ) then
        non = non + 1
        if ( .not. same1( val, 0.0_R8 ) ) okon = .false.
      endif
      if ( .not. ( abs(val) > FAR ) ) then
        nnear = nnear + 1
        cycle
      endif
      if ( t > 0.0_R8 .and. t < 1.0_R8 ) then
        nin = nin + 1
      else
        nvert = nvert + 1
      endif
      if ( inside(f, qx(k), qy(k)) .neqv. ( val > 0.0_R8 ) ) nwrong = nwrong + 1
    enddo
    call check ( closed .and. okabs .and. nwrong == 0 .and. nin > 0 .and. nvert > 0, &
                 name // ': |value| = sqrt(d2); the sign of the even-odd rule at ' // itoa(nin + nvert) // &
                 ' queries (' // itoa(nin) // ' inside a segment, ' // itoa(nvert) // ' at a vertex; ' // &
                 itoa(nnear) // ' within 1e-9 not judged)' )
    call check ( okon .and. non > 0, name // ': +0.0 at the ' // itoa(non) // ' queries on the front' )
  end subroutine signed_case


  subroutine signed_distances ()
    type(morph_ls_front_t) :: f
    call contour_front ( 1, 1, 5, [8,7], f )
    call signed_case ( f, 'signed distance, the circle' )
    call contour_front ( 1, 2, 8, [5,5], f )
    call signed_case ( f, 'signed distance, the circle on a ring of blocks of 8' )
    call contour_front ( 2, 1, 5, [8,7], f )
    call signed_case ( f, 'signed distance, two circles' )
    call star ( f )
    call signed_case ( f, 'signed distance, a star of 5 points (sharp tips, reflex notches)' )
  end subroutine signed_distances


  !> A star of 5 points counter-clockwise, tips at radius 1, notches at
  !> radius 0.4: 10 vertices, 10 segments; the turn at a tip is 142 degrees.
  subroutine star ( f )
    type(morph_ls_front_t), intent(out) :: f
    type(morph_status_t) :: st
    real(R8)    :: x(2,10), r
    integer(I4) :: seg(2,10), k
    do k = 1, 10
      r = 1.0_R8
      if ( mod(k, 2) == 0 ) r = 0.4_R8
      x(:,k)   = r*[ cos(0.2_R8*PI*real(k-1, R8)), sin(0.2_R8*PI*real(k-1, R8)) ]
      seg(:,k) = [ k, mod(k, 10) + 1 ]
    enddo
    call Morph_LS_Front_Init ( x, seg, f, st )
  end subroutine star

end program test_morph_ls_distance

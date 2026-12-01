!> Unit test of the level set's speed in the band (Morph_LS_Velocity).
!>   * Linear values on a straight front along x, its lengths, values, x0 and
!>     h dyadic: every difference and quotient is representable, so every
!>     operation is exact (with or without fused multiply-adds), and the
!>     slopes are the line's slope, the speed at a point the line's value
!>     there, the mean along a segment its value (V(t) + V(1-t) = 2 val), and
!>     the two segments at an inner vertex give the same speed, bit for bit.
!>   * A one-segment front and two separate segments: slope 0. Four segments
!>     in a row with values 1, 1, 5, 5: across a break vertex nothing is
!>     smeared (every slope 0), without it the middle two slope.
!>   * The vertex rule at a right-angled corner with a break (speeds 1 and 3):
!>     either side of the bisector, and on it the smaller index, with the
!>     incoming segment first and with it second, from either segment; an
!>     open end and a vertex with two segments in and two out keep the point;
!>     s = 0 and s = ns + 1: Vertex keeps them, At gives a NaN.
!>   * The extension on a grid of blocks with inactive blocks, for an ellipse
!>     with breaks, a square with breaks whose corners put nodes on the
!>     bisectors, and an open polyline along a row of nodes: the bits of an
!>     oracle that calls the public kernels at every node (brute force,
!>     Vertex, At), ties included; on the square's diagonals the speed of the
!>     smaller index; on the polyline one speed per column of nodes (constant
!>     along the normals); a rank with no active block.
!>   * The refusals of Slopes and Extend, each with its code, the results
!>     untouched.
!>   * 2 to 4 simulated ranks, and 3 with one rank that has no active block:
!>     each rank's blocks have the bits of one rank.
!> Built without OpenMP, the simulated ranks are skipped, and the output says
!> so.
program test_morph_ls_velocity
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  !$ use omp_lib, only: omp_get_thread_num
  use Morph_Types_m
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Grid
  use Morph_LS_Distance
  use Morph_AABB
  use Morph_LS_Velocity

  implicit none

  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -1.25_R8, -0.625_R8 ]   ! with H dyadic, every node coordinate is exact
  real(R8),    parameter :: PI      = 3.141592653589793_R8
  real(R8),    parameter :: QNAN    = transfer( 9221120237041090560_I8, 0.0_R8 )
  real(R8),    parameter :: PINF    = transfer( 9218868437227405312_I8, 0.0_R8 )
  real(R8),    parameter :: SENT    = 7.0_R8                    ! what a refusal must leave untouched
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]
  integer(I4), parameter :: NB      = 20

  integer(I4) :: nfail
  logical     :: omp

  nfail = 0
  omp = .false.
  !$ omp = .true.
  write(*,'(A)') '== Morph level-set speed in the band =='

  call linear_front ()
  call breaks_and_isolated ()
  call vertex_rule ()
  call extension ()
  call refusals ()
  if ( omp ) then
    call extension_ranks ()
  else
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  endif

  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' SPEED CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all speed checks PASS'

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


  logical function same3 ( a, b )
    real(R8), intent(in) :: a(:,:,:), b(:,:,:)
    same3 = size(a,1) == size(b,1) .and. size(a,2) == size(b,2) .and. size(a,3) == size(b,3)
    if ( same3 ) same3 = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same3


  !> A front from vertices x(2, nv), segments seg(2, ns) and breaks brk; a
  !> refusal counts as a failure.
  subroutine make_front ( x, seg, f, brk )
    real(R8),               intent(in)  :: x(:,:)
    integer(I4),            intent(in)  :: seg(:,:)
    type(morph_ls_front_t), intent(out) :: f
    logical, optional,      intent(in)  :: brk(:)
    type(morph_status_t) :: st
    call Morph_LS_Front_Init ( x, seg, f, st, brk )
    if ( .not. st%ok() ) call check ( .false., 'a test front: ' // trim(st%message) )
  end subroutine make_front


  !> Segments k -> k+1, k = 1 .. n-1, and n -> 1 when closed.
  function chain ( n, closed ) result ( seg )
    integer(I4), intent(in) :: n
    logical,     intent(in) :: closed
    integer(I4), allocatable :: seg(:,:)
    integer(I4) :: k, m
    m = n - 1
    if ( closed ) m = n
    allocate( seg(2,m) )
    do k = 1, m
      seg(1,k) = k
      seg(2,k) = mod(k, n) + 1
    enddo
  end function chain


  !> The speed at the nearest point of (qx, qy) after the vertex rule.
  real(R8) function speed ( f, val, g, qx, qy ) result ( v )
    type(morph_ls_front_t), intent(in) :: f
    real(R8),               intent(in) :: val(:), g(:), qx, qy
    integer(I4) :: s
    real(R8)    :: t, px, py, d2
    call Morph_LS_Nearest_Brute ( f, qx, qy, s, t, px, py, d2 )
    call Morph_LS_Velocity_Vertex ( f, qx, qy, s, t )
    v = Morph_LS_Velocity_At ( f, val, g, s, t )
  end function speed


  ! ---------------------------------------------------------------------------
  ! the speed on the front
  ! ---------------------------------------------------------------------------

  subroutine linear_front ()
    real(R8), parameter :: XS(6) = [ 0.0_R8, 0.25_R8, 0.5_R8, 1.0_R8, 1.125_R8, 1.625_R8 ]
    real(R8), parameter :: TS(5) = [ 0.0_R8, 0.25_R8, 0.5_R8, 0.75_R8, 1.0_R8 ]
    real(R8), parameter :: A = 3.0_R8, B = 2.0_R8
    type(morph_ls_front_t) :: f
    type(morph_status_t)   :: st
    real(R8)    :: x(2,6), val(5), g(5), len
    integer(I4) :: s, k
    logical     :: ok_at, ok_mean, ok_cont

    x(1,:) = XS
    x(2,:) = 0.0_R8
    call make_front ( x, chain(6, .false.), f )
    do s = 1, 5
      val(s) = A + B*(0.5_R8*(XS(s) + XS(s+1)))
    enddo
    g = SENT
    call Morph_LS_Velocity_Slopes ( f, val, g, st )
    call check ( st%ok() .and. all( g == B ), 'linear values on a straight front: every slope is the line''s (2), &
                 &bit for bit' )
    ok_at   = .true.
    ok_mean = .true.
    ok_cont = .true.
    do s = 1, 5
      len = XS(s+1) - XS(s)
      do k = 1, 5
        ok_at = ok_at .and. same1( Morph_LS_Velocity_At(f, val, g, s, TS(k)), A + B*(XS(s) + TS(k)*len) )
      enddo
      ok_mean = ok_mean .and. &
                same1( Morph_LS_Velocity_At(f, val, g, s, 0.25_R8) + Morph_LS_Velocity_At(f, val, g, s, 0.75_R8), &
                       2.0_R8*val(s) ) .and. &
                same1( Morph_LS_Velocity_At(f, val, g, s, 0.0_R8) + Morph_LS_Velocity_At(f, val, g, s, 1.0_R8), &
                       2.0_R8*val(s) )
      if ( s < 5 ) ok_cont = ok_cont .and. &
                   same1( Morph_LS_Velocity_At(f, val, g, s, 1.0_R8), Morph_LS_Velocity_At(f, val, g, s+1, 0.0_R8) )
    enddo
    call check ( ok_at, 'the speed at t = 0, 1/4, 1/2, 3/4, 1 of each segment: the line''s value, bit for bit' )
    call check ( ok_mean, 'the mean along each segment is its value: V(t) + V(1-t) = 2 val, bit for bit' )
    call check ( ok_cont, 'linear values: the two segments at each inner vertex give the same speed' )
  end subroutine linear_front


  subroutine breaks_and_isolated ()
    type(morph_ls_front_t) :: f1, f2, f4, f4b
    type(morph_status_t)   :: st
    real(R8) :: x(2,5), g1(1), g2(2), g4(4), val4(4)
    logical  :: brk(5)

    call make_front ( reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.5_R8 ], [2,2] ), reshape( [ 1, 2 ], [2,1] ), f1 )
    g1 = SENT
    call Morph_LS_Velocity_Slopes ( f1, [ 4.0_R8 ], g1, st )
    call check ( st%ok() .and. same1(g1(1), 0.0_R8), 'a one-segment front: slope 0' )

    call make_front ( reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 0.0_R8, 1.0_R8, 1.0_R8, 1.0_R8 ], [2,4] ), &
                      reshape( [ 1, 2, 3, 4 ], [2,2] ), f2 )
    g2 = SENT
    call Morph_LS_Velocity_Slopes ( f2, [ 1.0_R8, 9.0_R8 ], g2, st )
    call check ( st%ok() .and. same1(g2(1), 0.0_R8) .and. same1(g2(2), 0.0_R8), &
                 'two separate segments: slope 0 on each' )

    x(1,:) = [ 0.0_R8, 0.25_R8, 0.5_R8, 0.75_R8, 1.0_R8 ]
    x(2,:) = 0.0_R8
    val4 = [ 1.0_R8, 1.0_R8, 5.0_R8, 5.0_R8 ]
    brk = .false.
    brk(3) = .true.
    call make_front ( x, chain(5, .false.), f4b, brk )
    g4 = SENT
    call Morph_LS_Velocity_Slopes ( f4b, val4, g4, st )
    call check ( st%ok() .and. all( g4 == 0.0_R8 ) .and. &
                 same1( Morph_LS_Velocity_At(f4b, val4, g4, 2, 1.0_R8), 1.0_R8 ) .and. &
                 same1( Morph_LS_Velocity_At(f4b, val4, g4, 3, 0.0_R8), 5.0_R8 ), &
                 'values 1, 1, 5, 5 with a break between: every slope 0, speeds 1 and 5 at the break' )
    call make_front ( x, chain(5, .false.), f4 )
    g4 = SENT
    call Morph_LS_Velocity_Slopes ( f4, val4, g4, st )
    call check ( st%ok() .and. same1(g4(1), 0.0_R8) .and. same1(g4(2), 8.0_R8) .and. same1(g4(3), 8.0_R8) .and. &
                 same1(g4(4), 0.0_R8), 'the same without the break: slopes 0, 8, 8, 0' )
  end subroutine breaks_and_isolated


  subroutine vertex_rule ()
    type(morph_ls_front_t) :: fa, fb, fc, fo, fx
    type(morph_status_t)   :: st
    real(R8)    :: xc(2,3), va(2), vb(2), ga(2), gb(2), gc(2), t
    integer(I4) :: s, k
    logical     :: brk(3), ok

    ! the corner (1, 0): segment 1 comes in along x, segment 2 goes out along y; a break there
    xc  = reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 1.0_R8, 1.0_R8 ], [2,3] )
    brk = [ .false., .true., .false. ]
    call make_front ( xc, reshape( [ 1, 2, 2, 3 ], [2,2] ), fa, brk )
    va = [ 1.0_R8, 3.0_R8 ]
    ga = SENT
    call Morph_LS_Velocity_Slopes ( fa, va, ga, st )
    call check ( st%ok() .and. all( ga == 0.0_R8 ), 'a corner with a break: slopes 0' )
    call check ( same1( speed(fa, va, ga, 1.5_R8, -0.25_R8), 3.0_R8 ) .and. &
                 same1( speed(fa, va, ga, 1.25_R8, -0.5_R8), 1.0_R8 ) .and. &
                 same1( speed(fa, va, ga, 1.25_R8, -0.25_R8), 1.0_R8 ), &
                 'corner, the incoming segment first: beyond the bisector 3, before it 1, on it the smaller &
                 &index (1)' )
    s = 2
    t = 0.0_R8
    call Morph_LS_Velocity_Vertex ( fa, 1.25_R8, -0.25_R8, s, t )
    call check ( s == 1 .and. same1(t, 1.0_R8), 'on the bisector from the other segment: the smaller index too' )

    ! the same corner without the break: the slopes join the two speeds
    call make_front ( xc, reshape( [ 1, 2, 2, 3 ], [2,2] ), fc )
    gc = SENT
    call Morph_LS_Velocity_Slopes ( fc, va, gc, st )
    call check ( st%ok() .and. all( gc == 2.0_R8 ) .and. &
                 same1( speed(fc, va, gc, 1.5_R8, -0.25_R8), 2.0_R8 ) .and. &
                 same1( speed(fc, va, gc, 1.25_R8, -0.5_R8), 2.0_R8 ) .and. &
                 same1( speed(fc, va, gc, 1.25_R8, -0.25_R8), 2.0_R8 ), &
                 'the corner without the break: slopes 2, the speed 2 on either side and on the bisector' )

    ! the same corner with the outgoing segment first
    call make_front ( xc, reshape( [ 2, 3, 1, 2 ], [2,2] ), fb, brk )
    vb = [ 3.0_R8, 1.0_R8 ]
    gb = SENT
    call Morph_LS_Velocity_Slopes ( fb, vb, gb, st )
    call check ( st%ok() .and. &
                 same1( speed(fb, vb, gb, 1.5_R8, -0.25_R8), 3.0_R8 ) .and. &
                 same1( speed(fb, vb, gb, 1.25_R8, -0.5_R8), 1.0_R8 ) .and. &
                 same1( speed(fb, vb, gb, 1.25_R8, -0.25_R8), 3.0_R8 ), &
                 'corner, the outgoing segment first: the same sides, on the bisector the smaller index (3)' )

    ! an open end keeps the point at either end
    call make_front ( reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8 ], [2,2] ), reshape( [ 1, 2 ], [2,1] ), fo )
    s = 1
    t = 1.0_R8
    call Morph_LS_Velocity_Vertex ( fo, 1.5_R8, 0.25_R8, s, t )
    ok = s == 1 .and. same1(t, 1.0_R8)
    t = 0.0_R8
    call Morph_LS_Velocity_Vertex ( fo, -0.5_R8, 0.25_R8, s, t )
    call check ( ok .and. s == 1 .and. same1(t, 0.0_R8), 'an open end keeps the point' )

    ! two segments in and two out at (0, 0): every nearest point of (0, -1/2) is the vertex
    call make_front ( reshape( [ -1.0_R8, 1.0_R8, 0.0_R8, 0.0_R8, 1.0_R8, 1.0_R8, -0.5_R8, 1.0_R8, 0.5_R8, 1.0_R8 ], &
                               [2,5] ), reshape( [ 1, 2, 2, 3, 4, 2, 2, 5 ], [2,4] ), fx )
    ok = all( fx%next == 0 .or. fx%seg(2,:) /= 2 ) .and. all( fx%prev == 0 .or. fx%seg(1,:) /= 2 )
    s = 1
    t = 1.0_R8
    call Morph_LS_Velocity_Vertex ( fx, 0.0_R8, -0.5_R8, s, t )
    call check ( ok .and. s == 1 .and. same1(t, 1.0_R8), 'a vertex with two segments in and two out (no &
                 &neighbour across it) keeps the point' )

    ! no segment: s = 0 and s = ns + 1, at either end
    ok = .true.
    do k = 0, 1
      s = 0
      t = real(k, R8)
      call Morph_LS_Velocity_Vertex ( fa, 0.5_R8, 0.5_R8, s, t )
      ok = ok .and. s == 0 .and. same1(t, real(k, R8))
      s = 3
      t = real(k, R8)
      call Morph_LS_Velocity_Vertex ( fa, 0.5_R8, 0.5_R8, s, t )
      ok = ok .and. s == 3 .and. same1(t, real(k, R8))
    enddo
    t = Morph_LS_Velocity_At ( fa, va, ga, 0, 0.5_R8 )
    ok = ok .and. t /= t
    t = Morph_LS_Velocity_At ( fa, va, ga, 3, 0.5_R8 )
    call check ( ok .and. t /= t, 's = 0 and s = ns + 1 at t = 0 and 1: Vertex keeps them, At gives a NaN' )
  end subroutine vertex_rule


  ! ---------------------------------------------------------------------------
  ! the extension to the nodes
  ! ---------------------------------------------------------------------------

  !> Blocks 1, 5 and 20 inactive.
  function pattern () result ( act )
    logical :: act(NB)
    act = .true.
    act(1)  = .false.
    act(5)  = .false.
    act(20) = .false.
  end function pattern


  !> An ellipse of 37 segments with breaks at vertices 1, 13 and 25, its
  !> values and slopes.
  subroutine ellipse ( f, val, g )
    type(morph_ls_front_t), intent(out) :: f
    real(R8), allocatable,  intent(out) :: val(:), g(:)
    integer(I4), parameter :: M = 37
    real(R8)    :: x(2,M), th
    logical     :: brk(M)
    integer(I4) :: k
    type(morph_status_t) :: st
    do k = 1, M
      th = 2.0_R8*PI*real(k-1, R8)/real(M, R8)
      x(1,k) = -0.64_R8 + 0.35_R8*cos(th)
      x(2,k) = -0.14_R8 + 0.25_R8*sin(th)
    enddo
    brk = .false.
    brk(1)  = .true.
    brk(13) = .true.
    brk(25) = .true.
    call make_front ( x, chain(M, .true.), f, brk )
    allocate( val(M), g(M) )
    do k = 1, M
      val(k) = 1.0_R8 + 0.5_R8*sin(3.0_R8*(2.0_R8*PI*(real(k-1, R8) + 0.5_R8)/real(M, R8)))
    enddo
    call Morph_LS_Velocity_Slopes ( f, val, g, st )
    if ( .not. st%ok() ) call check ( .false., 'the ellipse''s slopes: ' // trim(st%message) )
  end subroutine ellipse


  !> V on one rank (a serial exchange) for the active blocks act; the grid and
  !> the tree; the oracle at every node: the same bits, and the nodes whose
  !> point the vertex rule moved.
  subroutine extend_one ( name, f, val, g, act, grid, vls, moved )
    character(len=*),       intent(in)  :: name
    type(morph_ls_front_t), intent(in)  :: f
    real(R8),               intent(in)  :: val(:), g(:)
    logical,                intent(in)  :: act(:)
    type(morph_ls_grid_t),  intent(out) :: grid
    real(R8), allocatable,  intent(out) :: vls(:,:,:)
    integer(I4),            intent(out) :: moved
    type(morph_exchange_serial_t) :: ex
    type(morph_aabb_t)   :: tree
    type(morph_status_t) :: st, st2, st3
    real(R8), allocatable :: orc(:,:,:)
    integer(I4) :: b, k, i, j, i0, j0, s, s0
    real(R8)    :: qx, qy, t, px, py, d2

    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=act, x0=X0 )
    call Morph_AABB_Build ( tree, f, st2 )
    allocate( vls(NBN, NBN, size(grid%blk)), orc(NBN, NBN, size(grid%blk)) )
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val, g, vls, st3 )
    moved = 0
    do k = 1, size(grid%blk)
      b  = grid%blk(k)
      i0 = mod(b-1, NBLK(1)) * NBN
      j0 = ((b-1)/NBLK(1)) * NBN
      do j = 1, NBN
        do i = 1, NBN
          qx = X0(1) + real(i0+i-1, R8)*H
          qy = X0(2) + real(j0+j-1, R8)*H
          call Morph_LS_Nearest_Brute ( f, qx, qy, s, t, px, py, d2 )
          s0 = s
          call Morph_LS_Velocity_Vertex ( f, qx, qy, s, t )
          if ( s /= s0 ) moved = moved + 1
          orc(i,j,k) = -Morph_LS_Velocity_At ( f, val, g, s, t )
        enddo
      enddo
    enddo
    call check ( st%ok() .and. st2%ok() .and. st3%ok() .and. same3(vls, orc), name // ': the oracle''s bits at all ' &
                 // itoa(size(vls)) // ' nodes of ' // itoa(size(grid%blk)) // ' active blocks' )
    write(*,'(A,A,A,I0,A)') '   (', name, ': ', moved, ' nodes moved by the vertex rule)'
  end subroutine extend_one


  !> V at the node (i, j) of the whole grid (an active block).
  real(R8) function v_at ( grid, vls, i, j ) result ( v )
    type(morph_ls_grid_t), intent(in) :: grid
    real(R8),              intent(in) :: vls(:,:,:)
    integer(I4),           intent(in) :: i, j
    integer(I4) :: b
    b = (i-1)/NBN + 1 + ((j-1)/NBN)*NBLK(1)
    v = vls(mod(i-1, NBN) + 1, mod(j-1, NBN) + 1, grid%slot(b))
  end function v_at


  subroutine extension ()
    type(morph_ls_front_t) :: f, fs, fp
    type(morph_ls_grid_t)  :: grid, g0
    type(morph_exchange_serial_t) :: ex
    type(morph_aabb_t)     :: tree
    type(morph_status_t)   :: st, st2
    real(R8), allocatable  :: val(:), g(:), vls(:,:,:), v0(:,:,:)
    real(R8)    :: xs(2,4), xp(2,6), vs(4), gs(4), vp(5), gp(5)
    logical     :: brk4(4), ok, act0(NB)
    integer(I4) :: moved, k, i, j, b, cnt
    integer(I4), parameter :: CI(4) = [ 17, 29, 29, 17 ], CJ(4) = [ 9, 9, 21, 21 ]    ! the square's corners
    integer(I4), parameter :: DI(4) = [ -1, 1, 1, -1 ], DJ(4) = [ -1, -1, 1, 1 ]      ! outward along the diagonal
    real(R8),    parameter :: SMALL(4) = [ 1.0_R8, 1.0_R8, 2.0_R8, 3.0_R8 ]           ! the smaller index's value

    call ellipse ( f, val, g )
    call extend_one ( 'an ellipse with breaks', f, val, g, pattern(), grid, vls, moved )
    call check ( moved > 0, 'the ellipse: the vertex rule moved points' )

    ! a square, corners on nodes, a break at each: nodes on the diagonals out of a corner tie
    xs = reshape( [ -0.75_R8, -0.375_R8, -0.375_R8, -0.375_R8, -0.375_R8, 0.0_R8, -0.75_R8, 0.0_R8 ], [2,4] )
    brk4 = .true.
    call make_front ( xs, chain(4, .true.), fs, brk4 )
    vs = [ 1.0_R8, 2.0_R8, 3.0_R8, 4.0_R8 ]
    call Morph_LS_Velocity_Slopes ( fs, vs, gs, st )
    call extend_one ( 'a square with breaks', fs, vs, gs, pattern(), grid, vls, moved )
    ok  = st%ok()
    cnt = 0
    do k = 1, 4
      ok = ok .and. same1( X0(1) + real(CI(k)-1, R8)*H, xs(1,k) ) .and. same1( X0(2) + real(CJ(k)-1, R8)*H, xs(2,k) )
      do i = 1, 3
        ok = ok .and. same1( v_at(grid, vls, CI(k) + i*DI(k), CJ(k) + i*DJ(k)), -SMALL(k) )
        cnt = cnt + 1
      enddo
    enddo
    call check ( ok, 'the square: on the diagonal out of each corner (' // itoa(cnt) // &
                 ' nodes) the speed of the smaller index' )

    ! an open polyline along the row of nodes y = -1/8, values not linear
    xp(1,:) = [ -1.0_R8, -0.875_R8, -0.75_R8, -0.5_R8, -0.4375_R8, -0.25_R8 ]
    xp(2,:) = -0.125_R8
    call make_front ( xp, chain(6, .false.), fp )
    vp = [ 0.25_R8, 1.0_R8, 2.25_R8, 4.0_R8, 6.25_R8 ]
    call Morph_LS_Velocity_Slopes ( fp, vp, gp, st )
    call extend_one ( 'an open polyline', fp, vp, gp, pattern(), grid, vls, moved )
    ok = st%ok()
    cnt = 0
    do i = 1, NBN*NBLK(1)
      do j = 1, NBN*NBLK(2)
        b = (i-1)/NBN + 1 + ((j-1)/NBN)*NBLK(1)
        if ( grid%slot(b) == 0 ) cycle
        ok = ok .and. same1( v_at(grid, vls, i, j), v_at(grid, vls, i, 9) )
        cnt = cnt + 1
      enddo
    enddo
    call check ( ok, 'the open polyline: one speed in each column of nodes (' // itoa(cnt) // &
                 ' nodes against the row j = 9)' )

    ! a rank with no active block
    act0 = .false.
    call Morph_LS_Grid_Init ( g0, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=act0, x0=X0 )
    call Morph_AABB_Build ( tree, f, st2 )
    allocate( v0(NBN, NBN, 0) )
    call Morph_LS_Velocity_Extend ( g0, f, tree, val, g, v0, st )
    call check ( st2%ok() .and. st%ok() .and. size(g0%blk) == 0, 'a rank with no active block: nothing to do' )
  end subroutine extension


  ! ---------------------------------------------------------------------------
  ! the refusals
  ! ---------------------------------------------------------------------------

  subroutine refusals ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t)  :: grid, g0
    type(morph_ls_front_t) :: f, f3, fe
    type(morph_aabb_t)     :: tree, tree3, tree0, treee
    type(morph_status_t)   :: st
    real(R8), allocatable  :: val(:), g(:), vls(:,:,:), bad(:,:,:), w(:), gw(:), e0(:)
    integer(I4) :: b, ns, n

    call ellipse ( f, val, g )
    ns = f%ns
    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=pattern(), x0=X0 )
    call Morph_AABB_Build ( tree, f, st )
    n = size(grid%blk)
    allocate( vls(NBN, NBN, n), e0(0) )
    vls = SENT

    ! the slopes
    allocate( gw(ns) )
    gw = SENT
    call Morph_LS_Velocity_Slopes ( f, val(1:ns-1), gw, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( gw == SENT ) .and. &
                 index(st%message, ' values and ') > 0, 'slopes refuse values not as long as the &
                 &front (shape), the slopes untouched' )
    deallocate( gw )
    allocate( gw(ns+1) )
    gw = SENT
    call Morph_LS_Velocity_Slopes ( f, val, gw, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( gw == SENT ) .and. &
                 index(st%message, ' values and ') > 0, 'slopes refuse slopes not as long as the front &
                 &(shape)' )
    deallocate( gw )
    allocate( gw(ns) )
    gw = SENT
    w = val
    w(5) = QNAN
    call Morph_LS_Velocity_Slopes ( f, w, gw, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( gw == SENT ) .and. &
                 index(st%message, 'not finite') > 0, 'slopes refuse a NaN value (input), the slopes &
                 &untouched' )
    w = val
    w(2) = PINF
    gw = SENT
    call Morph_LS_Velocity_Slopes ( f, w, gw, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( gw == SENT ) .and. &
                 index(st%message, 'not finite') > 0, 'slopes refuse an infinite value (input)' )

    ! the extension
    vls = SENT
    call Morph_LS_Velocity_Extend ( g0, f, tree, val, g, vls, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( vls == SENT ) .and. &
                 index(st%message, 'not initialised') > 0, 'the extension refuses a grid not initialised &
                 &(shape), V untouched' )
    allocate( bad(NBN, NBN, n+1) )
    bad = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val, g, bad, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( bad == SENT ) .and. &
                 index(st%message, 'V is ') > 0, 'the extension refuses a V with a block too many &
                 &(shape)' )
    deallocate( bad )
    allocate( bad(NBN-1, NBN, n) )
    bad = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val, g, bad, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( bad == SENT ) .and. &
                 index(st%message, 'V is ') > 0, 'the extension refuses a V of blocks of another &
                 &size (shape)' )
    deallocate( bad )
    allocate( bad(NBN, NBN-1, n) )
    bad = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val, g, bad, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( bad == SENT ) .and. &
                 index(st%message, 'V is ') > 0, 'the extension refuses a V of blocks of another &
                 &width (shape)' )
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val(1:ns-1), g, vls, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( vls == SENT ) .and. &
                 index(st%message, ' values and ') > 0, 'the extension refuses values not as long as the &
                 &front (shape)' )
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val, [ g, 0.0_R8 ], vls, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( vls == SENT ) .and. &
                 index(st%message, ' values and ') > 0, 'the extension refuses slopes not as long as the &
                 &front (shape)' )
    call Morph_AABB_Build ( treee, fe, st )
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, fe, treee, e0, e0, vls, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( vls == SENT ) .and. &
                 index(st%message, 'is empty') > 0, 'the extension refuses an empty front (input)' )
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree0, val, g, vls, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( vls == SENT ) .and. &
                 index(st%message, 'not built') > 0, 'the extension refuses a tree not built (input)' )
    call make_front ( reshape( [ 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 1.0_R8, 1.0_R8, 0.0_R8, 1.0_R8 ], [2,4] ), &
                      chain(4, .false.), f3 )
    call Morph_AABB_Build ( tree3, f3, st )
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree3, val, g, vls, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( vls == SENT ) .and. &
                 index(st%message, 'a tree of ') > 0, 'the extension refuses the tree of a front of &
                 &another size (input)' )
    w = val
    w(7) = QNAN
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, w, g, vls, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( vls == SENT ) .and. &
                 index(st%message, 'not finite') > 0, 'the extension refuses a NaN value (input)' )
    w = g
    w(ns) = -PINF
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val, w, vls, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( vls == SENT ) .and. &
                 index(st%message, 'not finite') > 0, 'the extension refuses an infinite slope &
                 &(input)' )
    vls = SENT
    call Morph_LS_Velocity_Extend ( grid, f, tree, val, g, vls, st )
    call check ( st%ok() .and. all( vls /= SENT ), 'and with the same arguments, unchanged, it fills V' )
  end subroutine refusals


  ! ---------------------------------------------------------------------------
  ! the simulated ranks
  ! ---------------------------------------------------------------------------

  subroutine extension_ranks ()
    call ranks_case ( 2, .false. )
    call ranks_case ( 3, .false. )
    call ranks_case ( 4, .false. )
    call ranks_case ( 3, .true. )
  end subroutine extension_ranks


  !> n ranks, block b on rank mod(3 b, n); idle: rank n-1 owns only inactive
  !> blocks. Each rank's V against one rank's, block by block.
  subroutine ranks_case ( n, idle )
    integer(I4), intent(in) :: n
    logical,     intent(in) :: idle
    type(morph_sim_world_t), target :: world
    type(morph_ls_front_t) :: f
    type(morph_ls_grid_t)  :: g1
    type(morph_aabb_t)     :: tree
    type(morph_status_t)   :: st, st2
    real(R8), allocatable  :: val(:), g(:), v1(:,:,:)
    logical     :: act(NB), oks(0:n-1)
    integer(I4) :: own(NB), b, nbr(0:n-1), moved
    character(len=:), allocatable :: tag

    act = pattern()
    do b = 1, NB
      own(b) = mod(3*b, n)
      if ( idle ) then
        own(b) = n - 1
        if ( act(b) ) own(b) = mod(b, n-1)
      endif
    enddo
    call ellipse ( f, val, g )
    call extend_one ( 'the ellipse on one rank', f, val, g, act, g1, v1, moved )
    call Morph_AABB_Build ( tree, f, st2 )
    call world%init ( n, st )
    oks = .false.
    nbr = -1
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t) :: gr
      type(morph_status_t)  :: s
      real(R8), allocatable :: v(:,:,:)
      integer(I4) :: tt, k
      logical     :: ok
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call Morph_LS_Grid_Init ( gr, NBN, NBLK, H, own, ex, s, active=act, x0=X0 )
      ok = s%ok()
      if ( ok ) then
        allocate( v(NBN, NBN, size(gr%blk)) )
        v = SENT
        call Morph_LS_Velocity_Extend ( gr, f, tree, val, g, v, s )
        ok = s%ok()
        do k = 1, size(gr%blk)
          ok = ok .and. same3( v(:,:,k:k), v1(:,:,g1%slot(gr%blk(k)):g1%slot(gr%blk(k))) )
        enddo
        nbr(tt) = size(gr%blk)
      endif
      oks(tt) = ok
    end block
    !$omp end parallel
    tag = ''
    if ( idle ) tag = ' (one with no active block)'
    call check ( st%ok() .and. st2%ok() .and. all( oks ) .and. sum(nbr) == count(act) .and. &
                 ( .not. idle .or. nbr(n-1) == 0 ), itoa(n) // ' simulated ranks' // tag // &
                 ': each rank''s blocks have the bits of one rank' )
  end subroutine ranks_case

end program test_morph_ls_velocity

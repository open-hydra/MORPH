!> Unit test of the fill of the blocks that the band activates (Morph_LS_Fill).
!>   * The bicubic kernel (Morph_LS_Bicubic) on the 9 monomials x^p y^q
!>     (p, q <= 2) and a sum of them with dyadic coefficients, at dyadic
!>     places inside the cell and up to 2 cells beyond it: the value and the
!>     derivatives are the polynomial's (every operation exact).
!>   * The bicubic of the gathered phi at a point (Morph_LS_Fill_Eval) on a
!>     grid of 12 x 8 nodes with x0(1) /= x0(2), from a cubic (which the
!>     bicubic does not reproduce, so the cell counts): the kernel's bits on
!>     the cell chosen here, inside, on a grid line, at the low and the high
!>     edge of each axis alone, at a corner and beyond the grid; the
!>     fallbacks with v and the gradient zero: a point 2e9 cells away or NaN
!>     (far), a node or a block not gathered, a gather not made (missing).
!>   * The distance (Morph_LS_Fill_Value) on a square grid of 128 x 128
!>     nodes, h = 1/64, the cases measured with the emulation: the zero level
!>     x = a, and y = b, where the nearest point of every node is a vertex of
!>     the zero level on a grid line: the exact distance, bit for bit; at 45
!>     degrees within 4 eps (the emulation: 1.00 eps, the rounding of the
!>     projected point and of the distance); a circle, the nodes 18.5h to
!>     32.5h from it on the solid side: within 7.45e-5 h of the exact
!>     distance (the emulation: 7.4402e-05 h, where the bicubic's zero level
!>     lies), no fallback. Starts far from the foot, as the nearest point on
!>     the front never is, so that Newton and the secant work: phi = (x -
!>     cx)^2 + (y - cy)^2 - R^2 gathered whole, which the bicubic reproduces
!>     (its zero level the circle, its gradient there 2R long, not 1 as a
!>     distance's); nodes inside and outside, starts on the circle and 0.3R
!>     beyond it, 0.4 to 0.6 radians off the foot on either side: within
!>     16 eps R of the exact distance (the rounding; the largest error is
!>     printed), no fallback. The fallbacks give sd
!>     and their cause: a start on a saddle (a zero gradient), a node of the
!>     start's cell removed (missing), a node missing only on the secant's
!>     path (missing), a start 2^-40 cells from the minimum of a parabola
!>     without zero (its first Newton step 5.5e11 cells away: far).
!>   * The sign of the value: + where sd > 0, - where sd is +0.0, -0.0 or
!>     negative.
!>   * The gather and the fill on a grid of 80 x 72 nodes with x0(1) /= x0(2)
!>     (a circle inside the grid, circles across its low-x, high-y and high-x
!>     edges, a zero level on a row of nodes, phi = 0 there the solid side):
!>     the gather against an oracle on the whole grid (the cut cells, the
!>     radius 3) node by node; Gather, Update, Remap and Fill_Blocks
!>     on the blocks the update activates against an oracle that calls the
!>     public kernels at each of their nodes (Morph_LS_Nearest_Brute,
!>     Morph_LS_Signed_Value, Morph_LS_Fill_Value with the oracle's gather):
!>     the same bits, the other slots untouched, no fallback; with the gather
!>     emptied, every node falls back to sd and is counted; with one block of
!>     the gather removed, the oracle's values and count, every fallback at
!>     sd. A zero level along the edge of an inactive block (a row, a column
!>     of cells): the cells with a corner in it not cut, as in the oracle. A
!>     circle of radius 0.75h around the first node of a block: the cell at
!>     the corner of four blocks cut by that node alone (its other corners
!>     and the block's second node on the other side), as in the oracle, the
!>     node that only that cell reaches gathered.
!>   * The refusals of Fill_Gather and Fill_Blocks, each with an input that
!>     no later refusal rejects: the gather empty, phi untouched, the count
!>     0; an exchange that fails at each call of both, and one call past the
!>     last of each kind that succeeds.
!>   * 2 to 4 simulated ranks, cut cells at the corner of four blocks of four
!>     ranks (one cut by the node across the corner alone, which comes from
!>     another rank), a rank without active blocks, the gather emptied on 3 ranks
!>     (the fallbacks of all the ranks counted on each): the gather of one
!>     rank on every rank, each rank's filled blocks with the bits of one
!>     rank, the same count; a refusal on one rank taken by all.
!> Built without OpenMP, the simulated ranks are skipped, and the output says
!> so. The output must be the same at 1 and 8 threads.
module test_fill_failing_exchange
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

end module test_fill_failing_exchange


program test_morph_ls_fill
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  !$ use omp_lib, only: omp_get_thread_num
  use Morph_Types_m
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Grid
  use Morph_LS_Distance
  use Morph_AABB
  use Morph_LS_Fill
  use test_fill_failing_exchange

  implicit none

  real(R8),    parameter :: QNAN = transfer( 9221120237041090560_I8, 0.0_R8 )
  real(R8),    parameter :: PINF = transfer( 9218868437227405312_I8, 0.0_R8 )
  real(R8),    parameter :: SENT = 7.0_R8                     ! what a refusal must leave untouched
  ! the square grid of the cases measured with the emulation
  integer(I4), parameter :: SN = 8, SB(2) = [ 16, 16 ]
  real(R8),    parameter :: SH = 1.0_R8/64.0_R8, SX0(2) = [ -1.0_R8, -1.0_R8 ]
  ! the grid of the band: 80 x 72 nodes; with H dyadic every node coordinate is exact
  integer(I4), parameter :: NBN = 8, NBLK(2) = [ 10, 9 ], NB = 90
  real(R8),    parameter :: H = 1.0_R8/32.0_R8, X0(2) = [ -1.25_R8, -0.625_R8 ]

  integer(I4) :: nfail
  logical     :: omp

  nfail = 0
  omp = .false.
  !$ omp = .true.
  write(*,'(A)') '== Morph level-set fill of new blocks =='

  call kernel ()
  call eval_cells ()
  call values ()
  call circle ()
  call far_starts ()
  call band_case ( 1, 'a circle inside the grid' )
  call band_case ( 2, 'a circle across the low-x edge' )
  call band_case ( 3, 'a circle across the high-y edge' )
  call band_case ( 4, 'a circle across the high-x edge' )
  call band_case ( 5, 'a row of zeros' )
  call gather_edge ( 6, 'a zero level between rows 40 and 41, the block above it at (6, 6) inactive' )
  call gather_edge ( 7, 'a zero level between columns 40 and 41, the block beyond it at (6, 6) inactive' )
  call gather_diagonal ()
  call refusals_gather ()
  call refusals_fill ()
  call failing_exchange ()
  if ( omp ) then
    call ranks ()
    call refusals_ranks ()
  else
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  endif

  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' FILL CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all fill checks PASS'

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


  logical function same1 ( a, b )
    real(R8), intent(in) :: a, b
    same1 = transfer(a, 0_I8) == transfer(b, 0_I8)
  end function same1


  logical function same3 ( a, b )
    real(R8), intent(in) :: a(:,:,:), b(:,:,:)
    same3 = size(a,1) == size(b,1) .and. size(a,2) == size(b,2) .and. size(a,3) == size(b,3)
    if ( same3 ) same3 = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same3


  ! ---------------------------------------------------------------------------
  ! the kernel and the bicubic of the gather
  ! ---------------------------------------------------------------------------

  !> sum of c(p,q) x^p y^q, and its derivatives along x and y.
  real(R8) function poly ( c, x, y )
    real(R8), intent(in) :: c(0:2,0:2), x, y
    poly = (c(0,0) + c(1,0)*x + c(2,0)*(x*x)) + (c(0,1) + c(1,1)*x + c(2,1)*(x*x))*y &
           + (c(0,2) + c(1,2)*x + c(2,2)*(x*x))*(y*y)
  end function poly

  real(R8) function poly_dx ( c, x, y )
    real(R8), intent(in) :: c(0:2,0:2), x, y
    poly_dx = (c(1,0) + 2.0_R8*c(2,0)*x) + (c(1,1) + 2.0_R8*c(2,1)*x)*y + (c(1,2) + 2.0_R8*c(2,2)*x)*(y*y)
  end function poly_dx

  real(R8) function poly_dy ( c, x, y )
    real(R8), intent(in) :: c(0:2,0:2), x, y
    poly_dy = (c(0,1) + c(1,1)*x + c(2,1)*(x*x)) + 2.0_R8*(c(0,2) + c(1,2)*x + c(2,2)*(x*x))*y
  end function poly_dy


  subroutine kernel ()
    real(R8) :: c(0:2,0:2), f(4,4), s(8), v, gx, gy
    integer(I4) :: m, a, b, k, l
    logical :: ok

    s  = [ 0.0_R8, 0.25_R8, 0.5_R8, 0.75_R8, 1.0_R8, -1.0_R8, 1.5_R8, 2.0_R8 ]
    ok = .true.
    do m = 0, 9                                         ! the 9 monomials, then a sum of them
      c = 0.0_R8
      if ( m < 9 ) then
        c(mod(m,3), m/3) = 1.0_R8
      else
        c = reshape( [ 0.75_R8, -1.5_R8, 0.25_R8, 2.0_R8, -0.5_R8, 1.25_R8, -2.25_R8, 0.125_R8, 3.0_R8 ], [3,3] )
      endif
      do a = 1, 4
        do b = 1, 4
          f(a,b) = poly ( c, real(a-2, R8), real(b-2, R8) )   ! node (a, b) at (a-2, b-2) from node (2, 2)
        enddo
      enddo
      do k = 1, 8
        do l = 1, 8
          call Morph_LS_Bicubic ( f, s(k), s(l), v, gx, gy )
          if ( .not. ( v == poly(c, s(k), s(l)) .and. gx == poly_dx(c, s(k), s(l)) .and. &
                       gy == poly_dy(c, s(k), s(l)) ) ) ok = .false.
        enddo
      enddo
    enddo
    call check ( ok, 'the bicubic kernel on the 9 monomials of degree 2 or less along each axis and a sum of them, &
                 &inside the cell and up to 2 cells beyond it: the polynomial''s value and derivatives' )
  end subroutine kernel


  !> Every node gathered: the whole grid f of nblk blocks of nbn.
  function hand_gather ( nbn, nblk, hh, xx0, f ) result ( g )
    integer(I4), intent(in) :: nbn, nblk(2)
    real(R8),    intent(in) :: hh, xx0(2), f(:,:)
    type(morph_ls_fill_gather_t) :: g
    integer(I4) :: b, ib, jb
    g%nbn  = nbn
    g%nblk = nblk
    g%h    = hh
    g%x0   = xx0
    allocate( g%tab(nblk(1)*nblk(2)), g%v(nbn, nbn, nblk(1)*nblk(2)) )
    do b = 1, nblk(1)*nblk(2)
      ib = mod(b-1, nblk(1))
      jb = (b-1)/nblk(1)
      g%tab(b) = b
      g%v(:,:,b) = f(ib*nbn+1:ib*nbn+nbn, jb*nbn+1:jb*nbn+nbn)
    enddo
  end function hand_gather


  !> A cubic of the node indices (exact).
  real(R8) function cubic ( i, j )
    integer(I4), intent(in) :: i, j
    cubic = real(i*i*i - 2*j*j*j + i*j*j - 3, R8)
  end function cubic


  subroutine eval_cells ()
    real(R8),    parameter :: HE = 0.125_R8, XE(2) = [ -0.75_R8, 0.375_R8 ]
    integer(I4), parameter :: NE = 4, BE(2) = [ 3, 2 ]
    type(morph_ls_fill_gather_t) :: g, gm, ge
    real(R8)    :: full(12,8), u(2,8), f(4,4), v, gx, gy, ev, egx, egy
    integer(I4) :: cell(2,8), i, j, k, a, b, why
    logical     :: ok, ok2

    do j = 1, 8
      do i = 1, 12
        full(i,j) = cubic ( i, j )
      enddo
    enddo
    g = hand_gather ( NE, BE, HE, XE, full )
    ! points in node units from the first node: inside, x low, x high, y low, y high, beyond x low, on a
    ! grid line, beyond the corner of the high edges; the cells (counting from 1) chosen here
    u    = reshape( [ 5.25_R8, 3.5_R8,   0.5_R8, 3.5_R8,  10.5_R8, 3.5_R8,  5.25_R8, 0.25_R8, &
                      5.25_R8, 6.75_R8, -2.0_R8, 3.5_R8,   6.0_R8, 4.0_R8,  11.0_R8, 7.0_R8 ], [2,8] )
    cell = reshape( [ 5,3, 1,3, 9,3, 5,1, 5,5, 1,3, 6,4, 9,5 ], [2,8] )
    ok = .true.
    do k = 1, 8
      do a = 1, 4
        do b = 1, 4
          f(a,b) = cubic ( cell(1,k) + a - 1, cell(2,k) + b - 1 )
        enddo
      enddo
      call Morph_LS_Bicubic ( f, u(1,k) - real(cell(1,k), R8), u(2,k) - real(cell(2,k), R8), ev, egx, egy )
      call Morph_LS_Fill_Eval ( g, XE(1) + u(1,k)*HE, XE(2) + u(2,k)*HE, v, gx, gy, why )
      if ( .not. ( why == 0 .and. same1(v, ev) .and. same1(gx, egx/HE) .and. same1(gy, egy/HE) ) ) ok = .false.
    enddo
    call check ( ok, 'the bicubic of the gather at a point, x0(1) /= x0(2), a cubic: the kernel''s bits on the cell &
                 &inside, on a grid line, at the low and the high edge of each axis alone, at a corner, beyond the grid' )

    ok = .true.
    v = SENT; gx = SENT; gy = SENT
    call Morph_LS_Fill_Eval ( g, XE(1) + 2.0e9_R8*HE, XE(2) + 3.5_R8*HE, v, gx, gy, why )
    ok = ok .and. why == MORPH_LS_FILL_FAR .and. v == 0.0_R8 .and. gx == 0.0_R8 .and. gy == 0.0_R8
    v = SENT; gx = SENT; gy = SENT
    call Morph_LS_Fill_Eval ( g, XE(1) + 5.25_R8*HE, XE(2) - 2.0e9_R8*HE, v, gx, gy, why )
    ok = ok .and. why == MORPH_LS_FILL_FAR .and. v == 0.0_R8 .and. gx == 0.0_R8 .and. gy == 0.0_R8
    v = SENT; gx = SENT; gy = SENT
    call Morph_LS_Fill_Eval ( g, QNAN, XE(2) + 3.5_R8*HE, v, gx, gy, why )
    ok = ok .and. why == MORPH_LS_FILL_FAR .and. v == 0.0_R8 .and. gx == 0.0_R8 .and. gy == 0.0_R8
    v = SENT; gx = SENT; gy = SENT
    call Morph_LS_Fill_Eval ( g, XE(1) + 5.25_R8*HE, QNAN, v, gx, gy, why )
    ok = ok .and. why == MORPH_LS_FILL_FAR .and. v == 0.0_R8 .and. gx == 0.0_R8 .and. gy == 0.0_R8
    call check ( ok, 'the bicubic of the gather at a point 2e9 cells away along x or y, or NaN: far, v and the &
                 &gradient zero' )

    ok  = .true.
    gm  = g
    gm%v(2,3,gm%tab(2)) = QNAN                          ! node (6, 3), in the cell of (5.25, 3.5)
    v = SENT; gx = SENT; gy = SENT
    call Morph_LS_Fill_Eval ( gm, XE(1) + 5.25_R8*HE, XE(2) + 3.5_R8*HE, v, gx, gy, why )
    ok = ok .and. why == MORPH_LS_FILL_MISSING .and. v == 0.0_R8 .and. gx == 0.0_R8 .and. gy == 0.0_R8
    gm  = g
    gm%tab(5) = 0                                       ! the block of nodes 5..8 x 5..8
    v = SENT; gx = SENT; gy = SENT
    call Morph_LS_Fill_Eval ( gm, XE(1) + 5.25_R8*HE, XE(2) + 3.5_R8*HE, v, gx, gy, why )
    ok = ok .and. why == MORPH_LS_FILL_MISSING .and. v == 0.0_R8 .and. gx == 0.0_R8 .and. gy == 0.0_R8
    call Morph_LS_Fill_Eval ( gm, XE(1) + 5.25_R8*HE, XE(2) + 0.25_R8*HE, v, gx, gy, why )
    ok2 = why == 0                                      ! a cell away from the block removed
    v = SENT; gx = SENT; gy = SENT
    call Morph_LS_Fill_Eval ( ge, XE(1) + 5.25_R8*HE, XE(2) + 3.5_R8*HE, v, gx, gy, why )
    ok = ok .and. why == MORPH_LS_FILL_MISSING .and. v == 0.0_R8 .and. gx == 0.0_R8 .and. gy == 0.0_R8
    call check ( ok .and. ok2, 'the bicubic of the gather with a node not gathered, a block not gathered, a gather &
                 &not made: missing, v and the gradient zero' )
  end subroutine eval_cells


  ! ---------------------------------------------------------------------------
  ! the distance on the square grid (the emulation's cases)
  ! ---------------------------------------------------------------------------

  !> The whole square grid on one rank, every block active: its slots, the
  !> zero level, the tree and the gather.
  subroutine square ( f, g, front, tree, gath, st )
    real(R8),                     intent(in)  :: f(:,:)
    type(morph_ls_grid_t),        intent(out) :: g
    type(morph_ls_front_t),       intent(out) :: front
    type(morph_aabb_t),           intent(out) :: tree
    type(morph_ls_fill_gather_t), intent(out) :: gath
    type(morph_status_t),         intent(out) :: st
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t) :: s1, s2, s3, s4
    real(R8), allocatable :: phi(:,:,:)
    integer(I4) :: b
    call Morph_LS_Grid_Init ( g, SN, SB, SH, [ (0, b = 1, SB(1)*SB(2)) ], ex, s1, x0=SX0 )
    allocate( phi(SN, SN, size(g%blk)) )
    call Morph_LS_Grid_Scatter ( g, f, phi, s2 )
    call Morph_LS_Contour ( g, ex, phi, front, s3 )
    call Morph_AABB_Build ( tree, front, s4 )
    call Morph_LS_Fill_Gather ( g, ex, phi, gath, st )
    if ( .not. ( s1%ok() .and. s2%ok() .and. s3%ok() .and. s4%ok() ) ) call st%fail ( MORPH_ERR_INPUT, 'setup' )
  end subroutine square


  !> The fill of the node (qx, qy) from the tree's nearest point.
  subroutine fill_node ( front, tree, gath, qx, qy, val, why, sd )
    type(morph_ls_front_t),       intent(in)  :: front
    type(morph_aabb_t),           intent(in)  :: tree
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: qx, qy
    real(R8),                     intent(out) :: val, sd
    integer(I4),                  intent(out) :: why
    real(R8)    :: t, px, py, d2
    integer(I4) :: s
    call Morph_AABB_Nearest ( tree, front, qx, qy, s, t, px, py, d2 )
    sd = Morph_LS_Signed_Value ( front, qx, qy, s, t, px, py, d2 )
    call Morph_LS_Fill_Value ( gath, qx, qy, px, py, sd, val, why )
  end subroutine fill_node


  subroutine values ()
    real(R8), parameter :: A = -0.1015625_R8, B = 0.0703125_R8, C5 = 0.0546875_R8
    type(morph_ls_grid_t)        :: g
    type(morph_ls_front_t)       :: front
    type(morph_aabb_t)           :: tree
    type(morph_ls_fill_gather_t) :: gath
    type(morph_status_t)         :: st
    real(R8), allocatable :: f(:,:)
    real(R8)    :: x(128), val, sd, ex, dmax, q0x, q0y
    integer(I4) :: i, j, why, nn, nbad, nfb, ax, pl
    logical     :: ok

    allocate( f(128,128) )
    do i = 1, 128
      x(i) = SX0(1) + real(i-1, R8)*SH
    enddo

    ! the zero level along an axis: x = A, then y = B
    do ax = 1, 2
      do j = 1, 128
        do i = 1, 128
          if ( ax == 1 ) then
            f(i,j) = x(i) - A
          else
            f(i,j) = x(j) - B
          endif
        enddo
      enddo
      call square ( f, g, front, tree, gath, st )
      nn = 0
      nbad = 0
      do j = 1, 128
        do i = 1, 128
          if ( .not. ( f(i,j) < -2.0_R8*SH ) ) cycle
          call fill_node ( front, tree, gath, x(i), x(j), val, why, sd )
          nn = nn + 1
          if ( why /= 0 .or. .not. same1(val, -abs(f(i,j))) ) nbad = nbad + 1
        enddo
      enddo
      if ( ax == 1 ) then
        call check ( st%ok() .and. nn > 0 .and. nbad == 0, 'the zero level x = a, every nearest point a vertex on &
                     &a grid line: the exact distance, bit for bit' )
      else
        call check ( st%ok() .and. nn > 0 .and. nbad == 0, 'the zero level y = b, every nearest point a vertex on &
                     &a grid line: the exact distance, bit for bit' )
      endif
      write(*,'(A,I0,A)') '   (', nn, ' nodes)'
    enddo

    ! at 45 degrees
    do j = 1, 128
      do i = 1, 128
        f(i,j) = (x(i) - A) + (x(j) - B)
      enddo
    enddo
    call square ( f, g, front, tree, gath, st )
    nn = 0
    nfb = 0
    dmax = 0.0_R8
    do j = 1, 128
      do i = 1, 128
        if ( .not. ( f(i,j) < -2.0_R8*SH ) ) cycle
        call fill_node ( front, tree, gath, x(i), x(j), val, why, sd )
        nn = nn + 1
        if ( why /= 0 ) nfb = nfb + 1
        ex = -abs(f(i,j)) / sqrt(2.0_R8)
        dmax = max( dmax, abs(val - ex) )
      enddo
    enddo
    call check ( st%ok() .and. nn > 0 .and. nfb == 0 .and. dmax <= 4.0_R8*epsilon(1.0_R8), &
                 'the zero level at 45 degrees: the exact distance within 4 eps' )
    write(*,'(A,I0,A)') '   (', nn, ' nodes)'

    ! a saddle, the start on it
    do j = 1, 128
      do i = 1, 128
        f(i,j) = (x(i) - A)*(x(j) - B)
      enddo
    enddo
    call square ( f, g, front, tree, gath, st )
    val = SENT
    call Morph_LS_Fill_Value ( gath, A + 5.0_R8*SH, B + 7.0_R8*SH, A, B, 0.375_R8, val, why )
    call check ( st%ok() .and. why == MORPH_LS_FILL_FLAT .and. same1(val, 0.375_R8), &
                 'a start on a saddle: a zero gradient, the value sd' )

    ! a node of the start's cell removed: (60, 80), the last column and the first row of the 4 x 4
    do j = 1, 128
      do i = 1, 128
        f(i,j) = x(i) - A
      enddo
    enddo
    call square ( f, g, front, tree, gath, st )
    call Morph_LS_Fill_Value ( gath, A - 6.0_R8*SH, 0.25_R8, A, 0.25_R8, 0.0_R8, val, why )
    ok = why == 0 .and. same1(val, -6.0_R8*SH)
    call Morph_LS_Fill_Value ( gath, A - 6.0_R8*SH, 0.25_R8, A, 0.25_R8, sign(0.0_R8, -1.0_R8), val, why )
    ok = ok .and. why == 0 .and. same1(val, -6.0_R8*SH)
    call Morph_LS_Fill_Value ( gath, A - 6.0_R8*SH, 0.25_R8, A, 0.25_R8, 1.0_R8, val, why )
    call check ( st%ok() .and. ok .and. why == 0 .and. same1(val, 6.0_R8*SH), 'the sign of the value: + where &
                 &sd > 0, - where sd is +0.0 or -0.0' )
    call Morph_LS_Fill_Value ( gath, A - 6.0_R8*SH, 0.25_R8, A, 0.25_R8, -6.0_R8*SH, val, why )
    ok = why == 0 .and. same1(val, -6.0_R8*SH)
    pl = gath%tab(8 + 9*16)
    ok = ok .and. pl > 0
    if ( pl > 0 ) gath%v(4,8,pl) = QNAN
    val = SENT
    call Morph_LS_Fill_Value ( gath, A - 6.0_R8*SH, 0.25_R8, A, 0.25_R8, -6.0_R8*SH, val, why )
    call check ( st%ok() .and. ok .and. why == MORPH_LS_FILL_MISSING .and. same1(val, -6.0_R8*SH), &
                 'a node of the start''s cell removed from the gather: missing, the value sd' )

    ! a node missing on the secant's path only: the start on the zero level 5h from the foot (A, 0.25),
    ! the node (60, 81) of the foot's cell removed
    call square ( f, g, front, tree, gath, st )
    pl = gath%tab(8 + 10*16)
    ok = pl > 0
    call Morph_LS_Fill_Value ( gath, A - 6.0_R8*SH, 0.25_R8, A, 0.25_R8 + 5.0_R8*SH, -0.75_R8, val, why )
    ok = ok .and. why == 0 .and. same1(val, -6.0_R8*SH)
    if ( pl > 0 ) gath%v(4,1,pl) = QNAN
    val = SENT
    call Morph_LS_Fill_Value ( gath, A - 6.0_R8*SH, 0.25_R8, A, 0.25_R8 + 5.0_R8*SH, -0.75_R8, val, why )
    call check ( st%ok() .and. ok .and. why == MORPH_LS_FILL_MISSING .and. same1(val, -0.75_R8), &
                 'a node missing on the secant''s path only: missing, the value sd' )

    ! a parabola without zero, the start 2^-40 cells from its minimum (every node gathered)
    do j = 1, 128
      do i = 1, 128
        f(i,j) = ((x(i) - C5)/SH)*((x(i) - C5)/SH) + 1.0_R8
      enddo
    enddo
    gath = hand_gather ( SN, SB, SH, SX0, f )
    q0x = C5 + (2.0_R8**(-40))*SH
    q0y = 0.25_R8
    val = SENT
    call Morph_LS_Fill_Value ( gath, q0x + 3.0_R8*SH, q0y, q0x, q0y, 0.5_R8, val, why )
    call check ( why == MORPH_LS_FILL_FAR .and. same1(val, 0.5_R8), 'a start 2^-40 cells from the minimum of a &
                 &parabola without zero: far, the value sd' )
  end subroutine values


  subroutine circle ()
    real(R8), parameter :: R = 0.3_R8, CX = 0.0390625_R8, CY = -0.0234375_R8
    type(morph_ls_grid_t)        :: g
    type(morph_ls_front_t)       :: front
    type(morph_aabb_t)           :: tree
    type(morph_ls_fill_gather_t) :: gath
    type(morph_status_t)         :: st
    real(R8), allocatable :: f(:,:), r2(:,:)
    real(R8)    :: x(128), val, sd, emax, dx, dy
    integer(I4) :: i, j, why, nn, nfb

    allocate( f(128,128), r2(128,128) )
    do i = 1, 128
      x(i) = SX0(1) + real(i-1, R8)*SH
    enddo
    do j = 1, 128
      do i = 1, 128
        dx = x(i) - CX
        dy = x(j) - CY
        r2(i,j) = sqrt(dx*dx + dy*dy)
        f(i,j)  = R - r2(i,j)
      enddo
    enddo
    call square ( f, g, front, tree, gath, st )
    nn = 0
    nfb = 0
    emax = 0.0_R8
    do j = 1, 128
      do i = 1, 128
        if ( .not. ( r2(i,j) >= R + 18.5_R8*SH .and. r2(i,j) <= R + 32.5_R8*SH ) ) cycle
        call fill_node ( front, tree, gath, x(i), x(j), val, why, sd )
        nn = nn + 1
        if ( why /= 0 ) nfb = nfb + 1
        emax = max( emax, abs(val - f(i,j)) / SH )
      enddo
    enddo
    call check ( st%ok() .and. nn > 0 .and. nfb == 0 .and. emax <= 7.45e-5_R8, 'a circle, the nodes 18.5h to &
                 &32.5h from it on the solid side: within 7.45e-5 h of the exact distance, no fallback' )
    write(*,'(A,I0,A,ES11.4,A)') '   (', nn, ' nodes, largest error ', emax, ' h)'
  end subroutine circle


  !> Starts far from the foot: phi = (x - cx)^2 + (y - cy)^2 - R^2 gathered
  !> whole, which the bicubic reproduces, so that its zero level is the circle
  !> and its gradient 2R long there (not 1, as a distance's); nodes inside
  !> and outside, starts on the circle and 0.3R beyond it, 0.4 to 0.6
  !> radians off the foot on either side.
  subroutine far_starts ()
    real(R8), parameter :: R = 0.25_R8, CX = -0.0234375_R8, CY = 0.0390625_R8, PHQ = 0.3_R8
    real(R8), parameter :: RHO(3) = [0.125_R8, 0.5_R8, 0.875_R8], DL(2) = [1.0_R8, 1.3_R8]
    real(R8), parameter :: TH(6) = [0.4_R8, 0.5_R8, 0.6_R8, -0.4_R8, -0.5_R8, -0.6_R8]
    type(morph_ls_fill_gather_t) :: gath
    real(R8), allocatable :: f(:,:)
    real(R8)    :: x(128), qx, qy, p0x, p0y, sd, val, emax
    integer(I4) :: i, j, a, k, l, why, nn, nfb

    allocate( f(128,128) )
    do i = 1, 128
      x(i) = SX0(1) + real(i-1, R8)*SH
    enddo
    do j = 1, 128
      do i = 1, 128
        f(i,j) = ((x(i) - CX)**2 + (x(j) - CY)**2) - R*R
      enddo
    enddo
    gath = hand_gather ( SN, SB, SH, SX0, f )
    nn = 0
    nfb = 0
    emax = 0.0_R8
    do a = 1, size(RHO)
      do k = 1, size(DL)
        do l = 1, size(TH)
          qx  = CX + RHO(a)*cos(PHQ)
          qy  = CY + RHO(a)*sin(PHQ)
          p0x = CX + (DL(k)*R)*cos(PHQ - TH(l))
          p0y = CY + (DL(k)*R)*sin(PHQ - TH(l))
          sd  = sign(1.0_R8, RHO(a) - R)
          call Morph_LS_Fill_Value ( gath, qx, qy, p0x, p0y, sd, val, why )
          nn = nn + 1
          if ( why /= 0 ) nfb = nfb + 1
          emax = max( emax, abs(val - (sqrt((qx - CX)**2 + (qy - CY)**2) - R)) / (epsilon(1.0_R8)*R) )
        enddo
      enddo
    enddo
    call check ( nn == 36 .and. nfb == 0 .and. emax <= 16.0_R8, 'starts 0.4 to 0.6 radians off the foot on &
                 &a circle the bicubic reproduces, its gradient 2R long: the exact distance within 16 eps R' )
    write(*,'(A,I0,A,F6.2,A)') '   (', nn, ' starts, largest error ', emax, ' eps R)'
  end subroutine far_starts


  ! ---------------------------------------------------------------------------
  ! the gather and the fill of the band
  ! ---------------------------------------------------------------------------

  !> phi on the whole grid of the band: kind 1 a circle inside the grid, 2
  !> one across its low-x edge, 3 across its high-y edge, 4 across its high-x
  !> edge (phi > 0 inside); 5 phi = y - y(41), zero on a row of nodes (the
  !> solid side below); 6 phi = y - (y(40) + h/2) and 7 phi = x - (x(40) +
  !> h/2), a zero level between the last row (column) of nodes of the blocks
  !> of row (column) 5 and the first of those of row (column) 6; 8 a circle
  !> of radius 0.75h around the node (41, 41), the first of the block (6, 6).
  function band_field ( kind ) result ( f )
    integer(I4), intent(in) :: kind
    real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2)), cx, cy, r, dx, dy
    integer(I4) :: i, j
    select case ( kind )
    case ( 1 )
      cx = 0.0_R8;  cy = 0.5_R8;  r = 0.35_R8
    case ( 2 )
      cx = X0(1) + 2.5_R8*H;  cy = 0.4375_R8;  r = 0.4_R8
    case ( 3 )
      cx = 0.15625_R8;  cy = X0(2) + 70.5_R8*H;  r = 0.4_R8
    case ( 8 )
      cx = X0(1) + 40.0_R8*H;  cy = X0(2) + 40.0_R8*H;  r = 0.75_R8*H
    case default
      cx = X0(1) + 76.5_R8*H;  cy = 0.53125_R8;  r = 0.4_R8
    end select
    do j = 1, NBN*NBLK(2)
      do i = 1, NBN*NBLK(1)
        dx = (X0(1) + real(i-1, R8)*H) - cx
        dy = (X0(2) + real(j-1, R8)*H) - cy
        f(i,j) = r - sqrt(dx*dx + dy*dy)
        if ( kind == 5 ) f(i,j) = (X0(2) + real(j-1, R8)*H) - (X0(2) + 40.0_R8*H)
        if ( kind == 6 ) f(i,j) = (X0(2) + real(j-1, R8)*H) - (X0(2) + 39.5_R8*H)
        if ( kind == 7 ) f(i,j) = (X0(1) + real(i-1, R8)*H) - (X0(1) + 39.5_R8*H)
      enddo
    enddo
  end function band_field


  !> The band before and after the update: the blocks with a node within 10h
  !> of the zero level, then also those with a node of the solid side within
  !> 26h.
  subroutine band_sets ( f, act_old, act_new )
    real(R8), intent(in)  :: f(:,:)
    logical,  intent(out) :: act_old(NB), act_new(NB)
    integer(I4) :: b, ib, jb
    real(R8)    :: blk(NBN,NBN)
    do b = 1, NB
      ib = mod(b-1, NBLK(1))
      jb = (b-1)/NBLK(1)
      blk = f(ib*NBN+1:ib*NBN+NBN, jb*NBN+1:jb*NBN+NBN)
      act_old(b) = any( abs(blk) <= 10.0_R8*H )
      act_new(b) = act_old(b) .or. any( blk < 0.0_R8 .and. blk >= -26.0_R8*H )
    enddo
  end subroutine band_sets


  !> The oracle's gather from the whole grid f and the active blocks act: the
  !> active nodes within radius of a corner of a cut cell (four active corners,
  !> phi > 0 at some, phi <= 0 at others).
  function oracle_gather ( f, act, radius ) result ( g )
    real(R8),    intent(in) :: f(:,:)
    logical,     intent(in) :: act(:)
    integer(I4), intent(in) :: radius
    type(morph_ls_fill_gather_t) :: g
    logical,  allocatable :: an(:,:), near(:,:)
    integer(I4) :: nx, ny, i, j, k, l, b, ib, jb, np
    logical :: pos(4)
    nx = size(f,1)
    ny = size(f,2)
    allocate( an(nx,ny), near(nx,ny) )
    do j = 1, ny
      do i = 1, nx
        an(i,j) = act( (i-1)/NBN + 1 + ((j-1)/NBN)*NBLK(1) )
      enddo
    enddo
    near = .false.
    do j = 1, ny-1
      do i = 1, nx-1
        if ( .not. ( an(i,j) .and. an(i+1,j) .and. an(i+1,j+1) .and. an(i,j+1) ) ) cycle
        pos = [ f(i,j), f(i+1,j), f(i+1,j+1), f(i,j+1) ] > 0.0_R8
        if ( all(pos) .or. .not. any(pos) ) cycle
        do l = max(j-radius, 1), min(j+1+radius, ny)
          do k = max(i-radius, 1), min(i+1+radius, nx)
            near(k,l) = an(k,l)
          enddo
        enddo
      enddo
    enddo
    g%nbn  = NBN
    g%nblk = NBLK
    g%h    = H
    g%x0   = X0
    allocate( g%tab(NB) )
    g%tab = 0
    np = 0
    do b = 1, NB
      ib = mod(b-1, NBLK(1))
      jb = (b-1)/NBLK(1)
      if ( any( near(ib*NBN+1:ib*NBN+NBN, jb*NBN+1:jb*NBN+NBN) ) ) then
        np = np + 1
        g%tab(b) = np
      endif
    enddo
    allocate( g%v(NBN, NBN, np) )
    g%v = QNAN
    do j = 1, ny
      do i = 1, nx
        if ( .not. near(i,j) ) cycle
        b = (i-1)/NBN + 1 + ((j-1)/NBN)*NBLK(1)
        g%v(i - mod(b-1, NBLK(1))*NBN, j - ((b-1)/NBLK(1))*NBN, g%tab(b)) = f(i,j)
      enddo
    enddo
  end function oracle_gather


  !> Whether the node (i, j) of the whole grid is in the gather g, and its value.
  logical function gathered ( g, i, j, v )
    type(morph_ls_fill_gather_t), intent(in)  :: g
    integer(I4),                  intent(in)  :: i, j
    real(R8),                     intent(out) :: v
    integer(I4) :: ib, jb, p
    ib = (i-1)/g%nbn + 1
    jb = (j-1)/g%nbn + 1
    p  = g%tab(ib + (jb-1)*g%nblk(1))
    v  = 0.0_R8
    gathered = .false.
    if ( p == 0 ) return
    v = g%v(i - (ib-1)*g%nbn, j - (jb-1)*g%nbn, p)
    gathered = abs(v) <= huge(1.0_R8)
  end function gathered


  !> Two gathers of the band's grid alike node by node; ng: the nodes in a.
  logical function same_gather ( a, b, ng )
    type(morph_ls_fill_gather_t), intent(in)  :: a, b
    integer(I4),                  intent(out) :: ng
    real(R8)    :: va, vb
    integer(I4) :: i, j
    logical     :: ga, gb
    ng = 0
    same_gather = allocated(a%tab) .and. allocated(b%tab)
    if ( .not. same_gather ) return
    same_gather = a%nbn == b%nbn .and. all( a%nblk == b%nblk ) .and. same1(a%h, b%h) .and. &
                  same1(a%x0(1), b%x0(1)) .and. same1(a%x0(2), b%x0(2)) .and. size(a%tab) == NB .and. &
                  size(b%tab) == NB
    if ( .not. same_gather ) return
    do j = 1, NBN*NBLK(2)
      do i = 1, NBN*NBLK(1)
        ga = gathered ( a, i, j, va )
        gb = gathered ( b, i, j, vb )
        if ( ga ) ng = ng + 1
        if ( .not. ( ga .eqv. gb ) ) same_gather = .false.
        if ( ga .and. gb ) same_gather = same_gather .and. same1(va, vb)
      enddo
    enddo
  end function same_gather


  !> The oracle's fill of the slot s of grid g: at each node the brute
  !> force's nearest point, the signed distance and Morph_LS_Fill_Value with
  !> the gather og; nfb: the fallbacks; nsd: the fallbacks whose value is not
  !> the signed distance itself.
  subroutine oracle_slot ( g, front, og, s, v, nfb, nsd )
    type(morph_ls_grid_t),        intent(in)    :: g
    type(morph_ls_front_t),       intent(in)    :: front
    type(morph_ls_fill_gather_t), intent(in)    :: og
    integer(I4),                  intent(in)    :: s
    real(R8),                     intent(out)   :: v(NBN,NBN)
    integer(I4),                  intent(inout) :: nfb, nsd
    real(R8)    :: qx, qy, t, px, py, d2, sd
    integer(I4) :: i, j, i0, j0, sg, why
    i0 = mod(g%blk(s)-1, NBLK(1))*NBN
    j0 = ((g%blk(s)-1)/NBLK(1))*NBN
    do j = 1, NBN
      do i = 1, NBN
        qx = X0(1) + real(i0+i-1, R8)*H
        qy = X0(2) + real(j0+j-1, R8)*H
        call Morph_LS_Nearest_Brute ( front, qx, qy, sg, t, px, py, d2 )
        sd = Morph_LS_Signed_Value ( front, qx, qy, sg, t, px, py, d2 )
        call Morph_LS_Fill_Value ( og, qx, qy, px, py, sd, v(i,j), why )
        if ( why /= 0 ) nfb = nfb + 1
        if ( why /= 0 .and. .not. same1(v(i,j), sd) ) nsd = nsd + 1
      enddo
    enddo
  end subroutine oracle_slot


  !> One rank: the band before the update, its zero level, tree and gather;
  !> the update, the slots remapped (NaN in the new ones) and which = the new
  !> slots.
  subroutine band_setup ( kind, ex, g, phi, front, tree, gath, which, st )
    integer(I4),                  intent(in)    :: kind
    class(morph_exchange_t),      intent(inout) :: ex
    type(morph_ls_grid_t),        intent(out)   :: g
    real(R8), allocatable,        intent(out)   :: phi(:,:,:)
    type(morph_ls_front_t),       intent(out)   :: front
    type(morph_aabb_t),           intent(out)   :: tree
    type(morph_ls_fill_gather_t), intent(out)   :: gath
    logical, allocatable,         intent(out)   :: which(:)
    type(morph_status_t),         intent(out)   :: st
    type(morph_status_t) :: s1, s2, s3, s4, s5, s6
    real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2))
    integer(I4), allocatable :: from(:)
    logical :: act_old(NB), act_new(NB)
    integer(I4) :: b
    f = band_field ( kind )
    call band_sets ( f, act_old, act_new )
    call Morph_LS_Grid_Init ( g, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, s1, active=act_old, x0=X0 )
    allocate( phi(NBN, NBN, size(g%blk)) )
    call Morph_LS_Grid_Scatter ( g, f, phi, s2 )
    call Morph_LS_Contour ( g, ex, phi, front, s3 )
    call Morph_AABB_Build ( tree, front, s4 )
    call Morph_LS_Fill_Gather ( g, ex, phi, gath, st )
    call Morph_LS_Grid_Update ( g, ex, act_new, from, s5 )
    call Morph_LS_Grid_Remap ( from, phi, s6 )
    which = from == 0
    if ( .not. ( s1%ok() .and. s2%ok() .and. s3%ok() .and. s4%ok() .and. s5%ok() .and. s6%ok() ) ) &
      call st%fail ( MORPH_ERR_INPUT, 'setup' )
  end subroutine band_setup


  subroutine band_case ( kind, name )
    integer(I4),      intent(in) :: kind
    character(len=*), intent(in) :: name
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t)         :: g
    type(morph_ls_front_t)        :: front
    type(morph_aabb_t)            :: tree
    type(morph_ls_fill_gather_t)  :: gath, og, gm
    type(morph_status_t)          :: st, sf
    real(R8), allocatable :: phi(:,:,:), phi0(:,:,:), p(:,:,:)
    real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2))
    logical,  allocatable :: which(:)
    logical  :: act_old(NB), act_new(NB), ok
    real(R8) :: v(NBN,NBN)
    integer(I4) :: ng, s, nfall, nfb, nsd, nfill, b, bmax, best

    f = band_field ( kind )
    call band_sets ( f, act_old, act_new )
    call band_setup ( kind, ex, g, phi, front, tree, gath, which, st )
    og = oracle_gather ( f, act_old, 3 )                ! the radius the module documents
    call check ( st%ok() .and. same_gather( gath, og, ng ) .and. ng > 0, name // ': the gather is the oracle''s, &
                 &node by node' )
    write(*,'(A,A,A,I0,A)') '   (', name, ': ', ng, ' nodes gathered)'

    ! the fill of the new blocks against the oracle
    phi0 = phi
    p = phi
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, p, nfall, sf )
    ok = sf%ok() .and. count(which) > 0 .and. nfall == 0
    nfb = 0
    nsd = 0
    nfill = 0
    do s = 1, size(g%blk)
      if ( which(s) ) then
        call oracle_slot ( g, front, og, s, v, nfb, nsd )
        ok = ok .and. same3( p(:,:,s:s), reshape(v, [NBN,NBN,1]) )
        nfill = nfill + NBN*NBN
      else
        ok = ok .and. same3( p(:,:,s:s), phi0(:,:,s:s) )
      endif
    enddo
    call check ( ok .and. nfb == 0, name // ': the new blocks filled with the oracle''s bits, the others untouched, &
                 &no fallback' )
    write(*,'(A,A,A,I0,A)') '   (', name, ': ', nfill, ' nodes filled)'

    ! the gather emptied: every node falls back to sd
    gm = gath
    gm%tab = 0
    p = phi
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gm, which, p, nfall, sf )
    ok = sf%ok() .and. nfall == nfill
    nfb = 0
    nsd = 0
    do s = 1, size(g%blk)
      if ( .not. which(s) ) cycle
      call oracle_slot ( g, front, gm, s, v, nfb, nsd )
      ok = ok .and. same3( p(:,:,s:s), reshape(v, [NBN,NBN,1]) )
    enddo
    call check ( ok .and. nfb == nfill .and. nsd == 0, name // ': the gather emptied, every node falls back to sd, &
                 &counted' )

    ! one block of the gather removed: the one with the most nodes gathered
    best = 0
    bmax = 0
    do b = 1, NB
      if ( gath%tab(b) == 0 ) cycle
      ng = count( abs(gath%v(:,:,gath%tab(b))) <= huge(1.0_R8) )
      if ( ng > best ) then
        best = ng
        bmax = b
      endif
    enddo
    gm = gath
    gm%tab(bmax) = 0
    p = phi
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gm, which, p, nfall, sf )
    ok = sf%ok()
    nfb = 0
    nsd = 0
    do s = 1, size(g%blk)
      if ( .not. which(s) ) cycle
      call oracle_slot ( g, front, gm, s, v, nfb, nsd )
      ok = ok .and. same3( p(:,:,s:s), reshape(v, [NBN,NBN,1]) )
    enddo
    call check ( ok .and. nfb > 0 .and. nfb < nfill .and. nfall == nfb .and. nsd == 0, name // ': a block of the &
                 &gather removed, the oracle''s values and count, the fallbacks at sd' )
    write(*,'(A,A,A,I0,A)') '   (', name, ': ', nfb, ' nodes fall back without that block)'
  end subroutine band_case


  !> The gather of one rank on the band of kind (6 or 7) without the block
  !> (6, 6): the zero level runs along that block's edge, and the cells with a
  !> corner in it are not cut (the contour would refuse this band). Against
  !> the oracle, node by node.
  subroutine gather_edge ( kind, name )
    integer(I4),      intent(in) :: kind
    character(len=*), intent(in) :: name
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t)         :: g
    type(morph_ls_fill_gather_t)  :: gath
    type(morph_status_t)          :: st, s1, s2
    real(R8), allocatable :: phi(:,:,:)
    real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2))
    logical     :: act(NB), act_new(NB)
    integer(I4) :: b, ng
    f = band_field ( kind )
    call band_sets ( f, act, act_new )
    act(6 + 5*NBLK(1)) = .false.
    call Morph_LS_Grid_Init ( g, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, s1, active=act, x0=X0 )
    allocate( phi(NBN, NBN, size(g%blk)) )
    call Morph_LS_Grid_Scatter ( g, f, phi, s2 )
    call Morph_LS_Fill_Gather ( g, ex, phi, gath, st )
    call check ( s1%ok() .and. s2%ok() .and. st%ok() .and. same_gather( gath, oracle_gather(f, act, 3), ng ) .and. &
                 ng > 0, name // ': the cells with a corner in an inactive block not cut, the oracle''s gather' )
  end subroutine gather_edge


  !> The gather of one rank on the band of kind 8: the cell (40, 40) at the
  !> corner of the blocks (5, 5), (6, 5), (5, 6) and (6, 6) is cut by its
  !> corner c alone, the first node of the block (6, 6), which the gather
  !> reads from the first nodes it collects (phi <= 0 at the cell's other
  !> three corners and at the block's second node (42, 42), > 0 at (41, 41));
  !> the node (37, 37) is within 3 nodes of no other cut cell. Against the
  !> oracle, node by node, (37, 37) gathered.
  subroutine gather_diagonal ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t)         :: g
    type(morph_ls_fill_gather_t)  :: gath
    type(morph_status_t)          :: st, s1, s2
    real(R8), allocatable :: phi(:,:,:)
    real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2)), v
    logical     :: act(NB), act_new(NB), pre
    integer(I4) :: b, ng
    f = band_field ( 8 )
    call band_sets ( f, act, act_new )
    pre = f(40,40) <= 0.0_R8 .and. f(41,40) <= 0.0_R8 .and. f(40,41) <= 0.0_R8 .and. f(41,41) > 0.0_R8 .and. &
          f(42,42) <= 0.0_R8 .and. all( act([ 5 + 4*NBLK(1), 6 + 4*NBLK(1), 5 + 5*NBLK(1), 6 + 5*NBLK(1) ]) )
    call Morph_LS_Grid_Init ( g, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, s1, active=act, x0=X0 )
    allocate( phi(NBN, NBN, size(g%blk)) )
    call Morph_LS_Grid_Scatter ( g, f, phi, s2 )
    call Morph_LS_Fill_Gather ( g, ex, phi, gath, st )
    call check ( pre .and. s1%ok() .and. s2%ok() .and. st%ok() .and. same_gather( gath, oracle_gather(f, act, 3), ng ) &
                 .and. gathered( gath, 37, 37, v ), 'a cell at the corner of four blocks cut by its corner across &
                 &the corner alone: the oracle''s gather, the node only it reaches gathered' )
  end subroutine gather_diagonal


  ! ---------------------------------------------------------------------------
  ! refusals
  ! ---------------------------------------------------------------------------

  logical function empty ( g )
    type(morph_ls_fill_gather_t), intent(in) :: g
    empty = .not. allocated(g%tab) .and. .not. allocated(g%v)
  end function empty


  subroutine refusals_gather ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t)        :: g, g0, g3
    type(morph_ls_fill_gather_t) :: gath
    type(morph_status_t)         :: st, s1, s2
    real(R8), allocatable :: phi(:,:,:), bad(:,:,:)
    real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2))
    logical  :: act_old(NB), act_new(NB), ok
    integer(I4) :: b

    f = band_field ( 1 )
    call band_sets ( f, act_old, act_new )
    call Morph_LS_Grid_Init ( g, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, s1, active=act_old, x0=X0 )
    allocate( phi(NBN, NBN, size(g%blk)) )
    call Morph_LS_Grid_Scatter ( g, f, phi, s2 )

    call Morph_LS_Grid_Init ( g0, 2, [3,3], H, [ (0, b = 1, 9) ], ex, st )
    ok = s1%ok() .and. s2%ok() .and. .not. st%ok()
    call Morph_LS_Fill_Gather ( g0, ex, phi, gath, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. index(st%message, 'not initialised') > 0 .and. &
                 empty( gath ), 'the gather on a grid whose Init was refused: refused (shape), empty' )

    allocate( bad(NBN, NBN, size(g%blk)-1) )
    bad = 1.0_R8
    call Morph_LS_Fill_Gather ( g, ex, bad, gath, st )
    ok = st%code == MORPH_ERR_SHAPE .and. index(st%message, 'phi is 8 x 8 x') > 0 .and. empty( gath )
    deallocate( bad )
    allocate( bad(NBN-1, NBN, size(g%blk)) )
    bad = 1.0_R8
    call Morph_LS_Fill_Gather ( g, ex, bad, gath, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. empty( gath )
    deallocate( bad )
    allocate( bad(NBN, NBN-1, size(g%blk)) )
    bad = 1.0_R8
    call Morph_LS_Fill_Gather ( g, ex, bad, gath, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. empty( gath ), &
                 'the gather of a phi of one slot too few, or one node too few along x or y: refused (shape), empty' )

    call Morph_LS_Grid_Init ( g3, 3, [1,2], H, [ 0, 0 ], ex, st )
    deallocate( bad )
    allocate( bad(3, 3, 2) )
    bad = 1.0_R8
    bad(2,2,1) = -1.0_R8
    call Morph_LS_Fill_Gather ( g3, ex, bad, gath, st )
    ok = st%code == MORPH_ERR_SHAPE .and. index(st%message, 'a grid of 3 x 6 nodes') > 0 .and. empty( gath )
    call Morph_LS_Grid_Init ( g3, 3, [2,1], H, [ 0, 0 ], ex, st )
    call Morph_LS_Fill_Gather ( g3, ex, bad, gath, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. index(st%message, 'a grid of 6 x 3 nodes') > 0 .and. &
                 empty( gath ), 'the gather on a grid of 3 nodes along x or along y: refused (shape), empty' )

    g%nranks = 2
    call Morph_LS_Fill_Gather ( g, ex, phi, gath, st )
    ok = st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'the exchange is rank 0 of 1') > 0 .and. empty( gath )
    g%nranks = 1
    g%me = 1
    call Morph_LS_Fill_Gather ( g, ex, phi, gath, st )
    g%me = 0
    call check ( ok .and. st%code == MORPH_ERR_EXCHANGE .and. empty( gath ), &
                 'the gather with an exchange of another number of ranks or another rank: refused, empty' )

    bad = phi
    bad(3,4,2) = QNAN
    call Morph_LS_Fill_Gather ( g, ex, bad, gath, st )
    ok = st%code == MORPH_ERR_INPUT .and. index(st%message, 'not finite') > 0 .and. empty( gath )
    bad = phi
    bad(8,8,size(g%blk)) = -PINF
    call Morph_LS_Fill_Gather ( g, ex, bad, gath, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. empty( gath ), &
                 'the gather of a NaN or an infinity on an active block: refused (input), empty' )
  end subroutine refusals_gather


  subroutine refusals_fill ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t)        :: g, g0
    type(morph_ls_front_t)       :: front, fe, f2
    type(morph_aabb_t)           :: tree, t0, te, tother
    type(morph_ls_fill_gather_t) :: gath, gw, gnone
    type(morph_status_t)         :: st, s0
    real(R8), allocatable :: phi(:,:,:), p(:,:,:), bad(:,:,:)
    logical,  allocatable :: which(:)
    integer(I4) :: nfall, b
    logical     :: ok
    real(R8)    :: xs(2,3)
    integer(I4) :: sg(2,2)

    call band_setup ( 1, ex, g, phi, front, tree, gath, which, s0 )
    allocate( p(NBN, NBN, size(g%blk)) )

    call Morph_LS_Grid_Init ( g0, 2, [3,3], H, [ (0, b = 1, 9) ], ex, st )
    ok = s0%ok() .and. .not. st%ok()
    p = SENT
    nfall = -1
    call Morph_LS_Fill_Blocks ( g0, ex, front, tree, gath, which, p, nfall, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. index(st%message, 'not initialised') > 0 .and. &
                 all( p == SENT ) .and. nfall == 0, 'the fill on a grid whose Init was refused: refused (shape), &
                 &phi untouched' )

    allocate( bad(NBN, NBN, size(g%blk)+1) )
    bad = SENT
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, bad, nfall, st )
    ok = st%code == MORPH_ERR_SHAPE .and. index(st%message, 'phi is 8 x 8 x') > 0 .and. all( bad == SENT )
    deallocate( bad )
    allocate( bad(NBN, NBN+1, size(g%blk)) )
    bad = SENT
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, bad, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. all( bad == SENT )
    deallocate( bad )
    allocate( bad(NBN+1, NBN, size(g%blk)) )
    bad = SENT
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, bad, nfall, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. all( bad == SENT ), 'the fill of a phi of one slot too &
                 &many, or one node too many along y or x: refused (shape), phi untouched' )

    p = SENT
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, [ which, .true. ], p, nfall, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. index(st%message, 'flags for') > 0 .and. all( p == SENT ), &
                 'the fill with one flag too many: refused (shape), phi untouched' )

    g%nranks = 2
    p = SENT
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, p, nfall, st )
    ok = st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'the exchange is rank 0 of 1') > 0 .and. &
         all( p == SENT )
    g%nranks = 1
    g%me = 1
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, p, nfall, st )
    g%me = 0
    call check ( ok .and. st%code == MORPH_ERR_EXCHANGE .and. all( p == SENT ), 'the fill with an exchange of &
                 &another number of ranks or another rank: refused, phi untouched' )

    p = SENT
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gnone, which, p, nfall, st )
    call check ( st%code == MORPH_ERR_INPUT .and. index(st%message, 'not made') > 0 .and. all( p == SENT ), &
                 'the fill from a gather not made: refused (input), phi untouched' )

    ok = .true.
    gw = gath
    gw%nbn = NBN + 1
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gw, which, p, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'another grid') > 0 .and. all( p == SENT )
    gw = gath
    gw%nblk(1) = NBLK(1) + 1
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gw, which, p, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'another grid') > 0 .and. all( p == SENT )
    gw = gath
    gw%nblk(2) = NBLK(2) - 1
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gw, which, p, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'another grid') > 0 .and. all( p == SENT )
    gw = gath
    gw%h = 2.0_R8*H
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gw, which, p, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'another grid') > 0 .and. all( p == SENT )
    gw = gath
    gw%x0(1) = X0(1) + H
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gw, which, p, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'another grid') > 0 .and. all( p == SENT )
    gw = gath
    gw%x0(2) = X0(2) - H
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gw, which, p, nfall, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'another grid') > 0 .and. &
                 all( p == SENT ), 'the fill from a gather of a grid of another block size, number of blocks along x &
                 &or y, spacing, first x or first y: refused (input), phi untouched' )

    call Morph_AABB_Build ( te, fe, st )                ! the tree of the empty front: no later refusal
    ok = st%ok()
    call Morph_LS_Fill_Blocks ( g, ex, fe, te, gath, which, p, nfall, st )
    call check ( ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'front is empty') > 0 .and. &
                 all( p == SENT ), 'the fill from an empty front (and its tree): refused (input), phi untouched' )

    call Morph_LS_Fill_Blocks ( g, ex, front, t0, gath, which, p, nfall, st )
    call check ( st%code == MORPH_ERR_INPUT .and. index(st%message, 'not built') > 0 .and. all( p == SENT ), &
                 'the fill with a tree not built: refused (input), phi untouched' )

    xs = reshape( [ 0.0_R8, 0.0_R8,  0.5_R8, 0.0_R8,  0.5_R8, 0.5_R8 ], [2,3] )
    sg = reshape( [ 1, 2,  2, 3 ], [2,2] )
    call Morph_LS_Front_Init ( xs, sg, f2, st )
    call Morph_AABB_Build ( tother, f2, st )
    call Morph_LS_Fill_Blocks ( g, ex, front, tother, gath, which, p, nfall, st )
    call check ( st%code == MORPH_ERR_INPUT .and. index(st%message, 'a tree of 2 segments') > 0 .and. &
                 all( p == SENT ), 'the fill with a tree of another front''s size: refused (input), phi untouched' )
  end subroutine refusals_fill


  !> One rank, the circle inside the grid: the calls of the gather and of the
  !> fill counted, then each made to fail in turn; one past the last of each
  !> kind succeeds with the same results.
  subroutine failing_exchange ()
    type(failing_exchange_t)     :: ex
    type(morph_ls_grid_t)        :: g, gold
    type(morph_ls_front_t)       :: front
    type(morph_aabb_t)           :: tree
    type(morph_ls_fill_gather_t) :: gath, ref
    type(morph_status_t)         :: st
    real(R8), allocatable :: phi(:,:,:), p(:,:,:), pref(:,:,:)
    real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2))
    logical,  allocatable :: which(:)
    logical     :: act_old(NB), act_new(NB), ok
    integer(I4) :: b, k, calls(2), nfall, nref, ng

    ! the gather
    f = band_field ( 1 )
    call band_sets ( f, act_old, act_new )
    call Morph_LS_Grid_Init ( gold, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=act_old, x0=X0 )
    allocate( phi(NBN, NBN, size(gold%blk)) )
    call Morph_LS_Grid_Scatter ( gold, f, phi, st )
    ex%calls = 0
    ex%fail  = 0
    call Morph_LS_Fill_Gather ( gold, ex, phi, ref, st )
    calls = ex%calls
    ok = st%ok() .and. all( calls == [6, 1] )
    do k = 1, calls(1)
      ex%calls = 0
      ex%fail  = [ k, 0 ]
      call Morph_LS_Fill_Gather ( gold, ex, phi, gath, st )
      if ( .not. ( st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'allgather') > 0 .and. empty( gath ) ) ) &
        ok = .false.
    enddo
    do k = 1, calls(2)
      ex%calls = 0
      ex%fail  = [ 0, k ]
      call Morph_LS_Fill_Gather ( gold, ex, phi, gath, st )
      if ( .not. ( st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'swap') > 0 .and. empty( gath ) ) ) &
        ok = .false.
    enddo
    ex%calls = 0
    ex%fail  = calls + 1
    call Morph_LS_Fill_Gather ( gold, ex, phi, gath, st )
    call check ( ok .and. st%ok() .and. same_gather( gath, ref, ng ), 'the gather with an exchange that fails at &
                 &each of its 6 allgathers and 1 swap: the status, the gather empty; one call past the last: the &
                 &same gather' )

    ! the fill, from the gather emptied: every node falls back, so a count that
    ! the failed exchange did not make shows
    ex%fail = 0
    call band_setup ( 1, ex, g, phi, front, tree, gath, which, st )
    gath%tab = 0
    pref = phi
    ex%calls = 0
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, pref, nref, st )
    calls = ex%calls
    ok = st%ok() .and. all( calls == [2, 0] ) .and. nref > 0
    p = phi
    p = SENT
    ex%calls = 0
    ex%fail  = [ 1, 0 ]
    nfall = -1
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, p, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_EXCHANGE .and. all( p == SENT ) .and. nfall == 0
    p = phi
    ex%calls = 0
    ex%fail  = [ 2, 0 ]
    nfall = -1
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, p, nfall, st )
    ok = ok .and. st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'allgather') > 0 .and. nfall == 0 .and. &
         same3( p, pref )
    p = phi
    ex%calls = 0
    ex%fail  = calls + 1
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, p, nfall, st )
    call check ( ok .and. st%ok() .and. same3( p, pref ) .and. nfall == nref, 'the fill with an exchange that &
                 &fails at each of its 2 allgathers: the status, the count 0, phi untouched before the work; one &
                 &call past the last: the same fill' )
  end subroutine failing_exchange


  ! ---------------------------------------------------------------------------
  ! simulated ranks
  ! ---------------------------------------------------------------------------

  !> Block b on rank mod(m*b, n).
  function owners ( n, m ) result ( own )
    integer(I4), intent(in) :: n, m
    integer(I4) :: own(NB), b
    do b = 1, NB
      own(b) = mod(m*b, n)
    enddo
  end function owners


  !> Four ranks, the blocks of every 2 x 2 on all four.
  function owners_four () result ( own )
    integer(I4) :: own(NB), b
    do b = 1, NB
      own(b) = mod(mod(b-1, NBLK(1)), 2) + 2*mod((b-1)/NBLK(1), 2)
    enddo
  end function owners_four


  !> n ranks, rank n-1 owning only blocks inactive before and after the update.
  function owners_idle ( n, kind ) result ( own )
    integer(I4), intent(in) :: n, kind
    integer(I4) :: own(NB), b
    logical :: act_old(NB), act_new(NB)
    call band_sets ( band_field(kind), act_old, act_new )
    do b = 1, NB
      own(b) = n-1
      if ( act_new(b) ) own(b) = mod(b, n-1)
    enddo
  end function owners_idle


  subroutine ranks ()
    call ranks_case ( 2, 1, owners(2, 1), '2 ranks, a circle inside the grid', .false., .false. )
    call ranks_case ( 3, 2, owners(3, 2), '3 ranks, a circle across the low-x edge', .false., .false. )
    call ranks_case ( 4, 1, owners_four(), '4 ranks, every 2 x 2 blocks on all four, a circle inside the grid', &
                      .false., .false. )
    call ranks_case ( 4, 3, owners(4, 3), '4 ranks, a circle across the high-y edge', .false., .false. )
    call ranks_case ( 3, 1, owners_idle(3, 1), '3 ranks, rank 2 without active blocks', .false., .false. )
    call ranks_case ( 3, 1, owners(3, 2), '3 ranks, the gather emptied on every rank (every node falls back)', &
                      .true., .false. )
    call ranks_case ( 4, 8, owners_four(), '4 ranks, every 2 x 2 blocks on all four, a cell at the corner of four &
                      &blocks cut by its corner across the corner alone (some nodes fall back)', .false., .true. )
  end subroutine ranks


  !> n ranks against one: the gather node by node, each filled block's bits,
  !> the count; empty: the gather emptied after it is made, on every rank
  !> (every node falls back); some: some nodes of one rank fall back, not all
  !> (else none).
  subroutine ranks_case ( n, kind, owner, name, empty, some )
    integer(I4),      intent(in) :: n, kind, owner(NB)
    character(len=*), intent(in) :: name
    logical,          intent(in) :: empty, some
    type(morph_sim_world_t), target :: world
    type(morph_exchange_serial_t) :: ex1
    type(morph_ls_grid_t)         :: g1
    type(morph_ls_front_t)        :: front1
    type(morph_aabb_t)            :: tree1
    type(morph_ls_fill_gather_t)  :: gath1, full1
    type(morph_status_t)          :: st1, st
    real(R8), allocatable :: phi1(:,:,:)
    logical,  allocatable :: which1(:)
    integer(I4) :: nfall1, nfills(0:n-1)
    logical     :: oks(0:n-1), ok

    call band_setup ( kind, ex1, g1, phi1, front1, tree1, gath1, which1, st1 )
    full1 = gath1
    if ( empty ) gath1%tab = 0
    call Morph_LS_Fill_Blocks ( g1, ex1, front1, tree1, gath1, which1, phi1, nfall1, st1 )
    call world%init ( n, st )
    oks = .false.
    nfills = -1
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t)   :: ex
      type(morph_ls_grid_t)        :: g, gold
      type(morph_ls_front_t)       :: front
      type(morph_aabb_t)           :: tree
      type(morph_ls_fill_gather_t) :: gath
      type(morph_status_t)         :: s1, s2, s3, s4, s5, s6, s7, s8
      real(R8), allocatable :: phi(:,:,:)
      real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2))
      integer(I4), allocatable :: from(:)
      logical  :: act_old(NB), act_new(NB), ok
      integer(I4) :: tt, k, nfall, ng
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      f = band_field ( kind )
      call band_sets ( f, act_old, act_new )
      call Morph_LS_Grid_Init ( gold, NBN, NBLK, H, owner, ex, s1, active=act_old, x0=X0 )
      allocate( phi(NBN, NBN, size(gold%blk)) )
      call Morph_LS_Grid_Scatter ( gold, f, phi, s2 )
      call Morph_LS_Contour ( gold, ex, phi, front, s3 )
      call Morph_AABB_Build ( tree, front, s4 )
      call Morph_LS_Fill_Gather ( gold, ex, phi, gath, s5 )
      ok = same_gather( gath, full1, ng )                ! before it is emptied
      if ( empty ) gath%tab = 0
      g = gold
      call Morph_LS_Grid_Update ( g, ex, act_new, from, s6 )
      call Morph_LS_Grid_Remap ( from, phi, s8 )
      call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, from == 0, phi, nfall, s7 )
      ok = ok .and. s1%ok() .and. s2%ok() .and. s3%ok() .and. s4%ok() .and. s5%ok() .and. s6%ok() .and. &
           s7%ok() .and. s8%ok() .and. nfall == nfall1
      do k = 1, size(g%blk)
        ok = ok .and. same3( phi(:,:,k:k), phi1(:,:,g1%slot(g%blk(k)):g1%slot(g%blk(k))) )
      enddo
      oks(tt) = ok
      nfills(tt) = count( from == 0 )
    end block
    !$omp end parallel
    ok = nfall1 == 0
    if ( some ) ok = nfall1 > 0 .and. nfall1 < count(which1)*NBN*NBN
    if ( empty ) ok = nfall1 == count(which1)*NBN*NBN .and. nfall1 > 0
    call check ( st%ok() .and. st1%ok() .and. ok .and. all( oks ) .and. sum(nfills) == count(which1), &
                 name // ': the gather of one rank on every rank, each rank''s blocks with the bits of one rank, &
                 &the same count' )
  end subroutine ranks_case


  !> 2 simulated ranks: rank 1 gives a NaN to the gather; rank 0 gives the
  !> fill one flag too few.
  subroutine refusals_ranks ()
    type(morph_sim_world_t), target :: world
    type(morph_status_t) :: st
    integer(I4) :: codes(0:1,2)
    logical     :: msgs(0:1,2), keep(0:1,2)

    codes = -1
    msgs  = .false.
    keep  = .false.
    call world%init ( 2, st )
    !$omp parallel num_threads(2)
    block
      type(morph_exchange_sim_t)   :: ex
      type(morph_ls_grid_t)        :: g, gold
      type(morph_ls_front_t)       :: front
      type(morph_aabb_t)           :: tree
      type(morph_ls_fill_gather_t) :: gath, gbad
      type(morph_status_t)         :: s
      real(R8), allocatable :: phi(:,:,:), bad(:,:,:)
      real(R8) :: f(NBN*NBLK(1), NBN*NBLK(2))
      integer(I4), allocatable :: from(:)
      logical,  allocatable :: which(:)
      logical  :: act_old(NB), act_new(NB)
      integer(I4) :: tt, nfall
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      f = band_field ( 1 )
      call band_sets ( f, act_old, act_new )
      call Morph_LS_Grid_Init ( gold, NBN, NBLK, H, owners(2, 1), ex, s, active=act_old, x0=X0 )
      allocate( phi(NBN, NBN, size(gold%blk)) )
      call Morph_LS_Grid_Scatter ( gold, f, phi, s )
      call Morph_LS_Contour ( gold, ex, phi, front, s )
      call Morph_AABB_Build ( tree, front, s )
      bad = phi
      if ( tt == 1 ) bad(2,2,1) = QNAN
      call Morph_LS_Fill_Gather ( gold, ex, bad, gbad, s )
      codes(tt,1) = s%code
      keep(tt,1)  = empty( gbad )
      if ( tt == 1 ) then
        msgs(tt,1) = index(s%message, 'not finite') > 0
      else
        msgs(tt,1) = index(s%message, 'refused on rank 1') > 0
      endif
      call Morph_LS_Fill_Gather ( gold, ex, phi, gath, s )
      g = gold
      call Morph_LS_Grid_Update ( g, ex, act_new, from, s )
      call Morph_LS_Grid_Remap ( from, phi, s )
      which = from == 0
      if ( tt == 0 ) which = which(2:)
      phi = SENT
      call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, which, phi, nfall, s )
      codes(tt,2) = s%code
      keep(tt,2)  = all( phi == SENT ) .and. nfall == 0
      if ( tt == 0 ) then
        msgs(tt,2) = index(s%message, 'flags for') > 0
      else
        msgs(tt,2) = index(s%message, 'refused on rank 0') > 0
      endif
    end block
    !$omp end parallel
    call check ( st%ok() .and. all( codes(:,1) == MORPH_ERR_INPUT ) .and. all( msgs(:,1) ) .and. all( keep(:,1) ), &
                 'the gather, 2 ranks, rank 1 gives a NaN: both refuse (its message there, its code here), empty' )
    call check ( all( codes(:,2) == MORPH_ERR_SHAPE ) .and. all( msgs(:,2) ) .and. all( keep(:,2) ), &
                 'the fill, 2 ranks, rank 0 gives one flag too few: both refuse, phi untouched' )
  end subroutine refusals_ranks

end program test_morph_ls_fill

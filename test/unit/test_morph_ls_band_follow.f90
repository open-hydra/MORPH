!> Unit test of the band that follows the front (Morph_LS_Band). The grid:
!> 80 x 72 nodes in blocks of 8 x 8, h = 1/32, x0 = (-1.25, -0.625), so that
!> every node coordinate is exact.
!>   * The decision of a block (Morph_LS_Band_Block) against the brute force,
!>     the least distance of its 64 nodes by Morph_LS_Nearest_Brute, block by
!>     block, on the front of the whole grid: a circle inside the grid,
!>     circles across the low-x edge, the low corner and the high corner (the
!>     corner block wanted), a zero level at 45 degrees (the bound below tight
!>     at the node across the diagonal); thresholds 0, 1.5h, 4h, 6.5h, 12.5h
!>     and 24.5h and, per block, its least distance (wanted, every node
!>     measured) and the number just below it (not wanted, every node
!>     measured); a block whose least distance is beyond thr + 2r settled by
!>     the bound below, within thr - 2r by the bound above (r the half
!>     diagonal), both met; an empty front: no block wanted, none measured.
!>   * Morph_LS_Band_Follow against an oracle made of the public kernels
!>     (Morph_LS_Contour, Morph_AABB_Build, the brute force with m_off for an
!>     active block and m_on for the others, Morph_LS_Fill_Gather,
!>     Morph_LS_Grid_Update, Morph_LS_Grid_Remap, Morph_LS_Fill_Blocks), on
!>     the four circles, the band before the blocks within 3.5h and every
!>     third block beyond 14.5h, m_on 6.5h, m_off 14.5h: the same set, from,
!>     count and bits, no NaN, blocks switched on and off; a second call with
!>     nothing to change: the same set, phi untouched, from the identity.
!>   * The hysteresis on a zero level along a row of nodes, m_on 12h and
!>     m_off 20h, the rows of blocks 0 to 29h from it (exact): an inactive
!>     block within m_on switched on (at m_on included), beyond it left off;
!>     an active block within m_off kept (at m_off included), beyond it
!>     switched off: the set written by hand and the oracle's; the new blocks
!>     hold the exact distance.
!>   * A growing circle (V = -1, dt = 0.3h): the band at the start is what
!>     Follow keeps of every block (m_off = m_on), then 60 steps of
!>     Morph_LS_HJ_Step each followed by Morph_LS_Band_Follow (m_on 6.5h,
!>     m_off 14.5h): at every step the oracle's set, from, count and bits, no
!>     NaN; blocks switched on and off.
!>   * The refusals, each with an input that no later refusal rejects, and
!>     its message: grid and phi untouched, from the identity (no slot for a
!>     grid not initialised), the count 0.
!>   * An exchange that fails at each call: before the new set, everything
!>     untouched; in the fill, the new set and from, the new blocks a NaN
!>     (its first call) or filled with the count 0 (its second); one call past
!>     the last of each kind: the same result.
!>   * 2 to 4 simulated ranks, a rank without active blocks among them: each
!>     rank's blocks with the bits of one rank, the same set and count, the
!>     new blocks of all the ranks those of one; the growing circle on 2 and 4
!>     ranks; a refusal on one rank taken by all; grids of different sizes.
!> Built without OpenMP, the simulated ranks are skipped, and the output says
!> so. The output must be the same at 1 and 8 threads.
module test_band_follow_failing_exchange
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

end module test_band_follow_failing_exchange


program test_morph_ls_band_follow
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  !$ use omp_lib, only: omp_get_thread_num
  use Morph_Types_m
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Grid
  use Morph_LS_Distance
  use Morph_AABB
  use Morph_LS_Fill
  use Morph_LS_Band
  use test_band_follow_failing_exchange

  implicit none

  real(R8),    parameter :: QNAN = transfer( 9221120237041090560_I8, 0.0_R8 )
  real(R8),    parameter :: PINF = transfer( 9218868437227405312_I8, 0.0_R8 )
  real(R8),    parameter :: SENT = 7.0_R8                     ! what a refusal must leave untouched
  integer(I4), parameter :: NBN = 8, NBLK(2) = [ 10, 9 ], NB = 90, NX = 80, NY = 72
  real(R8),    parameter :: H = 1.0_R8/32.0_R8, X0(2) = [ -1.25_R8, -0.625_R8 ]
  ! the thresholds of the band cases and of the growing circle; those of the hysteresis
  real(R8),    parameter :: MON = 6.5_R8*H, MOFF = 14.5_R8*H, HON = 12.0_R8*H, HOFF = 20.0_R8*H
  integer(I4), parameter :: NSTEP = 60

  integer(I4) :: nfail
  logical     :: omp

  nfail = 0
  omp = .false.
  !$ omp = .true.
  write(*,'(A)') '== Morph level-set band that follows the front =='

  call decisions ()
  call follow_case ( 1, 'a circle inside the grid' )
  call follow_case ( 2, 'a circle across the low-x edge' )
  call follow_case ( 3, 'a circle across the low corner' )
  call follow_case ( 4, 'a circle across the high corner' )
  call hysteresis ()
  call growing ()
  call refusals ()
  call refusals_late ()
  call failing_exchange ()
  if ( omp ) then
    call ranks ()
    call refusals_ranks ()
  else
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  endif

  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' BAND FOLLOW CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all band follow checks PASS'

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


  logical function same3 ( a, b )
    real(R8), intent(in) :: a(:,:,:), b(:,:,:)
    same3 = size(a,1) == size(b,1) .and. size(a,2) == size(b,2) .and. size(a,3) == size(b,3)
    if ( same3 ) same3 = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same3


  logical function same_int ( a, b )
    integer(I4), intent(in) :: a(:), b(:)
    same_int = size(a) == size(b)
    if ( same_int ) same_int = all( a == b )
  end function same_int


  !> from(s) = s for the n slots of a grid.
  logical function identity ( from, n )
    integer(I4), intent(in) :: from(:), n
    integer(I4) :: s
    identity = size(from) == n
    if ( identity ) identity = all( from == [ (s, s = 1, n) ] )
  end function identity


  !> The same active set and slots.
  logical function untouched ( g, gold )
    type(morph_ls_grid_t), intent(in) :: g, gold
    untouched = all( g%active .eqv. gold%active ) .and. size(g%blk) == size(gold%blk)
    if ( untouched ) untouched = all( g%blk == gold%blk )
  end function untouched


  !> The field of a case on the whole grid: phi > 0 inside the circles, above
  !> the row (kind 6) and beyond the line at 45 degrees (kind 5); kind 7 the
  !> circle that grows, kind 8 no zero level.
  function field ( kind ) result ( f )
    integer(I4), intent(in) :: kind
    real(R8) :: f(NX, NY), cx, cy, r, x, y
    integer(I4) :: i, j
    cx = 0.0_R8;  cy = 0.5_R8;  r = 0.35_R8
    select case ( kind )
    case ( 2 )
      cx = X0(1) + 2.5_R8*H;  cy = 0.4375_R8;  r = 0.4_R8
    case ( 3 )
      cx = X0(1) + 3.5_R8*H;  cy = X0(2) + 2.5_R8*H;  r = 0.3_R8
    case ( 4 )
      cx = X0(1) + 76.5_R8*H;  cy = X0(2) + 69.5_R8*H;  r = 0.3_R8
    case ( 7 )
      r = 0.25_R8
    end select
    do j = 1, NY
      do i = 1, NX
        x = X0(1) + real(i-1, R8)*H
        y = X0(2) + real(j-1, R8)*H
        f(i,j) = r - sqrt((x - cx)*(x - cx) + (y - cy)*(y - cy))
        if ( kind == 5 ) f(i,j) = real(i + j - 72, R8)*H        ! zero along i + j = 72
        if ( kind == 6 ) f(i,j) = real(j - 37, R8)*H            ! zero along the row of nodes j = 37
        if ( kind == 8 ) f(i,j) = 1.0_R8
      enddo
    enddo
  end function field


  !> The least distance of the nodes of block b from the front, node by node.
  real(R8) function brute ( front, b ) result ( d )
    type(morph_ls_front_t), intent(in) :: front
    integer(I4),            intent(in) :: b
    integer(I4) :: i, j, i0, j0, s
    real(R8)    :: t, px, py, d2, m
    i0 = mod(b-1, NBLK(1))*NBN
    j0 = ((b-1)/NBLK(1))*NBN
    m  = huge(1.0_R8)
    do j = 1, NBN
      do i = 1, NBN
        call Morph_LS_Nearest_Brute ( front, X0(1) + real(i0+i-1, R8)*H, X0(2) + real(j0+j-1, R8)*H, &
                                      s, t, px, py, d2 )
        m = min( m, d2 )
      enddo
    enddo
    d = sqrt(m)
  end function brute


  !> The front of a case on the whole grid, every block active, and its tree.
  subroutine whole ( kind, g, front, tree, st )
    integer(I4),            intent(in)  :: kind
    type(morph_ls_grid_t),  intent(out) :: g
    type(morph_ls_front_t), intent(out) :: front
    type(morph_aabb_t),     intent(out) :: tree
    type(morph_status_t),   intent(out) :: st
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t) :: s1, s2, s3
    real(R8), allocatable :: phi(:,:,:)
    integer(I4) :: b
    call Morph_LS_Grid_Init ( g, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, s1, x0=X0 )
    allocate( phi(NBN, NBN, NB) )
    call Morph_LS_Grid_Scatter ( g, field(kind), phi, s2 )
    call Morph_LS_Contour ( g, ex, phi, front, s3 )
    call Morph_AABB_Build ( tree, front, st )
    if ( .not. ( s1%ok() .and. s2%ok() .and. s3%ok() .and. front%ns > 0 ) ) call st%fail ( MORPH_ERR_INPUT, 'setup' )
  end subroutine whole


  !> A grid of the case on the active set act, the blocks on the ranks of
  !> owner, phi scattered from the case's field.
  subroutine setup ( kind, act, owner, ex, g, phi, st )
    integer(I4),             intent(in)    :: kind, owner(NB)
    logical,                 intent(in)    :: act(NB)
    class(morph_exchange_t), intent(inout) :: ex
    type(morph_ls_grid_t),   intent(out)   :: g
    real(R8), allocatable,   intent(out)   :: phi(:,:,:)
    type(morph_status_t),    intent(out)   :: st
    type(morph_status_t) :: s1
    call Morph_LS_Grid_Init ( g, NBN, NBLK, H, owner, ex, s1, active=act, x0=X0 )
    allocate( phi(NBN, NBN, size(g%blk)) )
    call Morph_LS_Grid_Scatter ( g, field(kind), phi, st )
    if ( .not. s1%ok() ) call st%fail ( MORPH_ERR_INPUT, 'setup' )
  end subroutine setup


  !> The band before an update: the blocks within 3.5h of the front of the
  !> whole grid, and every third block beyond m_off.
  function band_before ( kind ) result ( act )
    integer(I4), intent(in) :: kind
    logical :: act(NB)
    type(morph_ls_grid_t)  :: g
    type(morph_ls_front_t) :: front
    type(morph_aabb_t)     :: tree
    type(morph_status_t)   :: st
    real(R8)    :: d
    integer(I4) :: b
    call whole ( kind, g, front, tree, st )
    do b = 1, NB
      d = brute( front, b )
      act(b) = d <= 3.5_R8*H .or. ( d > MOFF .and. mod(b, 3) == 0 )
    enddo
  end function band_before


  !> The band before the hysteresis: the rows of blocks (from 0) 0, 3 and 6
  !> inactive (29h, 5h and 12h from the zero level), 1, 4, 5 and 8 active
  !> (21h, 0, 4h, 28h), 2 and 7 (13h, 20h) active at even columns; expect the
  !> set after it.
  subroutine band_hysteresis ( act, expect )
    logical, intent(out) :: act(NB), expect(NB)
    integer(I4) :: b, ib, jb
    do b = 1, NB
      ib = mod(b-1, NBLK(1))
      jb = (b-1)/NBLK(1)
      select case ( jb )
      case ( 0, 3, 6 )
        act(b) = .false.
      case ( 1, 4, 5, 8 )
        act(b) = .true.
      case default
        act(b) = mod(ib, 2) == 0
      end select
      expect(b) = ( jb >= 3 .and. jb <= 6 ) .or. ( ( jb == 2 .or. jb == 7 ) .and. mod(ib, 2) == 0 )
    enddo
  end subroutine band_hysteresis


  !> The oracle of Morph_LS_Band_Follow: the public kernels, the decision of
  !> this rank's blocks by the brute force.
  subroutine oracle ( g, ex, phi, m_on, m_off, from, nfall, st )
    type(morph_ls_grid_t),    intent(inout) :: g
    class(morph_exchange_t),  intent(inout) :: ex
    real(R8), allocatable,    intent(inout) :: phi(:,:,:)
    real(R8),                 intent(in)    :: m_on, m_off
    integer(I4), allocatable, intent(out)   :: from(:)
    integer(I4),              intent(out)   :: nfall
    type(morph_status_t),     intent(out)   :: st
    type(morph_ls_front_t)       :: front
    type(morph_aabb_t)           :: tree
    type(morph_ls_fill_gather_t) :: gath
    type(morph_status_t) :: s1, s2, s3, s4, s5
    logical     :: want(NB)
    integer(I4) :: b
    call Morph_LS_Contour ( g, ex, phi, front, s1 )
    call Morph_AABB_Build ( tree, front, s2 )
    want = .false.
    do b = 1, NB
      if ( g%owner(b) /= g%me ) cycle
      if ( g%active(b) ) then
        want(b) = brute( front, b ) <= m_off
      else
        want(b) = brute( front, b ) <= m_on
      endif
    enddo
    call Morph_LS_Fill_Gather ( g, ex, phi, gath, s3 )
    call Morph_LS_Grid_Update ( g, ex, want, from, s4 )
    call Morph_LS_Grid_Remap ( from, phi, s5 )
    call Morph_LS_Fill_Blocks ( g, ex, front, tree, gath, from == 0, phi, nfall, st )
    if ( .not. ( s1%ok() .and. s2%ok() .and. s3%ok() .and. s4%ok() .and. s5%ok() .and. front%ns > 0 ) ) &
      call st%fail ( MORPH_ERR_INPUT, 'oracle' )
  end subroutine oracle


  ! ---------------------------------------------------------------------------
  ! the decision of a block
  ! ---------------------------------------------------------------------------

  subroutine decisions ()
    character(len=32), parameter :: NAMES(5) = [ character(len=32) :: 'a circle inside the grid', &
                                    'a circle across the low-x edge', 'a circle across the low corner', &
                                    'a circle across the high corner', 'a zero level at 45 degrees' ]
    real(R8), parameter :: THR(6) = [ 0.0_R8, 1.5_R8*H, 4.0_R8*H, 6.5_R8*H, 12.5_R8*H, 24.5_R8*H ]
    type(morph_ls_grid_t)  :: g
    type(morph_ls_front_t) :: front, empty
    type(morph_aabb_t)     :: tree, etree
    type(morph_status_t)   :: st, s1, s2
    real(R8), allocatable  :: p(:,:), q(:,:)
    real(R8)    :: d, t, r, slack
    integer(I4) :: kind, b, k, nbad, nlow, nhigh, nex
    logical     :: wanted, exact, corner, ok
    character(len=200) :: what

    r     = ((0.5_R8*sqrt(2.0_R8))*real(NBN-1, R8))*H
    slack = 1.0e-9_R8*H
    do kind = 1, 5
      call whole ( kind, g, front, tree, st )
      nbad  = 0
      nlow  = 0
      nhigh = 0
      nex   = 0
      do b = 1, NB
        d = brute( front, b )
        do k = 1, size(THR) + 2
          if ( k <= size(THR) ) then
            t = THR(k)
          else if ( k == size(THR) + 1 ) then
            t = d                                     ! at the threshold: wanted
          else
            t = nearest( d, -1.0_R8 )                 ! just below it: not wanted
          endif
          call Morph_LS_Band_Block ( g, front, tree, b, t, wanted, exact )
          if ( wanted .neqv. ( d <= t ) ) nbad = nbad + 1
          if ( k > size(THR) .and. .not. exact ) nbad = nbad + 1
          if ( d - 2.0_R8*r > t + 2.0_R8*slack ) then          ! the bound below settles it
            if ( exact ) nbad = nbad + 1
            nlow = nlow + 1
          else if ( d + 2.0_R8*r < t - 2.0_R8*slack ) then     ! the bound above settles it
            if ( exact ) nbad = nbad + 1
            nhigh = nhigh + 1
          endif
          if ( exact ) nex = nex + 1
        enddo
      enddo
      corner = .true.
      if ( kind == 3 ) call Morph_LS_Band_Block ( g, front, tree, 1, 6.5_R8*H, corner, exact )
      if ( kind == 4 ) call Morph_LS_Band_Block ( g, front, tree, NB, 6.5_R8*H, corner, exact )
      write(*,'(A,A,A,I0,A,I0,A,I0,A)') '   ', trim(NAMES(kind)), ': of 90 blocks at 8 thresholds each, ', &
            nlow, ' beyond thr + 2r (the bound below must settle them), ', nhigh, ' within thr - 2r (the bound &
            &above must), ', nex, ' measured node by node'
      what = trim(NAMES(kind)) // ': the decision of the brute force on 90 blocks at 8 thresholds each, &
             &both bounds met'
      if ( kind == 3 .or. kind == 4 ) what = trim(what) // ', the corner block wanted at 6.5h'
      call check ( st%ok() .and. nbad == 0 .and. nlow > 0 .and. nhigh > 0 .and. nex > 0 .and. corner, trim(what) )
    enddo

    allocate( p(2,0), q(2,0) )
    call Morph_LS_Front_From_Points ( p, q, empty, s1 )
    call Morph_AABB_Build ( etree, empty, s2 )
    ok = s1%ok() .and. s2%ok() .and. empty%ns == 0
    do b = 1, NB
      call Morph_LS_Band_Block ( g, empty, etree, b, 24.5_R8*H, wanted, exact )
      ok = ok .and. .not. wanted .and. .not. exact
    enddo
    call check ( ok, 'an empty front: no block wanted, none measured' )
  end subroutine decisions


  ! ---------------------------------------------------------------------------
  ! the update against the oracle
  ! ---------------------------------------------------------------------------

  subroutine follow_case ( kind, name )
    integer(I4),      intent(in) :: kind
    character(len=*), intent(in) :: name
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g, go
    type(morph_status_t)  :: s1, s2, s3, so
    real(R8), allocatable :: phi(:,:,:), pho(:,:,:), p1(:,:,:)
    integer(I4), allocatable :: from(:), fro(:)
    logical     :: act(NB)
    integer(I4) :: nfall, nfo, b, non, noff

    act = band_before( kind )
    call setup ( kind, act, [ (0, b = 1, NB) ], ex, g, phi, s1 )
    go  = g
    pho = phi
    call Morph_LS_Band_Follow ( g, ex, phi, MON, MOFF, from, nfall, s2 )
    call oracle ( go, ex, pho, MON, MOFF, fro, nfo, so )
    non  = count( g%active .and. .not. act )
    noff = count( act .and. .not. g%active )
    write(*,'(A,A,A,I0,A,I0,A)') '   ', name, ': ', non, ' blocks switched on, ', noff, ' off'
    call check ( s1%ok() .and. s2%ok() .and. so%ok() .and. all( g%active .eqv. go%active ) .and. &
                 same_int( from, fro ) .and. nfall == nfo .and. same3( phi, pho ) .and. &
                 all( abs(phi) <= huge(1.0_R8) ) .and. non > 0 .and. noff > 0 .and. count( from == 0 ) == non, &
                 name // ': blocks switched on and off, the set, from, the count and the bits of the oracle, no NaN' )
    p1 = phi
    call Morph_LS_Band_Follow ( g, ex, phi, MON, MOFF, from, nfall, s3 )
    call check ( s3%ok() .and. all( g%active .eqv. go%active ) .and. same3( phi, p1 ) .and. &
                 identity( from, size(g%blk) ) .and. nfall == 0, name // ', a second call with nothing to change: &
                 &the same set, phi untouched, from the identity' )
  end subroutine follow_case


  subroutine hysteresis ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g, go
    type(morph_status_t)  :: s1, s2, so
    real(R8), allocatable :: phi(:,:,:), pho(:,:,:)
    integer(I4), allocatable :: from(:), fro(:)
    logical     :: act(NB), expect(NB), exact
    integer(I4) :: b, jb, s, i, j, nfall, nfo

    call band_hysteresis ( act, expect )
    call setup ( 6, act, [ (0, b = 1, NB) ], ex, g, phi, s1 )
    go  = g
    pho = phi
    call Morph_LS_Band_Follow ( g, ex, phi, HON, HOFF, from, nfall, s2 )
    call oracle ( go, ex, pho, HON, HOFF, fro, nfo, so )
    exact = count( from == 0 ) == 2*NBLK(1)                 ! the rows 3 and 6
    do s = 1, size(from)
      if ( from(s) /= 0 ) cycle
      b  = g%blk(s)
      jb = (b-1)/NBLK(1)
      do j = 1, NBN
        do i = 1, NBN
          exact = exact .and. phi(i,j,s) == real(jb*NBN + j - 37, R8)*H
        enddo
      enddo
    enddo
    call check ( s1%ok() .and. s2%ok() .and. so%ok() .and. all( g%active .eqv. expect ) .and. &
                 all( go%active .eqv. expect ) .and. same_int( from, fro ) .and. same3( phi, pho ) .and. &
                 nfall == 0 .and. nfo == 0 .and. exact, 'a zero level along a row of nodes, m_on 12h, m_off 20h: &
                 &inactive within m_on switched on (5h; 12h, at it), beyond it left off (13h, 20h, 29h); active &
                 &within m_off kept (0, 4h, 13h; 20h, at it), beyond it switched off (21h, 28h): the set written &
                 &by hand and the oracle''s, its bits; the new blocks the exact distance' )
  end subroutine hysteresis


  !> The growing circle with Morph_LS_Band_Follow on this rank: the band at
  !> the start, then NSTEP steps; nf(n) the count of step n (0: the start).
  subroutine run_loop ( ex, owner, g, phi, nf, st )
    class(morph_exchange_t), intent(inout) :: ex
    integer(I4),             intent(in)    :: owner(NB)
    type(morph_ls_grid_t),   intent(out)   :: g
    real(R8), allocatable,   intent(out)   :: phi(:,:,:)
    integer(I4),             intent(out)   :: nf(0:NSTEP)
    type(morph_status_t),    intent(out)   :: st
    real(R8),    allocatable :: vls(:,:,:)
    integer(I4), allocatable :: from(:)
    type(morph_status_t) :: s1, s2, s3
    logical     :: act(NB)
    integer(I4) :: n
    nf  = -1
    act = .true.
    call setup ( 7, act, owner, ex, g, phi, s1 )
    call Morph_LS_Band_Follow ( g, ex, phi, MON, MON, from, nf(0), st )
    if ( .not. s1%ok() ) call st%fail ( MORPH_ERR_INPUT, 'setup' )
    if ( .not. st%ok() ) return
    do n = 1, NSTEP
      if ( allocated(vls) ) deallocate( vls )
      allocate( vls(NBN, NBN, size(g%blk)) )
      vls = -1.0_R8
      call Morph_LS_HJ_Step ( g, ex, phi, vls, 0.3_R8*H, s2 )
      call Morph_LS_Band_Follow ( g, ex, phi, MON, MOFF, from, nf(n), s3 )
      if ( .not. ( s2%ok() .and. s3%ok() ) ) then
        call st%fail ( MORPH_ERR_INPUT, 'loop' )
        return
      endif
    enddo
  end subroutine run_loop


  subroutine growing ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g, go
    type(morph_status_t)  :: st, so, s1, s2, s3, s4
    real(R8), allocatable :: phi(:,:,:), pho(:,:,:), vls(:,:,:), vlo(:,:,:)
    integer(I4), allocatable :: from(:), fro(:)
    logical     :: ok, act(NB)
    integer(I4) :: n, nfall, nfo, b, non, noff, nb0, nstart
    character(len=200) :: what

    act = .true.
    call setup ( 7, act, [ (0, b = 1, NB) ], ex, g, phi, st )
    go  = g
    pho = phi
    call Morph_LS_Band_Follow ( g, ex, phi, MON, MON, from, nfall, s1 )
    call oracle ( go, ex, pho, MON, MON, fro, nfo, so )
    nstart = count( g%active )
    ok = st%ok() .and. s1%ok() .and. so%ok() .and. all( g%active .eqv. go%active ) .and. same3( phi, pho ) .and. &
         nstart < NB .and. nfall == 0 .and. count( from == 0 ) == 0
    non  = 0
    noff = 0
    do n = 1, NSTEP
      if ( allocated(vls) ) deallocate( vls )
      allocate( vls(NBN, NBN, size(g%blk)) )
      vls = -1.0_R8
      vlo = vls
      call Morph_LS_HJ_Step ( g, ex, phi, vls, 0.3_R8*H, s1 )
      call Morph_LS_HJ_Step ( go, ex, pho, vlo, 0.3_R8*H, s2 )
      nb0 = count( g%active )
      call Morph_LS_Band_Follow ( g, ex, phi, MON, MOFF, from, nfall, s3 )
      call oracle ( go, ex, pho, MON, MOFF, fro, nfo, s4 )
      non  = non + count( from == 0 )
      noff = noff + nb0 + count( from == 0 ) - count( g%active )
      ok = ok .and. s1%ok() .and. s2%ok() .and. s3%ok() .and. s4%ok() .and. all( g%active .eqv. go%active ) .and. &
           same_int( from, fro ) .and. nfall == nfo .and. same3( phi, pho ) .and. all( abs(phi) <= huge(1.0_R8) )
      if ( .not. ok ) exit
    enddo
    write(*,'(A,I0,A,I0,A,I0,A,I0,A)') '   a growing circle: the band at the start ', nstart, ' blocks, then in ', &
          NSTEP, ' steps ', non, ' blocks switched on, ', noff, ' off'
    write(what,'(A,I0,A)') 'a growing circle, the band at the start, then ', NSTEP, ' steps: blocks switched on &
          &and off, at every step the set, from, the count and the bits of the oracle, no NaN'
    call check ( ok .and. non > 0 .and. noff > 0, trim(what) )
  end subroutine growing


  ! ---------------------------------------------------------------------------
  ! refusals
  ! ---------------------------------------------------------------------------

  !> Refused with code and a message holding key: grid and phi untouched,
  !> from the identity, the count 0.
  logical function refused ( st, code, key, g, gold, p, pold, from, nfall )
    type(morph_status_t),  intent(in) :: st
    integer(I4),           intent(in) :: code
    character(len=*),      intent(in) :: key
    type(morph_ls_grid_t), intent(in) :: g, gold
    real(R8),              intent(in) :: p(:,:,:), pold(:,:,:)
    integer(I4),           intent(in) :: from(:), nfall
    refused = st%code == code .and. index(st%message, key) > 0 .and. untouched( g, gold ) .and. &
              same3( p, pold ) .and. identity( from, size(gold%blk) ) .and. nfall == 0
  end function refused


  subroutine refusals ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g, gold, g0
    type(morph_status_t)  :: st, s0
    real(R8), allocatable :: phi(:,:,:), p(:,:,:), bad(:,:,:)
    integer(I4), allocatable :: from(:)
    integer(I4) :: nfall, b
    logical     :: ok

    call setup ( 1, band_before(1), [ (0, b = 1, NB) ], ex, gold, phi, s0 )

    call Morph_LS_Grid_Init ( g0, 2, [3,3], H, [ (0, b = 1, 9) ], ex, st )
    ok = s0%ok() .and. .not. st%ok()
    p = phi
    nfall = -1
    call Morph_LS_Band_Follow ( g0, ex, p, MON, MOFF, from, nfall, st )
    call check ( ok .and. st%code == MORPH_ERR_SHAPE .and. index(st%message, 'band: the grid is not initialised') > 0 &
                 .and. same3( p, phi ) .and. nfall == 0 .and. allocated(from), 'a grid whose Init was refused: &
                 &refused (shape), phi untouched, from allocated without slots' )
    if ( allocated(from) ) call check ( size(from) == 0, 'a grid whose Init was refused: from without slots' )

    g = gold
    deallocate( p )
    nfall = -1
    call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. index(st%message, 'band: phi is not allocated') > 0 .and. &
                 .not. allocated(p) .and. untouched( g, gold ) .and. identity( from, size(gold%blk) ) .and. &
                 nfall == 0, 'phi not allocated: refused (shape), the grid untouched, from the identity' )

    allocate( bad(NBN, NBN, size(gold%blk)+1) )
    bad = SENT
    p = bad
    call Morph_LS_Band_Follow ( g, ex, bad, MON, MOFF, from, nfall, st )
    ok = refused( st, MORPH_ERR_SHAPE, 'band: phi is 8 x 8 x', g, gold, bad, p, from, nfall )
    deallocate( bad )
    allocate( bad(NBN, NBN+1, size(gold%blk)) )
    bad = SENT
    p = bad
    call Morph_LS_Band_Follow ( g, ex, bad, MON, MOFF, from, nfall, st )
    ok = ok .and. refused( st, MORPH_ERR_SHAPE, 'band: phi is 8 x 9 x', g, gold, bad, p, from, nfall )
    deallocate( bad )
    allocate( bad(NBN+1, NBN, size(gold%blk)) )
    bad = SENT
    p = bad
    call Morph_LS_Band_Follow ( g, ex, bad, MON, MOFF, from, nfall, st )
    call check ( ok .and. refused( st, MORPH_ERR_SHAPE, 'band: phi is 9 x 8 x', g, gold, bad, p, from, nfall ), &
                 'a phi of one slot too many, or one node too many along y or x: refused (shape), the grid and phi &
                 &untouched, from the identity' )

    p = phi
    g%nranks = 2
    call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, st )
    g%nranks = 1
    ok = refused( st, MORPH_ERR_EXCHANGE, 'band: the exchange is rank 0 of 1', g, gold, p, phi, from, nfall )
    g%me = 1
    call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, st )
    g%me = 0
    call check ( ok .and. refused( st, MORPH_ERR_EXCHANGE, 'band: the exchange is rank 0 of 1, the grid rank 1', &
                 g, gold, p, phi, from, nfall ), 'an exchange of another number of ranks or another rank: refused, &
                 &the grid and phi untouched, from the identity' )

    call Morph_LS_Band_Follow ( g, ex, p, 0.0_R8, MOFF, from, nfall, st )
    ok = refused( st, MORPH_ERR_INPUT, 'threshold to switch on is', g, gold, p, phi, from, nfall )
    call Morph_LS_Band_Follow ( g, ex, p, -H, MOFF, from, nfall, st )
    ok = ok .and. refused( st, MORPH_ERR_INPUT, 'threshold to switch on is', g, gold, p, phi, from, nfall )
    call Morph_LS_Band_Follow ( g, ex, p, QNAN, MOFF, from, nfall, st )
    ok = ok .and. refused( st, MORPH_ERR_INPUT, 'threshold to switch on is', g, gold, p, phi, from, nfall )
    call Morph_LS_Band_Follow ( g, ex, p, PINF, PINF, from, nfall, st )
    call check ( ok .and. refused( st, MORPH_ERR_INPUT, 'threshold to switch on is', g, gold, p, phi, from, &
                 nfall ), 'm_on 0, -h, NaN or infinite: refused (input), the grid and phi untouched' )

    call Morph_LS_Band_Follow ( g, ex, p, MON, nearest( MON, -1.0_R8 ), from, nfall, st )
    ok = refused( st, MORPH_ERR_INPUT, 'threshold to switch off is', g, gold, p, phi, from, nfall )
    call Morph_LS_Band_Follow ( g, ex, p, MON, QNAN, from, nfall, st )
    ok = ok .and. refused( st, MORPH_ERR_INPUT, 'threshold to switch off is', g, gold, p, phi, from, nfall )
    call Morph_LS_Band_Follow ( g, ex, p, MON, PINF, from, nfall, st )
    call check ( ok .and. refused( st, MORPH_ERR_INPUT, 'threshold to switch off is', g, gold, p, phi, from, &
                 nfall ), 'm_off one number below m_on, NaN or infinite: refused (input), the grid and phi untouched' )
  end subroutine refusals


  !> The refusals after the arguments: the contour's, the empty front, the gather's.
  subroutine refusals_late ()
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g, gold
    type(morph_status_t)  :: st, s0
    real(R8), allocatable :: phi(:,:,:), p(:,:,:)
    integer(I4), allocatable :: from(:)
    real(R8)    :: f3(3,3)
    logical     :: act(NB), expect(NB)
    integer(I4) :: nfall, b, i, j

    call setup ( 1, band_before(1), [ (0, b = 1, NB) ], ex, gold, phi, s0 )
    g = gold
    phi(3,4,2) = QNAN
    p = phi
    call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, st )
    call check ( s0%ok() .and. refused( st, MORPH_ERR_INPUT, 'contour: a value of phi that is not finite', g, gold, &
                 p, phi, from, nfall ), 'a NaN in phi: refused by the contour (input), the grid and phi untouched' )

    call setup ( 8, band_before(1), [ (0, b = 1, NB) ], ex, gold, phi, s0 )
    g = gold
    p = phi
    call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, st )
    call check ( s0%ok() .and. refused( st, MORPH_ERR_INPUT, 'band: the front is empty', g, gold, p, phi, from, &
                 nfall ), 'no zero level: refused (input, the front empty), the grid and phi untouched' )

    call band_hysteresis ( act, expect )
    act(4*NBLK(1) + 10) = .false.                         ! the block of the zero level at the high-x edge
    call setup ( 6, act, [ (0, b = 1, NB) ], ex, gold, phi, s0 )
    g = gold
    p = phi
    call Morph_LS_Band_Follow ( g, ex, p, HON, HOFF, from, nfall, st )
    call check ( s0%ok() .and. refused( st, MORPH_ERR_INPUT, 'reaches the edge of the band', g, gold, p, phi, from, &
                 nfall ), 'the zero level at the edge of the band: refused by the contour (input), the grid and phi &
                 &untouched' )

    call Morph_LS_Grid_Init ( gold, 3, [1,1], H, [ 0 ], ex, s0, x0=X0 )
    do j = 1, 3
      do i = 1, 3
        f3(i,j) = real(j - 2, R8)*H
      enddo
    enddo
    if ( allocated(phi) ) deallocate( phi )
    allocate( phi(3, 3, 1) )
    phi(:,:,1) = f3
    g = gold
    p = phi
    call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, st )
    call check ( s0%ok() .and. refused( st, MORPH_ERR_SHAPE, 'fill gather: a grid of 3 x 3 nodes', g, gold, p, phi, &
                 from, nfall ), 'a grid of 3 x 3 nodes with a zero level: refused by the gather (shape), the grid &
                 &and phi untouched' )
  end subroutine refusals_late


  subroutine failing_exchange ()
    type(failing_exchange_t) :: ex
    type(morph_ls_grid_t) :: g, gold, gref
    type(morph_status_t)  :: st, s0
    real(R8), allocatable :: phi(:,:,:), p(:,:,:), pref(:,:,:)
    integer(I4), allocatable :: from(:), fref(:)
    logical     :: act(NB), expect(NB), ok
    integer(I4) :: calls(2), k, s, nfall, nref
    character(len=300) :: what

    call band_hysteresis ( act, expect )
    call setup ( 6, act, [ (0, k = 1, NB) ], ex, gold, phi, s0 )
    gref = gold
    pref = phi
    ex%calls = 0
    ex%fail  = 0
    call Morph_LS_Band_Follow ( gref, ex, pref, HON, HOFF, fref, nref, st )
    calls = ex%calls
    ok = s0%ok() .and. st%ok() .and. count( fref == 0 ) > 0 .and. calls(1) > 2 .and. calls(2) > 0
    do k = 1, calls(1)
      g = gold
      p = phi
      ex%calls = 0
      ex%fail  = [ k, 0 ]
      nfall = -1
      call Morph_LS_Band_Follow ( g, ex, p, HON, HOFF, from, nfall, st )
      ok = ok .and. st%code == MORPH_ERR_EXCHANGE .and. index(st%message, 'allgather') > 0 .and. nfall == 0
      if ( k <= calls(1) - 2 ) then                       ! before the new set
        ok = ok .and. untouched( g, gold ) .and. same3( p, phi ) .and. identity( from, size(gold%blk) )
      else                                                ! in the fill
        ok = ok .and. all( g%active .eqv. gref%active ) .and. same_int( from, fref )
        do s = 1, size(from)
          if ( k == calls(1) - 1 .and. from(s) == 0 ) then
            ok = ok .and. all( transfer(p(:,:,s), 0_I8, NBN*NBN) == transfer(QNAN, 0_I8) )
          else
            ok = ok .and. same3( p(:,:,s:s), pref(:,:,s:s) )
          endif
        enddo
      endif
    enddo
    do k = 1, calls(2)
      g = gold
      p = phi
      ex%calls = 0
      ex%fail  = [ 0, k ]
      nfall = -1
      call Morph_LS_Band_Follow ( g, ex, p, HON, HOFF, from, nfall, st )
      ok = ok .and. refused( st, MORPH_ERR_EXCHANGE, 'swap', g, gold, p, phi, from, nfall )
    enddo
    g = gold
    p = phi
    ex%calls = 0
    ex%fail  = calls + 1
    call Morph_LS_Band_Follow ( g, ex, p, HON, HOFF, from, nfall, st )
    write(*,'(A,I0,A,I0,A)') '   the update calls ', calls(1), ' allgathers and ', calls(2), ' swaps'
    what = 'an exchange that fails at each of its calls: before the new set everything untouched; in the fill the &
           &new set and from, the new blocks a NaN (its first call) or filled with the count 0 (its second); one &
           &call past the last of each kind: the same result'
    call check ( ok .and. st%ok() .and. all( g%active .eqv. gref%active ) .and. same_int( from, fref ) .and. &
                 same3( p, pref ) .and. nfall == nref, trim(what) )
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
    integer(I4) :: own(NB), b, nfall
    type(morph_exchange_serial_t) :: ex
    type(morph_ls_grid_t) :: g
    type(morph_status_t)  :: st
    real(R8),    allocatable :: phi(:,:,:)
    integer(I4), allocatable :: from(:)
    logical :: act(NB)
    act = band_before( kind )
    call setup ( kind, act, [ (0, b = 1, NB) ], ex, g, phi, st )
    call Morph_LS_Band_Follow ( g, ex, phi, MON, MOFF, from, nfall, st )
    do b = 1, NB
      own(b) = n-1
      if ( act(b) .or. g%active(b) ) own(b) = mod(b, n-1)
    enddo
  end function owners_idle


  subroutine ranks ()
    call ranks_case ( 2, 1, owners(2, 1), '2 ranks, a circle inside the grid' )
    call ranks_case ( 3, 2, owners(3, 2), '3 ranks, a circle across the low-x edge' )
    call ranks_case ( 4, 1, owners_four(), '4 ranks, every 2 x 2 blocks on all four, a circle inside the grid' )
    call ranks_case ( 4, 3, owners(4, 3), '4 ranks, a circle across the low corner' )
    call ranks_case ( 3, 1, owners_idle(3, 1), '3 ranks, rank 2 without active blocks' )
    call ranks_growing ( 2, owners(2, 1), '2 ranks' )
    call ranks_growing ( 4, owners_four(), '4 ranks, every 2 x 2 blocks on all four' )
  end subroutine ranks


  subroutine ranks_case ( n, kind, owner, name )
    integer(I4),      intent(in) :: n, kind, owner(NB)
    character(len=*), intent(in) :: name
    type(morph_sim_world_t), target :: world
    type(morph_exchange_serial_t) :: ex1
    type(morph_ls_grid_t)         :: g1
    type(morph_status_t)          :: st1, st
    real(R8),    allocatable :: phi1(:,:,:)
    integer(I4), allocatable :: from1(:)
    integer(I4) :: nfall1, nnew(0:n-1), b
    logical     :: oks(0:n-1), act(NB)

    act = band_before( kind )
    call setup ( kind, act, [ (0, b = 1, NB) ], ex1, g1, phi1, st1 )
    call Morph_LS_Band_Follow ( g1, ex1, phi1, MON, MOFF, from1, nfall1, st1 )
    call world%init ( n, st )
    oks  = .false.
    nnew = -1
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t)      :: g
      type(morph_status_t)       :: s1, s2
      real(R8),    allocatable :: phi(:,:,:)
      integer(I4), allocatable :: from(:)
      integer(I4) :: tt, k, nfall
      logical     :: ok
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call setup ( kind, act, owner, ex, g, phi, s1 )
      call Morph_LS_Band_Follow ( g, ex, phi, MON, MOFF, from, nfall, s2 )
      ok = s1%ok() .and. s2%ok() .and. nfall == nfall1 .and. all( g%active .eqv. g1%active )
      do k = 1, size(g%blk)
        ok = ok .and. same3( phi(:,:,k:k), phi1(:,:,g1%slot(g%blk(k)):g1%slot(g%blk(k))) )
      enddo
      oks(tt)  = ok
      nnew(tt) = count( from == 0 )
    end block
    !$omp end parallel
    call check ( st%ok() .and. st1%ok() .and. all( oks ) .and. sum(nnew) == count( from1 == 0 ) .and. &
                 count( from1 == 0 ) > 0, name // ': the set and the count of one rank, each rank''s blocks with &
                 &the bits of one rank, the new blocks of all the ranks those of one' )
  end subroutine ranks_case


  subroutine ranks_growing ( n, owner, name )
    integer(I4),      intent(in) :: n, owner(NB)
    character(len=*), intent(in) :: name
    type(morph_sim_world_t), target :: world
    type(morph_exchange_serial_t) :: ex1
    type(morph_ls_grid_t)         :: g1
    type(morph_status_t)          :: st1, st
    real(R8), allocatable :: phi1(:,:,:)
    integer(I4) :: nf1(0:NSTEP), b
    logical     :: oks(0:n-1)

    call run_loop ( ex1, [ (0, b = 1, NB) ], g1, phi1, nf1, st1 )
    call world%init ( n, st )
    oks = .false.
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t)      :: g
      type(morph_status_t)       :: s
      real(R8), allocatable :: phi(:,:,:)
      integer(I4) :: tt, k, nf(0:NSTEP)
      logical     :: ok
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call run_loop ( ex, owner, g, phi, nf, s )
      ok = s%ok() .and. all( nf == nf1 ) .and. all( g%active .eqv. g1%active )
      do k = 1, size(g%blk)
        ok = ok .and. same3( phi(:,:,k:k), phi1(:,:,g1%slot(g%blk(k)):g1%slot(g%blk(k))) )
      enddo
      oks(tt) = ok
    end block
    !$omp end parallel
    call check ( st%ok() .and. st1%ok() .and. all( oks ), 'the growing circle, ' // name // ': at the end the set &
                 &of one rank, each rank''s blocks with the bits of one rank, the count of one rank at every step' )
  end subroutine ranks_growing


  !> 2 simulated ranks: rank 1 gives m_on = 0; rank 1 a NaN in phi; rank 1 a
  !> grid of 80 blocks, rank 0 of 90.
  subroutine refusals_ranks ()
    type(morph_sim_world_t), target :: world
    type(morph_status_t) :: st
    integer(I4) :: codes(0:1,3)
    logical     :: msgs(0:1,3), keep(0:1,3)

    codes = -1
    msgs  = .false.
    keep  = .false.
    call world%init ( 2, st )
    !$omp parallel num_threads(2)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t)      :: g, gold
      type(morph_status_t)       :: s, s0
      real(R8),    allocatable :: phi(:,:,:), p(:,:,:)
      integer(I4), allocatable :: from(:)
      real(R8)    :: m_on
      integer(I4) :: tt, nfall, b
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call setup ( 1, band_before(1), owners(2, 1), ex, gold, phi, s0 )

      g = gold
      p = phi
      m_on = MON
      if ( tt == 1 ) m_on = 0.0_R8
      call Morph_LS_Band_Follow ( g, ex, p, m_on, MOFF, from, nfall, s )
      codes(tt,1) = s%code
      keep(tt,1)  = s0%ok() .and. refused( s, s%code, '', g, gold, p, phi, from, nfall )
      if ( tt == 1 ) then
        msgs(tt,1) = index(s%message, 'threshold to switch on') > 0
      else
        msgs(tt,1) = index(s%message, 'refused on rank 1') > 0
      endif

      g = gold
      if ( tt == 1 ) phi(2,2,1) = QNAN
      p = phi
      call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, s )
      codes(tt,2) = s%code
      keep(tt,2)  = refused( s, s%code, '', g, gold, p, phi, from, nfall )
      if ( tt == 1 ) then
        msgs(tt,2) = index(s%message, 'not finite') > 0
      else
        msgs(tt,2) = index(s%message, 'refused on rank 1') > 0
      endif

      if ( tt == 1 ) then
        call Morph_LS_Grid_Init ( gold, NBN, [ NBLK(1), NBLK(2)-1 ], H, [ (mod(b, 2), b = 1, NB-NBLK(1)) ], ex, &
                                  s0, x0=X0 )
        deallocate( phi )
        allocate( phi(NBN, NBN, size(gold%blk)) )
        phi = 1.0_R8
      endif
      g = gold
      p = phi
      call Morph_LS_Band_Follow ( g, ex, p, MON, MOFF, from, nfall, s )
      codes(tt,3) = s%code
      keep(tt,3)  = s0%ok() .and. refused( s, s%code, 'different sizes', g, gold, p, phi, from, nfall )
      msgs(tt,3)  = .true.
    end block
    !$omp end parallel
    call check ( st%ok() .and. all( codes(:,1) == MORPH_ERR_INPUT ) .and. all( msgs(:,1) ) .and. all( keep(:,1) ), &
                 '2 ranks, rank 1 gives m_on = 0: both refuse (its message there, its code here), the grids and phi &
                 &untouched' )
    call check ( all( codes(:,2) == MORPH_ERR_INPUT ) .and. all( msgs(:,2) ) .and. all( keep(:,2) ), &
                 '2 ranks, rank 1 gives a NaN: both refuse by the contour, the grids and phi untouched' )
    call check ( all( codes(:,3) == MORPH_ERR_EXCHANGE ) .and. all( msgs(:,3) ) .and. all( keep(:,3) ), &
                 '2 ranks, grids of 90 and 80 blocks: both refuse (exchange), the grids and phi untouched' )
  end subroutine refusals_ranks

end program test_morph_ls_band_follow

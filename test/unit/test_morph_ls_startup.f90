!> Unit test of the inert field and the start-up of the level set
!> (Morph_LS_Inert, Morph_LS_Startup). Node coordinates, lengths and values
!> are dyadic, so every operation is exact and the expected values are
!> written from the geometry, not from the kernels.
!>   * The inert field: a straight casing (phi_I = distance from the line,
!>     positive on the propellant side), a stepped casing (distances to its
!>     three segments and to its corner, computed here), two planes with
!>     normals that are not unit, a casing and planes together (the least),
!>     no inert body (huge), psi.
!>   * The start-up on a straight front with two materials, each with its own
!>     linear displacement: a node of either material whose nearest point is
!>     on the other material's side takes its own material's line, from the
!>     walk backward (material 1) or forward (material 2); a node on the
!>     interface vertex; nodes of the material of their side; a displacement
!>     uniform per material (phi0 + c t0); material 0, not counted; a
!>     material that no segment has, counted as a fallback.
!>   * The walk on a closed front of six equal segments: an equal arc both
!>     ways goes backward; a shorter arc wins either way.
!>   * The field at a point (Morph_LS_Startup_Point) on the straight front:
!>     phi0 = 1/8 + y and its material's line, with the gradient (B, 1) of
!>     that line above the front, below it (phi0 < 0) and on it; at a vertex
!>     of the front and above one, the gradient (0, 1) of phi0 alone; the
!>     walk backward and forward, with the slope of the segment the walk
!>     ends on, not of the nearest; material 0 and a material no segment
!>     has. phi0 from a second front, the line y = -1/4, and D from the
!>     first. At a square corner (-1, 0), (0, 0), (0, -1) whose two
!>     segments give 5/8 and 7/8 at the vertex: in the vertex's fan, 5/8
!>     from it, at (3/8, 1/2) the first segment's value and at (1/2, 3/8)
!>     the second's (the vertex rule: the side of the bisector), the radial
!>     gradient without slope; on the vertex, its pseudo-normal
!>     (1, 1)/sqrt(2); on the front's last vertex and on its first, each
!>     one's own normal, (1, 0) and (0, 1); on the middle of the segment
!>     after the corner, that segment's normal and slope; inside the
!>     solid's corner, the nearer segment's normal and slope. On a front
!>     folded back on itself, where the vertex's
!>     pseudo-normal has length 0, the segment's normal. On three segments
!>     of materials 1, 2, 1, a point of material 1 over the middle one
!>     takes the nearer stretch's line and slope, backward or forward.
!>     With no extended front, phi0 huge and the slope alone; with no
!>     initial front, phi0 and its gradient. At every node of the grid,
!>     with its material, the value of Morph_LS_Startup_Field, bit for bit.
!>   * The refusals of both, each with its code, the results untouched.
!>   * 2 to 4 simulated ranks: each rank's blocks have the bits of one rank.
!> Built without OpenMP, the simulated ranks are skipped, and the output says
!> so.
program test_morph_ls_startup
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  !$ use omp_lib, only: omp_get_thread_num
  use Morph_Types_m
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Grid
  use Morph_LS_Distance
  use Morph_AABB
  use Morph_LS_Inert
  use Morph_LS_Startup

  implicit none

  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -0.75_R8, -0.625_R8 ]   ! with H dyadic, every node coordinate is exact
  real(R8),    parameter :: QNAN    = transfer( 9221120237041090560_I8, 0.0_R8 )
  real(R8),    parameter :: PINF    = transfer( 9218868437227405312_I8, 0.0_R8 )
  real(R8),    parameter :: SENT    = 7.0_R8                    ! what a refusal must leave untouched
  real(R8),    parameter :: LS      = 0.25_R8                   ! the segment length of the straight front
  real(R8),    parameter :: A1 = 0.5_R8,  B1 = 0.25_R8          ! material 1: D = A1 + B1 x
  real(R8),    parameter :: A2 = 1.0_R8,  B2 = -0.125_R8        ! material 2: D = A2 + B2 x
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 5, 4 ]
  integer(I4), parameter :: NB      = 20
  integer(I4), parameter :: NSF     = 16                        ! segments of the straight front, x from -2 to 2

  integer(I4) :: nfail
  logical     :: omp

  nfail = 0
  omp = .false.
  !$ omp = .true.
  write(*,'(A)') '== Morph inert field and level-set start-up =='

  call inert_line ()
  call inert_step ()
  call inert_planes ()
  call inert_refusals ()
  call startup_straight ()
  call startup_ring ()
  call startup_point ()
  call startup_refusals ()
  if ( omp ) then
    call ranks ( 2 )
    call ranks ( 3 )
    call ranks ( 4 )
  else
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  endif

  if ( nfail > 0 ) then
    write(*,'(I0,A)') nfail, ' START-UP CHECK(S) FAILED'
    error stop 1
  endif
  write(*,'(A)') 'RESULT: all start-up checks PASS'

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


  !> The status's message holds the phrase.
  logical function says ( st, phrase )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: phrase
    says = index(st%message, phrase) > 0
  end function says


  logical function same1 ( a, b )
    real(R8), intent(in) :: a, b
    same1 = transfer(a, 0_I8) == transfer(b, 0_I8)
  end function same1


  logical function same3 ( a, b )
    real(R8), intent(in) :: a(:,:,:), b(:,:,:)
    same3 = size(a,1) == size(b,1) .and. size(a,2) == size(b,2) .and. size(a,3) == size(b,3)
    if ( same3 ) same3 = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same3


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


  function pattern () result ( act )
    logical :: act(NB)
    act = .true.
    act(1)  = .false.
    act(7)  = .false.
    act(20) = .false.
  end function pattern


  !> A one-rank grid with the pattern's active blocks.
  subroutine one_grid ( grid )
    type(morph_ls_grid_t), intent(out) :: grid
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t) :: st
    integer(I4) :: b
    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=pattern(), x0=X0 )
    if ( .not. st%ok() ) call check ( .false., 'the test grid: ' // trim(st%message) )
  end subroutine one_grid


  !> The coordinates of node (i, j) of slot k.
  subroutine node ( grid, i, j, k, qx, qy )
    type(morph_ls_grid_t), intent(in)  :: grid
    integer(I4),           intent(in)  :: i, j, k
    real(R8),              intent(out) :: qx, qy
    integer(I4) :: b
    b  = grid%blk(k)
    qx = X0(1) + real(mod(b-1, NBLK(1))*NBN + i - 1, R8)*H
    qy = X0(2) + real(((b-1)/NBLK(1))*NBN + j - 1, R8)*H
  end subroutine node


  ! ------------------------------------------------------------ inert field

  !> The casing y = 1/4 from x = 4 to x = -4: the propellant on its left, below.
  subroutine line_casing ( f )
    type(morph_ls_front_t), intent(out) :: f
    call make_front ( reshape([ 4.0_R8, 0.25_R8, -4.0_R8, 0.25_R8 ], [2,2]), chain(2, .false.), f )
  end subroutine line_casing


  subroutine inert_line ()
    type(morph_ls_grid_t)  :: grid
    type(morph_ls_front_t) :: f
    type(morph_status_t)   :: st
    real(R8), allocatable  :: pi_(:,:,:)
    integer(I4) :: i, j, k
    real(R8)    :: qx, qy
    logical     :: ok
    call one_grid ( grid )
    call line_casing ( f )
    allocate( pi_(NBN, NBN, size(grid%blk)) )
    pi_ = SENT
    call Morph_LS_Inert_Field ( grid, pi_, st, casing=f )
    ok = st%ok()
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          ok = ok .and. same1( pi_(i,j,k), 0.25_R8 - qy )
        enddo
      enddo
    enddo
    call check ( ok, 'a straight casing: phi_I = 1/4 - y at every node, bit for bit, positive below' )
    pi_ = SENT
    call Morph_LS_Inert_Field ( grid, pi_, st )
    call check ( st%ok() .and. all( pi_ == huge(1.0_R8) ), 'no inert body: phi_I = huge everywhere' )
    call check ( same1( Morph_LS_Psi( -0.5_R8, 0.25_R8, 0.125_R8 ), 0.125_R8 ) .and. &
                 same1( Morph_LS_Psi( -0.5_R8, -0.25_R8, 1.0_R8 ), -0.25_R8 ) .and. &
                 same1( Morph_LS_Psi( 0.375_R8, -0.25_R8, 1.0_R8 ), 0.375_R8 ), &
                 'psi = min(max(phi_p0, phi), phi_I) on three nodes' )
  end subroutine inert_line


  !> The casing y = 1/2 for x > 0 and y = 1/4 for x < 0, the step at x = 0:
  !> vertices (4, 1/2), (0, 1/2), (0, 1/4), (-4, 1/4).
  subroutine inert_step ()
    type(morph_ls_grid_t)  :: grid
    type(morph_ls_front_t) :: f
    type(morph_status_t)   :: st
    real(R8), allocatable  :: pi_(:,:,:)
    integer(I4) :: i, j, k
    real(R8)    :: qx, qy, d, e
    logical     :: ok, inside
    call one_grid ( grid )
    call make_front ( reshape([ 4.0_R8, 0.5_R8, 0.0_R8, 0.5_R8, 0.0_R8, 0.25_R8, -4.0_R8, 0.25_R8 ], [2,4]), &
                      chain(4, .false.), f )
    allocate( pi_(NBN, NBN, size(grid%blk)) )
    pi_ = SENT
    call Morph_LS_Inert_Field ( grid, pi_, st, casing=f )
    ok = st%ok()
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          ! the least distance to the three segments, from the geometry
          if ( qx >= 0.0_R8 ) then
            d = abs(qy - 0.5_R8)
          else
            d = sqrt( qx*qx + (qy - 0.5_R8)*(qy - 0.5_R8) )
          endif
          if ( qy >= 0.25_R8 .and. qy <= 0.5_R8 ) then
            e = abs(qx)
          else if ( qy < 0.25_R8 ) then
            e = sqrt( qx*qx + (qy - 0.25_R8)*(qy - 0.25_R8) )
          else
            e = sqrt( qx*qx + (qy - 0.5_R8)*(qy - 0.5_R8) )
          endif
          d = min(d, e)
          if ( qx <= 0.0_R8 ) then
            e = abs(qy - 0.25_R8)
          else
            e = sqrt( qx*qx + (qy - 0.25_R8)*(qy - 0.25_R8) )
          endif
          d = min(d, e)
          inside = ( qx < 0.0_R8 .and. qy < 0.25_R8 ) .or. ( qx > 0.0_R8 .and. qy < 0.5_R8 ) .or. &
                   ( qx == 0.0_R8 .and. qy < 0.25_R8 )
          if ( .not. inside ) d = -d
          if ( d == 0.0_R8 ) then
            ok = ok .and. pi_(i,j,k) == 0.0_R8
          else
            ok = ok .and. same1( pi_(i,j,k), d )
          endif
        enddo
      enddo
    enddo
    call check ( ok, 'a stepped casing: phi_I = the signed distance from the geometry at every node, ' // &
                 'bit for bit (both take the square root of the same exact dx*dx + dy*dy)' )
  end subroutine inert_step


  !> Two planes: x <= 1 with normal (-2, 0), y >= -1/2 with normal (0, 4);
  !> then with the straight casing too.
  subroutine inert_planes ()
    type(morph_ls_grid_t)  :: grid
    type(morph_ls_front_t) :: f
    type(morph_status_t)   :: st
    real(R8), allocatable  :: pi_(:,:,:), pj(:,:,:)
    real(R8)    :: pp(2,2), pn(2,2), qx, qy
    integer(I4) :: i, j, k
    logical     :: ok, okc
    call one_grid ( grid )
    call line_casing ( f )
    pp = reshape([ 1.0_R8, 0.0_R8, 0.0_R8, -0.5_R8 ], [2,2])
    pn = reshape([ -2.0_R8, 0.0_R8, 0.0_R8, 4.0_R8 ], [2,2])
    allocate( pi_(NBN, NBN, size(grid%blk)), pj(NBN, NBN, size(grid%blk)) )
    pi_ = SENT
    pj  = SENT
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_p=pp, plane_n=pn )
    ok = st%ok()
    call Morph_LS_Inert_Field ( grid, pj, st, casing=f, plane_p=pp, plane_n=pn )
    okc = st%ok()
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          ok  = ok  .and. same1( pi_(i,j,k), min( 1.0_R8 - qx, qy + 0.5_R8 ) )
          okc = okc .and. same1( pj(i,j,k), min( 0.25_R8 - qy, 1.0_R8 - qx, qy + 0.5_R8 ) )
        enddo
      enddo
    enddo
    call check ( ok,  'two planes with normals of length 2 and 4: phi_I = min(1 - x, y + 1/2), bit for bit' )
    call check ( okc, 'the casing and the two planes: the least of the three, bit for bit' )
  end subroutine inert_planes


  subroutine inert_refusals ()
    type(morph_ls_grid_t)  :: grid, g0
    type(morph_ls_front_t) :: f, fe, fs
    type(morph_status_t)   :: st
    real(R8), allocatable  :: pi_(:,:,:), bad(:,:,:)
    real(R8) :: pp(2,1), pn(2,1), p3(3,1), u3(2,3)
    integer(I4) :: kb
    call one_grid ( grid )
    call line_casing ( f )
    allocate( pi_(NBN, NBN, size(grid%blk)), bad(NBN, NBN, size(grid%blk) + 1) )
    pp = 0.0_R8
    pn = reshape([ 0.0_R8, 1.0_R8 ], [2,1])
    pi_ = SENT
    call Morph_LS_Inert_Field ( g0, pi_, st, casing=f )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( pi_ == SENT ) .and. says( st, 'not initialised' ), &
                 'inert refused: a grid not initialised (its own message: the shape refusal has the same code)' )
    bad = SENT
    call Morph_LS_Inert_Field ( grid, bad, st, casing=f )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( bad == SENT ), 'inert refused: phi_I of another shape' )
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_p=pp )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( pi_ == SENT ) .and. says( st, 'go together' ), &
                 'inert refused: plane points without normals (its own message)' )
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_n=pn )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( pi_ == SENT ) .and. says( st, 'go together' ), &
                 'inert refused: normals without plane points (its own message)' )
    p3 = 0.0_R8
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_p=p3, plane_n=p3 )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( pi_ == SENT ), 'inert refused: planes that are (3, n)' )
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_p=pp, plane_n=reshape([ 0.0_R8, 1.0_R8, 0.0_R8, 1.0_R8 ], [2,2]) )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( pi_ == SENT ), 'inert refused: 1 plane point and 2 normals' )
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_p=reshape([ QNAN, 0.0_R8 ], [2,1]), plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. all( pi_ == SENT ), 'inert refused: a plane point that is NaN' )
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_p=pp, plane_n=reshape([ PINF, 0.0_R8 ], [2,1]) )
    call check ( st%code == MORPH_ERR_INPUT .and. all( pi_ == SENT ) .and. says( st, 'not finite' ), &
                 'inert refused: a normal that is infinite' )
    call Morph_LS_Inert_Field ( grid, pi_, st, plane_p=pp, plane_n=reshape([ 0.0_R8, 0.0_R8 ], [2,1]) )
    call check ( st%code == MORPH_ERR_INPUT .and. all( pi_ == SENT ), 'inert refused: a normal of length zero' )
    call Morph_LS_Inert_Unit ( reshape([ 3.0_R8, 4.0_R8, PINF, 0.0_R8, 0.0_R8, 0.0_R8 ], [2,3]), u3, kb )
    call check ( kb == 2, 'the unit normals name the first plane whose normal is infinite' )
    call make_front ( reshape([ 0.0_R8, 0.0_R8 ], [2,1]), reshape([ integer(I4) :: ], [2,0]), fe )
    call Morph_LS_Inert_Field ( grid, pi_, st, casing=fe )
    call check ( st%code == MORPH_ERR_INPUT .and. all( pi_ == SENT ) .and. says( st, 'casing is empty' ), &
                 'inert refused: an empty casing (its own message)' )
    ! from x = 1/4 to -4: nodes beyond the start only (t = 0 without prev)
    call make_front ( reshape([ 0.25_R8, 0.25_R8, -4.0_R8, 0.25_R8 ], [2,2]), chain(2, .false.), fs )
    call Morph_LS_Inert_Field ( grid, pi_, st, casing=fs )
    call check ( st%code == MORPH_ERR_INPUT .and. all( pi_ == SENT ), &
                 'inert refused: a casing whose start lies inside the grid (nodes beyond it)' )
    ! from x = 4 to -1/2: nodes beyond the end only (t = 1 without next)
    call make_front ( reshape([ 4.0_R8, 0.25_R8, -0.5_R8, 0.25_R8 ], [2,2]), chain(2, .false.), fs )
    call Morph_LS_Inert_Field ( grid, pi_, st, casing=fs )
    call check ( st%code == MORPH_ERR_INPUT .and. all( pi_ == SENT ), &
                 'inert refused: a casing whose end lies inside the grid (nodes beyond it)' )
  end subroutine inert_refusals


  ! ------------------------------------------------------------- start-up

  !> The straight front y = -1/8 from x = -2 to x = 2, NSF segments of LS, a
  !> break at the interface vertex x = 0; material 1 for x < 0, 2 for x > 0;
  !> per segment the mean of the material's line A + B x and the slope B.
  subroutine straight ( f, dval, dg, smat, uni )
    type(morph_ls_front_t),   intent(out) :: f
    real(R8), allocatable,    intent(out) :: dval(:), dg(:)
    integer(I4), allocatable, intent(out) :: smat(:)
    logical,                  intent(in)  :: uni
    real(R8)    :: x(2,NSF+1), xc
    logical     :: brk(NSF+1)
    integer(I4) :: k
    do k = 1, NSF + 1
      x(1,k) = -2.0_R8 + real(k-1, R8)*LS
      x(2,k) = -0.125_R8
    enddo
    brk = .false.
    brk(NSF/2 + 1) = .true.
    call make_front ( x, chain(NSF+1, .false.), f, brk )
    allocate( dval(NSF), dg(NSF), smat(NSF) )
    do k = 1, NSF
      xc = x(1,k) + 0.5_R8*LS
      if ( k <= NSF/2 ) then
        smat(k) = 1
        dval(k) = A1 + B1*xc
        dg(k)   = B1
        if ( uni ) dval(k) = 0.75_R8
      else
        smat(k) = 2
        dval(k) = A2 + B2*xc
        dg(k)   = B2
        if ( uni ) dval(k) = 0.375_R8
      endif
      if ( uni ) dg(k) = 0.0_R8
    enddo
  end subroutine straight


  !> The nearest point of each node on the straight front, as the caller's
  !> tree and vertex rule give it: the segment of x, a node on a vertex
  !> taken as the end (t = 1) of the segment before it; phi0 = 1/8 + y.
  subroutine nearest_straight ( grid, cps, cpt, phi0 )
    type(morph_ls_grid_t),    intent(in)  :: grid
    integer(I4), allocatable, intent(out) :: cps(:,:,:)
    real(R8),    allocatable, intent(out) :: cpt(:,:,:), phi0(:,:,:)
    integer(I4) :: i, j, k, s
    real(R8)    :: qx, qy, xa
    allocate( cps(NBN, NBN, size(grid%blk)), cpt(NBN, NBN, size(grid%blk)), phi0(NBN, NBN, size(grid%blk)) )
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          s  = ceiling( (qx + 2.0_R8) / LS )
          if ( s < 1 ) s = 1
          xa = -2.0_R8 + real(s-1, R8)*LS
          cps(i,j,k)  = s
          cpt(i,j,k)  = (qx - xa) / LS
          phi0(i,j,k) = 0.125_R8 + qy
        enddo
      enddo
    enddo
  end subroutine nearest_straight


  !> nmat by rule: 1 everywhere, 2 everywhere, the side (1 for x <= 0), 0, 3.
  function materials ( grid, rule ) result ( nm )
    type(morph_ls_grid_t), intent(in) :: grid
    integer(I4),           intent(in) :: rule
    integer(I4), allocatable :: nm(:,:,:)
    integer(I4) :: i, j, k
    real(R8)    :: qx, qy
    allocate( nm(NBN, NBN, size(grid%blk)) )
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          select case ( rule )
          case ( 3 )
            nm(i,j,k) = 2
            if ( qx <= 0.0_R8 ) nm(i,j,k) = 1
          case ( 4 )
            nm(i,j,k) = 0
          case ( 5 )
            nm(i,j,k) = 3
          case ( 6 )
            nm(i,j,k) = 2
            if ( qx <= 0.0_R8 ) nm(i,j,k) = 1
            if ( mod(nint((qx - X0(1))/H), 2) == 0 ) nm(i,j,k) = 3
          case default
            nm(i,j,k) = rule
          end select
        enddo
      enddo
    enddo
  end function materials


  subroutine startup_straight ()
    type(morph_ls_grid_t)  :: grid
    type(morph_ls_front_t) :: f
    type(morph_status_t)   :: st
    real(R8),    allocatable :: dval(:), dg(:), cpt(:,:,:), phi0(:,:,:), phi(:,:,:)
    integer(I4), allocatable :: smat(:), cps(:,:,:), nm3(:,:,:)
    integer(I4) :: i, j, k, nf, rule, nother, nvert
    real(R8)    :: qx, qy, want
    logical     :: ok, okv
    call one_grid ( grid )
    call straight ( f, dval, dg, smat, .false. )
    call nearest_straight ( grid, cps, cpt, phi0 )
    allocate( phi(NBN, NBN, size(grid%blk)) )
    do rule = 1, 3
      phi = SENT
      nf  = -1
      call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, materials(grid, rule), phi0, phi, nf, st )
      ok = st%ok() .and. nf == 0
      okv = .true.
      nother = 0
      nvert  = 0
      do k = 1, size(grid%blk)
        do j = 1, NBN
          do i = 1, NBN
            call node ( grid, i, j, k, qx, qy )
            if ( rule == 1 .or. ( rule == 3 .and. qx <= 0.0_R8 ) ) then
              want = A1 + B1*qx
            else
              want = A2 + B2*qx
            endif
            ok = ok .and. same1( phi(i,j,k), phi0(i,j,k) + want )
            if ( smat(cps(i,j,k)) /= materials_at(rule, qx) ) nother = nother + 1
            if ( qx == 0.0_R8 ) then
              nvert = nvert + 1
              okv = okv .and. same1( phi(i,j,k), phi0(i,j,k) + want )
            endif
          enddo
        enddo
      enddo
      select case ( rule )
      case ( 1 )
        call check ( ok .and. nother > 0, 'material 1 everywhere: every node on its line A1 + B1 x, ' // &
                     itoa(nother) // ' of them through the walk backward across the interface, no fallback' )
      case ( 2 )
        call check ( ok .and. nother > 0, 'material 2 everywhere: every node on its line A2 + B2 x, ' // &
                     itoa(nother) // ' of them through the walk forward across the interface, no fallback' )
        call check ( okv .and. nvert > 0, itoa(nvert) // ' nodes on the interface vertex (t = 1 of the ' // &
                     'material-1 segment, arc 0): A2, bit for bit' )
      case ( 3 )
        call check ( ok .and. nother == 0, 'the material of the side (x <= 0 is 1): every node on its own ' // &
                     'line, no walk, no fallback' )
      end select
    enddo
    ! uniform per material: phi0 + c t0
    call straight ( f, dval, dg, smat, .true. )
    phi = SENT
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, materials(grid, 3), phi0, phi, nf, st )
    ok = st%ok() .and. nf == 0
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          want = 0.375_R8
          if ( qx <= 0.0_R8 ) want = 0.75_R8
          ok = ok .and. same1( phi(i,j,k), phi0(i,j,k) + want )
        enddo
      enddo
    enddo
    call check ( ok, 'a displacement uniform per material: phi = phi0 + c t0 of the node''s material, bit for bit' )
    ! material 0 (not counted) and a material that no segment has (counted)
    call straight ( f, dval, dg, smat, .false. )
    phi = SENT
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, materials(grid, 4), phi0, phi, nf, st )
    ok = st%ok() .and. nf == 0
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          want = A2 + B2*qx
          if ( qx <= 0.0_R8 ) want = A1 + B1*qx
          ok = ok .and. same1( phi(i,j,k), phi0(i,j,k) + want )
        enddo
      enddo
    enddo
    call check ( ok, 'material 0: the nearest segment''s own line, not counted' )
    phi = SENT
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, materials(grid, 5), phi0, phi, nf, st )
    write(*,'(A,I0,A,I0,A)') '      material 3: ', nf, ' fallbacks for ', NBN*NBN*size(grid%blk), ' nodes'
    call check ( st%ok() .and. nf == NBN*NBN*size(grid%blk), 'material 3, on no segment: one fallback per node' )
    ! material 3 on every other column, the side's elsewhere: fallbacks and plain nodes mixed in every block
    nm3 = materials(grid, 6)
    phi = SENT
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm3, phi0, phi, nf, st )
    ok = st%ok() .and. nf == count(nm3 == 3) .and. count(nm3 == 3) < size(nm3)
    do k = 1, size(grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          call node ( grid, i, j, k, qx, qy )
          want = A2 + B2*qx
          if ( qx <= 0.0_R8 ) want = A1 + B1*qx
          ok = ok .and. same1( phi(i,j,k), phi0(i,j,k) + want )
        enddo
      enddo
    enddo
    write(*,'(A,I0,A,I0,A)') '      mixed: ', nf, ' fallbacks for ', size(nm3), ' nodes'
    call check ( ok, 'material 3 on every other column: the fallbacks counted node by node, every node on ' // &
                 'its own line' )
  end subroutine startup_straight


  integer(I4) function materials_at ( rule, qx )
    integer(I4), intent(in) :: rule
    real(R8),    intent(in) :: qx
    materials_at = rule
    if ( rule == 3 ) then
      materials_at = 2
      if ( qx <= 0.0_R8 ) materials_at = 1
    endif
  end function materials_at


  !> A closed front of six segments of 1/4 around the rectangle (0,0),
  !> (1/2,1/4); materials 1 2 2 2 1 1, values 1 .. 6, slope 0 except where
  !> said.
  subroutine startup_ring ()
    type(morph_ls_front_t) :: f, fo
    real(R8)    :: x(2,6), dval(6), dg(6), dn
    integer(I4) :: smat(6), k
    logical     :: fell, ok
    x = reshape([ 0.0_R8, 0.0_R8, 0.25_R8, 0.0_R8, 0.5_R8, 0.0_R8, 0.5_R8, 0.25_R8, 0.25_R8, 0.25_R8, &
                  0.0_R8, 0.25_R8 ], [2,6])
    call make_front ( x, chain(6, .true.), f )
    smat = [ 1, 2, 2, 2, 1, 1 ]
    dval = [ (real(k, R8), k = 1, 6) ]
    dg   = 0.0_R8
    call Morph_LS_Startup_Value ( f, dval, dg, smat, 3, 0.5_R8, 1, dn, fell )
    call check ( same1( dn, 1.0_R8 ) .and. .not. fell, 'a closed front, the arc equal both ways (3/8): ' // &
                 'the walk backward wins (segment 1, not 5)' )
    call Morph_LS_Startup_Value ( f, dval, dg, smat, 3, 0.75_R8, 1, dn, fell )
    call check ( same1( dn, 5.0_R8 ) .and. .not. fell, 'the forward arc shorter (5/16 against 7/16): segment 5' )
    call Morph_LS_Startup_Value ( f, dval, dg, smat, 3, 0.25_R8, 1, dn, fell )
    call check ( same1( dn, 1.0_R8 ) .and. .not. fell, 'the backward arc shorter (5/16 against 7/16): segment 1' )
    dg(1) = 2.0_R8
    dg(5) = 4.0_R8
    call Morph_LS_Startup_Value ( f, dval, dg, smat, 2, 0.5_R8, 1, dn, fell )
    ok = same1( dn, 1.0_R8 + 2.0_R8*(0.125_R8 + 0.125_R8) ) .and. .not. fell
    call Morph_LS_Startup_Value ( f, dval, dg, smat, 4, 0.5_R8, 1, dn, fell )
    ok = ok .and. same1( dn, 5.0_R8 - 4.0_R8*(0.125_R8 + 0.125_R8) ) .and. .not. fell
    call check ( ok, 'the extended line: backward dval + dg (L/2 + arc), forward dval - dg (L/2 + arc)' )
    call Morph_LS_Startup_Value ( f, dval, dg, smat, 3, 0.5_R8, 7, dn, fell )
    call check ( fell .and. same1( dn, 3.0_R8 ), 'a closed front without the material: a fallback, ' // &
                 'the segment''s own value, the walk stopped after ns steps' )
    ! an open chain 1 2 2 2: from segment 3 at t = 3/4, material 1 only backward (7/16), the forward walk
    ! reaching the open end after the shorter arc 5/16
    call make_front ( reshape([ 0.0_R8, 0.0_R8, 0.25_R8, 0.0_R8, 0.5_R8, 0.0_R8, 0.75_R8, 0.0_R8, 1.0_R8, 0.0_R8 ], &
                      [2,5]), chain(5, .false.), fo )
    dg = 0.0_R8
    dg(1) = 2.0_R8
    call Morph_LS_Startup_Value ( fo, dval(1:4), dg(1:4), [ 1, 2, 2, 2 ], 3, 0.75_R8, 1, dn, fell )
    call check ( same1( dn, 1.0_R8 + 2.0_R8*(0.125_R8 + 0.4375_R8) ) .and. .not. fell, 'an open chain, the ' // &
                 'material only backward: segment 1 extended, though the forward arc to the open end is shorter' )
  end subroutine startup_ring


  !> The field at a point: the scenes of the header. Every coordinate,
  !> length and value is dyadic but the corner's radial gradient, two
  !> correctly rounded quotients, and the pseudo-normal's 1/sqrt(2).
  subroutine startup_point ()
    type(morph_ls_grid_t)  :: grid
    type(morph_ls_front_t) :: f, fl, fc, ff, f3, none
    type(morph_aabb_t)     :: tf, tl, tc, tff, t3, tn
    type(morph_status_t)   :: st
    real(R8),    allocatable :: dval(:), dg(:), cpt(:,:,:), phi0(:,:,:), phi(:,:,:)
    integer(I4), allocatable :: smat(:), cps(:,:,:), nm(:,:,:)
    real(R8)    :: v, gx, gy, qx, qy, no(0)
    integer(I4) :: i, j, k, nf, rule, nbad, ino(0)
    real(R8), parameter :: XP = -0.4375_R8, XW = 0.3125_R8

    call straight ( f, dval, dg, smat, .false. )
    call Morph_AABB_Build ( tf, f, st )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 1, XP, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 + (A1 + B1*XP) ) .and. same1( gx, B1 ) .and. same1( gy, 1.0_R8 ), &
                 'the field at a point above the straight front, its own material: phi0 + its line, the gradient (B1, 1)' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 1, XP, -0.375_R8, v, gx, gy )
    call check ( same1( v, -0.25_R8 + (A1 + B1*XP) ) .and. same1( gx, B1 ) .and. same1( gy, 1.0_R8 ), &
                 'the field at a point below the front (phi0 < 0): the same gradient (B1, 1)' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 1, XP, -0.125_R8, v, gx, gy )
    call check ( same1( v, A1 + B1*XP ) .and. same1( gx, B1 ) .and. same1( gy, 1.0_R8 ), &
                 'the field at a point on the front: its line, the segment''s normal and the slope' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 1, -0.5_R8, -0.125_R8, v, gx, gy )
    call check ( same1( v, A1 + B1*(-0.5_R8) ) .and. same1( gx, 0.0_R8 ) .and. same1( gy, 1.0_R8 ), &
                 'the field on a vertex of the front: its line, the pseudo-normal over its length, no slope' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 1, -0.5_R8, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 + (A1 + B1*(-0.5_R8)) ) .and. same1( gx, 0.0_R8 ) .and. same1( gy, 1.0_R8 ), &
                 'the field above a vertex of the front: the gradient of phi0 alone' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 1, XW, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 + (A1 + B1*XW) ) .and. same1( gx, B1 ) .and. same1( gy, 1.0_R8 ), &
                 'the field at a point of material 1 over the other material''s side: the walk backward, the slope B1 ' // &
                 'of the segment it ends on' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 2, -XW, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 + (A2 + B2*(-XW)) ) .and. same1( gx, B2 ) .and. same1( gy, 1.0_R8 ), &
                 'the field at a point of material 2 over the other material''s side: the walk forward, the slope B2' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 0, XW, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 + (A2 + B2*XW) ) .and. same1( gx, B2 ) .and. same1( gy, 1.0_R8 ), &
                 'the field at a point of material 0: the nearest segment''s line and slope' )
    call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, 3, XW, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 + (A2 + B2*XW) ) .and. same1( gx, B2 ) .and. same1( gy, 1.0_R8 ), &
                 'the field at a point of a material no segment has: the nearest segment''s line and slope' )

    call make_front ( reshape([ -2.0_R8, -0.25_R8, 2.0_R8, -0.25_R8 ], [2,2]), chain(2, .false.), fl )
    call Morph_AABB_Build ( tl, fl, st )
    call Morph_LS_Startup_Point ( fl, tl, f, tf, dval, dg, smat, 1, XP, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.5_R8 + (A1 + B1*XP) ) .and. same1( gx, B1 ) .and. same1( gy, 1.0_R8 ), &
                 'the field with the line y = -1/4 as the extended front: phi0 from it, D from the initial front' )

    call make_front ( reshape([ -1.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, -1.0_R8 ], [2,3]), chain(3, .false.), fc )
    call Morph_AABB_Build ( tc, fc, st )
    call Morph_LS_Startup_Point ( fc, tc, fc, tc, [ 0.5_R8, 1.0_R8 ], [ 0.25_R8, 0.25_R8 ], [ 1, 1 ], 1, &
                                  0.375_R8, 0.5_R8, v, gx, gy )
    call check ( same1( v, 0.625_R8 + 0.625_R8 ) .and. same1( gx, 0.375_R8/0.625_R8 ) .and. same1( gy, 0.5_R8/0.625_R8 ), &
                 'the field in the fan of a square corner, 5/8 from it, on the first segment''s side of the bisector: ' // &
                 'the distance plus that segment''s D at the vertex, the radial gradient, no slope' )
    call Morph_LS_Startup_Point ( fc, tc, fc, tc, [ 0.5_R8, 1.0_R8 ], [ 0.25_R8, 0.25_R8 ], [ 1, 1 ], 1, &
                                  0.5_R8, 0.375_R8, v, gx, gy )
    call check ( same1( v, 0.625_R8 + 0.875_R8 ) .and. same1( gx, 0.5_R8/0.625_R8 ) .and. same1( gy, 0.375_R8/0.625_R8 ), &
                 'the field in the fan on the second segment''s side of the bisector: that segment''s D at the vertex' )
    call Morph_LS_Startup_Point ( fc, tc, fc, tc, [ 0.5_R8, 1.0_R8 ], [ 0.25_R8, 0.25_R8 ], [ 1, 1 ], 1, &
                                  0.0_R8, 0.0_R8, v, gx, gy )
    call check ( same1( v, 0.625_R8 ) .and. same1( gx, 1.0_R8/sqrt(2.0_R8) ) .and. same1( gy, 1.0_R8/sqrt(2.0_R8) ), &
                 'the field on the corner''s vertex: the first segment''s D there (a tie: the lower segment), the ' // &
                 'pseudo-normal (1, 1) over its length' )
    call Morph_LS_Startup_Point ( fc, tc, fc, tc, [ 0.5_R8, 1.0_R8 ], [ 0.25_R8, 0.25_R8 ], [ 1, 1 ], 1, &
                                  0.0_R8, -1.0_R8, v, gx, gy )
    call check ( same1( v, 1.125_R8 ) .and. same1( gx, 1.0_R8 ) .and. same1( gy, 0.0_R8 ), &
                 'the field on the front''s last vertex: the last segment''s D at its end, that vertex''s own normal (1, 0)' )
    call Morph_LS_Startup_Point ( fc, tc, fc, tc, [ 0.5_R8, 1.0_R8 ], [ 0.25_R8, 0.25_R8 ], [ 1, 1 ], 1, &
                                  -1.0_R8, 0.0_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 ) .and. gx == 0.0_R8 .and. same1( gy, 1.0_R8 ), &
                 'the field on the front''s first vertex: the first segment''s D at its start, that vertex''s own normal (0, 1)' )
    call Morph_LS_Startup_Point ( fc, tc, fc, tc, [ 0.5_R8, 1.0_R8 ], [ 0.25_R8, 0.25_R8 ], [ 1, 1 ], 1, &
                                  0.0_R8, -0.5_R8, v, gx, gy )
    call check ( same1( v, 1.0_R8 ) .and. same1( gx, 1.0_R8 ) .and. same1( gy, -0.25_R8 ), &
                 'the field on the middle of the segment after the corner: that segment''s normal (1, 0), not the ' // &
                 'corner''s, and its slope along it' )
    call Morph_LS_Startup_Point ( fc, tc, fc, tc, [ 0.5_R8, 1.0_R8 ], [ 0.25_R8, 0.25_R8 ], [ 1, 1 ], 1, &
                                  -0.25_R8, -0.5_R8, v, gx, gy )
    call check ( same1( v, -0.25_R8 + 1.0_R8 ) .and. same1( gx, 1.0_R8 ) .and. same1( gy, -0.25_R8 ), &
                 'the field inside the solid''s corner: the nearer segment, its normal reversed (phi0 < 0) and its ' // &
                 'slope along it' )

    call make_front ( reshape([ -1.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [2,3]), chain(3, .false.), ff )
    call Morph_AABB_Build ( tff, ff, st )
    call Morph_LS_Startup_Point ( ff, tff, ff, tff, [ 0.5_R8, 0.5_R8 ], [ 0.0_R8, 0.0_R8 ], [ 1, 1 ], 1, &
                                  0.0_R8, 0.0_R8, v, gx, gy )
    call check ( same1( v, 0.5_R8 ) .and. gx == 0.0_R8 .and. same1( abs(gy), 1.0_R8 ), &
                 'the field on the vertex of a front folded back on itself (a pseudo-normal of length 0): a segment''s normal' )

    call make_front ( reshape([ -1.0_R8, 0.0_R8, 0.0_R8, 0.0_R8, 1.0_R8, 0.0_R8, 2.0_R8, 0.0_R8 ], [2,4]), chain(4, .false.), &
                      f3, [ .false., .true., .true., .false. ] )
    call Morph_AABB_Build ( t3, f3, st )
    call Morph_LS_Startup_Point ( f3, t3, f3, t3, [ 0.5_R8, 9.0_R8, 2.0_R8 ], [ 0.25_R8, 0.0_R8, -0.5_R8 ], [ 1, 2, 1 ], 1, &
                                  0.25_R8, 0.5_R8, v, gx, gy )
    call check ( same1( v, 0.5_R8 + (0.5_R8 + 0.25_R8*0.75_R8) ) .and. same1( gx, 0.25_R8 ) .and. same1( gy, 1.0_R8 ), &
                 'the field between two stretches of its material, nearer to the one behind: that one''s line and slope' )
    call Morph_LS_Startup_Point ( f3, t3, f3, t3, [ 0.5_R8, 9.0_R8, 2.0_R8 ], [ 0.25_R8, 0.0_R8, -0.5_R8 ], [ 1, 2, 1 ], 1, &
                                  0.75_R8, 0.5_R8, v, gx, gy )
    call check ( same1( v, 0.5_R8 + (2.0_R8 + 0.5_R8*0.75_R8) ) .and. same1( gx, -0.5_R8 ) .and. same1( gy, 1.0_R8 ), &
                 'the field between two stretches of its material, nearer to the one ahead: that one''s line and slope' )

    call Morph_AABB_Build ( tn, none, st )
    call Morph_LS_Startup_Point ( none, tn, f, tf, dval, dg, smat, 1, XP, 0.25_R8, v, gx, gy )
    call check ( same1( v, huge(1.0_R8) ) .and. same1( gx, B1 ) .and. same1( gy, 0.0_R8 ), &
                 'the field with no extended front: phi0 huge, the slope alone' )
    call Morph_LS_Startup_Point ( f, tf, none, tn, no, no, ino, 1, XP, 0.25_R8, v, gx, gy )
    call check ( same1( v, 0.375_R8 ) .and. same1( gx, 0.0_R8 ) .and. same1( gy, 1.0_R8 ), &
                 'the field with no initial front: phi0 and its gradient' )

    call one_grid ( grid )
    call nearest_straight ( grid, cps, cpt, phi0 )
    allocate( phi(NBN, NBN, size(grid%blk)) )
    nbad = 0
    do rule = 3, 6, 3
      nm = materials(grid, rule)
      nf = -1
      call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm, phi0, phi, nf, st )
      if ( .not. st%ok() ) nbad = nbad + 1
      do k = 1, size(grid%blk)
        do j = 1, NBN
          do i = 1, NBN
            call node ( grid, i, j, k, qx, qy )
            call Morph_LS_Startup_Point ( f, tf, f, tf, dval, dg, smat, nm(i,j,k), qx, qy, v, gx, gy )
            if ( .not. same1( v, phi(i,j,k) ) ) nbad = nbad + 1
          enddo
        enddo
      enddo
    enddo
    call check ( nbad == 0, 'the field at every node of the grid, with its material (by its side, and with a material no ' // &
                 'segment has): the value of Morph_LS_Startup_Field, bit for bit' )
  end subroutine startup_point


  !> A one-rank grid with no active block.
  subroutine empty_grid ( grid )
    type(morph_ls_grid_t), intent(out) :: grid
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t) :: st
    integer(I4) :: b
    call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=[ (.false., b = 1, NB) ], &
                              x0=X0 )
    if ( .not. st%ok() .or. size(grid%blk) /= 0 ) call check ( .false., 'the empty test grid' )
  end subroutine empty_grid


  subroutine startup_refusals ()
    type(morph_ls_grid_t)  :: grid, g0, ge
    type(morph_ls_front_t) :: f, fe
    type(morph_status_t)   :: st
    real(R8),    allocatable :: dval(:), dg(:), cpt(:,:,:), phi0(:,:,:), phi(:,:,:), c2(:,:,:), e0(:,:,:), e1(:,:,:), e2(:,:,:)
    integer(I4), allocatable :: smat(:), cps(:,:,:), nm(:,:,:), s2(:,:,:), ei(:,:,:), ej(:,:,:)
    integer(I4) :: nf
    call one_grid ( grid )
    call straight ( f, dval, dg, smat, .false. )
    call nearest_straight ( grid, cps, cpt, phi0 )
    nm = materials(grid, 3)
    allocate( phi(NBN, NBN, size(grid%blk)) )
    phi = SENT
    nf  = -7
    call Morph_LS_Startup_Field ( g0, f, dval, dg, smat, cps, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7 .and. &
                 says( st, 'not initialised' ), 'start-up refused: a grid not initialised (its own message: ' // &
                 'the shape refusal has the same code)' )
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm, phi0(:,:,2:), phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: phi0 of another shape' )
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps(:,:,2:), cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: cps of another shape' )
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt(:,:,2:), nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: cpt of another shape' )
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm(:,:,2:), phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: nmat of another shape' )
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm, phi0, phi(:,:,2:), nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: phi of another shape' )
    call Morph_LS_Startup_Field ( grid, f, dval(2:), dg, smat, cps, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: one value fewer than segments' )
    call Morph_LS_Startup_Field ( grid, f, dval, dg(2:), smat, cps, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: one slope fewer than segments' )
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat(2:), cps, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: one material fewer than segments' )
    ! on a rank without active blocks, so that no nearest segment is out of 1..0 and only this refusal decides
    call make_front ( reshape([ 0.0_R8, 0.0_R8 ], [2,1]), reshape([ integer(I4) :: ], [2,0]), fe )
    call empty_grid ( ge )
    allocate( e0(NBN, NBN, 0), e1(NBN, NBN, 0), e2(NBN, NBN, 0), ei(NBN, NBN, 0), ej(NBN, NBN, 0) )
    call Morph_LS_Startup_Field ( ge, fe, dval(1:0), dg(1:0), smat(1:0), ei, e0, ej, e1, e2, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. nf == -7, 'start-up refused: an empty front (on a rank ' // &
                 'without active blocks: no other refusal applies)' )
    dval(3) = QNAN
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a value that is NaN' )
    dval(3) = 0.0_R8
    dg(4) = PINF
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a slope that is infinite' )
    dg(4) = 0.0_R8
    s2 = cps
    s2(3,4,1) = 0
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, s2, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a nearest segment 0' )
    s2(3,4,1) = NSF + 1
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, s2, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a nearest segment ns + 1' )
    c2 = cpt
    c2(2,2,2) = 1.5_R8
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, c2, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a parameter 1.5' )
    c2(2,2,2) = -0.25_R8
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, c2, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a parameter -1/4' )
    c2(2,2,2) = QNAN
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, c2, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a parameter that is NaN' )
    nm(1,1,1) = -1
    call Morph_LS_Startup_Field ( grid, f, dval, dg, smat, cps, cpt, nm, phi0, phi, nf, st )
    call check ( st%code == MORPH_ERR_INPUT .and. all( phi == SENT ) .and. nf == -7, &
                 'start-up refused: a negative material' )
  end subroutine startup_refusals


  ! ------------------------------------------------------------ the ranks

  !> n ranks, block b on rank mod(5 b, n): the inert field (casing and planes)
  !> and the start-up (material 2 everywhere) of each rank against one rank's.
  subroutine ranks ( n )
    integer(I4), intent(in) :: n
    type(morph_sim_world_t), target :: world
    type(morph_ls_grid_t)  :: g1
    type(morph_ls_front_t) :: fc, f
    type(morph_status_t)   :: st, st1
    real(R8),    allocatable :: dval(:), dg(:), cpt(:,:,:), phi0(:,:,:), p1(:,:,:), q1(:,:,:)
    integer(I4), allocatable :: smat(:), cps(:,:,:)
    real(R8)    :: pp(2,2), pn(2,2)
    logical     :: act(NB), oks(0:n-1)
    integer(I4) :: own(NB), b, nbr(0:n-1), nf1

    act = pattern()
    do b = 1, NB
      own(b) = mod(5*b, n)
    enddo
    pp = reshape([ 1.0_R8, 0.0_R8, 0.0_R8, -0.5_R8 ], [2,2])
    pn = reshape([ -2.0_R8, 0.0_R8, 0.0_R8, 4.0_R8 ], [2,2])
    call one_grid ( g1 )
    call line_casing ( fc )
    call straight ( f, dval, dg, smat, .false. )
    call nearest_straight ( g1, cps, cpt, phi0 )
    allocate( p1(NBN, NBN, size(g1%blk)), q1(NBN, NBN, size(g1%blk)) )
    call Morph_LS_Inert_Field ( g1, p1, st1, casing=fc, plane_p=pp, plane_n=pn )
    call Morph_LS_Startup_Field ( g1, f, dval, dg, smat, cps, cpt, materials(g1, 2), phi0, q1, nf1, st1 )
    call world%init ( n, st )
    oks = .false.
    nbr = -1
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_ls_grid_t) :: gr
      type(morph_status_t)  :: s
      real(R8),    allocatable :: v(:,:,:), w(:,:,:), ct(:,:,:), ph0(:,:,:)
      integer(I4), allocatable :: cs(:,:,:)
      integer(I4) :: tt, k, nf
      logical     :: ok
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call Morph_LS_Grid_Init ( gr, NBN, NBLK, H, own, ex, s, active=act, x0=X0 )
      ok = s%ok()
      if ( ok ) then
        allocate( v(NBN, NBN, size(gr%blk)), w(NBN, NBN, size(gr%blk)) )
        call nearest_straight ( gr, cs, ct, ph0 )
        v = SENT
        w = SENT
        call Morph_LS_Inert_Field ( gr, v, s, casing=fc, plane_p=pp, plane_n=pn )
        ok = s%ok()
        nf = -1
        call Morph_LS_Startup_Field ( gr, f, dval, dg, smat, cs, ct, materials(gr, 2), ph0, w, nf, s )
        ok = ok .and. s%ok() .and. nf == 0
        do k = 1, size(gr%blk)
          ok = ok .and. same3( v(:,:,k:k), p1(:,:,g1%slot(gr%blk(k)):g1%slot(gr%blk(k))) ) .and. &
                        same3( w(:,:,k:k), q1(:,:,g1%slot(gr%blk(k)):g1%slot(gr%blk(k))) )
        enddo
        nbr(tt) = size(gr%blk)
      endif
      oks(tt) = ok
    end block
    !$omp end parallel
    call check ( st%ok() .and. st1%ok() .and. all( oks ) .and. sum(nbr) == count(act), itoa(n) // &
                 ' simulated ranks: each rank''s blocks have the bits of one rank (inert field and start-up)' )
  end subroutine ranks

end program test_morph_ls_startup

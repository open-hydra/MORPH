!>@brief Unit test of the state of a regression for a restart
!> (Morph_Regression_State): a run that is interrupted, packed, freed,
!> unpacked and continued against the run that is not.
!>
!> THE SCENES, on the grid of the sub-steps' test (48 blocks of 8 x 8 nodes,
!> h = 1/32):
!>  * the port in a start: 64 sides round (0, 0.2), no body, a start's
!>    stroke of 2 h, a material no segment has at x > 0 (the start's field
!>    falls back there); 8 calls of up to 0.5 h, the first 4 inside the
!>    start; after the first call the caller makes the band's half width M
!>    12 (it was 10 at the start);
!>  * the island: the strip between its two mirror planes and a 16-gon of
!>    propellant that burns out, with its event, in a call that stops
!>    part way; 7 calls; after the second the caller lowers reinit_thr, and
!>    every sub-step reinitialises from there on;
!>  * half the grain in a start: under its casing of two segments, on a
!>    mirror plane, its convex corner held, a start's stroke of 2 h; 13
!>    calls, through the event of its span beside the held corner; its
!>    vertices are numbered against the chain (vertex v is node
!>    nv + 1 - v);
!>  * the grain on a plane that is no mirror, a corner held, of material 3
!>    (the materials of its segments are not their kinds): 12 calls, with
!>    reinitialisations, nodes that pass an anchor, and its event; its
!>    first vertex is in no segment (vertex v is node v - 1);
!>  * a tooth tapered 2.5 degrees between the mirror planes, 12 h tall, its
!>    top 6 h wide: 5 calls of 0.7 h; after the second the caller makes
!>    fin_angle 3 degrees (it was 2 at the start): the fin's event in call
!>    4 and again in call 5, a state restarted after the change continues
!>    with 3 degrees (fin_angle packed and unpacked).
!>
!> WHAT IS CHECKED, in each scene:
!>  - the state packed after the start and after every call is read here,
!>    integer by integer and real by real, in the order the module's header
!>    gives, against the scene's own arguments and the regression's
!>    components (the bits of the reals); its check value is computed here;
!>  - packing changes nothing: twice the same arrays, and a run that packs
!>    only at its end ends in the same state;
!>  - from the state of every call k = 0 .. N - 1: unpacked (over a
!>    regression still started every other time), packed again the same
!>    arrays; then the calls k + 1 .. N give, after each, the state, the
!>    fraction, the status and the events of the run that was not
!>    interrupted, bit for bit. The changes of the parameters made by the
!>    caller are made once, after their call: a restart from a later state
!>    has them from the state alone.
!> A regression whose history is written here, every value another (the
!> sums, the counts, D, every component of the wall nodes, the
!> parameters), inside the start and past it: packed, read here in the
!> order of the header, unpacked and packed again the same. The scenes
!> leave most counts at 0 and most flags false: here no two places of the
!> arrays can be taken one for the other.
!> On 2 to 4 simulated ranks (the port in a start, the island): the state
!> packed on every rank is that of one rank; unpacked on another split of
!> the blocks, the calls that follow give the states of one rank; a rank
!> given another state, or one changed after it was packed, and all refuse.
!> The refusals of the module's header, each with a state made here for it
!> (its check value right where the refusal is not the check value's); the
!> exchange failing at each call of the pack and of the unpack in turn.
module test_morph_regression_state_mat
  use iso_fortran_env, only: I4 => int32, R8 => real64
contains
  pure integer(I4) function mat_at ( x, y )
    real(R8), intent(in) :: x, y
    mat_at = 1
    if ( x /= x .or. y /= y ) mat_at = 0
  end function mat_at
  !> Material 2 at x > 0: on a wall of material 1 alone, one no segment has.
  pure integer(I4) function mat_two ( x, y )
    real(R8), intent(in) :: x, y
    mat_two = 1
    if ( x > 0.0_R8 ) mat_two = 2
    if ( x /= x .or. y /= y ) mat_two = 0
  end function mat_two
  !> Material 3 everywhere: that of the grain on a plane.
  pure integer(I4) function mat_three ( x, y )
    real(R8), intent(in) :: x, y
    mat_three = 3
    if ( x /= x .or. y /= y ) mat_three = 0
  end function mat_three
end module test_morph_regression_state_mat


!> A serial exchange that fails at a chosen call of each kind.
module test_morph_regression_state_fex
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,  only: morph_exchange_serial_t
  implicit none
  private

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

end module test_morph_regression_state_fex


program test_morph_regression_state
  use iso_fortran_env,     only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_Events
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Distance
  use Morph_Regression
  use Morph_Regression_Substep
  use Morph_Regression_State
  use test_morph_regression_state_mat
  use test_morph_regression_state_fex
  !$ use omp_lib

  implicit none

  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -1.0_R8, -0.5_R8 ]
  real(R8),    parameter :: PI      = 3.14159265358979323846_R8
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 8, 6 ]
  integer(I4), parameter :: NB      = NBLK(1)*NBLK(2)
  integer(I4), parameter :: OWN1(NB) = 0
  integer(I4), parameter :: NSC     = 5            ! the scenes
  integer(I4), parameter :: MAXC    = 13           ! the calls of a scene, at most
  integer(I4), parameter :: MAXE    = 4            ! the events of a call kept
  !> the arrays of a state, as the module's header gives them: the mark (the
  !> bytes of MRST), the integers of the header, those of the sums, the real
  !> parameters, and the check value's place, multiplier and modulus
  integer(I4), parameter :: MARK = 1297240916, NHEAD = 21, NSUM = 17, NPAR = 9, KCHK = 5
  integer(I8), parameter :: FMUL = 65599_I8, FMOD = 2147483647_I8

  !> What a call leaves: the state, and what the call returned.
  type :: snap_t
    integer(I4), allocatable :: ints(:)
    real(R8),    allocatable :: reals(:)
    real(R8)    :: frac = -1.0_R8
    integer(I4) :: code = -1, nev = -1
    integer(I4) :: ecode(MAXE) = 0, eface(MAXE) = 0, ecount(MAXE) = 0
    logical     :: estops(MAXE) = .false.
    real(R8)    :: estroke(MAXE) = 0.0_R8
    logical     :: instart = .false.
  end type snap_t

  !> A scene: the arguments of its start, the displacement of each call, the
  !> calls, and the change of the parameters the caller makes after call kpar
  !> (chg 1: M = 12; chg 2: reinit_thr = 1e-9; chg 3: fin_angle = 3 degrees).
  type :: scene_t
    character(len=28)        :: name = ''
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    type(morph_ls_front_t)   :: fc
    logical                  :: hasc = .false.
    real(R8),    allocatable :: pp(:,:), pn(:,:), d(:)
    logical,     allocatable :: mir(:), hv(:)
    integer(I4)              :: mat = 1, ncalls = 0, kpar = 0, chg = 0
  end type scene_t

  type(morph_exchange_serial_t) :: ex
  type(scene_t) :: sc(NSC)
  type(snap_t)  :: sn(0:MAXC,NSC)
  integer(I4)   :: nfail, n, q

  nfail = 0
  write(*,'(A)') '== Morph regression state =='
  call scenes ()
  do q = 1, NSC
    call whole ( q )
    call restarts ( sc(q), sn(:,q) )
  enddo
  call patterned ()
  call refusals ()
  call exchange_fails ()
  n = 1
  !$ n = 0
  if ( n == 1 ) then
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  else
    do n = 2, 4
      call ranks ( n, sc(1), sn(:,1), 2 )
      call ranks ( n, sc(2), sn(:,2), 3 )
    enddo
  endif
  if ( nfail == 0 ) then
    write(*,'(A)') 'ALL PASS'
  else
    write(*,'(A,I0,A)') 'FAIL: ', nfail, ' checks'
    error stop 1
  endif

contains

  subroutine check ( ok, what )
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if ( ok ) then
      write(*,'(A,A)') '   PASS ', what
    else
      write(*,'(A,A)') '   FAIL ', what
      nfail = nfail + 1
    endif
  end subroutine check


  !> The parameters of the tests: a band of 10 h, off beyond 14 h, 2
  !> iterations of the reinitialisation (4 * 2 <= 10 - 2).
  function params () result ( par )
    type(morph_reg_params_t) :: par
    par%M            = 10.0_R8
    par%m_off        = 14.0_R8*H
    par%reinit_iters = 2
  end function params


  !> A round port of n sides, radius r0 about (xc, yc), the fluid inside.
  subroutine port_wall ( wall, xc, yc, r0, n )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(in)  :: xc, yc, r0
    integer(I4),          intent(in)  :: n
    integer(I4) :: k
    real(R8)    :: th
    allocate( wall%x(2,n), wall%seg(2,n), wall%kind(n), wall%mat(n) )
    do k = 1, n
      th = 2.0_R8*PI*real(k-1, R8)/real(n, R8)
      wall%x(:,k)   = [ xc + r0*cos(th), yc + r0*sin(th) ]
      wall%seg(:,k) = [ k, mod(k, n) + 1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine port_wall


  !> The strip at y = 0, 16 segments from x = -1/2 to 1/2, and a 16-gon of
  !> propellant of radius 3 h about (0, 1/2), the fluid outside.
  subroutine island_wall ( wall )
    type(morph_wall2d_t), intent(out) :: wall
    integer(I4) :: k
    real(R8)    :: th
    allocate( wall%x(2,33), wall%seg(2,32), wall%kind(32), wall%mat(32) )
    do k = 0, 16
      wall%x(:,k+1) = [ -0.5_R8 + real(k, R8)/16.0_R8, 0.0_R8 ]
    enddo
    do k = 1, 16
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    do k = 1, 16                                             ! clockwise: the fluid outside
      th = -2.0_R8*PI*real(k-1, R8)/16.0_R8
      wall%x(:,17+k)   = [ (3.0_R8*H)*cos(th), 0.5_R8 + (3.0_R8*H)*sin(th) ]
      wall%seg(:,16+k) = [ 17 + k, 17 + mod(k, 16) + 1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine island_wall


  !> A tooth 12 h tall between the mirror planes x = -+1/2, its base at y =
  !> 1/4, its top 6 h wide, its flanks tapered by a (rad): 12 sides along
  !> each part of the base and each flank, 6 along the top.
  subroutine tooth_wall ( wall, a )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(in)  :: a
    real(R8)    :: xb
    integer(I4) :: k
    xb = 3.0_R8*H + (12.0_R8*H)*tan(a)
    allocate( wall%x(2,55), wall%seg(2,54), wall%kind(54), wall%mat(54) )
    do k = 0, 12
      wall%x(:,k+1)  = [ -0.5_R8 + (0.5_R8 - xb)*(real(k, R8)/12.0_R8), 0.25_R8 ]
      wall%x(:,k+43) = [ xb + (0.5_R8 - xb)*(real(k, R8)/12.0_R8), 0.25_R8 ]
    enddo
    do k = 1, 11
      wall%x(:,k+13) = [ -xb + (xb - 3.0_R8*H)*(real(k, R8)/12.0_R8), 0.25_R8 + real(k, R8)*H ]
      wall%x(:,k+31) = [ 3.0_R8*H + (xb - 3.0_R8*H)*(real(k, R8)/12.0_R8), 0.625_R8 - real(k, R8)*H ]
    enddo
    do k = 0, 6
      wall%x(:,k+25) = [ -3.0_R8*H + real(k, R8)*H, 0.625_R8 ]
    enddo
    do k = 1, 54
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine tooth_wall


  !> The grain's wall from (1/2, 3/4) down to (1/2, 3/8), along y = 3/8 to
  !> (-1/2, 3/8) (to (0, 3/8) when half) and up to (-1/2, 3/4), nodes 1/16
  !> apart; segment ns + 1 - k from vertex k to k + 1.
  subroutine grain_wall ( wall, half )
    type(morph_wall2d_t), intent(out) :: wall
    logical,              intent(in)  :: half
    integer(I4) :: k, nv
    nv = 29
    if ( half ) nv = 15
    allocate( wall%x(2,nv), wall%seg(2,nv-1), wall%kind(nv-1), wall%mat(nv-1) )
    do k = 0, 6
      wall%x(:,k+1) = [ 0.5_R8, 0.75_R8 - real(k, R8)/16.0_R8 ]
    enddo
    do k = 1, merge(8, 16, half)
      wall%x(:,7+k) = [ 0.5_R8 - real(k, R8)/16.0_R8, 0.375_R8 ]
    enddo
    if ( .not. half ) then
      do k = 1, 6
        wall%x(:,23+k) = [ -0.5_R8, 0.375_R8 + real(k, R8)/16.0_R8 ]
      enddo
    endif
    do k = 1, nv - 1
      wall%seg(:,nv-k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine grain_wall


  !> The four scenes of the header.
  subroutine scenes ()
    type(morph_wall2d_t) :: wg
    type(morph_status_t) :: st
    integer(I4) :: k

    sc(1)%name   = 'the port in a start'
    call port_wall ( sc(1)%wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    sc(1)%par    = params()
    sc(1)%par%t0 = 2.0_R8*H
    sc(1)%mat    = 2
    allocate( sc(1)%d(64) )
    do k = 1, 64
      sc(1)%d(k) = (0.4_R8*H)*(1.0_R8 + 0.25_R8*cos(2.0_R8*PI*(real(k, R8) - 0.5_R8)/64.0_R8))
    enddo
    sc(1)%ncalls = 8
    sc(1)%kpar   = 1
    sc(1)%chg    = 1

    sc(2)%name = 'the island'
    call island_wall ( sc(2)%wall )
    sc(2)%par  = params()
    allocate( sc(2)%pp(2,2), sc(2)%pn(2,2), sc(2)%d(32) )
    sc(2)%pp(:,1) = [ -0.5_R8, 0.0_R8 ]
    sc(2)%pn(:,1) = [  1.0_R8, 0.0_R8 ]
    sc(2)%pp(:,2) = [  0.5_R8, 0.0_R8 ]
    sc(2)%pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    sc(2)%mir     = [ .true., .true. ]
    do k = 1, 32
      sc(2)%d(k) = (0.7_R8*H)*(1.0_R8 + 0.2_R8*sin(real(k, R8)))
    enddo
    sc(2)%ncalls = 7
    sc(2)%kpar   = 2
    sc(2)%chg    = 2

    sc(3)%name   = 'half the grain in a start'
    call grain_wall ( sc(3)%wall, .true. )
    sc(3)%wall%x   = sc(3)%wall%x(:,15:1:-1)                  ! vertex v where vertex 16 - v was
    sc(3)%wall%seg = 16 - sc(3)%wall%seg
    sc(3)%par    = params()
    sc(3)%par%t0 = 2.0_R8*H
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.75_R8, 1.0_R8, 0.75_R8, -2.0_R8, 0.75_R8 ], [2,3]), &
                               reshape([ 1, 2, 2, 3 ], [2,2]), sc(3)%fc, st )   ! two segments: prev is not next
    sc(3)%hasc   = st%ok()
    allocate( sc(3)%pp(2,1), sc(3)%pn(2,1), sc(3)%hv(15), sc(3)%d(14) )
    sc(3)%pp(:,1) = [ 0.0_R8, 0.375_R8 ]
    sc(3)%pn(:,1) = [ 1.0_R8, 0.0_R8 ]
    sc(3)%mir     = [ .true. ]
    sc(3)%hv      = .false.
    sc(3)%hv(9)   = .true.
    do k = 1, 14
      sc(3)%d(k) = (0.8_R8*H)*(1.0_R8 + 0.1_R8*cos(real(k, R8)))
    enddo
    sc(3)%ncalls = 13

    sc(4)%name = 'the grain on a plane'
    call grain_wall ( wg, .false. )
    allocate( sc(4)%wall%x(2,30) )
    sc(4)%wall%x(:,1)    = [ 0.25_R8, 0.0_R8 ]               ! a vertex in no segment
    sc(4)%wall%x(:,2:30) = wg%x
    sc(4)%wall%seg  = wg%seg + 1
    sc(4)%wall%kind = wg%kind
    sc(4)%wall%mat  = [ ( 3, k = 1, size(wg%mat) ) ]         ! not the kinds, which are 1
    sc(4)%mat  = 3
    sc(4)%par  = params()
    allocate( sc(4)%pp(2,1), sc(4)%pn(2,1), sc(4)%hv(30), sc(4)%d(28) )
    sc(4)%pp(:,1) = [ 0.0_R8, 0.75_R8 ]
    sc(4)%pn(:,1) = [ 0.0_R8, -1.0_R8 ]
    sc(4)%mir     = [ .false. ]
    sc(4)%hv      = .false.
    sc(4)%hv(8)   = .true.
    do k = 1, 28
      sc(4)%d(k) = (0.8_R8*H)*(1.0_R8 + 0.1_R8*cos(real(k, R8)))
    enddo
    sc(4)%ncalls = 12

    sc(5)%name = 'a tooth tapered 2.5 degrees'
    call tooth_wall ( sc(5)%wall, 0.04363323129985824_R8 )
    sc(5)%par  = params()
    allocate( sc(5)%pp(2,2), sc(5)%pn(2,2), sc(5)%d(54) )
    sc(5)%pp(:,1) = [ -0.5_R8, 0.25_R8 ]
    sc(5)%pn(:,1) = [  1.0_R8, 0.0_R8 ]
    sc(5)%pp(:,2) = [  0.5_R8, 0.25_R8 ]
    sc(5)%pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    sc(5)%mir     = [ .true., .true. ]
    sc(5)%d       = 0.7_R8*H
    sc(5)%ncalls  = 5
    sc(5)%kpar    = 2
    sc(5)%chg     = 3
  end subroutine scenes


  !> The scene started as its caller would: each optional argument given
  !> only where the scene has it.
  subroutine start ( s, reg, xch, own, st )
    type(scene_t),            intent(in)    :: s
    type(morph_regression_t), intent(inout) :: reg
    class(morph_exchange_t),  intent(inout) :: xch
    integer(I4),              intent(in)    :: own(:)
    type(morph_status_t),     intent(out)   :: st
    procedure(morph_material_at_i), pointer :: mf
    mf => mat_at
    if ( s%mat == 2 ) mf => mat_two
    if ( s%mat == 3 ) mf => mat_three
    if ( s%hasc ) then
      call Morph_Regression_Init ( reg, s%wall, NBN, NBLK, H, X0, own, s%par, mf, xch, st, casing=s%fc, plane_p=s%pp, &
                                   plane_n=s%pn, plane_mirror=s%mir, hold_vertex=s%hv )
    else if ( allocated(s%hv) ) then
      call Morph_Regression_Init ( reg, s%wall, NBN, NBLK, H, X0, own, s%par, mf, xch, st, plane_p=s%pp, plane_n=s%pn, &
                                   plane_mirror=s%mir, hold_vertex=s%hv )
    else if ( allocated(s%pp) ) then
      call Morph_Regression_Init ( reg, s%wall, NBN, NBLK, H, X0, own, s%par, mf, xch, st, plane_p=s%pp, plane_n=s%pn, &
                                   plane_mirror=s%mir )
    else
      call Morph_Regression_Init ( reg, s%wall, NBN, NBLK, H, X0, own, s%par, mf, xch, st )
    endif
  end subroutine start


  !> Call c of the scene, its own list of events; then, after call kpar, the
  !> caller's change of the parameters.
  subroutine advance ( s, reg, xch, c, ev, frac, st )
    type(scene_t),            intent(in)    :: s
    type(morph_regression_t), intent(inout) :: reg
    class(morph_exchange_t),  intent(inout) :: xch
    integer(I4),              intent(in)    :: c
    type(morph_event_list_t), intent(inout) :: ev
    real(R8),                 intent(out)   :: frac
    type(morph_status_t),     intent(out)   :: st
    call ev%clear ()
    if ( s%mat == 2 ) then
      call Morph_Regression_Advance ( reg, s%d, xch, ev, frac, st, material_at=mat_two )
    else if ( s%mat == 3 ) then
      call Morph_Regression_Advance ( reg, s%d, xch, ev, frac, st, material_at=mat_three )
    else
      call Morph_Regression_Advance ( reg, s%d, xch, ev, frac, st, material_at=mat_at )
    endif
    if ( st%ok() .and. c == s%kpar ) then
      if ( s%chg == 1 ) reg%par%M = 12.0_R8
      if ( s%chg == 2 ) reg%par%reinit_thr = 1.0e-9_R8
      if ( s%chg == 3 ) reg%par%fin_angle = 0.05235987755982989_R8
    endif
  end subroutine advance


  subroutine unpack ( s, reg, ints, reals, xch, own, st )
    type(scene_t),            intent(in)    :: s
    type(morph_regression_t), intent(inout) :: reg
    integer(I4),              intent(in)    :: ints(:), own(:)
    real(R8),                 intent(in)    :: reals(:)
    class(morph_exchange_t),  intent(inout) :: xch
    type(morph_status_t),     intent(out)   :: st
    if ( s%mat == 2 ) then
      call Morph_Regression_Unpack ( reg, ints, reals, own, mat_two, xch, st )
    else if ( s%mat == 3 ) then
      call Morph_Regression_Unpack ( reg, ints, reals, own, mat_three, xch, st )
    else
      call Morph_Regression_Unpack ( reg, ints, reals, own, mat_at, xch, st )
    endif
  end subroutine unpack


  !> The regression packed into p, with what its last call returned.
  subroutine take ( p, reg, xch, ev, frac, st, ok )
    type(snap_t),             intent(inout) :: p
    type(morph_regression_t), intent(in)    :: reg
    class(morph_exchange_t),  intent(inout) :: xch
    type(morph_event_list_t), intent(in)    :: ev
    real(R8),                 intent(in)    :: frac
    type(morph_status_t),     intent(in)    :: st
    logical,                  intent(out)   :: ok
    type(morph_status_t) :: s
    integer(I4) :: e
    call Morph_Regression_Pack ( reg, xch, p%ints, p%reals, s )
    ok = s%ok()
    p%frac    = frac
    p%code    = st%code
    p%nev     = ev%n
    p%ecode   = 0
    p%eface   = 0
    p%ecount  = 0
    p%estops  = .false.
    p%estroke = 0.0_R8
    do e = 1, min( ev%n, MAXE )
      p%ecode(e)   = ev%ev(e)%code
      p%eface(e)   = ev%ev(e)%face
      p%ecount(e)  = ev%ev(e)%count
      p%estops(e)  = ev%ev(e)%stops
      p%estroke(e) = ev%ev(e)%stroke
    enddo
    p%instart = allocated(reg%phi0)
  end subroutine take


  !> The bits of reals.
  logical function eqr ( a, b )
    real(R8), intent(in) :: a(:), b(:)
    eqr = size(a) == size(b)
    if ( eqr ) eqr = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function eqr


  !> The two arrays of a state, bit for bit.
  logical function same_state ( a, b )
    type(snap_t), intent(in) :: a, b
    same_state = allocated(a%ints) .and. allocated(a%reals) .and. allocated(b%ints) .and. allocated(b%reals)
    if ( same_state ) same_state = size(a%ints) == size(b%ints)
    if ( same_state ) same_state = all( a%ints == b%ints ) .and. eqr ( a%reals, b%reals )
  end function same_state


  !> The state, and what the call returned.
  logical function same_snap ( a, b )
    type(snap_t), intent(in) :: a, b
    same_snap = same_state ( a, b )
    if ( .not. same_snap ) return
    same_snap = eqr ( [ a%frac ], [ b%frac ] ) .and. a%code == b%code .and. a%nev == b%nev .and. &
                all( a%ecode == b%ecode ) .and. all( a%eface == b%eface ) .and. all( a%ecount == b%ecount ) .and. &
                all( a%estops .eqv. b%estops ) .and. eqr ( a%estroke, b%estroke ) .and. ( a%instart .eqv. b%instart )
  end function same_snap


  elemental integer(I4) function b2i ( l )
    logical, intent(in) :: l
    b2i = 0
    if ( l ) b2i = 1
  end function b2i


  !> The check value of the two arrays, from the rule of the module's header.
  integer(I4) function own_check ( ints, reals ) result ( c )
    integer(I4), intent(in) :: ints(:)
    real(R8),    intent(in) :: reals(:)
    integer(I8) :: f, w
    integer(I4) :: k, j
    f = 0
    do k = 1, size(ints)
      if ( k == KCHK ) cycle
      f = mod( FMUL*f + int(ibits(ints(k), 0, 16), I8), FMOD )
      f = mod( FMUL*f + int(ibits(ints(k), 16, 16), I8), FMOD )
    enddo
    do k = 1, size(reals)
      w = transfer( reals(k), w )
      do j = 0, 3
        f = mod( FMUL*f + ibits(w, 16*j, 16), FMOD )
      enddo
    enddo
    c = int( f, I4 )
  end function own_check


  !> The state read here in the order of the module's header, against the
  !> scene's arguments and the components of the regression (one rank).
  logical function matches ( s, reg, p ) result ( ok )
    type(scene_t),            intent(in) :: s
    type(morph_regression_t), intent(in) :: reg
    type(snap_t),             intent(in) :: p
    integer(I4), allocatable :: hold(:), mir(:)
    integer(I4) :: nv, ns, nn, nch, npl, cnv, cns, nact, n2, ki, kr, b, k

    ok = allocated(p%ints) .and. allocated(p%reals) .and. reg%ready
    if ( .not. ok ) return
    nv   = size(s%wall%x,2)
    ns   = size(s%wall%seg,2)
    nn   = reg%nodes%nn
    nch  = reg%nodes%nch
    npl  = 0
    if ( allocated(s%pp) ) npl = size(s%pp,2)
    cnv  = 0
    cns  = 0
    if ( s%hasc ) cnv = s%fc%nv
    if ( s%hasc ) cns = s%fc%ns
    nact = count(reg%grid%active)
    n2   = NBN*NBN
    ok = size(p%ints)  == NHEAD + 4*ns + 4*cns + cnv + npl + nv + NB + NSUM + 2*nch + 6*nn .and. &
         size(p%reals) == 3 + 2*NPAR + 2*nv + 4*cnv + 3*cns + 4*npl + ns + 3 + 18*nn + 3*n2*nact
    if ( .not. ok ) return
    associate ( a => p%ints, r => p%reals )
      ok = all( a(1:NHEAD) == [ MARK, 3, size(a), size(r), own_check ( a, r ), NBN, NBLK(1), NBLK(2), nv, ns, nn, nch, &
                                npl, cnv, cns, nact, b2i(allocated(reg%phi0)), b2i(s%par%axisym), s%par%reinit_iters, &
                                b2i(reg%par%axisym), reg%par%reinit_iters ] )
      ok = ok .and. MORPH_REG_STATE_VERSION == 3
      ki = NHEAD
      ok = ok .and. all( a(ki+1:ki+2*ns) == reshape( s%wall%seg, [ 2*ns ] ) )
      ki = ki + 2*ns
      ok = ok .and. all( a(ki+1:ki+ns) == s%wall%kind )
      ki = ki + ns
      ok = ok .and. all( a(ki+1:ki+ns) == s%wall%mat )
      ki = ki + ns
      if ( s%hasc ) then
        ok = ok .and. all( a(ki+1:ki+2*cns) == reshape( s%fc%seg, [ 2*cns ] ) )
        ki = ki + 2*cns
        ok = ok .and. all( a(ki+1:ki+cns) == s%fc%prev )
        ki = ki + cns
        ok = ok .and. all( a(ki+1:ki+cns) == s%fc%next )
        ki = ki + cns
        ok = ok .and. all( a(ki+1:ki+cnv) == b2i(s%fc%brk) )
        ki = ki + cnv
      endif
      allocate( mir(npl), hold(nv) )
      if ( npl > 0 ) mir = b2i(s%mir)
      hold = 0
      if ( allocated(s%hv) ) hold = b2i(s%hv)
      ok = ok .and. all( a(ki+1:ki+npl) == mir )
      ki = ki + npl
      ok = ok .and. all( a(ki+1:ki+nv) == hold )
      ki = ki + nv
      ok = ok .and. all( a(ki+1:ki+NB) == b2i(reg%grid%active) )
      ki = ki + NB
      ok = ok .and. all( a(ki+1:ki+NSUM) == [ reg%nsub, reg%nreinit, reg%nfall, reg%nback, reg%nfell, reg%cnt%missing, &
                 reg%cnt%capped, reg%cnt%consumed, reg%cnt%merged, reg%cnt%passed, reg%cnt%crossed, reg%cnt%uncrossed, &
                 reg%cnt%lost, reg%cnt%tips, reg%cnt%walked, reg%cnt%stopped, reg%nfalse ] )
      ki = ki + NSUM
      ok = ok .and. all( a(ki+1:ki+2*nch) == b2i(reshape( reg%nodes%alive, [ 2*nch ] )) )
      ki = ki + 2*nch
      ok = ok .and. all( a(ki+1:ki+nn) == b2i(reg%nodes%anchor) )
      ki = ki + nn
      ok = ok .and. all( a(ki+1:ki+nn) == b2i(reg%nodes%inert) )
      ki = ki + nn
      ok = ok .and. all( a(ki+1:ki+2*nn) == b2i(reshape( reg%nodes%bend_on, [ 2*nn ] )) )
      ki = ki + 2*nn
      ok = ok .and. all( a(ki+1:ki+2*nn) == b2i(reshape( reg%nodes%bend_cvx, [ 2*nn ] )) )
      ki = ki + 2*nn
      ok = ok .and. ki == size(a)

      ok = ok .and. eqr ( r(1:3), [ H, X0(1), X0(2) ] )
      kr = 3
      ok = ok .and. eqr ( r(kr+1:kr+NPAR), [ s%par%M, s%par%t0, s%par%m_off, s%par%anchor_angle, s%par%ds_sub, &
                                            s%par%reinit_band, s%par%reinit_thr, s%par%reinit_beta, s%par%fin_angle ] )
      kr = kr + NPAR
      ok = ok .and. eqr ( r(kr+1:kr+NPAR), [ reg%par%M, reg%par%t0, reg%par%m_off, reg%par%anchor_angle, reg%par%ds_sub, &
                                            reg%par%reinit_band, reg%par%reinit_thr, reg%par%reinit_beta, &
                                            reg%par%fin_angle ] )
      kr = kr + NPAR
      ok = ok .and. eqr ( r(kr+1:kr+2*nv), reshape( s%wall%x, [ 2*nv ] ) )
      kr = kr + 2*nv
      if ( s%hasc ) then
        ok = ok .and. eqr ( r(kr+1:kr+2*cnv), reshape( s%fc%x, [ 2*cnv ] ) )
        kr = kr + 2*cnv
        ok = ok .and. eqr ( r(kr+1:kr+cns), s%fc%slen )
        kr = kr + cns
        ok = ok .and. eqr ( r(kr+1:kr+2*cns), reshape( s%fc%tu, [ 2*cns ] ) )
        kr = kr + 2*cns
        ok = ok .and. eqr ( r(kr+1:kr+2*cnv), reshape( s%fc%pn, [ 2*cnv ] ) )
        kr = kr + 2*cnv
      endif
      if ( npl > 0 ) then
        ok = ok .and. eqr ( r(kr+1:kr+2*npl), reshape( s%pp, [ 2*npl ] ) )
        kr = kr + 2*npl
        ok = ok .and. eqr ( r(kr+1:kr+2*npl), reshape( s%pn, [ 2*npl ] ) )
        kr = kr + 2*npl
      endif
      ok = ok .and. eqr ( r(kr+1:kr+ns), reg%D )
      kr = kr + ns
      ok = ok .and. eqr ( r(kr+1:kr+3), [ reg%vol_fluid, reg%vol_swept, reg%e_last ] )
      kr = kr + 3
      ok = ok .and. eqr ( r(kr+1:kr+2*nn), reshape( reg%nodes%x, [ 2*nn ] ) )
      kr = kr + 2*nn
      ok = ok .and. eqr ( r(kr+1:kr+nn), reg%nodes%u )
      kr = kr + nn
      ok = ok .and. eqr ( r(kr+1:kr+nn), reg%nodes%r0 )
      kr = kr + nn
      ok = ok .and. eqr ( r(kr+1:kr+4*nn), reshape( reg%nodes%d0, [ 4*nn ] ) )
      kr = kr + 4*nn
      ok = ok .and. eqr ( r(kr+1:kr+2*nn), reshape( reg%nodes%kp, [ 2*nn ] ) )
      kr = kr + 2*nn
      ok = ok .and. eqr ( r(kr+1:kr+4*nn), reshape( reg%nodes%bend_x, [ 4*nn ] ) )
      kr = kr + 4*nn
      ok = ok .and. eqr ( r(kr+1:kr+4*nn), reshape( reg%nodes%bend_n, [ 4*nn ] ) )
      kr = kr + 4*nn
      do b = 1, NB
        if ( .not. reg%grid%active(b) ) cycle
        k  = reg%grid%slot(b)
        ok = ok .and. eqr ( r(kr+1:kr+n2), reshape( reg%phi(:,:,k), [ n2 ] ) )
        kr = kr + n2
        ok = ok .and. eqr ( r(kr+1:kr+n2), reshape( reg%phiP0(:,:,k), [ n2 ] ) )
        kr = kr + n2
        ok = ok .and. eqr ( r(kr+1:kr+n2), reshape( reg%phiI(:,:,k), [ n2 ] ) )
        kr = kr + n2
      enddo
      ok = ok .and. kr == size(r)
    end associate
  end function matches


  !> Scene q, not interrupted: its states sn(0:N, q), and what they are.
  subroutine whole ( q )
    integer(I4), intent(in) :: q
    type(morph_regression_t) :: reg, r2
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    type(snap_t) :: twice
    real(R8)     :: frac, fmin
    integer(I4)  :: c, nin, nevt, n0, nstop, anch
    logical      :: ok, okp, okm, ok2
    character(len=:), allocatable :: nm

    nm = trim(sc(q)%name)
    call start ( sc(q), reg, ex, OWN1, st )
    ok   = st%ok()
    okm  = ok
    ok2  = .false.
    frac = -1.0_R8
    call ev%clear ()
    n0   = 0
    if ( ok ) then
      n0 = count(reg%grid%active)
      call take ( sn(0,q), reg, ex, ev, frac, st, okp )
      ok  = okp
      okm = ok
      if ( okm ) okm = matches ( sc(q), reg, sn(0,q) )
    endif
    nin   = 0
    nevt  = 0
    nstop = 0
    fmin  = 1.0_R8
    do c = 1, sc(q)%ncalls
      if ( .not. ok ) exit
      call advance ( sc(q), reg, ex, c, ev, frac, st )
      ok = st%ok()
      if ( .not. ok ) exit
      call take ( sn(c,q), reg, ex, ev, frac, st, okp )
      ok = okp
      if ( .not. ok ) exit
      okm = okm .and. matches ( sc(q), reg, sn(c,q) )
      if ( sn(c,q)%instart ) nin = nin + 1
      nevt = nevt + ev%n
      if ( ev%any_stop() ) nstop = nstop + 1
      fmin = min( fmin, frac )
    enddo
    call check ( ok, nm // ': started and advanced, its state packed after the start and after every call' )
    call check ( ok .and. okm, nm // ': every state read here in the order of the header is the scene''s start and ' // &
                 'the regression''s blocks, fields, nodes, D, sums, counts and parameters, its check value the one made here' )
    anch = 0
    if ( ok ) anch = count(reg%nodes%anchor)
    select case ( q )
    case ( 1 )
      if ( ok ) ok2 = nin == 4 .and. .not. allocated(reg%phi0) .and. reg%nfell > 0 .and. reg%par%M == 12.0_R8 .and. &
                      reg%par0%M == 10.0_R8 .and. count(reg%grid%active) > n0 .and. nevt == 0
      call check ( ok .and. ok2, nm // ': four calls inside the start, then past it; the start''s field fell back; M 12 ' // &
                   'now and 10 at the start; more active blocks than at the start; no event' )
    case ( 2 )
      if ( ok ) ok2 = nin == 0 .and. nstop >= 1 .and. fmin < 1.0_R8 .and. reg%nreinit > 0 .and. &
                      reg%par%reinit_thr == 1.0e-9_R8 .and. count(reg%grid%active) < n0
      call check ( ok .and. ok2, nm // ': a call stopped part way by its event; reinitialised after the caller ' // &
                   'lowered reinit_thr; fewer active blocks than at the start' )
    case ( 3 )
      if ( ok ) ok2 = nin == 2 .and. nstop >= 1 .and. anch >= 1 .and. reg%has_casing .and. count(reg%hold) == 1
      call check ( ok .and. ok2, nm // ': two calls inside the start; an event that stops; a casing, a held node, ' // &
                   'an anchor' )
    case ( 4 )
      if ( ok ) ok2 = nstop >= 1 .and. reg%nreinit > 0 .and. reg%cnt%passed > 0 .and. count(reg%hold) == 1
      call check ( ok .and. ok2, nm // ': an event that stops; reinitialisations; nodes that passed an anchor; a held node' )
    case ( 5 )
      if ( ok ) ok2 = nstop == 2 .and. nevt == 2 .and. sn(4,q)%nev == 1 .and. sn(5,q)%nev == 1 .and. &
                      sn(4,q)%ecode(1) == MORPH_EV_FIN_CONSUMED .and. sn(3,q)%nev == 0 .and. &
                      reg%par%fin_angle == 0.05235987755982989_R8 .and. reg%par0%fin_angle == 0.03490658503988659_R8
      call check ( ok .and. ok2, nm // ': no event before call 4; after fin_angle was raised to 3 degrees, ' // &
                   'FIN_CONSUMED in call 4 and again in call 5; fin_angle 3 degrees now and 2 at the start' )
    end select
    ok2 = ok
    if ( ok2 ) then
      call take ( twice, reg, ex, ev, frac, st, okp )
      ok2 = okp .and. same_snap ( twice, sn(sc(q)%ncalls,q) )
    endif
    if ( ok2 ) then
      call start ( sc(q), r2, ex, OWN1, st )
      do c = 1, sc(q)%ncalls
        call advance ( sc(q), r2, ex, c, ev, frac, st )
      enddo
      call take ( twice, r2, ex, ev, frac, st, okp )
      ok2 = okp .and. same_snap ( twice, sn(sc(q)%ncalls,q) )
    endif
    call check ( ok2, nm // ': packed twice, the same arrays; a run that packs only at its end ends in the same state' )
    if ( ok ) then
      write(*,'(A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,Z8.8)') '   # ', nm, ': calls ', sc(q)%ncalls, &
            ', sub-steps ', reg%nsub, ', states with the start''s fields ', nin + 1, ', events ', nevt, ', reinitialised ', &
            reg%nreinit, ', active blocks ', n0, ' then ', count(reg%grid%active), '; its last state: ', &
            size(sn(sc(q)%ncalls,q)%ints), ' integers, ', size(sn(sc(q)%ncalls,q)%reals), ' reals, of the fields ', &
            3*NBN*NBN*count(reg%grid%active), ', check value ', sn(sc(q)%ncalls,q)%ints(KCHK)
    endif
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( r2 )
  end subroutine whole


  !> The scene restarted from the state of every call (the header).
  subroutine restarts ( s, p )
    type(scene_t), intent(in) :: s
    type(snap_t),  intent(in) :: p(0:)
    type(morph_regression_t) :: reg
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    type(snap_t) :: cur
    real(R8)     :: frac
    integer(I4)  :: k, c, nki, nka
    logical      :: okr, oki, oka, good, cont, okp
    character(len=:), allocatable :: nm

    nm  = trim(s%name)
    okr = allocated(p(s%ncalls)%ints)
    oki = okr
    oka = okr
    nki = 0                                        ! the states of each kind restarted from: no check passes on none
    nka = 0
    do k = 0, s%ncalls - 1
      if ( .not. okr ) exit
      if ( mod(k, 2) == 0 ) call Morph_Regression_Free ( reg )   ! else over the regression of the restart before
      call unpack ( s, reg, p(k)%ints, p(k)%reals, ex, OWN1, st )
      good = st%ok() .and. reg%ready
      if ( good ) then
        call ev%clear ()
        call take ( cur, reg, ex, ev, p(k)%frac, st, okp )
        good = okp .and. same_state ( cur, p(k) )
        if ( good ) good = matches ( s, reg, p(k) )
      endif
      okr  = okr .and. good
      cont = good
      do c = k + 1, s%ncalls
        if ( .not. cont ) exit
        call advance ( s, reg, ex, c, ev, frac, st )
        call take ( cur, reg, ex, ev, frac, st, okp )
        cont = okp .and. same_snap ( cur, p(c) )
      enddo
      if ( p(k)%instart ) then
        oki = oki .and. cont
        nki = nki + 1
      else
        oka = oka .and. cont
        nka = nka + 1
      endif
    enddo
    call check ( okr, nm // ': unpacked from the state of every call and packed again, the same arrays' )
    call check ( okr .and. oki .and. nki > 0, &
                 nm // ': restarted from every state with the start''s fields still there, the calls ' // &
                 'that follow give the states, fractions, statuses and events of the run not interrupted' )
    call check ( okr .and. oka .and. nka > 0, &
                 nm // ': restarted from every state past the start, the calls that follow give the ' // &
                 'states, fractions, statuses and events of the run not interrupted' )
    call Morph_Regression_Free ( reg )
  end subroutine restarts


  !> A regression whose history is written here, every value another (the
  !> header): half the grain inside its start, then past it.
  subroutine patterned ()
    type(morph_regression_t) :: reg
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    type(snap_t) :: a, b
    real(R8)     :: frac, e(4)
    integer(I4)  :: c, j, pass
    logical      :: ok, okp

    ok = .true.
    e  = [ 1.0_R8, 2.0_R8, 3.0_R8, 4.0_R8 ]/8.0_R8
    do pass = 1, 2
      call start ( sc(3), reg, ex, OWN1, st )
      ok = ok .and. st%ok()
      if ( pass == 2 .and. ok ) then
        do c = 1, 4
          call advance ( sc(3), reg, ex, c, ev, frac, st )
          ok = ok .and. st%ok()
        enddo
      endif
      if ( ok ) ok = allocated(reg%phi0) .eqv. ( pass == 1 )
      if ( .not. ok ) exit
      reg%nsub          = 101
      reg%nreinit       = 102
      reg%nfall         = 103
      reg%nback         = 104
      reg%nfell         = 105
      reg%cnt%missing   = 106
      reg%cnt%capped    = 107
      reg%cnt%consumed  = 108
      reg%cnt%merged    = 109
      reg%cnt%passed    = 110
      reg%cnt%crossed   = 111
      reg%cnt%uncrossed = 112
      reg%cnt%lost      = 113
      reg%cnt%tips      = 114
      reg%cnt%walked    = 115
      reg%cnt%stopped   = 116
      reg%nfalse        = 117
      reg%vol_fluid     = 0.25_R8
      reg%vol_swept     = 0.375_R8
      reg%e_last        = 0.5_R8
      reg%par%M            = 11.0_R8
      reg%par%t0           = 0.5625_R8
      reg%par%m_off        = 0.75_R8
      reg%par%anchor_angle = 0.875_R8
      reg%par%ds_sub       = 0.125_R8
      reg%par%reinit_band  = 1.5_R8
      reg%par%reinit_thr   = 0.0625_R8
      reg%par%reinit_beta  = 0.25_R8
      reg%par%fin_angle    = 0.4375_R8
      reg%par%reinit_iters = 3
      reg%par%axisym       = .true.
      do j = 1, size(reg%D)
        reg%D(j) = 1.0_R8 + real(j, R8)/1024.0_R8
      enddo
      do j = 1, reg%nodes%nn
        reg%nodes%x(:,j)        = 2.0_R8 + e(1:2) + real(j, R8)/1024.0_R8
        reg%nodes%u(j)          = 3.0_R8 + real(j, R8)/1024.0_R8
        reg%nodes%r0(j)         = 4.0_R8 + real(j, R8)/1024.0_R8
        reg%nodes%d0(:,j)       = 5.0_R8 + e + real(j, R8)/1024.0_R8
        reg%nodes%kp(:,j)       = 6.0_R8 + e(1:2) + real(j, R8)/1024.0_R8
        reg%nodes%bend_x(:,:,j) = reshape( 7.0_R8 + e + real(j, R8)/1024.0_R8, [ 2, 2 ] )
        reg%nodes%bend_n(:,:,j) = reshape( 8.0_R8 + e + real(j, R8)/1024.0_R8, [ 2, 2 ] )
        reg%nodes%anchor(j)     = mod(j, 2) == 0
        reg%nodes%inert(j)      = mod(j, 3) == 0
        reg%nodes%bend_on(:,j)  = [ mod(j, 5) == 0, mod(j, 7) == 0 ]
        reg%nodes%bend_cvx(:,j) = [ mod(j, 4) == 0, mod(j, 11) == 0 ]
      enddo
      reg%nodes%alive(:,1) = [ .false., .true. ]
      call ev%clear ()
      call take ( a, reg, ex, ev, 0.0_R8, st, okp )
      ok = okp
      if ( ok ) ok = matches ( sc(3), reg, a )
      if ( .not. ok ) exit
      call unpack ( sc(3), reg, a%ints, a%reals, ex, OWN1, st )
      ok = st%ok() .and. reg%ready
      if ( .not. ok ) exit
      call take ( b, reg, ex, ev, 0.0_R8, st, okp )
      ok = okp
      if ( ok ) ok = same_state ( a, b )
      if ( ok ) ok = matches ( sc(3), reg, b )
      if ( .not. ok ) exit
    enddo
    call check ( ok, 'a regression whose sums, counts, displacements, wall nodes and parameters are written here, ' // &
                 'every value another, inside the start and past it: packed, read here in the order of the header, ' // &
                 'unpacked and packed again the same' )
    call Morph_Regression_Free ( reg )
  end subroutine patterned


  !> A state that Morph_Regression_Unpack must refuse with word in its
  !> message, over a regression already started, which it leaves not started
  !> (it is not packed any more).
  subroutine bad ( ints, reals, word, ok )
    integer(I4),      intent(in)    :: ints(:)
    real(R8),         intent(in)    :: reals(:)
    character(len=*), intent(in)    :: word
    logical,          intent(inout) :: ok
    type(morph_regression_t) :: reg
    type(morph_status_t)     :: st, s2
    integer(I4), allocatable :: a(:)
    real(R8),    allocatable :: r(:)
    call start ( sc(1), reg, ex, OWN1, st )
    if ( .not. st%ok() ) ok = .false.
    call Morph_Regression_Unpack ( reg, ints, reals, OWN1, mat_two, ex, st )
    if ( st%code /= MORPH_ERR_STATE .or. index(st%message, word) == 0 .or. reg%ready ) ok = .false.
    call Morph_Regression_Pack ( reg, ex, a, r, s2 )
    if ( s2%code /= MORPH_ERR_SHAPE .or. allocated(a) .or. allocated(r) ) ok = .false.
    call Morph_Regression_Free ( reg )
  end subroutine bad


  !> The refusals of the module's header, on the port's states: after its
  !> start (call 6) and inside it (call 2).
  subroutine refusals ()
    type(morph_regression_t) :: reg, fresh
    type(morph_status_t)     :: st
    type(snap_t) :: cur
    integer(I4), allocatable :: a0(:), a(:), ai(:)
    real(R8),    allocatable :: r0(:), r(:), ri(:)
    integer(I4) :: ni, nr, j, kact, b, own(NB)
    logical     :: ok, okp

    if ( .not. ( allocated(sn(6,1)%ints) .and. allocated(sn(2,1)%ints) ) ) then
      call check ( .false., 'refused: the states of the port to make the refused ones from' )
      return
    endif
    a0 = sn(6,1)%ints
    r0 = sn(6,1)%reals
    ni = size(a0)
    nr = size(r0)
    kact = NHEAD + 4*a0(10) + 4*a0(15) + a0(14) + a0(13) + a0(9)   ! the integers before the active blocks

    call Morph_Regression_Pack ( fresh, ex, a, r, st )
    ok = st%code == MORPH_ERR_SHAPE .and. index(st%message, 'not started') > 0 .and. .not. allocated(a) .and. &
         .not. allocated(r)
    call start ( sc(1), reg, ex, OWN1, st )
    ok = ok .and. st%ok()
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Pack ( reg, ex, a, r, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. index(st%message, 'not started') > 0 .and. .not. allocated(a) .and. &
         .not. allocated(r)
    call check ( ok, 'refused: a regression never started, and one freed, are not packed (MORPH_ERR_SHAPE); no array made' )

    call start ( sc(1), reg, ex, OWN1, st )
    ok = st%ok()
    if ( ok ) then
      reg%grid%nranks = 2                          ! the grid of two ranks, the exchange of one
      call Morph_Regression_Pack ( reg, ex, a, r, st )
      ok = st%code == MORPH_ERR_EXCHANGE .and. .not. allocated(a) .and. .not. allocated(r) .and. &
           index(st%message, 'the exchange is rank 0 of 1, the grid rank 0 of 2') > 0
      reg%grid%nranks = 1
      reg%grid%me     = 1                          ! the grid of another rank
      call Morph_Regression_Pack ( reg, ex, a, r, st )
      ok = ok .and. st%code == MORPH_ERR_EXCHANGE .and. .not. allocated(a) .and. .not. allocated(r) .and. &
           index(st%message, 'the exchange is rank 0 of 1, the grid rank 1 of 1') > 0
      reg%grid%me     = 0
      call Morph_Regression_Pack ( reg, ex, a, r, st )
      ok = ok .and. st%ok() .and. allocated(a) .and. allocated(r)
    endif
    call check ( ok, 'refused: an exchange that is not the grid''s, by the ranks and by the rank, is not packed ' // &
                 '(MORPH_ERR_EXCHANGE), no array made; with the grid''s own it is' )
    call Morph_Regression_Free ( reg )

    ok = .true.
    do j = 1, 4                                    ! a real component, an integer one, the held nodes, a field
      call start ( sc(3), reg, ex, OWN1, st )
      okp = st%ok() .and. reg%has_casing
      if ( okp ) then
        select case ( j )
        case ( 1 )
          reg%casing%slen = [ reg%casing%slen, 0.0_R8 ]
        case ( 2 )
          reg%face_mat = [ reg%face_mat, 1 ]
        case ( 3 )
          reg%hold = [ reg%hold, .false. ]
        case ( 4 )
          deallocate( reg%phiP0 )
        end select
        call Morph_Regression_Pack ( reg, ex, a, r, st )
        okp = st%code == MORPH_ERR_SHAPE .and. index(st%message, 'has not its size') > 0 .and. .not. allocated(a) .and. &
              .not. allocated(r)
      endif
      ok = ok .and. okp
      call Morph_Regression_Free ( reg )
    enddo
    call check ( ok, 'refused: a regression with one casing length too many, one material too many, one held node too ' // &
                 'many, or a field not there, is not packed (MORPH_ERR_SHAPE); no array made' )

    ok = .true.
    call bad ( a0(1:NHEAD-1), r0, 'fewer than a header', ok )
    call bad ( a0(1:0), r0, 'fewer than a header', ok )
    call check ( ok, 'refused: integers fewer than a header (one fewer, none)' )

    ok = .true.
    a  = a0
    a(1) = a(1) + 1
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'mark of a state', ok )
    call check ( ok, 'refused: another mark' )

    ok = .true.
    a  = a0
    a(2) = 4
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'a state of version 4', ok )
    call check ( ok, 'refused: another version' )

    ok = .true.
    a  = a0
    a(2) = 2
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'a state of version 2', ok )
    call check ( ok, 'refused: a state of version 2, written before nfalse was one of the sums (its message names ' // &
                 'the version)' )

    ok = .true.
    a  = a0
    a(2) = 1
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'a state of version 1', ok )
    call check ( ok, 'refused: a state of version 1, written before fin_angle was a parameter (its message names ' // &
                 'the version)' )

    ok = .true.
    a  = a0
    a(3) = ni + 1
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'the state was written with', ok )
    a  = a0
    a(4) = nr - 1
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'the state was written with', ok )
    call bad ( a0, r0(1:nr-1), 'the state was written with', ok )
    call bad ( a0(1:ni-1), r0, 'the state was written with', ok )
    call check ( ok, 'refused: lengths that are not those of the header (each written wrong; each array cut by one)' )

    ok = .true.
    do j = 6, 16
      a = a0
      a(j) = -1
      a(KCHK) = own_check ( a, r0 )
      call bad ( a, r0, 'a size below 0', ok )
    enddo
    call check ( ok, 'refused: each of the 11 sizes of the header below 0' )

    ok = .true.
    do j = 6, 16
      a = a0
      a(j) = a(j) + 1
      a(KCHK) = own_check ( a, r0 )
      call bad ( a, r0, 'do not account', ok )
    enddo
    call check ( ok, 'refused: each of the 11 sizes of the header one more than the lengths account for' )

    ok = .true.
    a  = a0
    b  = findloc( a0(kact+1:kact+NB), 0, dim=1 )
    if ( b == 0 ) ok = .false.
    if ( ok ) a(kact+b) = 1
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'not as many as the header counts', ok )
    call check ( ok, 'refused: a block more active than the header counts' )

    ok = .true.
    r  = r0
    r(nr) = nearest( r(nr), 1.0_R8 )
    call bad ( a0, r, 'check value', ok )
    r  = r0
    r(1) = nearest( r(1), -1.0_R8 )
    call bad ( a0, r, 'check value', ok )
    a  = a0
    a(kact+NB+1) = a(kact+NB+1) + 1
    call bad ( a, r0, 'check value', ok )
    a  = a0
    a(ni) = 1 - a(ni)
    call bad ( a, r0, 'check value', ok )
    a  = a0
    a(KCHK) = a(KCHK) + 1
    call bad ( a, r0, 'check value', ok )
    call check ( ok, 'refused: a state changed after it was packed (its last real, its first, a sum, its last integer, ' // &
                 'the check value itself, each alone)' )

    ! a state written by hand, its check value computed apart from the formula of the module's header (in Python:
    ! the low and the high 16 bits of each integer but the fifth, then each real's 64 bits 16 at a time from the
    ! lowest; f = mod(65599 f + bits, 2**31 - 1) from f = 0): 609018895
    ai = [ 1297240916, MORPH_REG_STATE_VERSION, 38, 24, 0, ( 0, j = 1, 11 ), 1, 0, 7, 1, -3, &
           ( 1000003*j - 7000000, j = 1, 17 ) ]
    ri = [ ( 0.375_R8*real(j - 11, R8), j = 1, 24 ) ]
    ok = own_check ( ai, ri ) == 609018895
    ai(KCHK) = 609018895
    call start ( sc(1), reg, ex, OWN1, st )
    ok = ok .and. st%ok()
    call Morph_Regression_Unpack ( reg, ai, ri, OWN1, mat_two, ex, st )
    ok = ok .and. .not. st%ok() .and. index(st%message, 'regression unpack') == 0 .and. .not. reg%ready
    call Morph_Regression_Free ( reg )
    ai(KCHK) = 609018896
    call bad ( ai, ri, 'check value', ok )
    call check ( ok, 'the check value of a state written here is the one computed apart from the formula: with it ' // &
                 'the state reaches the start, which refuses it; with another it is refused for its check value' )

    ok = .true.
    a  = [ a0, 0, 0, 0, 0, 0, 0 ]
    r  = [ r0, ( 0.0_R8, j = 1, 18 ) ]
    a(11) = a(11) + 1
    a(3)  = size(a)
    a(4)  = size(r)
    a(KCHK) = own_check ( a, r )
    call bad ( a, r, 'the nodes and the chains', ok )
    a  = [ a0, 0, 0 ]
    a(12) = a(12) + 1
    a(3)  = size(a)
    a(KCHK) = own_check ( a, r0 )
    call bad ( a, r0, 'the nodes and the chains', ok )
    call check ( ok, 'refused: a state of one node more, and one of one chain more, than the regression started from it' )

    ok = .true.
    ai = sn(2,1)%ints
    ri = [ sn(2,1)%reals, ( 0.0_R8, j = 1, 3*NBN*NBN ) ]
    b  = findloc( ai(kact+1:kact+NB), 0, dim=1 )
    if ( b == 0 .or. ai(17) /= 1 ) ok = .false.
    if ( ok ) ai(kact+b) = 1
    ai(16) = ai(16) + 1
    ai(4)  = size(ri)
    ai(KCHK) = own_check ( ai, ri )
    call bad ( ai, ri, 'inside the start', ok )
    call check ( ok, 'refused: a state inside the start''s stroke with a block active that the start has not' )

    call start ( sc(1), reg, ex, OWN1, st )
    ok = st%ok()
    call Morph_Regression_Unpack ( reg, a0, r0, [ OWN1, 0 ], mat_two, ex, st )
    ok = ok .and. st%code == MORPH_ERR_SHAPE .and. index(st%message, 'owners') > 0 .and. .not. reg%ready
    own    = OWN1
    own(1) = 1
    call Morph_Regression_Unpack ( reg, a0, r0, own, mat_two, ex, st )
    ok = ok .and. st%code == MORPH_ERR_INPUT .and. index(st%message, 'rank') > 0 .and. .not. reg%ready
    call check ( ok, 'refused: owners that are not one a block, and a block on a rank that is not there, with the ' // &
                 'start''s own status; the regression left not started' )

    call unpack ( sc(1), reg, a0, r0, ex, OWN1, st )
    ok = st%ok() .and. reg%ready
    if ( ok ) then
      call Morph_Regression_Pack ( reg, ex, cur%ints, cur%reals, st )
      okp = st%ok()
      if ( okp ) okp = same_state ( cur, sn(6,1) )
      ok = okp
    endif
    call check ( ok, 'after the refusals: the state itself unpacked into that regression, and packed again the same' )
    call Morph_Regression_Free ( reg )
  end subroutine refusals


  !> The exchange failing at each call of the pack and of the unpack in turn,
  !> on the port's states after its start and inside it.
  subroutine exchange_fails ()
    type(failing_exchange_t) :: fx
    type(morph_regression_t) :: reg
    type(morph_status_t)     :: st
    type(snap_t) :: cur
    integer(I4)  :: kind, k, kk, calls(3), pcalls(3), cin(3)
    logical      :: ok, okp, oku
    character(len=12) :: what(3)

    what = [ character(len=12) :: 'allgather', 'swap', 'ordered sum' ]
    calls  = 0
    pcalls = 0
    cin    = 0
    ok = allocated(sn(6,1)%ints) .and. allocated(sn(2,1)%ints)
    oku = ok
    okp = ok
    do kk = 6, 2, -4
      if ( .not. ok ) exit
      fx%fail  = 0
      fx%calls = 0
      call unpack ( sc(1), reg, sn(kk,1)%ints, sn(kk,1)%reals, fx, OWN1, st )
      calls = fx%calls
      ok = st%ok() .and. reg%ready
      if ( kk == 2 ) cin = calls
      do kind = 1, 3
        do k = 1, calls(kind)
          fx%fail  = 0
          fx%calls = 0
          fx%fail(kind) = k
          call unpack ( sc(1), reg, sn(kk,1)%ints, sn(kk,1)%reals, fx, OWN1, st )
          if ( st%code /= MORPH_ERR_EXCHANGE .or. index(st%message, trim(what(kind))) == 0 .or. reg%ready ) oku = .false.
        enddo
      enddo
      fx%fail  = 0
      fx%calls = 0
      call unpack ( sc(1), reg, sn(kk,1)%ints, sn(kk,1)%reals, fx, OWN1, st )
      oku = oku .and. st%ok() .and. reg%ready
      if ( kk == 6 ) pcalls = calls
    enddo
    calls = pcalls
    call check ( ok .and. oku .and. calls(1) > 1 .and. sum(cin) > 1, 'the exchange failing at each call of the unpack ' // &
                 'in turn (a state past the start, one inside it): its status, the regression left not started; then ' // &
                 'the unpack with no failure' )
    pcalls = 0
    if ( ok ) then
      fx%fail  = 0
      fx%calls = 0
      call Morph_Regression_Pack ( reg, fx, cur%ints, cur%reals, st )
      pcalls = fx%calls
      okp = st%ok()
      if ( okp ) okp = same_state ( cur, sn(2,1) ) .and. all( pcalls == [ 2, 0, 0 ] )
      do k = 1, pcalls(1)
        fx%fail  = 0
        fx%calls = 0
        fx%fail(1) = k
        call Morph_Regression_Pack ( reg, fx, cur%ints, cur%reals, st )
        if ( st%code /= MORPH_ERR_EXCHANGE .or. index(st%message, 'allgather') == 0 .or. allocated(cur%ints) .or. &
             allocated(cur%reals) .or. .not. reg%ready ) okp = .false.
      enddo
      fx%fail  = 0
      fx%calls = 0
      call Morph_Regression_Pack ( reg, fx, cur%ints, cur%reals, st )
      okp = okp .and. st%ok()
      if ( okp ) okp = same_state ( cur, sn(2,1) )
    endif
    call check ( ok .and. okp, 'the exchange failing at each of the two calls of the pack in turn: its status, no ' // &
                 'array made, the regression untouched (packed after them, the same state)' )
    write(*,'(A,3(1X,I0),A,3(1X,I0),A,3(1X,I0))') '   # the calls of the exchange (allgather, swap, ordered sum): the ' // &
          'unpack of a state past the start', calls, ', of one inside it', cin, ', the pack', pcalls
    call Morph_Regression_Free ( reg )
  end subroutine exchange_fails


  !> n simulated ranks against one, the scene s with the states p of one
  !> rank: packed after call k1 under one split of the blocks (block b on
  !> rank 5 b mod min(n, 3): every rank but the fourth has blocks), unpacked
  !> under another (block b on rank n - 1 - b mod n) and continued.
  subroutine ranks ( n, s, p, k1 )
    integer(I4),   intent(in) :: n, k1
    type(scene_t), intent(in) :: s
    type(snap_t),  intent(in) :: p(0:)
    type(morph_sim_world_t), target :: world
    type(morph_status_t) :: st
    integer(I4) :: own(NB), own2(NB), b
    logical     :: okp(0:n-1), oku(0:n-1), okd(0:n-1), okb(0:n-1), have
    character(len=:), allocatable :: nm

    nm = achar(48 + n) // ' simulated ranks, ' // trim(s%name)
    do b = 1, NB
      own(b)  = mod(5*b, min(n, 3))
      own2(b) = n - 1 - mod(b, n)
    enddo
    have = allocated(p(s%ncalls)%ints) .and. allocated(p(k1)%ints)
    okp = .false.
    oku = .false.
    okd = .false.
    okb = .false.
    call world%init ( n, st )
    if ( have ) then
      !$omp parallel num_threads(n)
      block
        type(morph_exchange_sim_t) :: xs
        type(morph_regression_t)   :: rg
        type(morph_event_list_t)   :: ev
        type(morph_status_t)       :: sr
        type(snap_t) :: cur, mine
        integer(I4), allocatable :: a(:)
        real(R8),    allocatable :: r(:)
        real(R8)    :: fr
        integer(I4) :: tt, c
        logical     :: ok, okk
        tt = 0
        !$ tt = omp_get_thread_num()
        xs%me = tt
        xs%world => world
        call start ( s, rg, xs, own, sr )
        ok = sr%ok()
        fr = -1.0_R8
        do c = 1, k1
          call advance ( s, rg, xs, c, ev, fr, sr )
          ok = ok .and. sr%ok()
        enddo
        call take ( mine, rg, xs, ev, fr, sr, okk )
        ok = ok .and. okk
        if ( ok ) ok = same_snap ( mine, p(k1) )
        okp(tt) = ok
        call Morph_Regression_Free ( rg )
        call unpack ( s, rg, p(k1)%ints, p(k1)%reals, xs, own2, sr )
        ok = ok .and. sr%ok() .and. rg%ready
        if ( ok ) ok = all( rg%grid%owner == own2 )
        do c = k1 + 1, s%ncalls
          call advance ( s, rg, xs, c, ev, fr, sr )
          call take ( cur, rg, xs, ev, fr, sr, okk )
          ok = ok .and. okk
          if ( ok ) ok = same_snap ( cur, p(c) )
        enddo
        oku(tt) = ok
        ! a rank given another state: its last real moved, its check value right
        a = p(k1)%ints
        r = p(k1)%reals
        if ( tt == n - 1 ) then
          r(size(r)) = nearest( r(size(r)), 1.0_R8 )
          a(KCHK)    = own_check ( a, r )
        endif
        call unpack ( s, rg, a, r, xs, own, sr )
        okd(tt) = sr%code == MORPH_ERR_STATE .and. index(sr%message, 'not given the same state') > 0 .and. .not. rg%ready
        ! a rank given a state changed after it was packed
        a = p(k1)%ints
        r = p(k1)%reals
        if ( tt == n - 1 ) r(size(r)) = nearest( r(size(r)), 1.0_R8 )
        call unpack ( s, rg, a, r, xs, own, sr )
        ok = sr%code == MORPH_ERR_STATE .and. .not. rg%ready
        if ( tt == n - 1 ) then
          ok = ok .and. index(sr%message, 'check value') > 0
        else
          ok = ok .and. index(sr%message, 'refused on rank ' // achar(48 + n - 1)) > 0
        endif
        call unpack ( s, rg, p(k1)%ints, p(k1)%reals, xs, own, sr )
        okb(tt) = ok .and. sr%ok() .and. rg%ready
        call Morph_Regression_Free ( rg )
      end block
      !$omp end parallel
    endif
    call check ( st%ok() .and. all( okp ), nm // ': the state packed on every rank is that of one rank, to the bit' )
    call check ( st%ok() .and. all( oku ), nm // ': unpacked on another split of the blocks, the calls that follow ' // &
                 'give the states, fractions and events of one rank' )
    call check ( st%ok() .and. all( okd ), nm // ': a rank given another state (a real moved, its check value right), ' // &
                 'all refuse' )
    call check ( st%ok() .and. all( okb ), nm // ': a rank given a state changed after it was packed, all refuse (its ' // &
                 'message there, its code and rank elsewhere); then the state itself is unpacked' )
  end subroutine ranks

end program test_morph_regression_state

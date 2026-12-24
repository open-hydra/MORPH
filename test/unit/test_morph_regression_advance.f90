!> Unit test of the regression's sub-steps (Morph_Regression_Advance).
!> Expected values are written from the geometry, not from the kernels.
!>   * The strip: a flat wall y = 1/2 from x = -1/2 to 1/2, nodes 1/16 apart,
!>     the fluid above, between two mirror planes x = -+1/2 on grid lines.
!>     phi is linear, so every step and every Newton is exact but for
!>     roundings: after four calls of 0.7 h the nodes are on y = 1/2 - D at
!>     their x, D is the sum of the displacements to the bit, each call is 3
!>     sub-steps and gives fraction 1 and no event; the volume swept is D
!>     times the width; the fluid gained is D + (1 - f) h^2, f the part of
!>     a cell the front is below a grid row: at each plane the polygon of the
!>     cell that holds the wall's end is a triangle where the fluid is a
!>     rectangle, half a cell at the start and half the front's height in
!>     its cell after; no node goes back, no fill falls back, nothing fires
!>     in the nodes' steps; the fields of the start alone are freed.
!>   * The port: a round port of 64 sides, no body, the displacement
!>     d (1 + cos(theta)/4) by side. Three calls of 2 d against six calls
!>     of d: the same sub-steps (a factor 2 between displacement and time),
!>     so the same bits in every field, node and sum of volumes, on a band
!>     that has gained blocks: nothing a call keeps for itself changes the
!>     result. D is the sum of each one's displacements in call order.
!>   * Two round ports of radius 0.15 whose centres are 0.6 apart: their
!>     fluids join when each has moved 0.15 = 4.8 h. The fluid of the nodes
!>     joins when two fluid nodes, one of each port, are a grid edge or a
!>     joined saddle's diagonal apart: not while the ports are more than
!>     sqrt(2) h apart, surely once they overlap by sqrt(2) h (the lens
!>     holds a node). The gap closes at twice the stroke and the event
!>     comes at the end of its sub-step: FRONTS_MERGE, count 1, between
!>     4.8 h - h/sqrt(2) and 4.8 h + h/sqrt(2) + a sub-step, less and plus
!>     0.1 h for the fronts' own error (the 48-gons' sagitta 0.01 h; the
!>     scheme's is not derived). It stops the call: the fraction is the
!>     part applied; the regression stays ready.
!>   * An island: the strip's wall at y = 0 and, in the fluid above it, a
!>     16-gon of propellant of radius 3 h about the node (0, 1/2). Its last
!>     solid node is its centre, which the front reaches at the 16-gon's
!>     inradius, 2.94 h: PATCH_CONSUMED with face 0, count 1, within a cell
!>     of it (the level set of an island of 6 cells: not derived). In that
!>     sub-step the band switches the island's blocks off: the fluid is
!>     compared before the band. A call made after it with the same list
!>     of events runs all its sub-steps: only the events of a sub-step stop.
!>   * Half an island: two half discs of propellant on the symmetry plane
!>     y = 0, of radius 3 h and 10 h. The small one's two ends finish when
!>     its front leaves the plane, at its 8 sides' inradius, 2.94 h, within a
!>     cell (not derived): PATCH_CONSUMED with the face of its first end,
!>     the wall segment 1, count 2.
!>   * A held corner: a grain with its casing r = 3/4, the wall from
!>     (1/2, 3/4) down to (1/2, 3/8), along r = 3/8 to (-1/2, 3/8) and up to
!>     (-1/2, 3/4), the segments numbered from the wall's last to its
!>     first; the first corner held. The span from the wall's start to it
!>     is 3/8 - D long: SPAN_BLOCKEDGE when it is under a quarter of 3/8, at
!>     D = 9 h but for the nodes' error at the corner (under half a cell:
!>     not derived), count 1, its face the wall segment of the span's first
!>     side, the last one (28), not the side's own number (1).
!>   * The chain made here: the sub-steps composed in this program from
!>     the public routines in the order of the module's header, on its own
!>     copies of the fields and of the nodes. It takes nothing from the
!>     regression but the start: the wall side of each wall segment is
!>     found from the places, phiP0 and phi_I are computed again on every
!>     block of each new set (Morph_LS_Inert_Field; the distance from the
!>     wall as a front of its own) where the module moves them, psi by its
!>     formula. After every call the blocks, phi, phiP0, phi_I, the nodes,
!>     D, the sums and counts, the events and the fraction are those of
!>     Morph_Regression_Advance, bit for bit: on the port with an uneven
!>     displacement, on the port reinitialised at every sub-step (a
!>     threshold of 1e-9), on the port with half its sides still (the speed
!>     rebuilt across the jump goes below 0 and is cut), on the port under a
!>     casing, on the strip with plane normals of length 2 as its band
!>     moves, on the island and on the half island through their events
!>     (the half island also under a casing: the plane a mirror beside a
!>     casing), on the grain with its held corner through its event, with
!>     its casing and with an inert plane in its place, and on half the
!>     grain, its casing and a mirror plane.
!>   * Its refusals, each by its own message, the regression untouched
!>     (a value at 0, infinite and a NaN where one must be finite and
!>     positive); the limits that pass: no displacement (fraction 1,
!>     nothing moves), the least one above 0, an off margin equal to M h, a
!>     beta of 0.
!>   * The strip 6 h above the grid's lower edge, asked 5 h in 17
!>     sub-steps: the nodes are within 3 nodes of the edge at the end of the
!>     11th, 6 h - 11 (5/17) h = 2.76 h above it. The call fails there, the
!>     regression is left not ready, the fraction is 10/17, the part applied
!>     before, and the next call is refused. The same toward the other three
!>     edges, 2 h from the limit: in the 7th sub-step, the fraction 6/17.
!>     From 3 h above the lower edge the first sub-step fails: fraction 0.
!>   * A casing that ends inside the grid: the port's band reaches a block
!>     beyond its end in the third sub-step. The call fails there, the
!>     regression not ready, the fraction 2/3.
!>   * An exchange of one rank that fails at a chosen call of each kind, on
!>     the port moved by a call of one sub-step: at each call in turn the
!>     exchange's status and the fraction 0; the regression ready and
!>     untouched, the start's fields still there, where the call failed
!>     before the step (the verdict at entry, the calls of the first front,
!>     counted on a front made alone), else not ready and the next call
!>     refused; one call past the last, the bits of the reference. In a call
!>     of two sub-steps, the last call of each kind: the fraction 1/2. That
!>     call makes the exchange's calls of two calls of one sub-step, less
!>     the verdict and the front of the second: the front is kept from one
!>     sub-step to the next.
!>   * 2 to 4 simulated ranks (block b on rank 5 b mod min(n, 3): with 4
!>     ranks the last has no block), on the port with its uneven displacement
!>     and on the island through its event: a negative displacement on the
!>     last rank alone is refused by all (its message there, its code and
!>     its rank elsewhere), ranks that ask different displacements are all
!>     refused, and nothing moves; then each rank's blocks, the nodes, D,
!>     the sums, the events and the fractions have the bits of one rank.
!> Built without OpenMP, the simulated ranks are skipped.
!> The bits of phi and of the nodes are printed folded, so the 1- and
!> 8-thread outputs, which the suite compares byte for byte, compare them.
!> One rank; the call of a kind whose count reaches fail(kind) fails (kind
!> 1 allgather, 2 swap, 3 ordered sum; 0 for none). calls(kind): the calls
!> so far.
module test_morph_regression_advance_fex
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

end module test_morph_regression_advance_fex


module test_morph_regression_advance_mat
  use iso_fortran_env, only: I4 => int32, R8 => real64
contains
  pure integer(I4) function mat_at ( x, y )
    real(R8), intent(in) :: x, y
    mat_at = 1
    if ( x /= x .or. y /= y ) mat_at = 0
  end function mat_at
end module test_morph_regression_advance_mat

program test_morph_regression_advance
  use iso_fortran_env,     only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_Events
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Distance
  use Morph_AABB
  use Morph_LS_Grid
  use Morph_LS_Velocity
  use Morph_LS_Band
  use Morph_LS_Fill
  use Morph_LS_Reinit
  use Morph_LS_Inert
  use Morph_LS_Nodes
  use Morph_LS_Checks
  use Morph_Regression
  use Morph_Regression_Substep
  use test_morph_regression_advance_mat
  use test_morph_regression_advance_fex
  !$ use omp_lib

  implicit none

  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -1.0_R8, -0.5_R8 ]
  real(R8),    parameter :: PI      = 3.14159265358979323846_R8
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 8, 6 ]
  integer(I4), parameter :: NB      = NBLK(1)*NBLK(2)
  !> the strip: phi linear, so a sub-step moves the front and the nodes
  !> exactly but for roundings of values under 1 (1.1e-16 each), under ten
  !> a sub-step; 12 sub-steps
  real(R8),    parameter :: TOL_FLAT = 1.4e-14_R8
  !> the strip's volumes: a sub-step sums at most 2048 cells and 16 sides,
  !> each within 3 roundings of a value under h^2 (2.2e-19 each); 12 sub-steps
  real(R8),    parameter :: TOL_VOL  = 2.0e-14_R8

  !> The test's own regression: what the chain made here carries from call
  !> to call.
  type :: own_t
    type(morph_ls_grid_t)        :: grid
    real(R8),    allocatable     :: phi(:,:,:), phiP0(:,:,:), phiI(:,:,:), D(:), xref(:,:)
    type(morph_ls_nodes_t)       :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_ls_front_t)       :: fw
    type(morph_aabb_t)           :: tw
    integer(I4), allocatable     :: sseg(:), endf(:,:)
    logical,     allocatable     :: hold(:)
    real(R8)    :: vf = 0.0_R8, vs = 0.0_R8, e = 0.0_R8
    integer(I4) :: nsub = 0, nre = 0, nfall = 0, nback = 0
  end type own_t

  type(morph_exchange_serial_t) :: ex
  integer(I4) :: nfail, n

  nfail = 0
  write(*,'(A)') '== Morph regression advance =='
  call flat ()
  call split ()
  call ports ()
  call island ()
  call half_island ()
  call corner ()
  call chains ()
  call refusals ()
  call midway ()
  call edges ()
  call short_casing ()
  call exchange_fails ()
  n = 1
  !$ n = 0
  if ( n == 1 ) then
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  else
    do n = 2, 4
      call ranks ( n, .false. )
      call ranks ( n, .true. )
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


  !> The strip's wall at y = yw: 16 segments from x = -1/2 to 1/2.
  subroutine strip_wall ( wall, yw )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(in)  :: yw
    integer(I4) :: k
    allocate( wall%x(2,17), wall%seg(2,16), wall%kind(16), wall%mat(16) )
    do k = 0, 16
      wall%x(:,k+1) = [ -0.5_R8 + real(k, R8)/16.0_R8, yw ]
    enddo
    do k = 1, 16
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine strip_wall


  !> The parameters of the tests: a band of 10 h, off beyond 14 h, 2
  !> iterations of the reinitialisation (4 * 2 <= 10 - 2).
  function params () result ( par )
    type(morph_reg_params_t) :: par
    par%M            = 10.0_R8
    par%m_off        = 14.0_R8*H
    par%reinit_iters = 2
  end function params


  !> The strip started: its wall at y = yw between the two mirror planes.
  subroutine start_strip ( reg, yw, st )
    type(morph_regression_t), intent(inout) :: reg
    real(R8),                 intent(in)    :: yw
    type(morph_status_t),     intent(out)   :: st
    type(morph_wall2d_t) :: wall
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: i
    call strip_wall ( wall, yw )
    pp(:,1) = [ -0.5_R8, yw ]
    pn(:,1) = [  1.0_R8, 0.0_R8 ]
    pp(:,2) = [  0.5_R8, yw ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
  end subroutine start_strip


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


  !> The bits of phi and of the nodes of a regression, folded.
  function folded ( reg ) result ( fold )
    type(morph_regression_t), intent(in) :: reg
    integer(I8) :: fold
    integer(I4) :: i, j, k, q
    fold = 0
    do k = 1, size(reg%phi,3)
      do j = 1, NBN
        do i = 1, NBN
          fold = ieor( ishftc(fold, 7), transfer(reg%phi(i,j,k), 0_I8) )
        enddo
      enddo
    enddo
    do q = 1, reg%nodes%nn
      fold = ieor( ishftc(fold, 7), transfer(reg%nodes%x(1,q), 0_I8) )
      fold = ieor( ishftc(fold, 7), transfer(reg%nodes%x(2,q), 0_I8) )
      fold = ieor( ishftc(fold, 7), transfer(reg%nodes%u(q), 0_I8) )
    enddo
  end function folded


  subroutine flat ()
    type(morph_regression_t) :: reg
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(16), frac, dd, f
    integer(I4) :: c
    logical     :: ok, okf

    call start_strip ( reg, 0.5_R8, st )
    call check ( st%ok() .and. reg%ready, 'the strip, a flat wall between two mirror planes: started' )
    d   = 0.7_R8*H
    dd  = 0.0_R8
    ok  = .true.
    okf = .true.
    do c = 1, 4
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
      ok  = ok .and. st%ok() .and. reg%ready
      okf = okf .and. frac == 1.0_R8
      dd  = dd + d(1)
    enddo
    call check ( ok, 'the strip: four calls of 0.7 h, the status OK and the regression ready after each' )
    call check ( okf .and. ev%n == 0, 'the strip: each fraction 1, no event' )
    call check ( all( reg%D == dd ), 'the strip: D the sum of the four displacements, bit for bit' )
    call check ( reg%nsub == 12, 'the strip: 3 sub-steps a call (0.7 h in strokes of at most 0.3 h), 12 in all' )
    call check ( maxval(abs(reg%nodes%x(2,:) - (0.5_R8 - dd))) <= TOL_FLAT .and. &
                 maxval(abs(reg%nodes%x(1,:) - reg%x_ref(1,:))) <= TOL_FLAT, &
                 'the strip: the nodes on the line y = 1/2 - D, each at its x, within 1.4e-14' )
    write(*,'(A,2ES10.2)') '   # the strip: the largest |y - (1/2 - D)| and |x - x at the start| of a node: ', &
          maxval(abs(reg%nodes%x(2,:) - (0.5_R8 - dd))), maxval(abs(reg%nodes%x(1,:) - reg%x_ref(1,:)))
    call check ( abs(reg%vol_swept - dd) <= TOL_VOL, 'the strip: the volume swept D times the width 1, within 2e-14' )
    f = dd/H - aint(dd/H)
    call check ( abs(reg%vol_fluid - (dd + (1.0_R8 - f)*H*H)) <= TOL_VOL, &
                 'the strip: the fluid gained D + (1 - f) h^2, the polygons'' cut corners at the two planes, within 2e-14' )
    write(*,'(A,2ES10.2)') '   # the strip: the volume swept less D, the fluid gained less D + (1 - f) h^2: ', &
          reg%vol_swept - dd, reg%vol_fluid - (dd + (1.0_R8 - f)*H*H)
    call check ( reg%nback == 0 .and. reg%nfall == 0 .and. reg%nreinit == 0, &
                 'the strip: no node back to solid, no fallback of the fill, no reinitialisation' )
    call check ( reg%cnt%missing == 0 .and. reg%cnt%capped == 0 .and. reg%cnt%consumed == 0 .and. reg%cnt%merged == 0 &
                 .and. reg%cnt%passed == 0 .and. reg%cnt%lost == 0 .and. all( reg%nodes%alive ), &
                 'the strip: nothing fired in the nodes'' steps, both ends alive' )
    call check ( .not. allocated(reg%phi0) .and. .not. allocated(reg%cps) .and. .not. allocated(reg%cpt) .and. &
                 .not. allocated(reg%nmat), 'the strip: the fields of the start alone freed' )
    write(*,'(A,Z16.16)') '   # the strip''s phi and nodes after the four calls, their bits folded: ', folded(reg)
    call Morph_Regression_Free ( reg )
  end subroutine flat


  !> The port started: 64 sides, radius 0.2 about (0, 0.2).
  subroutine start_port ( reg, st )
    type(morph_regression_t), intent(inout) :: reg
    type(morph_status_t),     intent(out)   :: st
    type(morph_wall2d_t) :: wall
    integer(I4) :: i
    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st )
  end subroutine start_port


  subroutine split ()
    type(morph_regression_t) :: ra, rb
    type(morph_event_list_t) :: eva, evb
    type(morph_status_t)     :: sta, stb
    real(R8)    :: d1(64), fa, fb
    integer(I4) :: k, c, n0
    logical     :: ok

    do k = 1, 64
      d1(k) = (0.4_R8*H)*(1.0_R8 + 0.25_R8*cos(2.0_R8*PI*(real(k, R8) - 0.5_R8)/64.0_R8))
    enddo
    call start_port ( ra, sta )
    call start_port ( rb, stb )
    call check ( sta%ok() .and. stb%ok(), 'the port, 64 sides round (0, 0.2), no body: started twice' )
    n0 = count(ra%grid%active)
    ok = .true.
    do c = 1, 3
      call Morph_Regression_Advance ( ra, 2.0_R8*d1, ex, eva, fa, sta )
      ok = ok .and. sta%ok() .and. fa == 1.0_R8 .and. ra%nsub == 4*c
      call Morph_Regression_Advance ( rb, d1, ex, evb, fb, stb )
      ok = ok .and. stb%ok() .and. fb == 1.0_R8 .and. rb%nsub == 4*c - 2
      call Morph_Regression_Advance ( rb, d1, ex, evb, fb, stb )
      ok = ok .and. stb%ok() .and. fb == 1.0_R8 .and. rb%nsub == 4*c
    enddo
    call check ( ok, 'the port: three calls of 2 d in 4 sub-steps each, six calls of d in 2 each (d up to 0.5 h)' )
    ok = size(ra%grid%blk) == size(rb%grid%blk)
    if ( ok ) ok = all( ra%grid%blk == rb%grid%blk )
    write(*,'(A,I0,A,I0)') '   # the port: active blocks at the start ', n0, ', after the calls ', count(ra%grid%active)
    call check ( ok .and. count(ra%grid%active) > n0, 'the port: the same active blocks, more than at the start' )
    if ( ok ) ok = same3(ra%phi, rb%phi) .and. same3(ra%phiP0, rb%phiP0) .and. same3(ra%phiI, rb%phiI)
    call check ( ok, 'the port: phi, phiP0 and phi_I the same bits' )
    call check ( same(ra%nodes%x, rb%nodes%x) .and. all( ra%nodes%u == rb%nodes%u ), 'the port: the nodes the same bits' )
    call check ( all( ra%D == (2.0_R8*d1 + 2.0_R8*d1) + 2.0_R8*d1 ) .and. &
                 all( rb%D == ((((d1 + d1) + d1) + d1) + d1) + d1 ), &
                 'the port: each D the sum of its calls'' displacements in their order, bit for bit' )
    call check ( ra%vol_fluid == rb%vol_fluid .and. ra%vol_swept == rb%vol_swept .and. ra%e_last == rb%e_last .and. &
                 ra%nback == rb%nback .and. ra%nfall == rb%nfall .and. ra%nreinit == rb%nreinit .and. &
                 eva%n == 0 .and. evb%n == 0, 'the port: the same sums, no event' )
    write(*,'(A,2ES11.3,A,ES11.3)') '   # the port: the fluid gained and the volume swept: ', ra%vol_fluid, ra%vol_swept, &
          ', E ', ra%e_last
    write(*,'(A,Z16.16)') '   # the port''s phi and nodes, their bits folded: ', folded(ra)
    call Morph_Regression_Free ( ra )
    call Morph_Regression_Free ( rb )
  end subroutine split


  !> Calls of d (ns) until an event or ncalls: the calls made, the last
  !> status and fraction.
  subroutine run ( reg, d, ncalls, ev, made, frac, st )
    type(morph_regression_t), intent(inout) :: reg
    real(R8),                 intent(in)    :: d(:)
    integer(I4),              intent(in)    :: ncalls
    type(morph_event_list_t), intent(inout) :: ev
    integer(I4),              intent(out)   :: made
    real(R8),                 intent(out)   :: frac
    type(morph_status_t),     intent(out)   :: st
    made = 0
    frac = 0.0_R8
    do while ( made < ncalls )
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
      made = made + 1
      if ( .not. st%ok() .or. ev%n > 0 ) exit
    enddo
  end subroutine run


  subroutine ports ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall, w1, w2
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(96), frac, s
    integer(I4) :: i, made
    logical     :: ok

    call port_wall ( w1, -0.3_R8, 0.2_R8, 0.15_R8, 48 )
    call port_wall ( w2,  0.3_R8, 0.2_R8, 0.15_R8, 48 )
    allocate( wall%x(2,96), wall%seg(2,96), wall%kind(96), wall%mat(96) )
    wall%x(:,1:48)    = w1%x
    wall%x(:,49:96)   = w2%x
    wall%seg(:,1:48)  = w1%seg
    wall%seg(:,49:96) = w2%seg + 48
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st )
    call check ( st%ok() .and. reg%nodes%nch == 2, 'two ports of radius 0.15, their centres 0.6 apart: started, two chains' )
    d = 0.7_R8*H
    call run ( reg, d, 12, ev, made, frac, st )
    ok = st%ok() .and. reg%ready .and. ev%n == 1
    s  = 0.0_R8
    if ( ok ) then
      s  = ev%ev(1)%stroke
      ok = ev%ev(1)%code == MORPH_EV_FRONTS_MERGE .and. ev%ev(1)%stops .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 0
    endif
    call check ( ok, 'the two ports: one event, FRONTS_MERGE that stops, count 1; the status OK, the regression ready' )
    write(*,'(A,F8.4,A,I0,A,F7.4)') '   # the two ports: joined at the stroke ', s/H, ' h, in call ', made, ', fraction ', frac
    call check ( s >= (4.8_R8 - sqrt(0.5_R8) - 0.1_R8)*H .and. s <= (4.8_R8 + sqrt(0.5_R8) + 0.7_R8/3.0_R8 + 0.1_R8)*H, &
                 'the two ports: joined between 3.99 h and 5.84 h of stroke (4.8 h for the circles)' )
    call check ( s == maxval(reg%D) .and. all( reg%D == reg%D(1) ) .and. &
                 abs(s - (real(made-1, R8) + frac)*d(1)) <= 4.0_R8*epsilon(1.0_R8)*s .and. &
                 nint(3.0_R8*frac) >= 1 .and. abs(3.0_R8*frac - real(nint(3.0_R8*frac), R8)) <= 4.0_R8*epsilon(1.0_R8), &
                 'the two ports: the stroke of the event the D of every segment, the calls before plus k/3 of the last' )
    call Morph_Regression_Free ( reg )
  end subroutine ports


  subroutine island ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(32), frac, s, pp(2,2), pn(2,2)
    integer(I4) :: i, made, n0
    logical     :: ok

    call island_wall ( wall, pp, pn )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    call check ( st%ok() .and. reg%nodes%nch == 2, 'an island of radius 3 h above the strip''s wall: started, two chains' )
    n0 = count(reg%grid%active)
    d  = 0.7_R8*H
    call run ( reg, d, 8, ev, made, frac, st )
    ok = st%ok() .and. reg%ready .and. ev%n == 1
    s  = 0.0_R8
    if ( ok ) then
      s  = ev%ev(1)%stroke
      ok = ev%ev(1)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(1)%stops .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 0
    endif
    call check ( ok, 'the island: one event, PATCH_CONSUMED with face 0 that stops, count 1; the status OK' )
    write(*,'(A,F8.4,A,I0,A,F7.4,A,I0,A,I0)') '   # the island: gone at the stroke ', s/H, ' h, in call ', made, ', fraction ', &
          frac, '; active blocks ', n0, ' at the start, then ', count(reg%grid%active)
    call check ( s >= 1.94_R8*H .and. s <= (3.94_R8 + 0.7_R8/3.0_R8)*H, &
                 'the island: gone between 1.94 h and 4.18 h of stroke (2.94 h, the 16-gon''s inradius)' )
    call check ( count(reg%grid%active) < n0, 'the island: its blocks switched off in the sub-step of the event' )
    n0 = reg%nsub
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. ev%n == 1 .and. reg%nsub == n0 + 3, &
                 'the island: the call after it, with the event still in the list, runs its 3 sub-steps' )
    call Morph_Regression_Free ( reg )
  end subroutine island


  !> Two half discs of propellant on the plane y = 0: radius 3 h about
  !> (-0.4, 0), 8 sides, and 10 h about (0.3, 0), 24 sides, the fluid above.
  subroutine bumps_wall ( wall, pp, pn )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(out) :: pp(2,1), pn(2,1)
    integer(I4) :: k
    real(R8)    :: th
    allocate( wall%x(2,34), wall%seg(2,32), wall%kind(32), wall%mat(32) )
    do k = 0, 8
      th = PI*(1.0_R8 - real(k, R8)/8.0_R8)
      wall%x(:,k+1) = [ -0.4_R8 + (3.0_R8*H)*cos(th), (3.0_R8*H)*sin(th) ]
    enddo
    do k = 0, 24
      th = PI*(1.0_R8 - real(k, R8)/24.0_R8)
      wall%x(:,10+k) = [ 0.3_R8 + (10.0_R8*H)*cos(th), (10.0_R8*H)*sin(th) ]
    enddo
    wall%x(2,[ 1, 9, 10, 34 ]) = 0.0_R8
    do k = 1, 8
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    do k = 1, 24
      wall%seg(:,8+k) = [ 9 + k, 10 + k ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    pp(:,1) = [ 0.0_R8, 0.0_R8 ]
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
  end subroutine bumps_wall


  subroutine half_island ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(32), frac, s, pp(2,1), pn(2,1)
    integer(I4) :: i, made
    logical     :: ok

    call bumps_wall ( wall, pp, pn )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true. ] )
    call check ( st%ok() .and. reg%nodes%nch == 2, 'half an island: two half discs on a symmetry plane, started, two chains' )
    d = 0.7_R8*H
    call run ( reg, d, 8, ev, made, frac, st )
    ok = st%ok() .and. reg%ready .and. ev%n == 1
    s  = 0.0_R8
    if ( ok ) then
      s  = ev%ev(1)%stroke
      ok = ev%ev(1)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(1)%stops .and. ev%ev(1)%count == 2 .and. ev%ev(1)%face == 1
    endif
    call check ( ok, 'half an island: one event, PATCH_CONSUMED with the face of its first end (1) that stops, count 2' )
    write(*,'(A,F8.4,A,I0,A,F7.4)') '   # half an island: its ends finished at the stroke ', s/H, ' h, in call ', made, &
          ', fraction ', frac
    call check ( s >= 1.94_R8*H .and. s <= (3.94_R8 + 0.7_R8/3.0_R8)*H .and. .not. any( reg%nodes%alive(:,1) ) .and. &
                 all( reg%nodes%alive(:,2) ), &
                 'half an island: finished between 1.94 h and 4.18 h of stroke (2.94 h), the other chain''s ends alive' )
    call Morph_Regression_Free ( reg )
  end subroutine half_island


  subroutine corner ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(28), frac, s
    integer(I4) :: i, made
    logical     :: hv(29), ok

    call grain_wall ( wall, .false. )
    hv    = .false.
    hv(7) = .true.
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.75_R8, -2.0_R8, 0.75_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fc, st )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, casing=fc, &
                                 hold_vertex=hv )
    ok = st%ok()
    if ( ok ) ok = reg%nodes%nch == 1 .and. count(reg%nodes%anchor) == 2 .and. count(reg%hold) == 1 .and. reg%cseg(1) == 28
    if ( ok ) ok = reg%hold(7) .and. reg%nodes%anchor(7) .and. reg%nodes%anchor(23)
    call check ( ok, 'a grain with its casing, its first corner held: started, the side 1 of its chain the wall segment 28' )
    d = 0.7_R8*H
    call run ( reg, d, 20, ev, made, frac, st )
    ok = st%ok() .and. reg%ready .and. ev%n == 1
    s  = 0.0_R8
    if ( ok ) then
      s  = ev%ev(1)%stroke
      ok = ev%ev(1)%code == MORPH_EV_SPAN_BLOCKEDGE .and. ev%ev(1)%stops .and. ev%ev(1)%count == 1
    endif
    call check ( ok, 'the held corner: one event, SPAN_BLOCKEDGE that stops, count 1; the status OK' )
    i = 0
    if ( ev%n >= 1 ) i = ev%ev(1)%face
    write(*,'(A,F8.4,A,I0,A,F7.4,A,I0)') '   # the held corner: the span collapsed at the stroke ', s/H, ' h, in call ', made, &
          ', fraction ', frac, ', face ', i
    call check ( s >= 8.5_R8*H .and. s <= (9.5_R8 + 0.7_R8/3.0_R8)*H, &
                 'the held corner: the span from the wall''s start under a quarter of its length between 8.5 h and 9.74 h ' // &
                 'of stroke (9 h for the exact corner)' )
    ok = ev%n == 1
    if ( ok ) ok = ev%ev(1)%face == 28
    call check ( ok, 'the held corner: the face of the event the wall segment of the span''s first side, 28' )
    call Morph_Regression_Free ( reg )
  end subroutine corner


  !> The test's own regression from one just started on wall: its copies of
  !> the grid, the fields and the nodes; the wall as a front and its tree;
  !> sseg, the wall segment of each side of the chains, endf, that of the
  !> first and last side of each open chain, and hold, from the places.
  subroutine own_start ( o, reg, wall, hv )
    type(own_t),              intent(out) :: o
    type(morph_regression_t), intent(in)  :: reg
    type(morph_wall2d_t),     intent(in)  :: wall
    logical,                  intent(in)  :: hv(:)
    type(morph_status_t) :: st
    integer(I4) :: c, ka, kb, s, v, nside

    o%grid  = reg%grid
    o%phi   = reg%phi
    o%phiP0 = reg%phiP0
    o%phiI  = reg%phiI
    o%nodes = reg%nodes
    o%xref  = reg%nodes%x
    allocate( o%D(size(wall%seg,2)), o%sseg(size(wall%seg,2)), o%endf(2,reg%nodes%nch), o%hold(reg%nodes%nn) )
    o%D    = 0.0_R8
    o%sseg = 0
    o%endf = 0
    call Morph_LS_Front_Init ( wall%x, wall%seg, o%fw, st )
    call Morph_AABB_Build ( o%tw, o%fw, st )
    nside = 0
    do c = 1, reg%nodes%nch
      do ka = reg%nodes%first(c), reg%nodes%first(c+1) - 1
        kb = ka + 1
        if ( ka == reg%nodes%first(c+1) - 1 ) then
          if ( .not. reg%nodes%closed(c) ) cycle
          kb = reg%nodes%first(c)
        endif
        nside = nside + 1
        do s = 1, size(wall%seg,2)
          if ( all( wall%x(:,wall%seg(1,s)) == reg%nodes%x(:,ka) ) .and. &
               all( wall%x(:,wall%seg(2,s)) == reg%nodes%x(:,kb) ) ) o%sseg(nside) = s
        enddo
        if ( .not. reg%nodes%closed(c) ) then
          if ( ka == reg%nodes%first(c) )       o%endf(1,c) = o%sseg(nside)
          if ( kb == reg%nodes%first(c+1) - 1 ) o%endf(2,c) = o%sseg(nside)
        endif
      enddo
    enddo
    o%hold = .false.
    do ka = 1, reg%nodes%nn
      do v = 1, size(wall%x,2)
        if ( all( wall%x(:,v) == reg%nodes%x(:,ka) ) ) o%hold(ka) = hv(v)
      enddo
    enddo
  end subroutine own_start


  !> One call of the chain made here (the module header's order) on o: the
  !> displacements d by wall segment, the casing fc where hasc, the planes.
  subroutine own_call ( o, par, d, hasc, fc, pp, pn, mir, ev, frac, st )
    type(own_t),              intent(inout) :: o
    type(morph_reg_params_t), intent(in)    :: par
    real(R8),                 intent(in)    :: d(:), pp(:,:), pn(:,:)
    logical,                  intent(in)    :: hasc, mir(:)
    type(morph_ls_front_t),   intent(in)    :: fc
    type(morph_event_list_t), intent(inout) :: ev
    real(R8),                 intent(out)   :: frac
    type(morph_status_t),     intent(out)   :: st
    type(morph_ls_front_t)       :: front
    type(morph_aabb_t)           :: tree
    type(morph_ls_fill_gather_t) :: gath
    real(R8),    allocatable :: d0(:), val(:), g(:), vls(:,:,:), psi0(:,:,:), psi1(:,:,:), phib(:,:,:), xp(:,:)
    integer(I4), allocatable :: from(:)
    logical,     allocatable :: alp(:,:), burn(:)
    integer(I4) :: n, k, s, c, ka, kb, sd, best, b, i0, j0, i, j, sl, nf, nt, ng, nb, nt2, ng2, nb2, ne0, e
    real(R8)    :: dmax, mx, my, t, px, py, d2, least, qx, qy, dv, dv2, sw, eik, stroke
    logical     :: done, halt

    call st%clear()
    frac = 1.0_R8
    dmax = maxval(d)
    if ( .not. dmax > 0.0_R8 ) return
    n  = ceiling(dmax/(par%ds_sub*H))
    d0 = o%D
    allocate( burn(size(d)) )
    burn = .true.
    do k = 1, n
      psi0 = min( max(o%phiP0, o%phi), o%phiI )
      call Morph_LS_Contour ( o%grid, ex, o%phi, front, st )
      if ( .not. st%ok() ) return
      call Morph_AABB_Build ( tree, front, st )
      if ( allocated(val) ) deallocate( val )
      allocate( val(front%ns) )
      do s = 1, front%ns
        mx = 0.5_R8*(front%x(1,front%seg(1,s)) + front%x(1,front%seg(2,s)))
        my = 0.5_R8*(front%x(2,front%seg(1,s)) + front%x(2,front%seg(2,s)))
        best  = 0
        least = huge(1.0_R8)
        sd    = 0
        do c = 1, o%nodes%nch
          do ka = o%nodes%first(c), o%nodes%first(c+1) - 1
            kb = ka + 1
            if ( ka == o%nodes%first(c+1) - 1 ) then
              if ( .not. o%nodes%closed(c) ) cycle
              kb = o%nodes%first(c)
            endif
            sd = sd + 1
            if ( all( o%nodes%x(:,ka) == o%nodes%x(:,kb) ) ) cycle
            call Morph_LS_Seg_Closest ( mx, my, o%nodes%x(1,ka), o%nodes%x(2,ka), o%nodes%x(1,kb), o%nodes%x(2,kb), &
                                        t, px, py, d2 )
            if ( d2 < least ) then
              least = d2
              best  = sd
            endif
          enddo
        enddo
        val(s) = d(o%sseg(best))
      enddo
      g = val
      call Morph_LS_Velocity_Slopes ( front, val, g, st )
      if ( allocated(vls) ) deallocate( vls )
      allocate( vls(NBN, NBN, size(o%grid%blk)) )
      call Morph_LS_Velocity_Extend ( o%grid, front, tree, val, g, vls, st )
      vls = min( vls, 0.0_R8 )
      call Morph_LS_HJ_Step ( o%grid, ex, o%phi, vls, 1.0_R8/real(n, R8), st )
      if ( .not. st%ok() ) return
      psi1 = min( max(o%phiP0, o%phi), o%phiI )
      call Morph_LS_Checks_Fluid ( o%grid, ex, psi0, psi1, par%axisym, nt, ng, dv, nb, st )
      if ( .not. st%ok() ) return
      call Morph_LS_Band_Follow ( o%grid, ex, o%phi, par%M*H, par%m_off, from, nf, st )
      if ( .not. st%ok() ) return
      deallocate( o%phiP0, o%phiI )
      allocate( o%phiP0(NBN, NBN, size(o%grid%blk)), o%phiI(NBN, NBN, size(o%grid%blk)) )
      do sl = 1, size(o%grid%blk)
        b  = o%grid%blk(sl)
        i0 = mod(b-1, NBLK(1))*NBN
        j0 = ((b-1)/NBLK(1))*NBN
        do j = 1, NBN
          do i = 1, NBN
            qx = X0(1) + real(i0+i-1, R8)*H
            qy = X0(2) + real(j0+j-1, R8)*H
            call Morph_AABB_Nearest ( o%tw, o%fw, qx, qy, s, t, px, py, d2 )
            o%phiP0(i,j,sl) = Morph_LS_Signed_Value ( o%fw, qx, qy, s, t, px, py, d2 )
          enddo
        enddo
      enddo
      o%phiI = huge(1.0_R8)
      if ( hasc ) then
        call Morph_LS_Inert_Field ( o%grid, o%phiI, st, casing=fc, plane_p=pp, plane_n=pn )
      else if ( size(pp,2) > 0 ) then
        call Morph_LS_Inert_Field ( o%grid, o%phiI, st, plane_p=pp, plane_n=pn )
      endif
      if ( .not. st%ok() ) return
      phib = o%phi
      call Morph_LS_Reinit_If_Needed_Grid ( o%grid, ex, o%phi, par%reinit_band*H, par%reinit_thr, par%reinit_iters, &
                                            par%reinit_beta, done, eik, st )
      if ( .not. st%ok() ) return
      if ( done ) then
        psi0 = min( max(o%phiP0, phib), o%phiI )
        psi1 = min( max(o%phiP0, o%phi), o%phiI )
        call Morph_LS_Checks_Fluid ( o%grid, ex, psi0, psi1, par%axisym, nt2, ng2, dv2, nb2, st )
        if ( .not. st%ok() ) return
        nt = nt + nt2
        ng = ng + ng2
        dv = dv + dv2
        nb = nb + nb2
        o%nre = o%nre + 1
      endif
      call Morph_LS_Contour ( o%grid, ex, o%phi, front, st )
      if ( .not. st%ok() ) return
      call Morph_AABB_Build ( tree, front, st )
      call Morph_LS_Fill_Gather ( o%grid, ex, o%phi, gath, st )
      if ( .not. st%ok() ) return
      xp  = o%nodes%x
      alp = o%nodes%alive
      if ( hasc ) then
        call Morph_LS_Nodes_Step ( o%nodes, gath, front, tree, dmax/real(n, R8), .true., o%cnt, st, casing=fc, &
                                   plane_p=pp, plane_n=pn, plane_mirror=mir, hold=o%hold )
      else
        call Morph_LS_Nodes_Step ( o%nodes, gath, front, tree, dmax/real(n, R8), .true., o%cnt, st, &
                                   plane_p=pp, plane_n=pn, plane_mirror=mir, hold=o%hold )
      endif
      if ( .not. st%ok() ) return
      call Morph_LS_Checks_Swept ( xp, o%nodes%x, o%nodes%first, o%nodes%closed, burn, d(o%sseg)*(1.0_R8/real(n, R8)), &
                                   par%axisym, sw, st )
      if ( .not. st%ok() ) return
      o%D    = d0 + d*(real(k, R8)/real(n, R8))
      stroke = maxval(o%D)
      ne0    = ev%n
      call Morph_LS_Checks_Spans ( o%nodes%x, o%xref, o%nodes%first, o%nodes%closed, o%nodes%anchor, o%hold, stroke, ev, st )
      if ( .not. st%ok() ) return
      do e = ne0 + 1, ev%n
        ev%ev(e)%face = o%sseg(ev%ev(e)%face)
      enddo
      call Morph_LS_Checks_Events ( nt, ng, alp, o%nodes%alive, o%endf, stroke, ev, st )
      if ( .not. st%ok() ) return
      o%vf    = o%vf + dv
      o%vs    = o%vs + sw
      o%nsub  = o%nsub + 1
      o%nfall = o%nfall + nf
      o%nback = o%nback + nb
      o%e     = eik
      frac    = real(k, R8)/real(n, R8)
      halt = .false.
      do e = ne0 + 1, ev%n
        if ( ev%ev(e)%stops ) halt = .true.
      enddo
      if ( halt ) exit
    enddo
  end subroutine own_call


  !> True when the regression and the test's own have the same bits: blocks,
  !> fields, nodes, D, sums and counts.
  logical function agree ( reg, o ) result ( ok )
    type(morph_regression_t), intent(in) :: reg
    type(own_t),              intent(in) :: o
    ok = reg%ready .and. size(reg%grid%blk) == size(o%grid%blk)
    if ( ok ) ok = all( reg%grid%blk == o%grid%blk ) .and. all( reg%grid%active .eqv. o%grid%active )
    if ( ok ) ok = same3(reg%phi, o%phi) .and. same3(reg%phiP0, o%phiP0) .and. same3(reg%phiI, o%phiI)
    if ( ok ) ok = same(reg%nodes%x, o%nodes%x) .and. all( reg%nodes%u == o%nodes%u ) .and. &
                   all( reg%nodes%anchor .eqv. o%nodes%anchor ) .and. all( reg%nodes%alive .eqv. o%nodes%alive ) .and. &
                   all( reg%nodes%inert .eqv. o%nodes%inert )
    if ( ok ) ok = all( reg%D == o%D ) .and. reg%vol_fluid == o%vf .and. reg%vol_swept == o%vs .and. reg%e_last == o%e
    if ( ok ) ok = reg%nsub == o%nsub .and. reg%nreinit == o%nre .and. reg%nfall == o%nfall .and. reg%nback == o%nback
    if ( ok ) ok = reg%cnt%missing == o%cnt%missing .and. reg%cnt%capped == o%cnt%capped .and. &
                   reg%cnt%consumed == o%cnt%consumed .and. reg%cnt%merged == o%cnt%merged .and. &
                   reg%cnt%passed == o%cnt%passed .and. reg%cnt%crossed == o%cnt%crossed .and. &
                   reg%cnt%uncrossed == o%cnt%uncrossed .and. reg%cnt%lost == o%cnt%lost .and. &
                   reg%cnt%tips == o%cnt%tips .and. reg%cnt%walked == o%cnt%walked .and. reg%cnt%stopped == o%cnt%stopped
  end function agree


  !> True when the two lists hold the same events.
  logical function same_events ( a, b ) result ( ok )
    type(morph_event_list_t), intent(in) :: a, b
    integer(I4) :: e
    ok = a%n == b%n
    if ( .not. ok ) return
    do e = 1, a%n
      ok = ok .and. a%ev(e)%code == b%ev(e)%code .and. a%ev(e)%face == b%ev(e)%face .and. &
           a%ev(e)%count == b%ev(e)%count .and. a%ev(e)%stroke == b%ev(e)%stroke .and. &
           ( a%ev(e)%stops .eqv. b%ev(e)%stops ) .and. a%ev(e)%message == b%ev(e)%message
    enddo
  end function same_events


  !> A regression started on wall and the test's own, moved by ncalls calls
  !> of d (until an event): compared after every call.
  subroutine both ( what, wall, par, d, ncalls, hasc, fc, pp, pn, mir, hv, nev )
    character(len=*),         intent(in) :: what
    type(morph_wall2d_t),     intent(in) :: wall
    type(morph_reg_params_t), intent(in) :: par
    real(R8),                 intent(in) :: d(:), pp(:,:), pn(:,:)
    integer(I4),              intent(in) :: ncalls, nev
    logical,                  intent(in) :: hasc, mir(:), hv(:)
    type(morph_ls_front_t),   intent(in) :: fc
    type(morph_regression_t) :: reg
    type(own_t)              :: o
    type(morph_event_list_t) :: ev, evo
    type(morph_status_t)     :: st, sto
    real(R8)    :: frac, fraco
    integer(I4) :: i, c, n0
    logical     :: ok

    if ( hasc ) then
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc, &
                                   plane_p=pp, plane_n=pn, plane_mirror=mir, hold_vertex=hv )
    else if ( size(pp,2) > 0 ) then
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                   plane_p=pp, plane_n=pn, plane_mirror=mir, hold_vertex=hv )
    else
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, hold_vertex=hv )
    endif
    ok = st%ok()
    if ( ok ) then
      call own_start ( o, reg, wall, hv )
      ok = all( o%sseg > 0 ) .and. all( o%sseg == reg%cseg ) .and. all( o%endf == reg%end_face ) .and. &
           all( o%hold .eqv. reg%hold )
    endif
    call check ( ok, 'the chain made here, ' // what // ': started; the sides'' wall segments, the ends'' and the held ' // &
                 'nodes found from the places are the regression''s' )
    if ( .not. ok ) return
    n0 = count(reg%grid%active)
    do c = 1, ncalls
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
      call own_call ( o, par, d, hasc, fc, pp, pn, mir, evo, fraco, sto )
      ok = ok .and. st%ok() .and. sto%ok() .and. frac == fraco
      if ( ok ) ok = agree ( reg, o ) .and. same_events ( ev, evo )
      if ( .not. ok .or. ev%n > 0 ) exit
    enddo
    call check ( ok, 'the chain made here, ' // what // &
                 ': after every call the blocks, the fields, the nodes, D, the sums, the events and the fraction, bit for bit' )
    write(*,'(A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,Z16.16)') '   # ', what, ': calls ', min(c, ncalls), ', sub-steps ', &
          reg%nsub, ', reinitialised ', reg%nreinit, ', active blocks ', n0, ' then ', count(reg%grid%active), ', events ', &
          ev%n, ', nodes passed ', reg%cnt%passed, ', bits folded ', folded(reg)
    if ( nev > 0 ) call check ( ev%n == nev, 'the chain made here, ' // what // ': through its event' )
    if ( nev == 0 .and. ev%n /= 0 ) call check ( .false., 'the chain made here, ' // what // ': no event' )
    call Morph_Regression_Free ( reg )
  end subroutine both


  subroutine chains ()
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc, fp, none
    type(morph_reg_params_t) :: par
    type(morph_status_t)     :: st
    real(R8)    :: d(64), dh(64), d2(32), d3(28), pp(2,2), pn(2,2), p1(2,1), n1(2,1), nop(2,0)
    logical     :: nomir(0), hv(64)
    integer(I4) :: k

    hv = .false.
    do k = 1, 64
      d(k) = (0.9_R8*H)*(1.0_R8 + 0.25_R8*cos(2.0_R8*PI*(real(k, R8) - 0.5_R8)/64.0_R8))
    enddo
    dh = 0.9_R8*H
    dh(33:64) = 0.0_R8
    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    par = params()
    call both ( 'the port', wall, par, d, 5, .false., none, nop, nop, nomir, hv(1:64), 0 )
    par%reinit_thr = 1.0e-9_R8
    call both ( 'the port reinitialised', wall, par, d, 3, .false., none, nop, nop, nomir, hv(1:64), 0 )
    call both ( 'the port half still', wall, params(), dh, 4, .false., none, nop, nop, nomir, hv(1:64), 0 )
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.9_R8, -2.0_R8, 0.9_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fp, st )
    call both ( 'the port under a casing', wall, params(), d, 5, .true., fp, nop, nop, nomir, hv(1:64), 0 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call strip_wall ( wall, 0.5_R8 )
    pp(:,1) = [ -0.5_R8, 0.5_R8 ]
    pn(:,1) = [  2.0_R8, 0.0_R8 ]
    pp(:,2) = [  0.5_R8, 0.5_R8 ]
    pn(:,2) = [ -2.0_R8, 0.0_R8 ]
    do k = 1, 16
      d2(k) = (0.9_R8*H)*(1.0_R8 + 0.05_R8*sin(real(k, R8)))
    enddo
    call both ( 'the strip, normals of length 2', wall, params(), d2(1:16), 12, .false., none, pp, pn, [ .true., .true. ], &
                hv(1:17), 0 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call island_wall ( wall, pp, pn )
    do k = 1, 32
      d2(k) = (0.7_R8*H)*(1.0_R8 + 0.2_R8*sin(real(k, R8)))
    enddo
    call both ( 'the island', wall, params(), d2, 8, .false., none, pp, pn, [ .true., .true. ], hv(1:33), 1 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call bumps_wall ( wall, p1, n1 )
    call both ( 'half an island', wall, params(), d2, 8, .false., none, p1, n1, [ .true. ], hv(1:34), 1 )
    call both ( 'half an island under a casing', wall, params(), d2, 8, .true., fp, p1, n1, [ .true. ], hv(1:34), 1 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call grain_wall ( wall, .false. )
    hv(7) = .true.
    do k = 1, 28
      d3(k) = (0.8_R8*H)*(1.0_R8 + 0.1_R8*cos(real(k, R8)))
    enddo
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.75_R8, -2.0_R8, 0.75_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fc, st )
    call both ( 'the grain', wall, params(), d3, 20, .true., fc, nop, nop, nomir, hv(1:29), 1 )
    p1(:,1) = [ 0.0_R8, 0.75_R8 ]
    n1(:,1) = [ 0.0_R8, -1.0_R8 ]
    call both ( 'the grain on a plane', wall, params(), d3, 20, .false., none, p1, n1, [ .false. ], hv(1:29), 1 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call grain_wall ( wall, .true. )
    p1(:,1) = [ 0.0_R8, 0.375_R8 ]
    n1(:,1) = [ 1.0_R8, 0.0_R8 ]
    call both ( 'half the grain', wall, params(), d3(1:14), 20, .true., fc, p1, n1, [ .true. ], hv(1:15), 1 )
  end subroutine chains


  !> Morph_Regression_Advance refuses: the code, a word of the message,
  !> fraction 0, the regression as it was (r0) and ready.
  subroutine refused ( reg, r0, d, code, what, word )
    type(morph_regression_t), intent(inout) :: reg
    type(morph_regression_t), intent(in)    :: r0
    real(R8),                 intent(in)    :: d(:)
    integer(I4),              intent(in)    :: code
    character(len=*),         intent(in)    :: what, word
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8) :: frac
    logical  :: ok
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    ok = st%code == code .and. index(st%message, word) > 0 .and. frac == 0.0_R8 .and. ev%n == 0 .and. reg%ready
    if ( ok ) ok = same3(reg%phi, r0%phi) .and. same(reg%nodes%x, r0%nodes%x) .and. all( reg%D == r0%D ) .and. &
                   reg%nsub == r0%nsub .and. allocated(reg%phi0)
    call check ( ok, 'refused: ' // what )
    reg = r0
  end subroutine refused


  subroutine refusals ()
    type(morph_regression_t) :: reg, r0, rn
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(16), frac, nan, inf, zero, least
    integer(I4) :: i

    zero  = 0.0_R8
    nan   = zero/zero
    inf   = huge(1.0_R8)
    inf   = 2.0_R8*inf
    least = tiny(1.0_R8)
    least = least*epsilon(1.0_R8)
    d    = 0.7_R8*H
    frac = -1.0_R8
    call Morph_Regression_Advance ( rn, d, ex, ev, frac, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. index(st%message, 'not started') > 0 .and. frac == 0.0_R8 .and. &
                 .not. rn%ready, 'refused: a regression not started' )
    call start_strip ( reg, 0.5_R8, st )
    r0 = reg
    call refused ( reg, r0, d(1:15), MORPH_ERR_SHAPE, '15 displacements for 16 wall segments', '15 displacements' )
    d(7) = -1.0e-12_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a displacement below 0', 'negative or not finite' )
    d(7) = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a displacement that is a NaN', 'negative or not finite' )
    d(7) = huge(1.0_R8)
    d(7) = 2.0_R8*d(7)
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a displacement that is infinite', 'negative or not finite' )
    d = 0.7_R8*H
    reg%par%ds_sub = 0.0_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'ds_sub = 0', 'ds_sub is' )
    reg%par%ds_sub = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a ds_sub that is a NaN', 'ds_sub is' )
    reg%par%ds_sub = inf
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a ds_sub that is infinite', 'ds_sub is' )
    reg%par%M = 0.0_R8
    reg%par%reinit_iters = 0
    reg%par%m_off = 0.0_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a band of M = 0', 'margin M h' )
    reg%par%M = inf
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a band of M infinite', 'margin M h' )
    reg%par%M = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a band of M that is a NaN', 'margin M h' )
    reg%par%m_off = 9.9_R8*H
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'm_off below M h', 'off margin' )
    reg%par%m_off = inf
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'an m_off that is infinite', 'off margin' )
    reg%par%m_off = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'an m_off that is a NaN', 'off margin' )
    reg%par%reinit_iters = -1
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation of -1 iterations', '-1 iterations' )
    reg%par%reinit_beta = -0.5_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation''s beta below 0', 'beta is' )
    reg%par%reinit_beta = inf
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation''s beta that is infinite', 'beta is' )
    reg%par%reinit_beta = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation''s beta that is a NaN', 'beta is' )
    reg%par%reinit_band = 0.0_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation''s band of 0', 'band is' )
    reg%par%reinit_band = inf
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation''s band that is infinite', 'band is' )
    reg%par%reinit_band = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation''s band that is a NaN', 'band is' )
    reg%par%reinit_thr = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a reinitialisation''s threshold that is a NaN', 'threshold is a NaN' )
    reg%par%reinit_iters = 3
    call refused ( reg, r0, d, MORPH_ERR_INPUT, '3 iterations of the reinitialisation in a band of M = 10 (12 > 8)', &
                   '3 iterations' )
    reg%par%reinit_iters = 3
    reg%par%M = 11.5_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, '3 iterations in a band of M = 11.5 (12 > 9.5, where 3 a iteration would pass)', &
                   '3 iterations' )
    reg%par%M = 9.5_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, '2 iterations in a band of M = 9.5 (8 > 7.5, where M - 1 would pass)', &
                   '2 iterations' )
    reg%par%t0 = H
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a start''s stroke t0 above 0', 'no rule yet' )
    d = 1.0e9_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a displacement of more sub-steps than half the largest integer', &
                   'sub-steps asked' )
    d    = 0.0_R8
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. ev%n == 0 .and. reg%ready .and. reg%nsub == 0 .and. &
                 same3(reg%phi, r0%phi) .and. same(reg%nodes%x, r0%nodes%x) .and. all( reg%D == 0.0_R8 ) .and. &
                 allocated(reg%phi0), 'no displacement: fraction 1, nothing moves' )
    reg%par%ds_sub = 1.0e10_R8
    d = least
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 1 .and. all( reg%D == least ) .and. least > 0.0_R8, &
                 'the least displacement above 0 over a huge ds_sub (their quotient 0): one sub-step, fraction 1' )
    reg = r0
    reg%par%m_off = reg%par%M*reg%grid%h
    d = 0.25_R8*H
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 1, 'an off margin equal to M h: accepted, one sub-step' )
    reg = r0
    reg%par%reinit_beta = 0.0_R8
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 1, 'a reinitialisation''s beta of 0: accepted, one sub-step' )
    call Morph_Regression_Free ( reg )
    call strip_wall ( wall, 0.5_R8 )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st )
    r0 = reg
    d  = 0.7_R8*H
    if ( st%ok() ) then
      call refused ( reg, r0, d, MORPH_ERR_INPUT, 'an open chain without casing and planes', 'open chain' )
    else
      call check ( .false., 'the flat wall without bodies starts (to refuse its advance): ' // trim(st%message) )
    endif
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( r0 )
  end subroutine refusals


  subroutine midway ()
    type(morph_regression_t) :: reg
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(16), frac
    integer(I4) :: nsub
    logical     :: ok

    call start_strip ( reg, -0.5_R8 + 6.0_R8*H, st )
    call check ( st%ok(), 'the strip 6 h above the grid''s lower edge: started' )
    d = 5.0_R8*H
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    nsub = reg%nsub
    write(*,'(A,I0,A,I0,1X,A)') '   # the front at the grid''s edge: stopped after ', nsub, ' sub-steps of 17, status ', &
          st%code, trim(st%message)
    ok = st%code == MORPH_ERR_INPUT .and. index(st%message, 'within 3 nodes') > 0 .and. .not. reg%ready
    call check ( ok, 'the front at the grid''s edge: the call fails in its 11th sub-step, a wall node within 3 nodes ' // &
                 'of the edge, and leaves the regression not ready' )
    call check ( nsub == 10 .and. frac == 10.0_R8/17.0_R8, &
                 'the front at the grid''s edge: the fraction 10/17, the part applied by the sub-steps before it' )
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%code == MORPH_ERR_SHAPE .and. index(st%message, 'not started') > 0 .and. frac == 0.0_R8, &
                 'the front at the grid''s edge: the next call refused, a regression not started' )
    call Morph_Regression_Free ( reg )
  end subroutine midway


  !> The island's wall: the strip's at y = 0 and the 16-gon of radius 3 h
  !> about (0, 1/2), clockwise; its two mirror planes.
  subroutine island_wall ( wall, pp, pn )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(out) :: pp(2,2), pn(2,2)
    type(morph_wall2d_t) :: ws
    integer(I4) :: k
    real(R8)    :: th
    call strip_wall ( ws, 0.0_R8 )
    allocate( wall%x(2,33), wall%seg(2,32), wall%kind(32), wall%mat(32) )
    wall%x(:,1:17)   = ws%x
    wall%seg(:,1:16) = ws%seg
    do k = 1, 16                                             ! clockwise: the fluid outside
      th = -2.0_R8*PI*real(k-1, R8)/16.0_R8
      wall%x(:,17+k)   = [ (3.0_R8*H)*cos(th), 0.5_R8 + (3.0_R8*H)*sin(th) ]
      wall%seg(:,16+k) = [ 17 + k, 17 + mod(k, 16) + 1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    pp(:,1) = [ -0.5_R8, 0.0_R8 ]
    pn(:,1) = [  1.0_R8, 0.0_R8 ]
    pp(:,2) = [  0.5_R8, 0.0_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
  end subroutine island_wall


  !> The grain's wall from (1/2, 3/4) down to (1/2, 3/8), along r = 3/8 to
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


  !> n simulated ranks against one: the port (isl false) or the island.
  !> Block b on rank 5 b mod min(n, 3): every rank but the fourth has blocks.
  subroutine ranks ( n, isl )
    integer(I4), intent(in) :: n
    logical,     intent(in) :: isl
    type(morph_sim_world_t), target :: world
    type(morph_regression_t) :: r1
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev1
    type(morph_status_t)     :: st, st1
    real(R8), allocatable    :: d(:)
    real(R8)    :: pp(2,2), pn(2,2), f1(8), frac
    integer(I4) :: own(NB), b, nbr(0:n-1), i, k, nc, c
    logical     :: oks(0:n-1), okr(0:n-1), ok1(0:n-1)
    character(len=24) :: what

    do b = 1, NB
      own(b) = mod(5*b, min(n, 3))
    enddo
    if ( isl ) then
      what = 'the island'
      call island_wall ( wall, pp, pn )
      allocate( d(32) )
      do k = 1, 32
        d(k) = (0.7_R8*H)*(1.0_R8 + 0.2_R8*sin(real(k, R8)))
      enddo
      call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st1, &
                                   plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    else
      what = 'the port'
      call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
      allocate( d(64) )
      do k = 1, 64
        d(k) = (0.9_R8*H)*(1.0_R8 + 0.25_R8*cos(2.0_R8*PI*(real(k, R8) - 0.5_R8)/64.0_R8))
      enddo
      call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st1 )
    endif
    nc = 0
    f1 = -1.0_R8
    do c = 1, 5
      call Morph_Regression_Advance ( r1, d, ex, ev1, frac, st )
      st1%code = max(st1%code, st%code)
      nc     = c
      f1(c)  = frac
      if ( ev1%n > 0 ) exit
    enddo
    call world%init ( n, st )
    oks = .false.
    okr = .false.
    ok1 = .false.
    nbr = -1
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: xs
      type(morph_regression_t)   :: rg
      type(morph_event_list_t)   :: evr
      type(morph_status_t)       :: s
      real(R8)    :: fr
      integer(I4) :: tt, kk, k1, cc, e
      logical     :: ok
      tt = 0
      !$ tt = omp_get_thread_num()
      xs%me = tt
      xs%world => world
      if ( isl ) then
        call Morph_Regression_Init ( rg, wall, NBN, NBLK, H, X0, own, params(), mat_at, xs, s, &
                                     plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
      else
        call Morph_Regression_Init ( rg, wall, NBN, NBLK, H, X0, own, params(), mat_at, xs, s )
      endif
      ok = s%ok() .and. rg%ready
      fr = -1.0_R8
      if ( tt == n - 1 ) then
        call Morph_Regression_Advance ( rg, -d, xs, evr, fr, s )
        ok1(tt) = index(s%message, 'negative') > 0
      else
        call Morph_Regression_Advance ( rg, d, xs, evr, fr, s )
        ok1(tt) = index(s%message, 'refused on rank ' // achar(48 + n - 1)) > 0
      endif
      ok1(tt) = ok1(tt) .and. ok .and. s%code == MORPH_ERR_INPUT .and. fr == 0.0_R8 .and. rg%ready .and. rg%nsub == 0 .and. &
                all( rg%D == 0.0_R8 ) .and. evr%n == 0
      fr = -1.0_R8
      call Morph_Regression_Advance ( rg, real(1 + min(tt, 1), R8)*d, xs, evr, fr, s )
      okr(tt) = ok .and. s%code == MORPH_ERR_INPUT .and. fr == 0.0_R8 .and. rg%ready .and. rg%nsub == 0 .and. &
                all( rg%D == 0.0_R8 ) .and. evr%n == 0
      if ( tt == 0 ) okr(tt) = okr(tt) .and. index(s%message, 'different displacements') > 0
      do cc = 1, nc
        call Morph_Regression_Advance ( rg, d, xs, evr, fr, s )
        ok = ok .and. s%ok() .and. fr == f1(cc)
      enddo
      if ( ok ) ok = all( rg%grid%active .eqv. r1%grid%active )
      if ( ok ) then
        do kk = 1, size(rg%grid%blk)
          k1 = r1%grid%slot(rg%grid%blk(kk))
          ok = ok .and. same(rg%phi(:,:,kk), r1%phi(:,:,k1)) .and. same(rg%phiP0(:,:,kk), r1%phiP0(:,:,k1)) &
                  .and. same(rg%phiI(:,:,kk), r1%phiI(:,:,k1))
        enddo
        ok = ok .and. same(rg%nodes%x, r1%nodes%x) .and. all( rg%nodes%u == r1%nodes%u ) .and. &
             all( rg%nodes%anchor .eqv. r1%nodes%anchor ) .and. all( rg%nodes%alive .eqv. r1%nodes%alive )
        ok = ok .and. all( rg%D == r1%D ) .and. rg%vol_fluid == r1%vol_fluid .and. rg%vol_swept == r1%vol_swept .and. &
             rg%e_last == r1%e_last .and. rg%nsub == r1%nsub .and. rg%nreinit == r1%nreinit .and. &
             rg%nfall == r1%nfall .and. rg%nback == r1%nback .and. rg%cnt%missing == r1%cnt%missing .and. &
             rg%cnt%lost == r1%cnt%lost .and. evr%n == ev1%n
        if ( ok ) then
          do e = 1, ev1%n
            ok = ok .and. evr%ev(e)%code == ev1%ev(e)%code .and. evr%ev(e)%face == ev1%ev(e)%face .and. &
                 evr%ev(e)%count == ev1%ev(e)%count .and. evr%ev(e)%stroke == ev1%ev(e)%stroke
          enddo
        endif
        nbr(tt) = size(rg%grid%blk)
      endif
      oks(tt) = ok
      call Morph_Regression_Free ( rg )
    end block
    !$omp end parallel
    call check ( st%ok() .and. all( ok1 ), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                 ': a negative displacement on the last rank alone, all refuse (its message there, its code and rank &
                 &elsewhere), nothing moved' )
    call check ( st%ok() .and. all( okr ), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                 ': ranks that ask different displacements all refused, nothing moved' )
    call check ( st1%ok() .and. all( oks ) .and. sum(nbr) == count(r1%grid%active) .and. &
                 ( ev1%n == 1 .eqv. isl ), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                 ': each rank''s blocks, the nodes, D, the sums, the events and the fractions have the bits of one rank' )
    call Morph_Regression_Free ( r1 )
  end subroutine ranks


  !> A strip's wall of 16 sides h long from a, each side e, between the mirror
  !> planes at its two ends; moved by d a segment in one call: it fails in
  !> the sub-step after nsub of n, the regression not ready.
  subroutine edge ( what, a, e, d, nsub, n )
    character(len=*), intent(in) :: what
    real(R8),         intent(in) :: a(2), e(2), d
    integer(I4),      intent(in) :: nsub, n
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: dd(16), frac, pp(2,2), pn(2,2)
    integer(I4) :: i, k
    logical     :: ok

    allocate( wall%x(2,17), wall%seg(2,16), wall%kind(16), wall%mat(16) )
    do k = 0, 16
      wall%x(:,k+1) = a + real(k, R8)*e
    enddo
    do k = 1, 16
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    pp(:,1) = wall%x(:,1)
    pn(:,1) = e
    pp(:,2) = wall%x(:,17)
    pn(:,2) = -e
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    dd = d
    frac = -1.0_R8
    if ( ok ) call Morph_Regression_Advance ( reg, dd, ex, ev, frac, st )
    if ( ok ) ok = st%code == MORPH_ERR_INPUT .and. index(st%message, 'within 3 nodes') > 0 .and. .not. reg%ready .and. &
                   reg%nsub == nsub .and. frac == real(nsub, R8)/real(n, R8)
    call check ( ok, what )
    if ( .not. ok ) write(*,'(A,I0,A,ES12.4,1X,I0,1X,A)') '   # sub-steps ', reg%nsub, ', fraction ', frac, st%code, &
                                                         trim(st%message)
    call Morph_Regression_Free ( reg )
  end subroutine edge


  subroutine edges ()
    call edge ( 'the strip 3 h above the grid''s lower edge: its first sub-step fails, the fraction 0, not ready', &
                [ -0.5_R8, -0.5_R8 + 3.0_R8*H ], [ H, 0.0_R8 ], 0.7_R8*H, 0, 3 )
    call edge ( 'a strip 2 h below the limit at the grid''s upper edge, asked 5 h: fails in the 7th sub-step of 17', &
                [ 0.25_R8, -0.5_R8 + 42.0_R8*H ], [ -H, 0.0_R8 ], 5.0_R8*H, 6, 17 )
    call edge ( 'a strip 2 h from the limit at the grid''s left edge, asked 5 h: fails in the 7th sub-step of 17', &
                [ -1.0_R8 + 5.0_R8*H, 0.25_R8 ], [ 0.0_R8, -H ], 5.0_R8*H, 6, 17 )
    call edge ( 'a strip 2 h from the limit at the grid''s right edge, asked 5 h: fails in the 7th sub-step of 17', &
                [ -1.0_R8 + 58.0_R8*H, -0.25_R8 ], [ 0.0_R8, H ], 5.0_R8*H, 6, 17 )
  end subroutine edges


  subroutine short_casing ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(64), frac
    integer(I4) :: i
    logical     :: ok

    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    call Morph_LS_Front_Init ( reshape([ 0.74_R8, 0.9_R8, -0.52_R8, 0.9_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fc, st )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, casing=fc )
    ok = st%ok()
    call check ( ok, 'the port under a casing that ends at x = -0.52: started (its blocks under the casing)' )
    d = 0.7_R8*H
    frac = -1.0_R8
    if ( ok ) call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    if ( ok ) ok = st%code == MORPH_ERR_INPUT .and. index(st%message, 'beyond an open end of the casing') > 0 .and. &
                   .not. reg%ready .and. reg%nsub == 2 .and. frac == 2.0_R8/3.0_R8
    call check ( ok, 'the short casing: a block just activated beyond its end, the call fails in its 3rd sub-step, ' // &
                 'the fraction 2/3, not ready' )
    if ( .not. ok ) write(*,'(A,I0,A,ES12.4,1X,I0,1X,A)') '   # sub-steps ', reg%nsub, ', fraction ', frac, st%code, &
                                                         trim(st%message)
    call Morph_Regression_Free ( reg )
  end subroutine short_casing


  !> One rank, the port. A call of one sub-step: the exchange's calls counted
  !> (and those of a front made alone, the calls before the step with the
  !> verdict at entry), then each made to fail in turn; one call past the
  !> last. A call of two sub-steps: the last call of each kind fails.
  subroutine exchange_fails ()
    type(failing_exchange_t) :: fx
    type(morph_regression_t) :: reg, r1
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: front
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st, s2
    real(R8), allocatable    :: pb(:,:,:)
    real(R8)    :: d(64), frac
    integer(I4) :: i, k, kind, calls(3), pre(3), ca(3), cb(3), nkept, nnot
    logical     :: ok, unch
    character(len=12) :: what(3)

    what = [ character(len=12) :: 'allgather', 'swap', 'ordered sum' ]
    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    d = 0.25_R8*H
    call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, fx, st )
    fx%calls = 0
    call Morph_LS_Contour ( r1%grid, fx, r1%phi, front, s2 )
    pre    = fx%calls
    pre(1) = pre(1) + 1
    ok = st%ok() .and. s2%ok()
    fx%calls = 0
    call Morph_Regression_Advance ( r1, d, fx, ev, frac, s2 )
    calls = fx%calls
    ok = ok .and. s2%ok() .and. frac == 1.0_R8 .and. r1%nsub == 1 .and. all( calls >= pre ) .and. sum(calls) > sum(pre)
    nkept = 0
    nnot  = 0
    do kind = 1, 3
      do k = 1, calls(kind)
        fx%fail = 0
        call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, fx, st )
        pb = reg%phi
        fx%calls = 0
        fx%fail(kind) = k
        frac = -1.0_R8
        call Morph_Regression_Advance ( reg, d, fx, ev, frac, s2 )
        if ( .not. ( st%ok() .and. s2%code == MORPH_ERR_EXCHANGE .and. index(s2%message, trim(what(kind))) > 0 .and. &
                     frac == 0.0_R8 .and. ev%n == 0 ) ) ok = .false.
        if ( reg%ready .neqv. ( k <= pre(kind) ) ) ok = .false.
        if ( reg%ready ) then
          nkept = nkept + 1
          unch  = all( shape(reg%phi) == shape(pb) )
          if ( unch ) unch = same3(reg%phi, pb)
          if ( .not. ( unch .and. reg%nsub == 0 .and. all( reg%D == 0.0_R8 ) .and. allocated(reg%phi0) ) ) ok = .false.
        else
          nnot = nnot + 1
          fx%fail = 0
          call Morph_Regression_Advance ( reg, d, fx, ev, frac, s2 )
          if ( s2%code /= MORPH_ERR_SHAPE ) ok = .false.
        endif
        call Morph_Regression_Free ( reg )
      enddo
    enddo
    fx%fail = 0
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, fx, st )
    fx%calls = 0
    fx%fail  = calls + 1
    call Morph_Regression_Advance ( reg, d, fx, ev, frac, s2 )
    if ( ok ) ok = st%ok() .and. s2%ok() .and. frac == 1.0_R8 .and. all( shape(reg%phi) == shape(r1%phi) )
    if ( ok ) ok = same3(reg%phi, r1%phi) .and. same(reg%nodes%x, r1%nodes%x) .and. all( reg%D == r1%D ) .and. &
                   nkept == sum(pre) .and. nnot == sum(calls) - sum(pre)
    call check ( ok, 'an exchange that fails at each call in turn (the port, one sub-step): its status, the fraction 0; ' // &
                 'ready and untouched where it failed before the step, else not ready and the next call refused; one ' // &
                 'call past the last, the bits of the reference' )
    write(*,'(A,3(I0,1X),A,3(I0,1X),A,I0,A,I0)') '   # the exchange''s calls in that call (allgathers, swaps, ordered sums): ', &
          calls, '; before the step: ', pre, '; left ready by ', nkept, ' failures, not ready by ', nnot
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( r1 )

    d = 0.5_R8*H
    fx%fail = 0
    call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, fx, st )
    fx%calls = 0
    call Morph_Regression_Advance ( r1, d, fx, ev, frac, s2 )
    calls = fx%calls
    ok = st%ok() .and. s2%ok() .and. r1%nsub == 2
    do kind = 1, 3
      fx%fail = 0
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, fx, st )
      fx%calls = 0
      fx%fail(kind) = calls(kind)
      frac = -1.0_R8
      call Morph_Regression_Advance ( reg, d, fx, ev, frac, s2 )
      if ( .not. ( st%ok() .and. s2%code == MORPH_ERR_EXCHANGE .and. frac == 0.5_R8 .and. .not. reg%ready .and. &
                   reg%nsub == 1 ) ) ok = .false.
      call Morph_Regression_Free ( reg )
    enddo
    call check ( ok, 'an exchange that fails at its last call of each kind in a call of two sub-steps: the fraction 1/2, ' // &
                 'one sub-step counted, not ready' )
    d = 0.25_R8*H
    fx%fail = 0
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, fx, st )
    fx%calls = 0
    call Morph_Regression_Advance ( reg, d, fx, ev, frac, s2 )
    ca = fx%calls
    ok = st%ok() .and. s2%ok()
    fx%calls = 0
    call Morph_LS_Contour ( reg%grid, fx, reg%phi, front, s2 )
    pre    = fx%calls
    pre(1) = pre(1) + 1
    ok = ok .and. s2%ok()
    fx%calls = 0
    call Morph_Regression_Advance ( reg, d, fx, ev, frac, s2 )
    cb = fx%calls
    ok = ok .and. s2%ok() .and. reg%nsub == 2 .and. all( shape(reg%phi) == shape(r1%phi) )
    if ( ok ) ok = same3(reg%phi, r1%phi) .and. same(reg%nodes%x, r1%nodes%x)
    call check ( ok .and. all( calls == ca + cb - pre ), 'a call of two sub-steps: the bits of two calls of one, and their ' // &
                 'calls of the exchange less the verdict and the front of the second (the front kept between sub-steps)' )
    write(*,'(A,3(I0,1X),A,3(I0,1X),A,3(I0,1X),A,3(I0,1X))') '   # the exchange''s calls: two sub-steps in a call ', calls, &
          '; the two calls of one ', ca, 'and ', cb, '; a verdict and a front ', pre
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( r1 )
  end subroutine exchange_fails


  logical function same ( a, b )
    real(R8), intent(in) :: a(:,:), b(:,:)
    same = size(a) == size(b)
    if ( same ) same = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same


  logical function same3 ( a, b )
    real(R8), intent(in) :: a(:,:,:), b(:,:,:)
    same3 = size(a) == size(b)
    if ( same3 ) same3 = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same3

end program test_morph_regression_advance

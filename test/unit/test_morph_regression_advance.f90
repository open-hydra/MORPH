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
!>   * The two ports with 8 sides, a vertex of each toward the other, the
!>     second at a tenth of the first's displacement: 1.1 s closes the gap of
!>     9.6 h, s = 8.73 h, between (9.6 h - sqrt(2) h)/1.1 and (9.6 h +
!>     sqrt(2) h)/1.1 + a sub-step, less and plus 0.1 h. The arcs of the two
!>     vertices meet 3.9 h off the middle of the gap, no two sides that face
!>     each other near: the contact is read on what remains to be burnt. The
!>     segments are numbered so that the k-th side of the chains is the other
!>     port's segment k.
!>   * A slab of propellant 8 h thick at x = 0 between the two planes, its
!>     upper face at 6 degrees to the lower, the displacement of the upper
!>     growing toward the thick side by tan(6 degrees) of the length in 8
!>     calls, so that it burns to parallel; the last quarter of the lower
!>     face at a tenth. Before that quarter the thickness left at x after c
!>     calls is (8 - c) (1 + 0.42 x) h (the cosine of 6 degrees taken as 1):
!>     it closes all at once at c = 8, FRONTS_MERGE between 8 - sqrt(2)/0.79
!>     and 8 + sqrt(2)/1.1 calls + a sub-step, less and plus 0.1 call. Every
!>     group is a contact (nfalse 0): the two faces, 3 degrees off parallel
!>     at the start, are read along the slopes of their displacements.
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
!>   * The strip on its casing: its wall numbered backward (side 1 is wall
!>     segment 16), its mirror planes, a casing y = 1/2 - 7 h/4 under it.
!>     phi is linear: with calls of 0.7 h in 3 sub-steps the 7th ends at
!>     D = 1.63 h, the 8th (call 3, fraction 2/3) at 1.87 h, with every node
!>     cut onto the casing beyond the front: FACE_INERT, count 16, face 16,
!>     the stroke that D. The call after it makes 3 sub-steps, no event.
!>   * Through the facade: a module that uses nothing of MORPH but Morph_API
!>     starts a round port, moves it, packs, frees, unpacks and moves it.
!>   * The fins (FIN_CONSUMED: two runs of the wall of the start, or a run
!>     and a symmetry plane, within fin_angle, within half a cell of the
!>     stroke where they meet). Half a fin 3 h wide and 12 h tall on the
!>     mirror plane x = -1/2, its wall numbered backward: one pair, its flank
!>     against the plane, gap 3 h; the flank's segments 0.35 h a call, the
!>     others 0.175 h, in 2 sub-steps (ceiling(0.35/0.3)): the 14th sub-step
!>     ends at 2.45 h, the 15th at 2.625 h >= 3 h - h/2: FIN_CONSUMED in call 8,
!>     fraction 1/2,
!>     count 1, face the wall segment of the flank's first side (41), the
!>     stroke that D; each of the two calls after it stops in its first
!>     sub-step with the same event (a state: the caller gives the wall anew).
!>     A tooth whose flanks meet at a point, 1.5 degrees: FIN_CONSUMED in the
!>     first sub-step of the first call. Whole teeth 12 h tall,
!>     their top 6 h wide, between the two mirror planes: tapered by 2
!>     degrees, the event in call 4 (the flanks meet first at the top's
!>     corners, 6 h apart); by 2.5 degrees none in four calls, and with
!>     fin_angle 3 degrees the event in call 4. A slab, a closed rectangle of
!>     propellant 16 h by 6 h: FIN_CONSUMED in call 4, fraction 2/3, before
!>     the island burns out (one event). The chain made here and 2 to 4
!>     simulated ranks run half the fin through its event; fin_angle below 0,
!>     above pi/4, a NaN and infinite are refused, 0 and pi/4 accepted.
!>   * The start's stroke t0 > 0: while the largest D at the end of a
!>     sub-step is within t0, phi is phi0 + D at the nearest point of the
!>     initial front and the wall nodes read that field itself. The strip
!>     with t0 = 2.5 h, four calls of 0.7 h in 3 sub-steps: the 10th
!>     sub-step ends at 2.33 h, the 11th at 2.57 h. After each of the first
!>     three calls the start's fields are there and phi is phi0 + D to the
!>     bit; the fourth frees them; the nodes are on y = 1/2 - D and the
!>     volumes are the strip's above, all through; a fifth call needs no
!>     material_at, nor a sixth with t0 raised to 100 h: the start does not
!>     come back. With t0 = h and calls of h/2 in 2 sub-steps (every D
!>     dyadic): D = t0 to the bit at the end of the second call, whose
!>     last sub-step is still of the start; the third call, without
!>     material_at, is two ordinary sub-steps.
!>   * The strip in the start with a displacement linear along the wall,
!>     a + b x at the middle of each wall segment (a = 1/64, b = 1/128:
!>     0.38 h to 0.62 h a call, every value dyadic), t0 = 2.5 h: the start
!>     lasts four calls. After each, phi is phi0 + c (a + b x) at every
!>     node to the bit, x that of the nearest point of the wall (the
!>     slopes of the start's field); the wall nodes are on the line
!>     y = 1/2 - c (a + b x), each at its x, within 1e-15; the volume
!>     swept is, over the 12 sub-steps, the displacement times the mean
!>     of the line's lengths before and after (the rule of
!>     Morph_LS_Checks_Swept), within 2e-14. Printed: the largest offset
!>     of a node from its line in the start, and after the call that
!>     follows it.
!>   * The port in a start of 2 h, half its sides at 0.5 h a call and half
!>     still, one material, so nothing marks the two jumps: after each of the
!>     four calls phi has grown at every node by no less than 0 and by no more
!>     than the largest displacement, within 1e-15, and both are met.
!>   * The start at an obtuse end: the strip's wall with its right end on
!>     an inert plane that leans away from it (unit normal (-4/5, -3/5):
!>     the propellant's wedge there is 126.87 degrees), t0 = 2 h, 0.5 h a
!>     call on every side. The front turns round the wall's end on an arc
!>     and meets the plane at 90 degrees: after each of the four calls
!>     every node is at distance D from the wall, and the end is on the
!>     plane at (1/2 + 3 D/5, 1/2 - 4 D/5), D from the wall's end along it,
!>     within 1e-15.
!>   * The port in the start, t0 = 2 h, 0.5 h a call on every side: the
!>     start's field is the distance from the 64-gon less D, linear along
!>     its own gradient, so a Newton step lands on its zero: after each of
!>     the four calls of the start every node is at distance D from the
!>     64-gon within 1e-15 (ten roundings of values under 1). The bicubic
!>     of the grid's values leaves them 1e-2 h away: printed, after the
!>     two calls that follow the start.
!>   * The island in the start, t0 = 4 h, 0.7 h a call on every side: its
!>     last solid node is its centre, at the 16 sides' inradius
!>     3 h cos(pi/16) = 2.942 h from the wall, so phi0 + D passes 0 there
!>     between the 12th sub-step (D = 2.8 h) and the 13th (3.03 h):
!>     PATCH_CONSUMED with face 0, count 1, in the first sub-step of the
!>     fifth call, the fraction 1/3, its stroke that D to the bit; the
!>     start's fields still there.
!>   * The grain in the start, t0 = 2 h, 0.5 h a call on every side, under
!>     its casing: the two sides and the bottom burn parallel to
!>     themselves and meet at the two crests (-+(1/2 - D), 3/8 + D), the
!>     ends on the casing at (-+(1/2 - D), 3/4). After each of the four
!>     calls every node is at distance D from the wall, the two anchors on
!>     the crests and the two ends at their places, within TOL_CREST.
!>   * The chain made here: the sub-steps composed in this program from
!>     the public routines in the order of the module's header, on its own
!>     copies of the fields and of the nodes. It takes nothing from the
!>     regression but the start (its fields, its two fronts, the nearest
!>     points and the materials of the nodes): the wall side of each wall segment is
!>     found from the places, phiP0 and phi_I are computed again on every
!>     block of each new set (Morph_LS_Inert_Field; the distance from the
!>     wall as a front of its own) where the module moves them, psi by its
!>     formula. After every call the blocks, phi, phiP0, phi_I, the nodes,
!>     D, the sums and counts, the events and the fraction are those of
!>     Morph_Regression_Advance, bit for bit: on the port with an uneven
!>     displacement, on the port reinitialised at every sub-step (a
!>     threshold of 1e-9), on the port with half its sides still (the
!>     displacement asked jumps between two sides), on the port under a
!>     casing, on the strip with plane normals of length 2 as its band
!>     moves, on a strip of unequal sides with a displacement that steepens
!>     along it (the bounds of the speed hold it at some nodes, counted with
!>     a second extension without them), on the island and on the half
!>     island through their events
!>     (the half island also under a casing: the plane a mirror beside a
!>     casing), on the grain with its held corner through its event, with
!>     its casing and with an inert plane in its place, and on half the
!>     grain, its casing and a mirror plane, and on the strip on its casing
!>     with a displacement that varies by side. With a start's stroke (the
!>     sub-steps of the start made here from Morph_LS_Velocity_Slopes,
!>     Morph_LS_Startup_Field and the fluid's check, the nodes on
!>     Morph_LS_Startup_Point through a field of this program's own): the
!>     port through the end of the start inside a call (also with a
!>     material function that gives, at x > 0, a material no segment has:
!>     the fallbacks of the start's field counted the same), the strip of
!>     two materials with a material function that changes 3 h past the
!>     wall's own change (the places between take the D of their material
!>     from its nearest segment back along the wall, not from the nearest
!>     segment), the grain with its held corner, the island and the half
!>     island under a casing through their events in the start.
!>   * Its refusals, each by its own message, the regression untouched
!>     (a value at 0, infinite and a NaN where one must be finite and
!>     positive); a wall node made a NaN from outside: the speed from the
!>     wall refuses it in the first sub-step, and the call returns that
!>     status, the regression ready and untouched; the limits that pass:
!>     no displacement (fraction 1,
!>     nothing moves), the least one above 0, an off margin equal to M h, a
!>     beta of 0. The start's stroke: below 0, a NaN and infinite refused;
!>     material_at not given where the first sub-step is of the start
!>     (also where it ends at t0 to the bit) refused; not given where the
!>     first sub-step ends beyond t0, or where nothing is asked, accepted.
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
!>     The port again with a start of 2 h and a material function that
!>     gives, at x > 0, a material no segment has: the fallbacks of the
!>     start's field, summed over the ranks, are those of one rank, above
!>     0; then a start's field refused on one rank alone (its nearest
!>     segment of a node put out of range) is refused by all, the
!>     regression not ready.
!>   * The failing exchange again in the sub-steps of the start (t0 = 2 h):
!>     only the verdict at entry comes before the field, and a call of two
!>     sub-steps makes the exchange's calls of two calls of one less that
!>     verdict.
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
  !> Material 2 at x > 0: on a wall of material 1 alone, one no segment has.
  pure integer(I4) function mat_two ( x, y )
    real(R8), intent(in) :: x, y
    mat_two = 1
    if ( x > 0.0_R8 ) mat_two = 2
    if ( x /= x .or. y /= y ) mat_two = 0
  end function mat_two
  !> Material 1 at x < 3/32, 2 from there: the change 3 h past x = 0.
  pure integer(I4) function mat_past ( x, y )
    real(R8), intent(in) :: x, y
    mat_past = 2
    if ( x < 0.09375_R8 ) mat_past = 1
    if ( x /= x .or. y /= y ) mat_past = 0
  end function mat_past
end module test_morph_regression_advance_mat


!> The start's field at a point for the chain made here: the kernel
!> Morph_LS_Startup_Point on this program's copies of the two fronts, with
!> their trees built here, the D and the slopes of the sub-step, the
!> materials of the wall and the scene's material function.
module test_morph_regression_advance_fld
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_LS_Distance, only: morph_ls_front_t
  use Morph_AABB,        only: morph_aabb_t
  use Morph_LS_Fill,     only: morph_ls_field_t
  use Morph_LS_Startup,  only: Morph_LS_Startup_Point
  use Morph_Regression,  only: morph_material_at_i
  implicit none
  private
  type, public, extends(morph_ls_field_t) :: own_field_t
    type(morph_ls_front_t)   :: f0, fe
    type(morph_aabb_t)       :: t0, te
    real(R8),    allocatable :: dval(:), dg(:)
    integer(I4), allocatable :: smat(:)
    procedure(morph_material_at_i), pointer, nopass :: mat => null()
  contains
    procedure :: at => own_at
  end type own_field_t
contains
  pure subroutine own_at ( this, px, py, v, gx, gy )
    class(own_field_t), intent(in)  :: this
    real(R8),           intent(in)  :: px, py
    real(R8),           intent(out) :: v, gx, gy
    call Morph_LS_Startup_Point ( this%fe, this%te, this%f0, this%t0, this%dval, this%dg, this%smat, this%mat ( px, py ), &
                                  px, py, v, gx, gy )
  end subroutine own_at
end module test_morph_regression_advance_fld

!> The regression through the facade: this module uses nothing of MORPH but
!> Morph_API, so it compiles only where the facade exports what a caller of
!> the regression needs. A round port of 32 sides, no body.
module test_morph_regression_advance_api
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_API
  implicit none
  private
  public :: through_facade
contains
  pure integer(I4) function one ( x, y )
    real(R8), intent(in) :: x, y
    one = 1
    if ( x /= x .or. y /= y ) one = 0
  end function one

  subroutine through_facade ( ok )
    logical, intent(out) :: ok(5)
    real(R8), parameter :: H = 1.0_R8 / 32.0_R8, PI = 3.14159265358979323846_R8
    type(morph_regression_t)      :: reg
    type(morph_wall2d_t)          :: wall
    type(morph_reg_params_t)      :: par
    type(morph_event_list_t)      :: ev
    type(morph_status_t)          :: st
    type(morph_exchange_serial_t) :: ex
    integer(I4), allocatable :: ints(:)
    real(R8),    allocatable :: reals(:)
    real(R8)    :: frac, d(32), th
    integer(I4) :: k
    allocate( wall%x(2,32), wall%seg(2,32), wall%kind(32), wall%mat(32) )
    do k = 1, 32
      th = 2.0_R8*PI*real(k-1, R8)/32.0_R8
      wall%x(:,k)   = [ 0.2_R8*cos(th), 0.2_R8 + 0.2_R8*sin(th) ]
      wall%seg(:,k) = [ k, mod(k, 32) + 1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    par%M            = 10.0_R8
    par%m_off        = 14.0_R8*H
    par%reinit_iters = 2
    call Morph_Regression_Init ( reg, wall, 8, [ 8, 6 ], H, [ -1.0_R8, -0.5_R8 ], [ (0, k = 1, 48) ], par, one, ex, st )
    ok(1) = st%ok() .and. reg%ready
    d = 0.5_R8*H
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    ok(2) = st%ok() .and. frac == 1.0_R8 .and. ev%n == 0
    call Morph_Regression_Pack ( reg, ex, ints, reals, st )
    ok(3) = st%ok() .and. allocated(ints) .and. allocated(reals)     ! each read guarded on its own: a refused call
    if ( ok(3) ) ok(3) = size(ints) > 2 .and. size(reals) > 0        ! leaves the arrays unallocated
    if ( ok(3) ) ok(3) = ints(2) == MORPH_REG_STATE_VERSION
    call Morph_Regression_Free ( reg )
    ok(4) = .not. reg%ready
    if ( .not. ( allocated(ints) .and. allocated(reals) ) ) then
      ok(4) = .false.
      ok(5) = .false.
      return
    endif
    call Morph_Regression_Unpack ( reg, ints, reals, [ (0, k = 1, 48) ], one, ex, st )
    ok(4) = ok(4) .and. st%ok() .and. reg%ready
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    ok(5) = st%ok() .and. frac == 1.0_R8 .and. ev%n == 0
    if ( ok(5) ) ok(5) = allocated(reg%D)                            ! a refused unpack leaves D unallocated
    if ( ok(5) ) ok(5) = all( reg%D == H )
    call Morph_Regression_Free ( reg )
  end subroutine through_facade
end module test_morph_regression_advance_api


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
  use Morph_LS_Startup
  use Morph_LS_Nodes
  use Morph_LS_Checks
  use Morph_Regression
  use Morph_Regression_Substep
  use test_morph_regression_advance_mat
  use test_morph_regression_advance_fld
  use test_morph_regression_advance_fex
  use test_morph_regression_advance_api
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
  !> a node on the start's field: its two coordinates are rounded (1.1e-16
  !> each, values under 1), Newton's last step leaves a few roundings of the
  !> field (values under 1), and the distance computed here adds three:
  !> under ten roundings
  real(R8),    parameter :: TOL_GON   = 1.0e-15_R8
  !> the grain's crests in the start: the crossing of two least-squares
  !> lines, at right angles, each through nodes within TOL_GON of a straight
  !> offset. Nodes spread evenly over a window of length L give a line off
  !> by at most 1 + sqrt(12) (1/2 + a/L) times their error at a beyond the
  !> window's end: 6.2 times with a <= L (the window starts 3 h from the
  !> crest and is at least 3 h long). The ends on the casing are zeros of
  !> the field along it, as the nodes
  real(R8),    parameter :: TOL_CREST = 1.0e-14_R8

  !> The test's own regression: what the chain made here carries from call
  !> to call.
  type :: own_t
    type(morph_ls_grid_t)        :: grid
    real(R8),    allocatable     :: phi(:,:,:), phiP0(:,:,:), phiI(:,:,:), D(:), xref(:,:)
    type(morph_ls_nodes_t)       :: nodes
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_ls_front_t)       :: fw
    type(morph_aabb_t)           :: tw
    integer(I4), allocatable     :: sseg(:), endf(:,:), fa(:,:), fb(:,:)
    real(R8),    allocatable     :: fgap(:), fhalf(:)
    logical,     allocatable     :: hold(:)
    integer(I4) :: nbound = 0                !> node readings of the speed held by its bounds
    real(R8)    :: vf = 0.0_R8, vs = 0.0_R8, e = 0.0_R8
    integer(I4) :: nsub = 0, nre = 0, nfall = 0, nback = 0, nfell = 0, nfalse = 0
    !> the start: its fields while they are there (has0), the field at a point
    real(R8),    allocatable     :: phi0(:,:,:), cpt(:,:,:)
    integer(I4), allocatable     :: cps(:,:,:), nmat(:,:,:)
    logical                      :: has0 = .false.
    type(own_field_t)            :: fld
  end type own_t

  type(morph_exchange_serial_t) :: ex
  integer(I4) :: nfail, n

  nfail = 0
  write(*,'(A)') '== Morph regression advance =='
  call flat ()
  call split ()
  call ports ()
  call ports_two_speeds ()
  call wedge ()
  call island ()
  call half_island ()
  call corner ()
  call inert_strip ()
  call fin_half ()
  call fin_teeth ()
  call fin_slab ()
  call fin_point ()
  call fin_point_turned ()
  call facade ()
  call start_stroke ()
  call start_tilt ()
  call start_jump ()
  call start_obtuse ()
  call start_gon ()
  call start_island ()
  call start_grain ()
  call chains ()
  call chains_start ()
  call refusals ()
  call midway ()
  call edges ()
  call short_casing ()
  call exchange_fails ( 0.0_R8 )
  call exchange_fails ( 2.0_R8*H )
  n = 1
  !$ n = 0
  if ( n == 1 ) then
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  else
    do n = 2, 4
      call ranks ( n, 0, 0.0_R8 )
      call ranks ( n, 1, 0.0_R8 )
      call ranks ( n, 0, 2.0_R8*H )
      call ranks ( n, 2, 0.0_R8 )
      call ranks ( n, 3, 0.0_R8 )
      call ranks ( n, 4, 0.0_R8 )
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


  !> The strip started: its wall at y = yw between the two mirror planes;
  !> with the start's stroke t0 where given.
  subroutine start_strip ( reg, yw, st, t0 )
    type(morph_regression_t), intent(inout) :: reg
    real(R8),                 intent(in)    :: yw
    type(morph_status_t),     intent(out)   :: st
    real(R8), optional,       intent(in)    :: t0
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    real(R8)    :: pp(2,2), pn(2,2)
    integer(I4) :: i
    call strip_wall ( wall, yw )
    pp(:,1) = [ -0.5_R8, yw ]
    pn(:,1) = [  1.0_R8, 0.0_R8 ]
    pp(:,2) = [  0.5_R8, yw ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    par = params()
    if ( present(t0) ) par%t0 = t0
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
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


  !> The distance of p from the wall's polyline, by its own arithmetic.
  real(R8) function dist_wall ( wall, p ) result ( dm )
    type(morph_wall2d_t), intent(in) :: wall
    real(R8),             intent(in) :: p(2)
    real(R8)    :: a(2), b(2), q(2), t
    integer(I4) :: s
    dm = huge(1.0_R8)
    do s = 1, size(wall%seg,2)
      a = wall%x(:,wall%seg(1,s))
      b = wall%x(:,wall%seg(2,s))
      t = dot_product(p - a, b - a)/dot_product(b - a, b - a)
      t = min( 1.0_R8, max( 0.0_R8, t ) )
      q = a + t*(b - a)
      dm = min( dm, sqrt(dot_product(p - q, p - q)) )
    enddo
  end function dist_wall


  !> The largest |distance from the wall - dd| of a node.
  real(R8) function off_wall ( reg, wall, dd ) result ( e )
    type(morph_regression_t), intent(in) :: reg
    type(morph_wall2d_t),     intent(in) :: wall
    real(R8),                 intent(in) :: dd
    integer(I4) :: q
    e = 0.0_R8
    do q = 1, reg%nodes%nn
      e = max( e, abs(dist_wall ( wall, reg%nodes%x(:,q) ) - dd) )
    enddo
  end function off_wall


  !> The start's stroke on the strip: t0 = 2.5 h passed inside the fourth
  !> call of 0.7 h; t0 = h reached to the bit by two calls of h/2.
  subroutine start_stroke ()
    type(morph_regression_t) :: reg
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(16), frac, dd, f
    integer(I4) :: c
    logical     :: ok, okk, okf, okn

    call start_strip ( reg, 0.5_R8, st, 2.5_R8*H )
    ok  = st%ok() .and. reg%ready
    okk = .true.
    okf = .true.
    okn = .true.
    d   = 0.7_R8*H
    dd  = 0.0_R8
    do c = 1, 4
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
      dd  = dd + d(1)
      ok  = ok .and. st%ok() .and. reg%ready .and. frac == 1.0_R8 .and. reg%nsub == 3*c .and. all( reg%D == dd )
      okk = okk .and. ( allocated(reg%phi0) .eqv. ( c <= 3 ) )
      if ( allocated(reg%phi0) ) then
        if ( .not. all( reg%phi == reg%phi0 + dd ) ) okf = .false.
      endif
      okn = okn .and. maxval(abs(reg%nodes%x(2,:) - (0.5_R8 - dd))) <= TOL_FLAT .and. &
            maxval(abs(reg%nodes%x(1,:) - reg%x_ref(1,:))) <= TOL_FLAT
    enddo
    call check ( ok, 'the strip with a start of 2.5 h: four calls of 0.7 h with material_at, each OK, fraction 1, ' // &
                 '3 sub-steps, D the sum of the displacements bit for bit' )
    call check ( okk, 'the strip in the start: its fields there after each of the first three calls (D up to 2.1 h), ' // &
                 'freed by the fourth (its second sub-step ends at 2.57 h)' )
    call check ( okf, 'the strip in the start: phi is phi0 + D at every node, bit for bit, after each of the three calls' )
    call check ( okn, 'the strip through the start: the nodes on y = 1/2 - D, each at its x, within 1.4e-14, after every call' )
    f = dd/H - aint(dd/H)
    call check ( abs(reg%vol_swept - dd) <= TOL_VOL .and. abs(reg%vol_fluid - (dd + (1.0_R8 - f)*H*H)) <= TOL_VOL, &
                 'the strip through the start: the volume swept D times the width 1, the fluid gained D + (1 - f) h^2, ' // &
                 'within 2e-14' )
    call check ( reg%nback == 0 .and. reg%nfall == 0 .and. reg%nfell == 0 .and. reg%nreinit == 0 .and. ev%n == 0 .and. &
                 reg%cnt%missing == 0 .and. reg%cnt%capped == 0 .and. all( reg%nodes%alive ), &
                 'the strip through the start: no node back to solid, no fallback of the fill nor of the start''s field, ' // &
                 'no reinitialisation, no event, nothing fired in the nodes'' steps' )
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 15, 'the strip after the start: a call without ' // &
                 'material_at accepted, 3 sub-steps' )
    reg%par%t0 = 100.0_R8*H
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 18 .and. .not. allocated(reg%phi0) .and. &
                 maxval(abs(reg%nodes%x(2,:) - (0.5_R8 - reg%D(1)))) <= 1.5_R8*TOL_FLAT, &
                 'the strip after the start: with t0 raised to 100 h the start does not come back (a call without ' // &
                 'material_at, 3 ordinary sub-steps, the nodes on their line within 2.1e-14)' )
    write(*,'(A,Z16.16)') '   # the strip through a start of 2.5 h, phi and nodes after the six calls, their bits folded: ', &
          folded(reg)
    call Morph_Regression_Free ( reg )

    call start_strip ( reg, 0.5_R8, st, H )
    d  = 0.5_R8*H
    ok = st%ok()
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
    ok = ok .and. st%ok() .and. reg%nsub == 2 .and. allocated(reg%phi0)
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
    ok = ok .and. st%ok() .and. reg%nsub == 4 .and. all( reg%D == H ) .and. reg%par%t0 == H .and. allocated(reg%phi0)
    if ( ok ) ok = all( reg%phi == reg%phi0 + H )
    call check ( ok, 'a start of h, calls of h/2 in 2 sub-steps: D = t0 to the bit after the second call, whose last ' // &
                 'sub-step is of the start (its fields there, phi = phi0 + t0 bit for bit)' )
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 6 .and. .not. allocated(reg%phi0), &
                 'a start of h: the third call, its first sub-step beyond t0, needs no material_at: two ordinary ' // &
                 'sub-steps, the start''s fields freed' )
    call Morph_Regression_Free ( reg )
  end subroutine start_stroke


  !> The strip in the start with a displacement linear along the wall: the
  !> front is the line y = 1/2 - c (a + b x) after c calls.
  subroutine start_tilt ()
    real(R8), parameter :: SLA = 1.0_R8/64.0_R8, SLB = 1.0_R8/128.0_R8
    type(morph_regression_t) :: reg
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(16), frac, cc, qx, e, e5, vs, q0, q1
    integer(I4) :: c, k, sl, i0, i
    logical     :: ok, okf, okv

    call start_strip ( reg, 0.5_R8, st, 2.5_R8*H )
    ok  = st%ok() .and. reg%ready
    okf = .true.
    okv = .false.
    do k = 1, 16
      d(k) = SLA + SLB*(-0.5_R8 + real(2*k-1, R8)/32.0_R8)
    enddo
    e  = 0.0_R8
    e5 = -1.0_R8
    vs = 0.0_R8
    do c = 1, 5
      if ( .not. ok ) exit
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
      cc = real(c, R8)
      ok = st%ok() .and. reg%ready .and. frac == 1.0_R8 .and. reg%nsub == 3*c .and. all( reg%D == cc*d ) .and. &
           ( allocated(reg%phi0) .eqv. ( c <= 4 ) ) .and. ev%n == 0
      if ( .not. ok ) exit
      if ( c == 5 ) then
        e5 = maxval(abs(reg%nodes%x(2,:) - (0.5_R8 - cc*(SLA + SLB*reg%nodes%x(1,:)))))
        exit
      endif
      do sl = 1, size(reg%grid%blk)
        i0 = mod(reg%grid%blk(sl)-1, NBLK(1))*NBN
        do i = 1, NBN
          qx = min( max( X0(1) + real(i0+i-1, R8)*H, -0.5_R8 ), 0.5_R8 )
          if ( .not. all( reg%phi(i,:,sl) == reg%phi0(i,:,sl) + cc*(SLA + SLB*qx) ) ) okf = .false.
        enddo
      enddo
      e = max( e, maxval(abs(reg%nodes%x(2,:) - (0.5_R8 - cc*(SLA + SLB*reg%nodes%x(1,:))))) )
      do k = 1, 3
        q0 = (real(3*(c-1)+k-1, R8)/3.0_R8)*SLB
        q1 = (real(3*(c-1)+k, R8)/3.0_R8)*SLB
        vs = vs + (SLA/3.0_R8)*(0.5_R8*(sqrt(1.0_R8 + q0*q0) + sqrt(1.0_R8 + q1*q1)))
      enddo
      if ( c == 4 ) okv = abs(reg%vol_swept - vs) <= TOL_VOL .and. reg%nfell == 0 .and. reg%nback == 0
    enddo
    call check ( ok, 'the strip in a start of 2.5 h, a displacement a + b x along the wall (0.38 h to 0.62 h a call): ' // &
                 'five calls, each OK, fraction 1, 3 sub-steps, D the sum bit for bit, no event; the start''s fields ' // &
                 'there through the fourth' )
    call check ( ok .and. okf, 'the tilted strip in the start: phi is phi0 + c (a + b x) at every node, x that of the ' // &
                 'nearest point of the wall, bit for bit, after each of the four calls' )
    call check ( ok .and. e <= TOL_GON, 'the tilted strip in the start: after each call the nodes on the line ' // &
                 'y = 1/2 - c (a + b x), each at its x, within 1e-15' )
    call check ( ok .and. okv, 'the tilted strip in the start: the volume swept is, over the 12 sub-steps, the ' // &
                 'displacement times the mean of the line''s lengths before and after, within 2e-14; no fallback, ' // &
                 'no node back to solid' )
    write(*,'(A,ES9.1,A,ES9.1)') '   # the tilted strip: the largest offset of a node from its line, in h, in the start: ', &
          e/H, '; after the call that follows: ', e5/H
    call Morph_Regression_Free ( reg )
  end subroutine start_tilt


  !> The start on a port with half its sides still, the jump not marked: phi
  !> grows within the sides' displacements.
  subroutine start_jump ()
    type(morph_regression_t) :: reg
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    real(R8)    :: d(64), frac, lo, hi, top
    integer(I4) :: c, i, sl
    logical     :: ok, okb, okm

    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    par    = params()
    par%t0 = 2.0_R8*H
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st )
    ok  = st%ok() .and. reg%ready
    okb = .true.
    okm = .true.
    d        = 0.5_R8*H
    d(33:64) = 0.0_R8
    do c = 1, 4
      if ( .not. ok ) exit
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
      ok = st%ok() .and. frac == 1.0_R8 .and. ev%n == 0 .and. allocated(reg%phi0)
      if ( .not. ok ) exit
      lo  =  huge(1.0_R8)
      hi  = -huge(1.0_R8)
      top = real(c, R8)*0.5_R8*H
      do sl = 1, size(reg%grid%blk)
        lo = min( lo, minval(reg%phi(:,:,sl) - reg%phi0(:,:,sl)) )
        hi = max( hi, maxval(reg%phi(:,:,sl) - reg%phi0(:,:,sl)) )
      enddo
      okb = okb .and. lo >= -TOL_GON .and. hi <= top + TOL_GON
      okm = okm .and. lo <= TOL_GON .and. hi >= top - TOL_GON
    enddo
    call check ( ok, 'the port in a start of 2 h, half its sides at 0.5 h a call and half still, one material: four ' // &
                 'calls, each OK, fraction 1, no event, the start''s fields there' )
    call check ( ok .and. okb, 'the port with half its sides still, in the start: at every node phi has grown by no less ' // &
                 'than the least displacement of a side (0: no propellant comes back), no more than the largest, within 1e-15' )
    call check ( ok .and. okm, 'the port with half its sides still, in the start: both are met' )
    call Morph_Regression_Free ( reg )
  end subroutine start_jump


  !> The start at an obtuse end: the front turns round the wall's end on an
  !> arc and meets the inert plane at 90 degrees.
  subroutine start_obtuse ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(16), frac, dd, pp(2,2), pn(2,2), e, ee
    integer(I4) :: i, c
    logical     :: ok

    call strip_wall ( wall, 0.5_R8 )
    pp(:,1) = [ -0.5_R8, 0.5_R8 ]
    pn(:,1) = [  1.0_R8, 0.0_R8 ]
    pp(:,2) = [  0.5_R8, 0.5_R8 ]
    pn(:,2) = [ -0.8_R8, -0.6_R8 ]
    par     = params()
    par%t0  = 2.0_R8*H
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .false. ] )
    ok = st%ok()
    if ( ok ) ok = reg%nodes%nn == 17 .and. all( reg%nodes%x(:,17) == [ 0.5_R8, 0.5_R8 ] )
    call check ( ok, 'the strip with its right end on an inert plane that leans away (a wedge of 126.87 degrees), a ' // &
                 'start of 2 h: started, 17 nodes, the last on the wall''s end' )
    d  = 0.5_R8*H
    dd = 0.0_R8
    e  = 0.0_R8
    ee = 0.0_R8
    do c = 1, 4
      if ( .not. ok ) exit
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
      dd = dd + d(1)
      ok = st%ok() .and. frac == 1.0_R8 .and. allocated(reg%phi0) .and. all( reg%D == dd ) .and. ev%n == 0 .and. &
           all( reg%nodes%alive )
      if ( .not. ok ) exit
      e  = max( e, off_wall ( reg, wall, dd ) )
      ee = max( ee, maxval(abs(reg%nodes%x(:,17) - [ 0.5_R8 + 0.6_R8*dd, 0.5_R8 - 0.8_R8*dd ])) )
    enddo
    call check ( ok, 'the obtuse end in the start: four calls of 0.5 h, each OK, D the sum, no event, every node alive, ' // &
                 'the start''s fields there' )
    call check ( ok .and. e <= TOL_GON, 'the obtuse end in the start: after each call every node at distance D from the ' // &
                 'wall within 1e-15' )
    call check ( ok .and. ee <= TOL_GON, 'the obtuse end in the start: after each call the end on the plane at ' // &
                 '(1/2 + 3 D/5, 1/2 - 4 D/5), D from the wall''s end, within 1e-15' )
    write(*,'(A,2ES9.1)') '   # the obtuse end in the start: the largest |distance from the wall - D| of a node and the ' // &
          'largest offset of the end from its place, in h: ', e/H, ee/H
    if ( .not. ok ) write(*,'(A,I0,1X,A)') '   # status ', st%code, trim(st%message)
    call Morph_Regression_Free ( reg )
  end subroutine start_obtuse


  !> The port in the start: the nodes on the offset of the 64-gon.
  subroutine start_gon ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(64), frac, e(6)
    integer(I4) :: i, c
    logical     :: ok

    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    par    = params()
    par%t0 = 2.0_R8*H
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st )
    ok = st%ok()
    d  = 0.5_R8*H
    e  = -1.0_R8
    do c = 1, 6
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
      ok   = ok .and. st%ok() .and. frac == 1.0_R8 .and. ( allocated(reg%phi0) .eqv. ( c <= 4 ) )
      e(c) = off_wall ( reg, wall, reg%D(1) )
    enddo
    call check ( ok .and. reg%nsub == 12 .and. ev%n == 0, 'the port with a start of 2 h: six calls of 0.5 h, the start''s ' // &
                 'fields there through the fourth (D = t0), freed by the fifth' )
    call check ( all( e(1:4) >= 0.0_R8 .and. e(1:4) <= TOL_GON ), 'the port in the start: after each of its four calls ' // &
                 'every node at distance D from the 64-gon within 1e-15' )
    write(*,'(A,4ES9.1,A,2ES9.1)') '   # the port: the largest |distance from the 64-gon - D| of a node, in h, after ' // &
          'each call of the start: ', e(1:4)/H, '; after the two that follow: ', e(5:6)/H
    call Morph_Regression_Free ( reg )
  end subroutine start_gon


  !> The island in the start: gone when D passes the 16 sides' inradius.
  subroutine start_island ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(32), frac, d13, pp(2,2), pn(2,2)
    integer(I4) :: i, made
    logical     :: ok

    call island_wall ( wall, pp, pn )
    par    = params()
    par%t0 = 4.0_R8*H
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    d  = 0.7_R8*H
    call run ( reg, d, 8, ev, made, frac, st, .true. )
    d13 = (((d(1) + d(1)) + d(1)) + d(1)) + d(1)*(real(1, R8)/real(3, R8))
    ok  = ok .and. st%ok() .and. reg%ready .and. ev%n == 1 .and. made == 5 .and. reg%nsub == 13 .and. &
          frac == real(1, R8)/real(3, R8) .and. allocated(reg%phi0)
    if ( ok ) ok = ev%ev(1)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(1)%stops .and. ev%ev(1)%count == 1 .and. &
                   ev%ev(1)%face == 0 .and. ev%ev(1)%stroke == d13 .and. all( reg%D == d13 )
    call check ( ok .and. 12.0_R8*(0.7_R8/3.0_R8) < 3.0_R8*cos(PI/16.0_R8) .and. &
                 3.0_R8*cos(PI/16.0_R8) < 13.0_R8*(0.7_R8/3.0_R8), &
                 'the island in a start of 4 h: gone in the 13th sub-step, the first whose D (3.03 h) is past the ' // &
                 'inradius 2.942 h: PATCH_CONSUMED, face 0, count 1, in the fifth call, fraction 1/3, its stroke that ' // &
                 'D to the bit, the start''s fields there' )
    if ( .not. ok ) write(*,'(A,I0,A,I0,A,I0,A,ES12.4,1X,I0,1X,A)') '   # events ', ev%n, ', calls ', made, ', sub-steps ', &
                                                                   reg%nsub, ', fraction ', frac, st%code, trim(st%message)
    call Morph_Regression_Free ( reg )
  end subroutine start_island


  !> The grain in the start: the crests where the offsets of its sides meet.
  subroutine start_grain ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc
    type(morph_reg_params_t) :: par
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(28), frac, dd, e, ea, ee
    integer(I4) :: i, c, q, na
    logical     :: ok

    call grain_wall ( wall, .false. )
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.75_R8, -2.0_R8, 0.75_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fc, st )
    par    = params()
    par%t0 = 2.0_R8*H
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc )
    ok = st%ok()
    na = 0
    if ( ok ) na = count(reg%nodes%anchor)
    ok = ok .and. na == 2 .and. reg%nodes%nn == 29
    if ( ok ) ok = reg%nodes%anchor(7) .and. reg%nodes%anchor(23)
    call check ( ok, 'the grain under its casing with a start of 2 h: started, 29 nodes, its two convex corners (nodes 7 ' // &
                 'and 23) the anchors' )
    d  = 0.5_R8*H
    dd = 0.0_R8
    e  = 0.0_R8
    ea = 0.0_R8
    ee = 0.0_R8
    do c = 1, 4
      if ( .not. ok ) exit
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
      dd = dd + d(1)
      ok = st%ok() .and. frac == 1.0_R8 .and. allocated(reg%phi0) .and. all( reg%D == dd ) .and. ev%n == 0
      if ( .not. ok ) exit
      e  = max( e, off_wall ( reg, wall, dd ) )
      ea = max( ea, maxval(abs(reg%nodes%x(:,7)  - [   0.5_R8 - dd,  0.375_R8 + dd ])), &
                    maxval(abs(reg%nodes%x(:,23) - [ -(0.5_R8 - dd), 0.375_R8 + dd ])) )
      ee = max( ee, maxval(abs(reg%nodes%x(:,1)  - [   0.5_R8 - dd,  0.75_R8 ])), &
                    maxval(abs(reg%nodes%x(:,29) - [ -(0.5_R8 - dd), 0.75_R8 ])) )
    enddo
    call check ( ok, 'the grain in the start: four calls of 0.5 h, each OK, D the sum, no event, the start''s fields there' )
    call check ( ok .and. e <= TOL_GON, 'the grain in the start: after each call every node at distance D from the wall ' // &
                 'within 1e-15' )
    call check ( ok .and. ea <= TOL_CREST .and. ee <= TOL_CREST, 'the grain in the start: after each call the two ' // &
                 'anchors on the crests (-+(1/2 - D), 3/8 + D) and the two ends at (-+(1/2 - D), 3/4) on the casing' )
    do q = 1, reg%nodes%nn
      if ( q == 7 .or. q == 23 ) cycle
      if ( reg%nodes%anchor(q) ) ok = .false.
    enddo
    call check ( ok, 'the grain in the start: no other anchor' )
    write(*,'(A,3ES9.1)') '   # the grain in the start: the largest |distance from the wall - D| of a node, the largest ' // &
          'offsets of an anchor from its crest and of an end from its place, in h: ', e/H, ea/H, ee/H
    call Morph_Regression_Free ( reg )
  end subroutine start_grain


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
                 ra%nfalse == rb%nfalse .and. &
                 eva%n == 0 .and. evb%n == 0, 'the port: the same sums, no event' )
    write(*,'(A,2ES11.3,A,ES11.3)') '   # the port: the fluid gained and the volume swept: ', ra%vol_fluid, ra%vol_swept, &
          ', E ', ra%e_last
    write(*,'(A,Z16.16)') '   # the port''s phi and nodes, their bits folded: ', folded(ra)
    call Morph_Regression_Free ( ra )
    call Morph_Regression_Free ( rb )
  end subroutine split


  !> Calls of d (ns) until an event or ncalls: the calls made, the last
  !> status and fraction. With mat_at as material_at where given is true.
  subroutine run ( reg, d, ncalls, ev, made, frac, st, given )
    type(morph_regression_t), intent(inout) :: reg
    real(R8),                 intent(in)    :: d(:)
    integer(I4),              intent(in)    :: ncalls
    type(morph_event_list_t), intent(inout) :: ev
    integer(I4),              intent(out)   :: made
    real(R8),                 intent(out)   :: frac
    type(morph_status_t),     intent(out)   :: st
    logical, optional,        intent(in)    :: given
    logical :: withmat
    withmat = .false.
    if ( present(given) ) withmat = given
    made = 0
    frac = 0.0_R8
    do while ( made < ncalls )
      if ( withmat ) then
        call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
      else
        call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
      endif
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


  !> One wall of two, its segments numbered so that the k-th side of the
  !> chains is another face's: segment 1 is the first of a, then those of b,
  !> then the rest of a. sa and sb the numbers given to a's and b's.
  subroutine two_walls ( a, b, wall, sa, sb )
    type(morph_wall2d_t), intent(in)  :: a, b
    type(morph_wall2d_t), intent(out) :: wall
    integer(I4), allocatable, intent(out) :: sa(:), sb(:)
    integer(I4) :: na, nb, va, k
    na = size(a%seg,2)
    nb = size(b%seg,2)
    va = size(a%x,2)
    sa = [ 1, ( nb + k, k = 2, na ) ]
    sb = [ ( 1 + k, k = 1, nb ) ]
    allocate( wall%x(2,va+size(b%x,2)), wall%seg(2,na+nb), wall%kind(na+nb), wall%mat(na+nb) )
    wall%x(:,:va)   = a%x
    wall%x(:,va+1:) = b%x
    wall%seg(:,sa)  = a%seg
    wall%seg(:,sb)  = b%seg + va
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine two_walls


  !> The ports 0.6 apart as octagons, a vertex of each toward the other, the
  !> second at a tenth of the first's displacement: their fronts, two arcs
  !> about those vertices, meet when 1.1 s is the gap, 0.3 = 9.6 h, 3.9 h
  !> off the middle of it.
  subroutine ports_two_speeds ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall, w1, w2
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    integer(I4), allocatable :: s1(:), s2(:)
    real(R8)    :: d(16), frac, s
    integer(I4) :: i, made
    logical     :: ok

    call port_wall ( w1, -0.3_R8, 0.2_R8, 0.15_R8, 8 )
    call port_wall ( w2,  0.3_R8, 0.2_R8, 0.15_R8, 8 )
    call two_walls ( w1, w2, wall, s1, s2 )
    d(s1) = 0.7_R8*H
    d(s2) = 0.07_R8*H
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st )
    ok = st%ok()
    if ( ok ) call run ( reg, d, 16, ev, made, frac, st )
    ok = ok .and. st%ok() .and. ev%n == 1
    s  = 0.0_R8
    if ( ok ) then
      s  = ev%ev(1)%stroke
      ok = ev%ev(1)%code == MORPH_EV_FRONTS_MERGE .and. ev%ev(1)%count == 1
    endif
    write(*,'(A,F8.4,A,I0,A,F7.4,A,I0)') '   # the two ports, one at a tenth of the other: joined at the stroke ', s/H, &
          ' h, in call ', made, ', fraction ', frac, ', groups no contact ', reg%nfalse
    call check ( ok .and. s >= ((9.6_R8 - sqrt(2.0_R8))/1.1_R8 - 0.1_R8)*H .and. &
                 s <= ((9.6_R8 + sqrt(2.0_R8))/1.1_R8 + 0.7_R8/3.0_R8 + 0.1_R8)*H, &
                 'two ports of 8 sides, the second at a tenth of the first''s displacement: joined, one event, between ' // &
                 '7.34 h and 10.35 h of the first''s stroke (8.73 h for the arcs of their two vertices)' )
    call Morph_Regression_Free ( reg )
  end subroutine ports_two_speeds


  !> A slab of propellant 8 h thick at x = 0 between the planes x = -+1/2,
  !> the gas above and below; its upper face, 16 segments, at 6 degrees; its
  !> lower face flat, one segment from x = 1/2 to 1/4 and one from there to
  !> -1/2. d the displacement that closes it in 8 calls, all at once where
  !> x < 1/4: 1/2 h a call on the long lower segment; on the upper ones 1/2
  !> h at x = 0 and growing toward the thick side by tan(6 degrees)/8 of the
  !> length, which turns the face flat in the 8 calls; a tenth of 1/2 h on
  !> the short lower segment.
  subroutine wedge_wall ( wall, d, pp, pn )
    type(morph_wall2d_t),  intent(out) :: wall
    real(R8), allocatable, intent(out) :: d(:)
    real(R8),              intent(out) :: pp(2,2), pn(2,2)
    type(morph_wall2d_t)     :: up, lo
    integer(I4), allocatable :: su(:), sl(:)
    real(R8)    :: t
    integer(I4) :: k
    t = tan( 6.0_R8*PI/180.0_R8 )
    call strip_wall ( up, 0.355_R8 )
    up%x(2,:) = up%x(2,:) + t*up%x(1,:)
    allocate( lo%x(2,3), lo%seg(2,2) )
    lo%x   = reshape( [ 0.5_R8, 0.105_R8, 0.25_R8, 0.105_R8, -0.5_R8, 0.105_R8 ], [2,3] )
    lo%seg = reshape( [ 1, 2, 2, 3 ], [2,2] )
    call two_walls ( up, lo, wall, su, sl )
    allocate( d(18) )
    do k = 1, 16
      d(su(k)) = 0.5_R8*H + (t/8.0_R8)*(0.5_R8*(up%x(1,k) + up%x(1,k+1)))
    enddo
    d(sl) = [ 0.05_R8*H, 0.5_R8*H ]
    pp = reshape( [ -0.5_R8, 0.0_R8, 0.5_R8, 0.0_R8 ], [2,2] )
    pn = reshape( [ 1.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [2,2] )
  end subroutine wedge_wall


  subroutine wedge ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8), allocatable :: d(:)
    real(R8)    :: frac, pp(2,2), pn(2,2), c
    integer(I4) :: i, made
    logical     :: ok

    call wedge_wall ( wall, d, pp, pn )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    if ( ok ) call run ( reg, d, 11, ev, made, frac, st )
    ok = ok .and. st%ok() .and. ev%n >= 1 .and. reg%nfalse == 0
    if ( ok ) ok = ev%ev(1)%code == MORPH_EV_FRONTS_MERGE
    do i = 2, ev%n                                     ! its thin end burnt out: the two faces' ends on that plane
      ok = ok .and. ev%ev(i)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(i)%face > 0
    enddo
    c = real(made-1, R8) + frac
    write(*,'(A,F8.4,A,I0)') '   # the slab with a face at 6 degrees: closed after ', c, ' calls, groups no contact ', reg%nfalse
    call check ( ok .and. c >= 8.0_R8 - sqrt(2.0_R8)/0.79_R8 - 0.1_R8 .and. c <= 8.0_R8 + sqrt(2.0_R8)/1.1_R8 + 1.0_R8/3.0_R8 &
                 + 0.1_R8, 'a slab whose faces, at 6 degrees at the start, burn so as to meet all at once: ' // &
                 'FRONTS_MERGE between 6.1 and 9.7 calls (8 for the exact faces), no group left out' )
    call Morph_Regression_Free ( reg )
  end subroutine wedge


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
  !> the grid, the fields (the start's too, with its two fronts, their trees
  !> built here) and the nodes; the wall as a front and its tree;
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
    o%phi0  = reg%phi0
    o%cps   = reg%cps
    o%cpt   = reg%cpt
    o%nmat  = reg%nmat
    o%has0  = .true.
    o%fld%f0   = reg%front0
    o%fld%fe   = reg%frontE
    o%fld%smat = wall%mat
    call Morph_AABB_Build ( o%fld%t0, o%fld%f0, st )
    call Morph_AABB_Build ( o%fld%te, o%fld%fe, st )
    allocate( o%D(size(wall%seg,2)), o%sseg(size(wall%seg,2)), o%endf(2,reg%nodes%nch), o%hold(reg%nodes%nn) )
    o%D    = 0.0_R8
    o%sseg = 0
    o%nbound = 0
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
    call Morph_LS_Checks_Fin_Pairs ( o%xref, o%nodes%first, o%nodes%closed, reg%plane_p, reg%plane_n, reg%plane_mirror, &
                                     H, o%fa, o%fb, o%fgap, o%fhalf, st )
  end subroutine own_start


  !> One call of the chain made here (the module header's order) on o: the
  !> displacements d by wall segment, the casing fc where hasc, the planes.
  !> A sub-step is of the start with t0 > 0, while the start's fields are
  !> there and the largest D at its end is within t0.
  subroutine own_call ( o, par, d, hasc, fc, pp, pn, mir, ev, frac, st )
    type(own_t), target,      intent(inout) :: o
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
    real(R8),    allocatable :: d0(:), val(:), g(:), vlo(:), vhi(:), vls(:,:,:), psi0(:,:,:), psi1(:,:,:), phib(:,:,:)
    real(R8),    allocatable :: xp(:,:), vfree(:,:,:), dg(:)
    type(morph_status_t)     :: stf
    integer(I4), allocatable :: from(:)
    logical,     allocatable :: alp(:,:), burn(:), inp(:)
    integer(I4) :: n, k, s, b, i0, j0, i, j, sl, nf, nt, ng, nb, nt2, ng2, nb2, ne0, e, nfl, ngr, kt, kg, kf, nfa
    type(morph_ls_groups_t) :: grp(2)
    real(R8)    :: dmax, t, px, py, d2, qx, qy, dv, dv2, sw, eik, stroke
    logical     :: done, halt, instart

    call st%clear()
    frac = 1.0_R8
    dmax = maxval(d)
    if ( .not. dmax > 0.0_R8 ) return
    n  = ceiling(dmax/(par%ds_sub*H))
    d0 = o%D
    allocate( burn(size(d)), phib(0,0,0) )
    burn = .true.
    do k = 1, n
      ngr  = 0
      psi0 = min( max(o%phiP0, o%phi), o%phiI )
      instart = par%t0 > 0.0_R8 .and. o%has0
      if ( instart ) instart = maxval( d0 + d*(real(k, R8)/real(n, R8)) ) <= par%t0
      nfl = 0
      if ( instart ) then
        o%fld%dval = d0 + d*(real(k, R8)/real(n, R8))
        o%fld%dg   = o%fld%dval
        call Morph_LS_Velocity_Slopes ( o%fld%f0, o%fld%dval, o%fld%dg, st, limited=.true. )
        if ( .not. st%ok() ) return
        call Morph_LS_Startup_Field ( o%grid, o%fld%f0, o%fld%dval, o%fld%dg, o%fld%smat, o%cps, o%cpt, o%nmat, o%phi0, &
                                      o%phi, nfl, st )
        if ( .not. st%ok() ) return
        psi1 = min( max(o%phiP0, o%phi), o%phiI )
        ngr  = 1
        call Morph_LS_Checks_Fluid ( o%grid, ex, psi0, psi1, par%axisym, nt, ng, dv, nb, st, groups=grp(1) )
        if ( .not. st%ok() ) return
        nf   = 0
        done = .false.
        eik  = o%e
      else
        o%has0 = .false.
        call Morph_LS_Contour ( o%grid, ex, o%phi, front, st )
        if ( .not. st%ok() ) return
        call Morph_AABB_Build ( tree, front, st )
        if ( allocated(val) ) deallocate( val, g, vlo, vhi )
        allocate( val(front%ns), g(front%ns), vlo(front%ns), vhi(front%ns) )
        call Morph_LS_Velocity_Wall ( front, o%nodes%first, o%nodes%closed, o%nodes%x, d(o%sseg), val, g, vlo, vhi, st )
        if ( .not. st%ok() ) return
        if ( allocated(vls) ) deallocate( vls )
        allocate( vls(NBN, NBN, size(o%grid%blk)) )
        call Morph_LS_Velocity_Extend ( o%grid, front, tree, val, g, vls, st, vlo, vhi )
        vfree = vls
        call Morph_LS_Velocity_Extend ( o%grid, front, tree, val, g, vfree, stf )
        if ( st%ok() .and. stf%ok() ) o%nbound = o%nbound + count( vfree /= vls )
        call Morph_LS_HJ_Step ( o%grid, ex, o%phi, vls, 1.0_R8/real(n, R8), st )
        if ( .not. st%ok() ) return
        psi1 = min( max(o%phiP0, o%phi), o%phiI )
        ngr  = 1
        call Morph_LS_Checks_Fluid ( o%grid, ex, psi0, psi1, par%axisym, nt, ng, dv, nb, st, groups=grp(1) )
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
          ngr  = 2
          call Morph_LS_Checks_Fluid ( o%grid, ex, psi0, psi1, par%axisym, nt2, ng2, dv2, nb2, st, groups=grp(2) )
          if ( .not. st%ok() ) return
          nt = nt + nt2
          ng = ng + ng2
          dv = dv + dv2
          nb = nb + nb2
          o%nre = o%nre + 1
        endif
      endif
      call Morph_LS_Contour ( o%grid, ex, o%phi, front, st )
      if ( .not. st%ok() ) return
      call Morph_AABB_Build ( tree, front, st )
      call Morph_LS_Fill_Gather ( o%grid, ex, o%phi, gath, st )
      if ( .not. st%ok() ) return
      if ( instart ) gath%exact => o%fld
      xp  = o%nodes%x
      alp = o%nodes%alive
      inp = o%nodes%inert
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
      call Morph_LS_Checks_Inert ( inp, o%nodes%inert, o%nodes%first, o%nodes%closed, stroke, ev, st )
      if ( .not. st%ok() ) return
      call Morph_LS_Checks_Fins ( o%fa, o%fb, o%fgap, o%fhalf, o%nodes%first, o%nodes%closed, o%D(o%sseg), par%fin_angle, &
                                  H, stroke, ev, st )
      if ( .not. st%ok() ) return
      do e = ne0 + 1, ev%n
        ev%ev(e)%face = o%sseg(ev%ev(e)%face)
      enddo
      nt  = 0
      ng  = 0
      nfa = 0
      dg  = o%D
      call Morph_LS_Velocity_Slopes ( o%fw, o%D, dg, st, limited=.true. )
      if ( .not. st%ok() ) return
      do e = 1, ngr
        call Morph_LS_Checks_Contacts ( grp(e), X0, H, o%nodes%x, o%xref, o%nodes%first, o%nodes%closed, o%D(o%sseg), &
                                        dg(o%sseg), kt, kg, kf, st )
        if ( .not. st%ok() ) return
        nt  = nt + kt
        ng  = ng + kg
        nfa = nfa + kf
      enddo
      call Morph_LS_Checks_Events ( nt, ng, alp, o%nodes%alive, o%endf, stroke, ev, st )
      if ( .not. st%ok() ) return
      o%vf    = o%vf + dv
      o%vs    = o%vs + sw
      o%nsub  = o%nsub + 1
      o%nfall = o%nfall + nf
      o%nback = o%nback + nb
      o%nfell = o%nfell + nfl
      o%nfalse = o%nfalse + nfa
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
    if ( ok ) ok = reg%nfell == o%nfell .and. reg%nfalse == o%nfalse .and. ( allocated(reg%phi0) .eqv. o%has0 )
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
  !> of d (until an event): compared after every call. The material
  !> function mfun where given, else mat_at; passed to the calls where the
  !> parameters have a start's stroke.
  subroutine both ( what, wall, par, d, ncalls, hasc, fc, pp, pn, mir, hv, nev, mfun, held )
    character(len=*),         intent(in) :: what
    type(morph_wall2d_t),     intent(in) :: wall
    type(morph_reg_params_t), intent(in) :: par
    real(R8),                 intent(in) :: d(:), pp(:,:), pn(:,:)
    integer(I4),              intent(in) :: ncalls, nev
    logical,                  intent(in) :: hasc, mir(:), hv(:)
    type(morph_ls_front_t),   intent(in) :: fc
    procedure(morph_material_at_i), optional :: mfun
    logical, optional,        intent(in) :: held
    procedure(morph_material_at_i), pointer  :: mf
    type(morph_regression_t) :: reg
    type(own_t), target      :: o
    type(morph_event_list_t) :: ev, evo
    type(morph_status_t)     :: st, sto
    real(R8)    :: frac, fraco
    integer(I4) :: i, c, n0
    logical     :: ok

    mf => mat_at
    if ( present(mfun) ) mf => mfun
    if ( hasc ) then
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, ex, st, casing=fc, &
                                   plane_p=pp, plane_n=pn, plane_mirror=mir, hold_vertex=hv )
    else if ( size(pp,2) > 0 ) then
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, ex, st, &
                                   plane_p=pp, plane_n=pn, plane_mirror=mir, hold_vertex=hv )
    else
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, ex, st, hold_vertex=hv )
    endif
    ok = st%ok()
    if ( ok ) then
      call own_start ( o, reg, wall, hv )
      o%fld%mat => mf
      ok = all( o%sseg > 0 ) .and. all( o%sseg == reg%cseg ) .and. all( o%endf == reg%end_face ) .and. &
           all( o%hold .eqv. reg%hold )
    endif
    call check ( ok, 'the chain made here, ' // what // ': started; the sides'' wall segments, the ends'' and the held ' // &
                 'nodes found from the places are the regression''s' )
    if ( .not. ok ) return
    n0 = count(reg%grid%active)
    do c = 1, ncalls
      if ( par%t0 > 0.0_R8 ) then
        call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mf )
      else
        call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
      endif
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
    if ( par%t0 > 0.0_R8 ) write(*,'(A,A,A,I0,A,L1)') '   # ', what, ': fallbacks of the start''s field ', reg%nfell, &
          ', the start''s fields still there ', allocated(reg%phi0)
    if ( present(held) ) then
      call check ( ( o%nbound > 0 ) .eqv. held, 'the chain made here, ' // what // &
                   ': the bounds of the speed hold it at some nodes' )
      write(*,'(A,A,A,I0)') '   # ', what, ': node readings of the speed held by its bounds, over the sub-steps: ', o%nbound
    endif
    if ( nev > 0 ) call check ( ev%n == nev, 'the chain made here, ' // what // ': through its event' )
    if ( nev == 0 .and. ev%n /= 0 ) call check ( .false., 'the chain made here, ' // what // ': no event' )
    call Morph_Regression_Free ( reg )
  end subroutine both


  !> The strip's wall numbered from its last segment to its first (segment j
  !> joins vertices 17 - j and 18 - j), its two mirror planes, and a casing
  !> y = 1/2 - 7 h/4 across the grid, the propellant above it.
  subroutine strip_cased ( wall, fc, pp, pn )
    type(morph_wall2d_t),   intent(out) :: wall
    type(morph_ls_front_t), intent(out) :: fc
    real(R8),               intent(out) :: pp(2,2), pn(2,2)
    type(morph_status_t) :: st
    integer(I4) :: j
    call strip_wall ( wall, 0.5_R8 )
    do j = 1, 16
      wall%seg(:,j) = [ 17 - j, 18 - j ]
    enddo
    pp = reshape([ -0.5_R8, 0.5_R8, 0.5_R8, 0.5_R8 ], [2,2])
    pn = reshape([ 1.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [2,2])
    call Morph_LS_Front_Init ( reshape([ -2.0_R8, 0.5_R8 - 1.75_R8*H, 2.0_R8, 0.5_R8 - 1.75_R8*H ], [2,2]), &
                               reshape([ 1, 2 ], [2,1]), fc, st )
    if ( .not. st%ok() ) call check ( .false., 'the strip''s casing: ' // trim(st%message) )
  end subroutine strip_cased


  subroutine inert_strip ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(16), frac, s, pp(2,2), pn(2,2)
    integer(I4) :: i, made, n0
    logical     :: ok

    call strip_cased ( wall, fc, pp, pn )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, casing=fc, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    if ( ok ) ok = reg%nodes%nch == 1 .and. reg%cseg(1) == 16 .and. .not. any( reg%nodes%inert )
    call check ( ok, 'the strip 7 h/4 above its casing: started, side 1 the wall segment 16, no node inert' )
    if ( .not. st%ok() ) return
    d = 0.7_R8*H
    call run ( reg, d, 4, ev, made, frac, st )
    ok = st%ok() .and. reg%ready .and. ev%n == 1 .and. made == 3 .and. frac == 2.0_R8/3.0_R8
    s  = 0.0_R8
    if ( ok ) then
      s  = ev%ev(1)%stroke
      ok = ev%ev(1)%code == MORPH_EV_FACE_INERT .and. ev%ev(1)%stops .and. ev%ev(1)%count == 16 .and. &
           ev%ev(1)%face == 16 .and. all( reg%nodes%inert )
    endif
    call check ( ok, 'the strip on its casing: one event, FACE_INERT that stops, count 16, face 16, in call 3 at ' // &
                 'the fraction 2/3, every node inert; the status OK, the regression ready' )
    write(*,'(A,F8.4,A,I0,A,F7.4)') '   # the strip on its casing: inert at the stroke ', s/H, ' h, in call ', made, &
          ', fraction ', frac
    call check ( s == maxval(reg%D) .and. abs(s - (2.0_R8 + 2.0_R8/3.0_R8)*d(1)) <= 4.0_R8*epsilon(1.0_R8)*s, &
                 'the strip on its casing: the stroke of the event 8 sub-steps of 0.7 h / 3, the D of the regression' )
    n0 = reg%nsub
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. ev%n == 1 .and. reg%nsub == n0 + 3 .and. all( reg%nodes%inert ), &
                 'the strip on its casing: the call after it makes its 3 sub-steps, no new event, every node inert' )
    call Morph_Regression_Free ( reg )
  end subroutine inert_strip


  !> Half a fin 3 h wide and 12 h tall on the mirror plane x = -1/2: its top
  !> from (-1/2, 5/8) to (-1/2 + 3 h, 5/8), its flank down to y = 1/4, its
  !> base on to the mirror plane x = 1/2, every side h long (nodes 1 to 45);
  !> wall segment j joins vertices 45 - j and 46 - j.
  subroutine half_fin_wall ( wall, pp, pn )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(out) :: pp(2,2), pn(2,2)
    integer(I4) :: k
    allocate( wall%x(2,45), wall%seg(2,44), wall%kind(44), wall%mat(44) )
    do k = 0, 3
      wall%x(:,k+1) = [ -0.5_R8 + real(k, R8)*H, 0.625_R8 ]
    enddo
    do k = 1, 12
      wall%x(:,k+4) = [ -0.5_R8 + 3.0_R8*H, 0.625_R8 - real(k, R8)*H ]
    enddo
    do k = 1, 29
      wall%x(:,k+16) = [ -0.5_R8 + real(3 + k, R8)*H, 0.25_R8 ]
    enddo
    do k = 1, 44
      wall%seg(:,45-k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    pp = reshape([ -0.5_R8, 0.25_R8, 0.5_R8, 0.25_R8 ], [2,2])
    pn = reshape([ 1.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [2,2])
  end subroutine half_fin_wall


  !> A whole tooth 12 h tall between the mirror planes x = -+1/2, its base at
  !> y = 1/4, its top 6 h wide, its flanks tapered by a (rad): 12 sides along
  !> each part of the base and along each flank, 6 along the top (sides 1-12
  !> the base, 13-24 the left flank, 25-30 the top, 31-42, 43-54).
  subroutine tooth_wall ( wall, a, pp, pn )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(in)  :: a
    real(R8),             intent(out) :: pp(2,2), pn(2,2)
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
    pp = reshape([ -0.5_R8, 0.25_R8, 0.5_R8, 0.25_R8 ], [2,2])
    pn = reshape([ 1.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [2,2])
  end subroutine tooth_wall


  subroutine fin_half ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(44), frac, s, pp(2,2), pn(2,2)
    integer(I4) :: i, made, n0
    logical     :: ok

    call half_fin_wall ( wall, pp, pn )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    if ( ok ) ok = size(reg%fin_gap) == 1 .and. reg%cseg(4) == 41
    if ( ok ) ok = all( reg%fin_a(:,1) == [4, 12] ) .and. all( reg%fin_b(:,1) == [0, 0] ) .and. &
                   reg%fin_gap(1) == 3.0_R8*H .and. reg%fin_half(1) == 0.0_R8
    call check ( ok, 'half the fin on its mirror plane: started, one pair, its flank (sides 4 to 15) against the plane, ' // &
                 'gap 3 h, half-angle 0; side 4 the wall segment 41' )
    if ( .not. st%ok() ) return
    d = 0.175_R8*H
    d(30:41) = 0.35_R8*H                                   ! the flank's segments
    call run ( reg, d, 10, ev, made, frac, st )
    ok = st%ok() .and. reg%ready .and. ev%n == 1 .and. made == 8 .and. frac == 0.5_R8
    s  = 0.0_R8
    if ( ok ) then
      s  = ev%ev(1)%stroke
      ok = ev%ev(1)%code == MORPH_EV_FIN_CONSUMED .and. ev%ev(1)%stops .and. ev%ev(1)%count == 1 .and. &
           ev%ev(1)%face == 41 .and. s == maxval(reg%D) .and. abs(s - 7.5_R8*d(30)) <= 4.0_R8*epsilon(1.0_R8)*s
    endif
    call check ( ok, 'half the fin: one event, FIN_CONSUMED that stops, count 1, face 41, in call 8 at the fraction 1/2, ' // &
                 'the stroke 15 sub-steps of the flank''s 0.35 h / 2 (2.625 h >= 3 h - h/2; the rest burns half as fast)' )
    write(*,'(A,F8.4,A,I0,A,F7.4)') '   # half the fin: the event at the stroke ', s/H, ' h, in call ', made, ', fraction ', frac
    ok = .true.
    do i = 2, 3
      n0 = reg%nsub
      if ( ok ) call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
      ok = ok .and. st%ok() .and. frac == 0.5_R8 .and. ev%n == i .and. reg%nsub == n0 + 1
      if ( ok ) ok = ev%ev(i)%code == MORPH_EV_FIN_CONSUMED .and. ev%ev(i)%face == 41 .and. ev%ev(i)%stops
    enddo
    call check ( ok, 'half the fin: each of the two calls after it gives FIN_CONSUMED again in its first sub-step ' // &
                 '(a state, until the wall is given anew), fraction 1/2 (at 2.8 h and 2.975 h, before the flank ' // &
                 'reaches the plane)' )
    call Morph_Regression_Free ( reg )
  end subroutine fin_half


  subroutine fin_teeth ()
    real(R8), parameter :: A2 = 0.03490658503988659_R8, A25 = 0.04363323129985824_R8, A3 = 0.05235987755982989_R8
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(54), frac, pp(2,2), pn(2,2)
    integer(I4) :: i, made, k
    logical     :: ok(3)
    real(R8)    :: ang(3), fa(3)
    integer(I4) :: nev(3)

    ang = [ A2, A25, A25 ]
    fa  = [ A2, A2, A3 ]
    nev = [ 1, 0, 1 ]
    d   = 0.7_R8*H
    do k = 1, 3
      call tooth_wall ( wall, ang(k), pp, pn )
      par = params()
      par%fin_angle = fa(k)
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                   plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
      ok(k) = st%ok()
      if ( ok(k) ) ok(k) = size(reg%fin_gap) == 1
      if ( ok(k) ) ok(k) = all( reg%fin_a(:,1) == [13, 12] ) .and. all( reg%fin_b(:,1) == [31, 12] ) .and. &
                           abs(reg%fin_gap(1) - 6.0_R8*H) <= 1.0e-15_R8
      call ev%clear()
      if ( ok(k) ) call run ( reg, d, 4, ev, made, frac, st )
      ok(k) = ok(k) .and. st%ok() .and. ev%n == nev(k)
      if ( ok(k) .and. nev(k) == 1 ) ok(k) = ev%ev(1)%code == MORPH_EV_FIN_CONSUMED .and. made == 4 .and. &
                                             frac == 2.0_R8/3.0_R8 .and. ev%ev(1)%face == 13
      if ( ok(k) .and. nev(k) == 0 ) ok(k) = made == 4 .and. frac == 1.0_R8
      call Morph_Regression_Free ( reg )
      deallocate( wall%x, wall%seg, wall%kind, wall%mat )
    enddo
    call check ( ok(1), 'a tooth tapered by 2 degrees: one pair, its flanks (sides 13 to 24, 31 to 42), gap 6 h; ' // &
                 'FIN_CONSUMED in call 4 at the fraction 2/3, face 13' )
    call check ( ok(2), 'a tooth tapered by 2.5 degrees: no event in four calls (2.8 h, past the 2.57 h of the ' // &
                 '2-degree tooth''s) at fin_angle 2 degrees' )
    call check ( ok(3), 'the same tooth at fin_angle 3 degrees: FIN_CONSUMED in call 4 at the fraction 2/3, face 13' )
  end subroutine fin_teeth


  !> A slab: the strip's wall at y = 0 and, in the fluid above it, a closed
  !> rectangle of propellant 16 h by 6 h, from (-8 h, 1/4) up, along y = 1/4
  !> + 6 h, down and back along y = 1/4, every side h long (segments 17 to
  !> 60, its chain from the least); the island's two mirror planes.
  subroutine fin_slab ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall, ws
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(60), frac, pp(2,2), pn(2,2)
    integer(I4) :: i, k, made
    logical     :: ok

    call island_wall ( ws, pp, pn )
    allocate( wall%x(2,61), wall%seg(2,60), wall%kind(60), wall%mat(60) )
    wall%x(:,1:17)   = ws%x(:,1:17)
    wall%seg(:,1:16) = ws%seg(:,1:16)
    do k = 0, 5
      wall%x(:,k+18) = [ -8.0_R8*H, 0.25_R8 + real(k, R8)*H ]
      wall%x(:,k+40) = [  8.0_R8*H, 0.25_R8 + real(6 - k, R8)*H ]
    enddo
    do k = 0, 15
      wall%x(:,k+24) = [ -8.0_R8*H + real(k, R8)*H, 0.25_R8 + 6.0_R8*H ]
      wall%x(:,k+46) = [  8.0_R8*H - real(k, R8)*H, 0.25_R8 ]
    enddo
    do k = 1, 44
      wall%seg(:,16+k) = [ 17 + k, 17 + mod(k, 44) + 1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    if ( ok ) ok = size(reg%fin_gap) == 2 .and. reg%nodes%nch == 2
    if ( ok ) ok = all( reg%fin_a(:,1) == [17, 6] ) .and. all( reg%fin_b(:,1) == [39, 6] ) .and. &
                   all( reg%fin_a(:,2) == [23, 16] ) .and. all( reg%fin_b(:,2) == [45, 16] ) .and. &
                   reg%fin_gap(1) == 16.0_R8*H .and. reg%fin_gap(2) == 6.0_R8*H
    d = 0.7_R8*H
    if ( ok ) call run ( reg, d, 6, ev, made, frac, st )
    ok = ok .and. st%ok() .and. ev%n == 1 .and. made == 4 .and. frac == 2.0_R8/3.0_R8
    if ( ok ) ok = ev%ev(1)%code == MORPH_EV_FIN_CONSUMED .and. ev%ev(1)%count == 1 .and. ev%ev(1)%face == 23
    call check ( ok, 'a slab 16 h by 6 h above the strip: two pairs (gaps 16 h, 6 h); FIN_CONSUMED for the long ' // &
                 'sides, face 23, in call 4 at the fraction 2/3, before the island burns out (one event)' )
    call Morph_Regression_Free ( reg )
  end subroutine fin_slab


  !> A tooth whose flanks meet at a point: 30 h tall from its base at y =
  !> -1/4, its half-angle a, between the mirror planes x = -+1/2; 12 sides
  !> along each part of the base, 30 along each flank (sides 13-42, 43-72).
  subroutine point_wall ( wall, a, pp, pn )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(in)  :: a
    real(R8),             intent(out) :: pp(2,2), pn(2,2)
    real(R8)    :: xb
    integer(I4) :: k
    xb = (30.0_R8*H)*tan(a)
    allocate( wall%x(2,85), wall%seg(2,84), wall%kind(84), wall%mat(84) )
    do k = 0, 12
      wall%x(:,k+1)  = [ -0.5_R8 + (0.5_R8 - xb)*(real(k, R8)/12.0_R8), -0.25_R8 ]
      wall%x(:,k+73) = [ xb + (0.5_R8 - xb)*(real(k, R8)/12.0_R8), -0.25_R8 ]
    enddo
    do k = 1, 29
      wall%x(:,k+13) = [ -xb*(1.0_R8 - real(k, R8)/30.0_R8), -0.25_R8 + real(k, R8)*H ]
      wall%x(:,k+43) = [  xb*(real(k, R8)/30.0_R8), -0.25_R8 + real(30 - k, R8)*H ]
    enddo
    wall%x(:,43) = [ 0.0_R8, -0.25_R8 + 30.0_R8*H ]
    do k = 1, 84
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    pp = reshape([ -0.5_R8, -0.25_R8, 0.5_R8, -0.25_R8 ], [2,2])
    pn = reshape([ 1.0_R8, 0.0_R8, -1.0_R8, 0.0_R8 ], [2,2])
  end subroutine point_wall


  subroutine fin_point ()
    real(R8), parameter :: A15 = 0.02617993877991494_R8
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(84), frac, pp(2,2), pn(2,2)
    integer(I4) :: i, made, e, nfin
    logical     :: ok

    call point_wall ( wall, A15, pp, pn )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    if ( ok ) ok = size(reg%fin_gap) == 1
    if ( ok ) ok = all( reg%fin_a(:,1) == [13, 30] ) .and. all( reg%fin_b(:,1) == [43, 30] ) .and. &
                   reg%fin_gap(1) <= 1.0e-15_R8 .and. abs(reg%fin_half(1) - A15) <= 2.0_R8**(-30)
    d = 0.7_R8*H
    if ( ok ) call run ( reg, d, 2, ev, made, frac, st )
    ok = ok .and. st%ok() .and. made == 1 .and. frac == 1.0_R8/3.0_R8 .and. reg%nsub == 1
    nfin = 0
    do e = 1, ev%n
      if ( ev%ev(e)%code == MORPH_EV_FIN_CONSUMED .and. ev%ev(e)%count == 1 .and. ev%ev(e)%face == 13 ) nfin = nfin + 1
    enddo
    call check ( ok .and. nfin == 1, 'a tooth whose flanks meet at a point, 1.5 degrees: one pair, gap 0 (to 1e-15), ' // &
                 'FIN_CONSUMED (face 13) in the first sub-step of the first call: the wall asks for a new mesh at once' )
    write(*,'(A,I0,A,99(1X,I0))') '   # the pointed tooth: ', ev%n, ' events of the first sub-step, codes', &
          ( ev%ev(e)%code, e = 1, ev%n )
    call Morph_Regression_Free ( reg )
  end subroutine fin_point


  !> The tooth of 2.5 degrees whose flanks meet at a point, 12 h tall, turned
  !> by 42.5 degrees about the middle of its base (y = -1/8), between mirror
  !> planes 1/4 from it: 6 sides along each part of the base, 12 along each
  !> flank (sides 7-18, 19-30); the grid's nodes no longer lie along its axis.
  subroutine turned_point_wall ( wall, pp, pn )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8),             intent(out) :: pp(2,2), pn(2,2)
    real(R8), parameter :: A = 2.5_R8*PI/180.0_R8, TH = 42.5_R8*PI/180.0_R8, YB = -0.125_R8, W = 0.25_R8
    real(R8)    :: xb, q(2,37), c, s
    integer(I4) :: k
    xb = (12.0_R8*H)*tan(A)
    do k = 0, 6
      q(:,k+1)  = [ -W + (W - xb)*(real(k, R8)/6.0_R8), YB ]
      q(:,k+31) = [ xb + (W - xb)*(real(k, R8)/6.0_R8), YB ]
    enddo
    do k = 1, 11
      q(:,k+7)  = [ -xb*(1.0_R8 - real(k, R8)/12.0_R8), YB + real(k, R8)*H ]
      q(:,k+19) = [ xb*(real(k, R8)/12.0_R8), YB + real(12 - k, R8)*H ]
    enddo
    q(:,19) = [ 0.0_R8, YB + 12.0_R8*H ]
    c = cos(TH)
    s = sin(TH)
    allocate( wall%x(2,37), wall%seg(2,36), wall%kind(36), wall%mat(36) )
    do k = 1, 37
      wall%x(:,k) = [ c*q(1,k) - s*(q(2,k) - YB), YB + s*q(1,k) + c*(q(2,k) - YB) ]
    enddo
    do k = 1, 36
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    pp = reshape([ -c*W, YB - s*W, c*W, YB + s*W ], [2,2])
    pn = reshape([ c, s, -c, -s ], [2,2])
  end subroutine turned_point_wall


  !> The turned tooth (turned_point_wall): thinner than a cell for 11.4 cells
  !> from its apex, where the grid's nodes join and part with no two faces
  !> meeting. In four calls of 0.7 h no touch and no island gone, and some
  !> groups counted as no contact; no FIN_CONSUMED (2.5 degrees is above the
  !> fin angle).
  subroutine fin_point_turned ()
    type(morph_regression_t) :: reg
    type(morph_wall2d_t)     :: wall
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8)    :: d(36), frac, pp(2,2), pn(2,2)
    integer(I4) :: i, made, e, nbad
    logical     :: ok

    call turned_point_wall ( wall, pp, pn )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], params(), mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    ok = st%ok()
    d  = 0.7_R8*H
    made = 0
    if ( ok ) call run ( reg, d, 4, ev, made, frac, st )
    nbad = 0
    do e = 1, ev%n
      if ( ev%ev(e)%code == MORPH_EV_FRONTS_MERGE .or. ev%ev(e)%code == MORPH_EV_FIN_CONSUMED ) nbad = nbad + 1
      if ( ev%ev(e)%code == MORPH_EV_PATCH_CONSUMED .and. ev%ev(e)%face == 0 ) nbad = nbad + 1
    enddo
    call check ( ok .and. st%ok() .and. made == 4 .and. nbad == 0 .and. reg%nfalse > 0, 'a tooth of 2.5 degrees ' // &
                 'whose flanks meet at a point, turned 42.5 degrees from the grid: in four calls of 0.7 h no touch, no ' // &
                 'island gone and no fin; some groups no contact' )
    write(*,'(A,I0,A,I0,A,I0,A,99(1X,I0))') '   # the turned tooth: calls ', made, ', groups no contact ', reg%nfalse, &
          ', events ', ev%n, ', codes', ( ev%ev(e)%code, e = 1, ev%n )
    call Morph_Regression_Free ( reg )
  end subroutine fin_point_turned


  subroutine facade ()
    logical :: ok(5)
    call through_facade ( ok )
    call check ( ok(1), 'through Morph_API alone: a round port of 32 sides started' )
    call check ( ok(2), 'through Morph_API alone: one call of 0.5 h applied whole, no event' )
    call check ( ok(3), 'through Morph_API alone: the state packed, of the version MORPH_REG_STATE_VERSION' )
    call check ( ok(4), 'through Morph_API alone: freed, then unpacked, ready' )
    call check ( ok(5), 'through Morph_API alone: the next call applied whole, D = h on every segment' )
  end subroutine facade


  subroutine chains ()
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc, fp, none
    type(morph_reg_params_t) :: par
    type(morph_status_t)     :: st
    real(R8)    :: d(64), dh(64), d2(32), d3(28), d4(16), pp(2,2), pn(2,2), p1(2,1), n1(2,1), nop(2,0)
    logical     :: nomir(0), hv(64)
    real(R8), allocatable :: dw(:)
    integer(I4) :: k
    real(R8), parameter :: PAT(4) = [ 0.1_R8, 0.2_R8, 1.0_R8, 0.9_R8 ]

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
    ! sides of 2 h and 6 h in turn, displacements 0.1, 0.2, 1, 0.9 of 0.9 h in turn: on each long side the slope is
    ! twice the difference from the short side before it, and its line passes that side's value (below, then above)
    do k = 1, 16
      wall%x(1,k+1) = wall%x(1,k) + real(1 + 2*mod(k+1, 2), R8)/32.0_R8
      d4(k) = (0.9_R8*H)*PAT(mod(k-1, 4) + 1)
    enddo
    call both ( 'the strip of unequal sides', wall, params(), d4, 4, .false., none, pp, pn, [ .true., .true. ], &
                hv(1:17), 0, held=.true. )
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
    hv = .false.
    call strip_cased ( wall, fc, pp, pn )
    call both ( 'the strip on its casing', wall, params(), d2(1:16), 5, .true., fc, pp, pn, [ .true., .true. ], &
                hv(1:17), 1 )
    call half_fin_wall ( wall, pp, pn )
    call both ( 'half the fin', wall, params(), [ ( 0.7_R8*H, k = 1, 44 ) ], 5, .false., none, pp, pn, &
                [ .true., .true. ], hv(1:45), 1 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call wedge_wall ( wall, dw, pp, pn )
    call both ( 'the slab with a face at 6 degrees', wall, params(), dw, 11, .false., none, pp, pn, [ .true., .true. ], &
                hv(1:20), 2 )
  end subroutine chains


  !> The chain made here with a start's stroke: the scenes of the header.
  subroutine chains_start ()
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc, fp, none
    type(morph_reg_params_t) :: par
    type(morph_status_t)     :: st
    real(R8)    :: d(64), d2(32), d3(28), pp(2,2), pn(2,2), p1(2,1), n1(2,1), nop(2,0)
    logical     :: nomir(0), hv(64)
    integer(I4) :: k

    hv = .false.
    do k = 1, 64
      d(k) = (0.9_R8*H)*(1.0_R8 + 0.25_R8*cos(2.0_R8*PI*(real(k, R8) - 0.5_R8)/64.0_R8))
    enddo
    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    par = params()
    par%t0 = 2.0_R8*H
    call both ( 'the port, a start of 2 h', wall, par, d, 5, .false., none, nop, nop, nomir, hv(1:64), 0 )
    call both ( 'the port, a start of 2 h, a material no segment has', wall, par, d, 3, .false., none, nop, nop, nomir, &
                hv(1:64), 0, mat_two )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call strip_wall ( wall, 0.5_R8 )
    wall%mat(9:16) = 2
    pp(:,1) = [ -0.5_R8, 0.5_R8 ]
    pn(:,1) = [  1.0_R8, 0.0_R8 ]
    pp(:,2) = [  0.5_R8, 0.5_R8 ]
    pn(:,2) = [ -1.0_R8, 0.0_R8 ]
    d2(1:8)  = 0.8_R8*H
    d2(9:16) = 0.9_R8*H
    call both ( 'the strip of two materials, a start of 2 h', wall, par, d2(1:16), 5, .false., none, pp, pn, &
                [ .true., .true. ], hv(1:17), 0, mat_past )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call island_wall ( wall, pp, pn )
    do k = 1, 32
      d2(k) = (0.7_R8*H)*(1.0_R8 + 0.2_R8*sin(real(k, R8)))
    enddo
    par%t0 = 4.0_R8*H
    call both ( 'the island, a start of 4 h', wall, par, d2, 8, .false., none, pp, pn, [ .true., .true. ], hv(1:33), 1 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.9_R8, -2.0_R8, 0.9_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fp, st )
    call bumps_wall ( wall, p1, n1 )
    call both ( 'half an island under a casing, a start of 4 h', wall, par, d2, 8, .true., fp, p1, n1, [ .true. ], &
                hv(1:34), 1 )
    deallocate( wall%x, wall%seg, wall%kind, wall%mat )

    call grain_wall ( wall, .false. )
    hv(7) = .true.
    do k = 1, 28
      d3(k) = (0.8_R8*H)*(1.0_R8 + 0.1_R8*cos(real(k, R8)))
    enddo
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.75_R8, -2.0_R8, 0.75_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fc, st )
    par%t0 = 2.0_R8*H
    call both ( 'the grain, a start of 2 h', wall, par, d3, 6, .true., fc, nop, nop, nomir, hv(1:29), 0 )
  end subroutine chains_start


  !> Morph_Regression_Advance refuses: the code, a word of the message,
  !> fraction 0, the regression as it was (r0) and ready. With mat_at as
  !> material_at where given is true.
  subroutine refused ( reg, r0, d, code, what, word, given )
    type(morph_regression_t), intent(inout) :: reg
    type(morph_regression_t), intent(in)    :: r0
    real(R8),                 intent(in)    :: d(:)
    integer(I4),              intent(in)    :: code
    character(len=*),         intent(in)    :: what, word
    logical, optional,        intent(in)    :: given
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st
    real(R8) :: frac
    logical  :: ok, withmat
    withmat = .false.
    if ( present(given) ) withmat = given
    frac = -1.0_R8
    if ( withmat ) then
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st, material_at=mat_at )
    else
      call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    endif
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
    ! a kernel that makes no exchange fails in the first sub-step: the speed from the wall, on a node that is not a number
    reg%nodes%x(2,5) = nan
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%code == MORPH_ERR_INPUT .and. index(st%message, 'speed from a wall') > 0 .and. frac == 0.0_R8 .and. &
                 ev%n == 0 .and. reg%ready .and. same3(reg%phi, r0%phi) .and. all( reg%D == r0%D ) .and. &
                 reg%nsub == r0%nsub .and. allocated(reg%phi0), &
                 'refused in its first sub-step: a wall node that is not a number, by the speed from the wall, ' // &
                 'its status and message returned, the regression ready and untouched' )
    reg = r0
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
    reg%par%fin_angle = -1.0e-300_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a fin angle below 0', 'fin angle' )
    reg%par%fin_angle = nearest( MORPH_LS_FIN_FACE, 1.0_R8 )
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a fin angle an ulp above pi/4', 'fin angle' )
    reg%par%fin_angle = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a fin angle that is a NaN', 'fin angle' )
    reg%par%fin_angle = inf
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a fin angle that is infinite', 'fin angle' )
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
    reg%par%t0 = -1.0e-12_R8
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a start''s stroke t0 below 0', 'stroke t0 is' )
    reg%par%t0 = nan
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a start''s stroke t0 that is a NaN', 'stroke t0 is' )
    reg%par%t0 = inf
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a start''s stroke t0 that is infinite (material_at given)', 'stroke t0 is', &
                   .true. )
    reg%par%t0 = H
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a first sub-step of the start (t0 = h, 0.7 h in 3 sub-steps) without ' // &
                   'material_at', 'material_at is not given' )
    reg%par%t0 = 0.25_R8*H
    d = 0.5_R8*H
    call refused ( reg, r0, d, MORPH_ERR_INPUT, 'a first sub-step that ends at t0 to the bit (t0 = h/4, h/2 in 2 ' // &
                   'sub-steps) without material_at', 'material_at is not given' )
    d = 0.7_R8*H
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
    reg = r0
    reg%par%fin_angle = 0.0_R8
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    i = 0
    if ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 1 ) i = 1
    reg = r0
    reg%par%fin_angle = MORPH_LS_FIN_FACE
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( i == 1 .and. st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 1, &
                 'a fin angle of 0, and one of pi/4: accepted, one sub-step' )
    block
      type(morph_reg_params_t) :: p0
      call check ( abs(p0%fin_angle - atan(1.0_R8)/22.5_R8) <= 4.0_R8*epsilon(1.0_R8)*p0%fin_angle, &
                   'the fin angle by default: 2 degrees' )
    end block
    reg = r0
    reg%par%t0 = H
    d    = 0.0_R8
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 0 .and. allocated(reg%phi0), &
                 'no displacement with a start''s stroke and without material_at: fraction 1, nothing moves' )
    reg = r0
    reg%par%t0 = 0.2_R8*H
    d    = 0.7_R8*H
    frac = -1.0_R8
    call Morph_Regression_Advance ( reg, d, ex, ev, frac, st )
    call check ( st%ok() .and. frac == 1.0_R8 .and. reg%nsub == 3 .and. .not. allocated(reg%phi0), &
                 'a first sub-step beyond t0 (t0 = 0.2 h, 0.7 h in 3 sub-steps) without material_at: accepted, three ' // &
                 'ordinary sub-steps, the start''s fields freed' )
    d = 0.25_R8*H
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


  !> One call of Morph_Regression_Advance on any exchange: with mat_two as
  !> material_at where withmat.
  subroutine adv ( reg, d, xch, ev, frac, st, withmat )
    type(morph_regression_t), intent(inout) :: reg
    real(R8),                 intent(in)    :: d(:)
    class(morph_exchange_t),  intent(inout) :: xch
    type(morph_event_list_t), intent(inout) :: ev
    real(R8),                 intent(out)   :: frac
    type(morph_status_t),     intent(out)   :: st
    logical,                  intent(in)    :: withmat
    if ( withmat ) then
      call Morph_Regression_Advance ( reg, d, xch, ev, frac, st, material_at=mat_two )
    else
      call Morph_Regression_Advance ( reg, d, xch, ev, frac, st )
    endif
  end subroutine adv


  !> n simulated ranks against one: the port (sc 0), the island (1), half
  !> the fin (2), the turned tooth (3, its groups at the tip across the
  !> ranks' blocks) or the slab with a face at 6 degrees, at twice its
  !> displacement (4); with t0 > 0 (the port) a start of t0 and the material
  !> function mat_two. Block b on rank 5 b mod min(n, 3): every rank but the
  !> fourth has blocks.
  subroutine ranks ( n, sc, t0 )
    integer(I4), intent(in) :: n, sc
    real(R8),    intent(in) :: t0
    type(morph_sim_world_t), target :: world
    type(morph_regression_t) :: r1
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    type(morph_event_list_t) :: ev1
    type(morph_status_t)     :: st, st1
    real(R8), allocatable    :: d(:)
    real(R8)    :: pp(2,2), pn(2,2), f1(8), frac
    integer(I4) :: own(NB), b, nbr(0:n-1), i, k, nc, c, bad
    logical     :: oks(0:n-1), okr(0:n-1), ok1(0:n-1), okb(0:n-1), wm
    character(len=24) :: what

    do b = 1, NB
      own(b) = mod(5*b, min(n, 3))
    enddo
    par    = params()
    par%t0 = t0
    wm     = t0 > 0.0_R8
    if ( sc == 4 ) then
      what = 'the slab at 6 degrees'
      call wedge_wall ( wall, d, pp, pn )
      d = 2.0_R8*d
      call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st1, &
                                   plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    else if ( sc == 3 ) then
      what = 'the turned tooth'
      call turned_point_wall ( wall, pp, pn )
      allocate( d(36) )
      d = 0.7_R8*H
      call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st1, &
                                   plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    else if ( sc == 2 ) then
      what = 'half the fin'
      call half_fin_wall ( wall, pp, pn )
      allocate( d(44) )
      d = 0.7_R8*H
      call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st1, &
                                   plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    else if ( sc == 1 ) then
      what = 'the island'
      call island_wall ( wall, pp, pn )
      allocate( d(32) )
      do k = 1, 32
        d(k) = (0.7_R8*H)*(1.0_R8 + 0.2_R8*sin(real(k, R8)))
      enddo
      call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st1, &
                                   plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
    else
      what = 'the port'
      if ( wm ) what = 'the port in a start'
      call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
      allocate( d(64) )
      do k = 1, 64
        d(k) = (0.9_R8*H)*(1.0_R8 + 0.25_R8*cos(2.0_R8*PI*(real(k, R8) - 0.5_R8)/64.0_R8))
      enddo
      if ( wm ) then
        call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_two, ex, st1 )
      else
        call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st1 )
      endif
    endif
    nc = 0
    f1 = -1.0_R8
    do c = 1, 5
      call adv ( r1, d, ex, ev1, frac, st, wm )
      st1%code = max(st1%code, st%code)
      nc     = c
      f1(c)  = frac
      if ( ev1%n > 0 ) exit
    enddo
    call world%init ( n, st )
    oks = .false.
    okr = .false.
    ok1 = .false.
    okb = .true.
    nbr = -1
    bad = min(n, 3) - 1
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
      if ( sc > 0 ) then
        call Morph_Regression_Init ( rg, wall, NBN, NBLK, H, X0, own, par, mat_at, xs, s, &
                                     plane_p=pp, plane_n=pn, plane_mirror=[ .true., .true. ] )
      else if ( wm ) then
        call Morph_Regression_Init ( rg, wall, NBN, NBLK, H, X0, own, par, mat_two, xs, s )
      else
        call Morph_Regression_Init ( rg, wall, NBN, NBLK, H, X0, own, par, mat_at, xs, s )
      endif
      ok = s%ok() .and. rg%ready
      fr = -1.0_R8
      if ( tt == n - 1 ) then
        call adv ( rg, -d, xs, evr, fr, s, wm )
        ok1(tt) = index(s%message, 'negative') > 0
      else
        call adv ( rg, d, xs, evr, fr, s, wm )
        ok1(tt) = index(s%message, 'refused on rank ' // achar(48 + n - 1)) > 0
      endif
      ok1(tt) = ok1(tt) .and. ok .and. s%code == MORPH_ERR_INPUT .and. fr == 0.0_R8 .and. rg%ready .and. rg%nsub == 0 .and. &
                all( rg%D == 0.0_R8 ) .and. evr%n == 0
      fr = -1.0_R8
      call adv ( rg, real(1 + min(tt, 1), R8)*d, xs, evr, fr, s, wm )
      okr(tt) = ok .and. s%code == MORPH_ERR_INPUT .and. fr == 0.0_R8 .and. rg%ready .and. rg%nsub == 0 .and. &
                all( rg%D == 0.0_R8 ) .and. evr%n == 0
      if ( tt == 0 ) okr(tt) = okr(tt) .and. index(s%message, 'different displacements') > 0
      do cc = 1, nc
        call adv ( rg, d, xs, evr, fr, s, wm )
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
             rg%nfall == r1%nfall .and. rg%nback == r1%nback .and. rg%nfell == r1%nfell .and. &
             rg%nfalse == r1%nfalse .and. &
             rg%cnt%missing == r1%cnt%missing .and. rg%cnt%lost == r1%cnt%lost .and. evr%n == ev1%n
        if ( ok ) then
          do e = 1, ev1%n
            ok = ok .and. evr%ev(e)%code == ev1%ev(e)%code .and. evr%ev(e)%face == ev1%ev(e)%face .and. &
                 evr%ev(e)%count == ev1%ev(e)%count .and. evr%ev(e)%stroke == ev1%ev(e)%stroke
          enddo
        endif
        nbr(tt) = size(rg%grid%blk)
      endif
      oks(tt) = ok
      if ( wm ) then
        ! a start's field refused on rank bad alone: the nearest segment of one of its nodes out of range
        call Morph_Regression_Init ( rg, wall, NBN, NBLK, H, X0, own, par, mat_two, xs, s )
        ok = s%ok() .and. rg%ready
        if ( ok .and. tt == bad ) ok = size(rg%cps) > 0
        if ( ok .and. tt == bad ) rg%cps(1,1,1) = 0
        fr = -1.0_R8
        call adv ( rg, d, xs, evr, fr, s, wm )
        ok = ok .and. s%code == MORPH_ERR_INPUT .and. fr == 0.0_R8 .and. .not. rg%ready .and. rg%nsub == 0
        if ( tt == bad ) then
          ok = ok .and. index(s%message, 'nearest segment out of') > 0
        else
          ok = ok .and. index(s%message, 'start field: refused on rank ' // achar(48 + bad)) > 0
        endif
        okb(tt) = ok
      endif
      call Morph_Regression_Free ( rg )
    end block
    !$omp end parallel
    call check ( st%ok() .and. all( ok1 ), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                 ': a negative displacement on the last rank alone, all refuse (its message there, its code and rank &
                 &elsewhere), nothing moved' )
    call check ( st%ok() .and. all( okr ), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                 ': ranks that ask different displacements all refused, nothing moved' )
    call check ( st1%ok() .and. all( oks ) .and. sum(nbr) == count(r1%grid%active) .and. &
                 ( ev1%n == 1 .eqv. ( sc == 1 .or. sc == 2 .or. sc == 4 ) ), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                 ': each rank''s blocks, the nodes, D, the sums, the events and the fractions have the bits of one rank' )
    if ( sc == 3 ) call check ( st1%ok() .and. ev1%n == 0 .and. r1%nfalse > 0, achar(48+n) // ' simulated ranks, ' // &
                                trim(what) // ': groups that were no contact (nfalse above 0), the same on every rank' )
    if ( wm ) then
      call check ( r1%nfell > 0 .and. .not. allocated(r1%phi0), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                   ': the fallbacks of the start''s field (a material no segment has, at x > 0) above 0, the start passed' )
      call check ( all( okb ), achar(48+n) // ' simulated ranks, ' // trim(what) // &
                   ': a start''s field refused on one rank alone (a nearest segment out of range), all refuse (its ' // &
                   'message there, its code and rank elsewhere), not ready' )
      if ( n == 2 ) write(*,'(A,I0,A,I0)') '   # the port in a start: fallbacks of the start''s field ', r1%nfell, &
            ', sub-steps ', r1%nsub
    endif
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
  !> (and those before the step: the verdict at entry and a front made
  !> alone), then each made to fail in turn; one call past the last. A call
  !> of two sub-steps: the last call of each kind fails. With t0 > 0 the
  !> sub-steps are of the start, and only the verdict at entry comes before
  !> the field.
  subroutine exchange_fails ( t0 )
    real(R8), intent(in) :: t0
    type(failing_exchange_t) :: fx
    type(morph_regression_t) :: reg, r1
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par
    type(morph_ls_front_t)   :: front
    type(morph_event_list_t) :: ev
    type(morph_status_t)     :: st, s2
    real(R8), allocatable    :: pb(:,:,:)
    real(R8)    :: d(64), frac
    integer(I4) :: i, k, kind, calls(3), pre(3), ca(3), cb(3), nkept, nnot
    logical     :: ok, unch, wm
    character(len=12) :: what(3)
    character(len=24) :: tag
    procedure(morph_material_at_i), pointer :: mf

    what = [ character(len=12) :: 'allgather', 'swap', 'ordered sum' ]
    par    = params()
    par%t0 = t0
    wm     = t0 > 0.0_R8
    tag    = 'the port'
    mf     => mat_at
    if ( wm ) tag = 'the port in a start'
    if ( wm ) mf => mat_two
    call port_wall ( wall, 0.0_R8, 0.2_R8, 0.2_R8, 64 )
    d = 0.25_R8*H
    call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, fx, st )
    ok = st%ok()
    if ( wm ) then
      pre = [ 1, 0, 0 ]
    else
      fx%calls = 0
      call Morph_LS_Contour ( r1%grid, fx, r1%phi, front, s2 )
      pre    = fx%calls
      pre(1) = pre(1) + 1
      ok = ok .and. s2%ok()
    endif
    fx%calls = 0
    call adv ( r1, d, fx, ev, frac, s2, wm )
    calls = fx%calls
    ok = ok .and. s2%ok() .and. frac == 1.0_R8 .and. r1%nsub == 1 .and. all( calls >= pre ) .and. sum(calls) > sum(pre) &
            .and. ( allocated(r1%phi0) .eqv. wm )
    nkept = 0
    nnot  = 0
    do kind = 1, 3
      do k = 1, calls(kind)
        fx%fail = 0
        call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, fx, st )
        pb = reg%phi
        fx%calls = 0
        fx%fail(kind) = k
        frac = -1.0_R8
        call adv ( reg, d, fx, ev, frac, s2, wm )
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
          call adv ( reg, d, fx, ev, frac, s2, wm )
          if ( s2%code /= MORPH_ERR_SHAPE ) ok = .false.
        endif
        call Morph_Regression_Free ( reg )
      enddo
    enddo
    fx%fail = 0
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, fx, st )
    fx%calls = 0
    fx%fail  = calls + 1
    call adv ( reg, d, fx, ev, frac, s2, wm )
    if ( ok ) ok = st%ok() .and. s2%ok() .and. frac == 1.0_R8 .and. all( shape(reg%phi) == shape(r1%phi) )
    if ( ok ) ok = same3(reg%phi, r1%phi) .and. same(reg%nodes%x, r1%nodes%x) .and. all( reg%D == r1%D ) .and. &
                   nkept == sum(pre) .and. nnot == sum(calls) - sum(pre)
    call check ( ok, 'an exchange that fails at each call in turn (' // trim(tag) // ', one sub-step): its status, the ' // &
                 'fraction 0; ready and untouched where it failed before the step, else not ready and the next call ' // &
                 'refused; one call past the last, the bits of the reference' )
    if ( wm ) then
      write(*,'(A,3(I0,1X),A,3(I0,1X),A,I0,A,I0)') '   # the exchange''s calls in that call of the start (allgathers, ' // &
            'swaps, ordered sums): ', calls, '; before the field: ', pre, '; left ready by ', nkept, &
            ' failures, not ready by ', nnot
    else
      write(*,'(A,3(I0,1X),A,3(I0,1X),A,I0,A,I0)') '   # the exchange''s calls in that call (allgathers, swaps, ' // &
            'ordered sums): ', calls, '; before the step: ', pre, '; left ready by ', nkept, ' failures, not ready by ', nnot
    endif
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( r1 )

    d = 0.5_R8*H
    fx%fail = 0
    call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, fx, st )
    fx%calls = 0
    call adv ( r1, d, fx, ev, frac, s2, wm )
    calls = fx%calls
    ok = st%ok() .and. s2%ok() .and. r1%nsub == 2
    do kind = 1, 3
      fx%fail = 0
      call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, fx, st )
      fx%calls = 0
      fx%fail(kind) = calls(kind)
      frac = -1.0_R8
      call adv ( reg, d, fx, ev, frac, s2, wm )
      if ( .not. ( st%ok() .and. s2%code == MORPH_ERR_EXCHANGE .and. frac == 0.5_R8 .and. .not. reg%ready .and. &
                   reg%nsub == 1 ) ) ok = .false.
      call Morph_Regression_Free ( reg )
    enddo
    if ( wm ) then
      call check ( ok, 'an exchange that fails at its last call of each kind in a call of two sub-steps of the start: ' // &
                   'the fraction 1/2, one sub-step counted, not ready' )
    else
      call check ( ok, 'an exchange that fails at its last call of each kind in a call of two sub-steps: the fraction ' // &
                   '1/2, one sub-step counted, not ready' )
    endif
    d = 0.25_R8*H
    fx%fail = 0
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mf, fx, st )
    fx%calls = 0
    call adv ( reg, d, fx, ev, frac, s2, wm )
    ca = fx%calls
    ok = st%ok() .and. s2%ok()
    if ( .not. wm ) then
      fx%calls = 0
      call Morph_LS_Contour ( reg%grid, fx, reg%phi, front, s2 )
      pre    = fx%calls
      pre(1) = pre(1) + 1
      ok = ok .and. s2%ok()
    endif
    fx%calls = 0
    call adv ( reg, d, fx, ev, frac, s2, wm )
    cb = fx%calls
    ok = ok .and. s2%ok() .and. reg%nsub == 2 .and. all( shape(reg%phi) == shape(r1%phi) )
    if ( ok ) ok = same3(reg%phi, r1%phi) .and. same(reg%nodes%x, r1%nodes%x)
    if ( wm ) then
      call check ( ok .and. all( calls == ca + cb - pre ), 'a call of two sub-steps of the start: the bits of two calls ' // &
                   'of one, and their calls of the exchange less the verdict of the second' )
    else
      call check ( ok .and. all( calls == ca + cb - pre ), 'a call of two sub-steps: the bits of two calls of one, and ' // &
                   'their calls of the exchange less the verdict and the front of the second (the front kept between ' // &
                   'sub-steps)' )
    endif
    if ( wm ) then
      write(*,'(A,3(I0,1X),A,3(I0,1X),A,3(I0,1X),A,3(I0,1X))') '   # the exchange''s calls in the start: two sub-steps ' // &
            'in a call ', calls, '; the two calls of one ', ca, 'and ', cb, '; a verdict ', pre
    else
      write(*,'(A,3(I0,1X),A,3(I0,1X),A,3(I0,1X),A,3(I0,1X))') '   # the exchange''s calls: two sub-steps in a call ', &
            calls, '; the two calls of one ', ca, 'and ', cb, '; a verdict and a front ', pre
    endif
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

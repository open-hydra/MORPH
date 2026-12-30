!>@brief The checks of a sub-step of the regression in 2-D: the shape of the
!> fluid region (walls that touch, islands that burn out), the change of its
!> volume, the volume the wall faces swept, the faces that become inert, the
!> fins that vanish all at once, and the events they give.
!>
!> THE FLUID REGION. The caller gives psi on its active blocks, the field
!> whose positive side is the fluid (Morph_LS_Psi); psi > 0 at a node is
!> fluid, psi <= 0 solid (-0.0 too), as Morph_LS_Contour reads phi. The two
!> fields, psi_prev and psi, are on the same slots: those of before the band
!> is updated, or psi_prev moved to the new slots (Morph_LS_Grid_Remap: a
!> NaN in every node of the blocks just activated).
!>
!> THE TERMS. A node of an active block; the east edge (i, j)->(i+1, j) and
!> the north edge (i, j)->(i, j+1) of the whole grid, of the block of node
!> (i, j); the cell (i, j), corners a = (i, j), b = (i+1, j), c = (i+1, j+1),
!> d = (i, j+1), of the block of a. A term enters when all its nodes are in
!> active blocks (the flags of the grid, as the contour reads them: the
!> ghosts toward an inactive block are extrapolated, finite and not read)
!> and finite in psi_prev and in psi. No node of a block just activated
!> changes sign: it lies at least the band's margin less the stroke from the
!> front. A block switched off may hold nodes that changed (an island burnt
!> out is far from every front): compare before the band is updated.
!>
!> THE INDEX chi = regions - holes of the fluid of the nodes:
!> (fluid nodes) - (edges with both ends fluid) + (cells with four fluid
!> corners) - (cells whose saddle is joined). A saddle: a and c of one sign,
!> b and d of the other; joined when its centre (((a+b)+c)+d)/4 > 0, the
!> contour's rule, its fluid diagonal then one more edge. The region the
!> contour bounds retracts cell by cell onto these nodes, edges and cells,
!> so chi is its Euler characteristic, at the edge of the grid too.
!>
!> THE PLACES WHERE THE SHAPE CHANGES. The change of chi over the terms that
!> enter is split among the nodes whose sign changed: a node's own term to
!> it; an edge's to its lower node if that one changed, else to the other; a
!> cell's to the first of its corners a, b, c, d that changed. Two such
!> nodes are neighbours when they are at most one apart along each axis of
!> the grid; a group is the nodes reached from neighbour to neighbour, its
!> change the sum of its nodes' (no edge and no cell has nodes of two
!> groups, so it is the change of chi where that group alone changes). A
!> saddle whose centre alone changed side is a group by itself. ntouch is
!> the sum of -change over the groups that lower chi, ngone the sum of the
!> change over those that raise it. Where no node goes back from fluid to
!> solid (nback, the nodes with psi_prev > 0 and psi <= 0, is 0), two fluid
!> regions that join or a ring that closes round an island give 1 in ntouch,
!> an island that burns out 1 in ngone, both seen in one sub-step; a touch
!> and an end in one group cancel. Where asked (groups), the groups whose
!> change is not 0 come out too: each its change and its nodes, the index
!> of each along each axis of the whole grid from 0 (x0 + index h is its
!> place); a saddle whose centre alone changed side by the node of its
!> corner a. They follow the records gathered rank after rank: a set.
!>
!> THE VOLUME of the fluid in a cell: the polygon of its fluid corners and
!> the points of its edges (Morph_LS_Edge_Cross from the lower node, in the
!> cell's own coordinates from a, 0 to h), counter-clockwise from a; a
!> saddle not joined, the triangle of a then that of c (b then d when b and
!> d are the fluid ones). Its area and first moment by the shoelace, over
!> the vertices in order: cr = x(k) y(k+1) - x(k+1) y(k), s = s + cr,
!> m = m + cr (y(k) + y(k+1)), from 0 (two triangles: one sum); area s/2,
!> moment m/6; the volume the area in the plane, 2 pi ((r_a area) + moment)
!> in the meridian plane, r_a = x0(2) + (j - 1) h the radius of a (the
!> grid's second axis). dvol = the sum, over the cells that enter, of
!> volume(psi) - volume(psi_prev).
!>
!> THE SWEPT VOLUME (Morph_LS_Checks_Swept): the sides of the chains of wall
!> nodes in order (an open chain node k to k+1, a closed one also its last
!> to its first), one per wall face; over the burning ones, in order,
!> disp ((A_prev + A)/2), A the side's length L, sqrt(dx dx + dy dy), in
!> the plane, 2 pi (rbar L) in the meridian plane (rbar = (r_k + r_k+1)/2):
!> the trapezoid, second order in the stroke of the sub-step.
!>
!> THE SPANS NEXT TO THE HELD ANCHORS (Morph_LS_Checks_Spans): a caller
!> holds the corners of its mesh blocks (hold in Morph_LS_Nodes_Step: an
!> anchor on a held node stays on it). A held node that is not an anchor
!> bounds no span: the passings keep the spacing of the span it lies in,
!> until an anchor reaches it. The length of a span is read, not its single
!> sides: the wall nodes keep their proportions. The spans of a chain:
!> an open chain's from its first node to its first anchor, from anchor to
!> anchor and from its last anchor to its last node; a closed chain's from
!> anchor to anchor, the last across the chain's start; none in a closed
!> chain without anchors. A span with a held anchor at either end has
!> collapsed when l < 0.25 lr: l the sum, in order from 0, of the lengths
!> of its sides now (sqrt(dx dx + dy dy)), lr the same sum over the same
!> sides (the same nodes) at x_ref, the places at the start or at the last
!> remeshing. The collapsed spans give one SPAN_BLOCKEDGE (count the spans,
!> face the first side of the first, in the order of the swept volume's
!> sides; the stroke): the block's face there needs a new mesh. It is a
!> state, not a change: each sub-step that ends with a span collapsed gives
!> it, and it stops the call.
!>
!> THE FACES THAT BECOME INERT (Morph_LS_Checks_Inert): a side, in the
!> order of the swept volume's sides, is inert where both its nodes are
!> (Morph_LS_Nodes: on the casing or an inert plane, the propellant gone
!> there). The sides inert at the end of the sub-step and not at its start
!> give one FACE_INERT (count the sides, face the first, the stroke): the
!> propellant is gone along them. A node's flag is computed at every step
!> from its place, so a side may become inert again after it was not.
!>
!> THE FINS THAT VANISH ALL AT ONCE (Morph_LS_Checks_Fin_Pairs on the wall
!> of the start, Morph_LS_Checks_Fins at the end of each sub-step). A run is
!> a maximal stretch of consecutive sides of a chain, each of nonzero
!> length, whose directions turn from its first side's by at most
!> FIN_STRAIGHT (the angle atan2(|t1 x t|, t1 . t)); an open chain's runs
!> start at its first side, a closed chain's at its first side that turns by
!> more than FIN_STRAIGHT from the one before it or follows one of zero
!> length (its first side where none does), and go round. Its length L is
!> the sum of its sides', a0 and a1 its first and last nodes, d the unit
!> direction of a1 - a0, n = (d_y, -d_x) its right normal (the propellant's
!> side), m = (a0 + a1)/2. The runs of L >= FIN_LMIN h pair, in this order:
!> for each run A, with each run B after it in its chain, then with each
!> mirror plane in order:
!>  * A and B: the half-angle atan2(|dA x dB|, -dA . dB)/2 at most
!>    MORPH_LS_FIN_FACE; each middle on the other's propellant side,
!>    (mB - mA).nA > 0 and (mA - mB).nB > 0; [lo, hi], lo = max(0, min(s0,
!>    s1)), hi = min(LA, max(s0, s1)), s0 = (b0 - a0).dA and s1 = (b1 -
!>    a0).dA, at least FIN_LMIN h long; and the segment from pm = a0 +
!>    ((lo + hi)/2) dA to qm = b0 + t dB, t = (pm - b0).dB within [0, LB],
!>    crossing no side of any chain but those of A and of B and the side
!>    next to each end of either. gap = the least distance between a0 +
!>    [lo, hi] dA and the segment b0 b1 (the least of each end's distance
!>    from the other segment);
!>  * A and a mirror plane of point p and unit normal u (the normal given,
!>    divided by its length; none where it is 0): the angle between their
!>    lines, atan2(|dA . u|, |dA x u|), at most MORPH_LS_FIN_FACE; the plane
!>    on A's propellant side, (-v u).nA > 0, v = (mA - p).u; and the segment
!>    from mA to mA - v u crossing no side but A's and the sides next to its
!>    ends. gap = the least of |(a0 - p).u| and |(a1 - p).u|.
!> A segment p q crosses side a b where den = (q - p) x (b - a) /= 0,
!> ((a - p) x (b - a))/den is in (FIN_TOL, 1 - FIN_TOL) and ((a - p) x (q -
!> p))/den in [-FIN_TOL, 1 + FIN_TOL]: a way through a vertex of the wall
!> meets both its sides, whatever their rounding (in [0, 1] it can pass
!> between them: 1 + 1.1e-15 on one, -1.2e-15 on the other). A pair keeps A and B (their first side, numbered as
!> the swept volume's, and their number of sides; B none for a plane), gap
!> and the half-angle (with a plane, the angle). At the end of a sub-step
!> a pair of half-angle at most fin_angle + FIN_MARGIN fires when its
!> stroke, (sA + sB)/2 with sA and sB the largest accumulated displacement
!> over A's and over B's sides (a plane: sA), is at least its begin less
!> FIN_EARLY h, the begin gap/2 (a plane: gap): there the two runs, moved
!> parallel to themselves, meet first, and the piece of propellant between
!> them is within half a cell of vanishing all at once. The pairs that fire
!> give one FIN_CONSUMED (count the pairs, face the first side of the first
!> one's A, the stroke): the wall needs a new mesh. It is a state, as
!> SPAN_BLOCKEDGE: each sub-step that ends with a pair fired gives it, and
!> it stops the call: the caller gives the wall anew (a new start on a new
!> mesh); a call made without it advances one sub-step and gives it again.
!> A fin whose two flanks meet at a point (begin 0) within fin_angle fires
!> in the first sub-step: such a wall asks for a new mesh at once. Two
!> chains are never paired: walls of two chains meet as FRONTS_MERGE.
!>
!> THE CONTACTS (Morph_LS_Checks_Contacts). At the tip of propellant
!> thinner than a cell the grid's nodes can join or part where no two faces
!> meet; the wall of the start tells a meeting of two faces from it. A group
!> of the fluid, P its nodes, R = CONTACT_R h, A = CONTACT_ANGLE, is a
!> contact where one of these holds:
!>  * an island gone (change > 0) with a node of an island's wall within R
!>    of a node of P (the nodes now): a closed chain with the propellant
!>    inside, clockwise at x_ref (the fluid on the wall's left), its
!>    signed area sum (x_k y_k+1 - x_k+1 y_k), in order from 0, below 0; a
!>    bore (the fluid inside) is no island's wall, nor a chain of area 0;
!>  * the sides whose middle now lies within R of a node of P, of nonzero
!>    length at x_ref, at least two of them: with their unit directions t
!>    at x_ref, (pi - acos(c))/2 at most A, c the least t_i . t_j, in [-1,
!>    1];
!>  * the feet on the wall of the start at most A: from each node p of P,
!>    at q = p and after each of CONTACT_MOVES moves of q to the place
!>    between its two feet (below), while that place is within
!>    CONTACT_REACH h of p, the half-angle (pi - acos(((u . v)/|u|)/|v|))/2,
!>    u and v from q to the feet, in [-1, 1]; the least over the nodes and
!>    the moves, a q within CONTACT_ON h of a foot, whose direction is
!>    rounding, left out of it (the moves go on).
!> The feet of q. A side of length L at x_ref has moved by disp at its
!> middle and by D = disp + g (s - L/2) at s from its first node, g its
!> slope in [-CONTACT_SLOPE, CONTACT_SLOPE]; the distance that remains from
!> one of its points to q is their distance less D. It is least at
!> s = a + b g/sqrt(1 - g g), in [0, L], a the coordinate of q along the side
!> and b its distance from the side's line on the propellant's side, 0
!> behind it. A foot is that point where it is inside its side, at an end of
!> an open chain, or at a node where the two sides that meet both have
!> theirs (a side of length 0 is left out: the sides before and after it
!> meet), and q is not behind the side: a face burns into its own
!> propellant. Each side has its foot, at a node both, each with its D. f1
!> is the foot of least remaining distance, f2 the least of those at least
!> max(|f1 - q|, h/2) from f1, the first in chain order among equal ones;
!> none where there is no f2 (the moves end). Behind a side and from f1:
!> but for CONTACT_ON h, a rounding.
!> The place, (l + D1 - D2)/2 from f1 (l = |f2 - f1|, D1 and D2 there),
!> leaves as much to burn from either foot (the fronts meet there at a
!> contact), kept CONTACT_OFF h off either foot, halfway if l < 2 CONTACT_OFF h.
!> ntouch and ngone count the contacts' changes; the other groups are no
!> event and count in nfalse.
!>
!> THE EVENTS (Morph_LS_Checks_Events): ntouch > 0 gives FRONTS_MERGE (count
!> ntouch); ngone > 0 PATCH_CONSUMED with face 0 (count ngone: islands, their
!> closed walls gone); the ends of open chains alive at the start of the
!> sub-step and dead at its end, PATCH_CONSUMED with a face (count, the wall
!> face of the first in chain order, its start before its end); in this
!> order, each with the stroke. The volumes give no event.
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ: a build without fused multiply-adds gives the bits of any
!> implementation of the same formulas in the same order. A block's sums go
!> cell by cell (i fastest), each term in the order node, east edge, north
!> edge, cell.
!>
!> THE OTHER RANKS. Morph_LS_Checks_Fluid is a collective: every rank calls
!> it, in the same order, outside any OpenMP region; the ranks share their
!> verdicts, the sums go in block order (ordered_sum), and every rank
!> gathers the changed nodes of all (no gather where no rank has one) and
!> joins them by itself: ntouch, ngone, dvol and nback the same on every
!> rank, with the same bits for any split of the blocks and any number of
!> threads. The other seven talk to no other rank.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE,
!> MORPH_ERR_INPUT or MORPH_ERR_EXCHANGE in the status, with the outputs
!> zero and the events untouched.
module Morph_LS_Checks
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Events,      only: morph_event_list_t, MORPH_EV_FRONTS_MERGE, MORPH_EV_PATCH_CONSUMED, &
                               MORPH_EV_SPAN_BLOCKEDGE, MORPH_EV_FACE_INERT, MORPH_EV_FIN_CONSUMED
  use Morph_Exchange,    only: morph_exchange_t
  use Morph_LS_HJ,       only: MORPH_LS_NG
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Halo_Fill
  use Morph_LS_Distance, only: Morph_LS_Edge_Cross, Morph_LS_Share_Verdict

  implicit none
  private

  integer(I4), parameter :: NG = MORPH_LS_NG
  real(R8),    parameter :: TWOPI = 6.283185307179586_R8

  !> The fins (module header). FIN_MARGIN: a fin built at fin_angle exactly
  !> fires. Its half-angle comes from two chords of at least 2 h cos(0.5
  !> degrees), each end within e = 2**(-53) X of its place on each axis, X the
  !> largest |coordinate| of the wall: each chord's direction within
  !> 2 sqrt(2) e over its length, the half-angle within the mean of the two,
  !> at most 1.6e-16 X/h rad. 2**(-30) rad covers X up to 5.9e6 h, and is
  !> 1.1e-7 of the 0.5 degrees to the first angle that must not fire.
  real(R8),    parameter, public :: MORPH_LS_FIN_FACE = 0.7853981633974483_R8   !> pi/4: the largest half-angle
  real(R8),    parameter :: FIN_STRAIGHT = 0.008726646259971648_R8   ! 0.5 degrees: the turn within a run
  real(R8),    parameter :: FIN_LMIN     = 2.0_R8                    ! the least run and overlap, in h
  real(R8),    parameter :: FIN_EARLY    = 0.5_R8                    ! the event this much before the begin, in h
  real(R8),    parameter :: FIN_TOL      = 1.0e-9_R8                 ! a crossing: strictly inside the segment
  real(R8),    parameter :: FIN_MARGIN   = 2.0_R8**(-30)             ! rad, above

  !> The contacts (module header): the angle, the reach in h, the moves.
  real(R8),    parameter :: CONTACT_ANGLE = 0.03490658503988659_R8  ! 2 degrees, its own (not fin_angle)
  real(R8),    parameter :: CONTACT_R     = 2.0_R8
  integer(I4), parameter :: CONTACT_MOVES = 32
  real(R8),    parameter :: CONTACT_REACH = 3.0_R8                  ! the moves', in h
  real(R8),    parameter :: CONTACT_OFF   = 0.5_R8                  ! a moved point off its feet, in h
  real(R8),    parameter :: CONTACT_SLOPE = 0.95_R8                 ! the largest slope of a side's displacement
  real(R8),    parameter :: CONTACT_ON    = 1.0e-6_R8               ! a point this near a foot is on it, in h
  real(R8),    parameter :: PI            = 3.141592653589793_R8

  !> A block's changed nodes, three numbers each (sum_groups).
  type :: changes_t
    real(R8), allocatable :: r(:)
  end type changes_t

  !> The groups of a call of Morph_LS_Checks_Fluid whose change is not 0
  !> (module header): n of them; ch(g) the change of group g; its nodes
  !> off(g) + 1 to off(g + 1) of node, two indices each, along each axis of
  !> the whole grid from 0.
  type, public :: morph_ls_groups_t
    integer(I4) :: n = 0
    integer(I4), allocatable :: ch(:), off(:), node(:,:)
  end type morph_ls_groups_t

  public :: Morph_LS_Checks_Fluid, Morph_LS_Checks_Swept, Morph_LS_Checks_Spans, Morph_LS_Checks_Events
  public :: Morph_LS_Checks_Inert, Morph_LS_Checks_Fin_Pairs, Morph_LS_Checks_Fins, Morph_LS_Checks_Contacts

contains

  !> ntouch, ngone, dvol and nback of a sub-step (module header) from psi_prev
  !> and psi on this rank's active blocks, (nbn, nbn, slot); axisym the
  !> meridian plane. A collective. Refused on every rank (its own message on the
  !> refusing rank, the first refusing rank's code elsewhere), the outputs
  !> 0: a grid not initialised, psi_prev or psi not (nbn, nbn, slots)
  !> (MORPH_ERR_SHAPE); an exchange that is not the grid's
  !> (MORPH_ERR_EXCHANGE); psi not finite, psi_prev infinite or a slot of it
  !> neither all NaN nor all finite, a grid below the axis (x0(2) < 0) in
  !> the meridian plane (MORPH_ERR_INPUT). An exchange that fails returns its
  !> status. groups, where given: the groups whose change is not 0 (none
  !> where it refuses or an exchange fails).
  subroutine Morph_LS_Checks_Fluid ( grid, exch, psi_prev, psi, axisym, ntouch, ngone, dvol, nback, status, groups )
    type(morph_ls_grid_t),   intent(in)    :: grid
    class(morph_exchange_t), intent(inout) :: exch
    real(R8),                intent(in)    :: psi_prev(:,:,:), psi(:,:,:)
    logical,                 intent(in)    :: axisym
    integer(I4),             intent(out)   :: ntouch, ngone, nback
    real(R8),                intent(out)   :: dvol
    type(morph_status_t),    intent(out)   :: status
    type(morph_ls_groups_t), intent(out), optional :: groups
    real(R8), allocatable :: w0(:,:,:), w1(:,:,:), mine(:), cg(:), got(:), c0(:), c1(:)
    integer(I4), allocatable :: gch(:), goff(:), gnode(:,:)
    real(R8), allocatable :: pvol(:), pback(:), nrec(:), rec(:)
    integer(I4), allocatable :: counts(:), act(:)
    integer(I4) :: n, ns, nb, nr, pr, code, s, k, b, ktouch, kgone
    real(R8)    :: tvol, tback
    logical     :: ok
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    ntouch = 0
    ngone  = 0
    nback  = 0
    dvol   = 0.0_R8
    if ( present(groups) ) call no_groups ( groups )
    code  = MORPH_OK
    msg   = ''
    if ( .not. allocated(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      msg  = 'level-set checks: the grid is not initialised'
    else if ( size(psi,1) /= grid%nbn .or. size(psi,2) /= grid%nbn .or. size(psi,3) /= size(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set checks: psi is ', size(psi,1), ' x ', size(psi,2), &
            ' x ', size(psi,3), ' (the grid: ', grid%nbn, ' nodes per block side, ', size(grid%blk), ' blocks here)'
    else if ( size(psi_prev,1) /= grid%nbn .or. size(psi_prev,2) /= grid%nbn &
              .or. size(psi_prev,3) /= size(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set checks: psi_prev is ', size(psi_prev,1), ' x ', &
            size(psi_prev,2), ' x ', size(psi_prev,3), ' (the grid: ', grid%nbn, ' nodes per block side, ', &
            size(grid%blk), ' blocks here)'
    else if ( exch%rank() /= grid%me .or. exch%nranks() /= grid%nranks ) then
      code = MORPH_ERR_EXCHANGE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'level-set checks: the exchange is rank ', exch%rank(), ' of ', &
            exch%nranks(), ', the grid rank ', grid%me, ' of ', grid%nranks
    else if ( .not. all( abs(psi) <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set checks: a value of psi that is not finite on an active block'
    else if ( bad_prev(psi_prev) ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set checks: psi_prev infinite, or a slot of it neither all NaN (a block just activated) nor all finite'
    else if ( axisym .and. grid%x0(2) < 0.0_R8 ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set checks: in the meridian plane the grid starts below the axis (x0(2) < 0)'
    endif
    call Morph_LS_Share_Verdict ( exch, 'level-set checks', code, msg, [ real(R8) :: ], got, status, ok )
    if ( .not. ok ) return

    n  = grid%nbn
    ns = size(grid%blk)
    nb = size(grid%owner)
    nr = grid%nranks
    allocate( w0(1-NG:n+NG, 1-NG:n+NG, ns), w1(1-NG:n+NG, 1-NG:n+NG, ns) )
    w0 = 0.0_R8
    w1 = 0.0_R8
    w0(1:n,1:n,:) = psi_prev
    w1(1:n,1:n,:) = psi
    call Morph_LS_Halo_Fill ( grid, exch, w0, status )
    if ( .not. status%ok() ) return
    call Morph_LS_Halo_Fill ( grid, exch, w1, status )
    if ( .not. status%ok() ) return
    ! the first node of every active block in both fields: the corner c of a block's north-east cell
    allocate( counts(0:nr-1) )
    do pr = 0, nr-1
      counts(pr) = 3*count( grid%owner == pr .and. grid%active )
    enddo
    allocate( mine(3*ns), cg(sum(counts)) )
    do s = 1, ns
      mine(3*s-2) = real(grid%blk(s), R8)
      mine(3*s-1) = psi_prev(1,1,s)
      mine(3*s)   = psi(1,1,s)
    enddo
    call exch%allgather ( mine, cg, counts, status )
    if ( .not. status%ok() ) return
    allocate( c0(nb), c1(nb) )
    c0 = 0.0_R8
    c1 = 0.0_R8
    do k = 1, size(cg)/3
      b = nint(cg(3*k-2), I4)
      c0(b) = cg(3*k-1)
      c1(b) = cg(3*k)
    enddo

    allocate( pvol(ns), pback(ns) )
    call all_terms ( grid, w0, w1, c0, c1, axisym, mine, pvol, pback )
    ! the changed nodes of every rank: how many numbers each has, then, where any has one, the numbers
    allocate( nrec(nr) )
    call exch%allgather ( [ real(size(mine), R8) ], nrec, [ (1, pr = 1, nr) ], status )
    if ( .not. status%ok() ) return
    ktouch = 0
    kgone  = 0
    allocate( gch(0), goff(1), gnode(2,0) )            ! no group where no node changed (sum_groups, called below where
    goff = 0                                           ! any did, gives them anew): every bound set on every path
    if ( sum(nrec) > 0.0_R8 ) then
      do pr = 0, nr-1
        counts(pr) = nint(nrec(pr+1), I4)
      enddo
      allocate( rec(sum(counts)) )
      call exch%allgather ( mine, rec, counts, status )
      if ( .not. status%ok() ) return
      call sum_groups ( rec, n, grid%nblk, ktouch, kgone, gch, goff, gnode )
    endif
    act = pack( [ (b, b = 1, nb) ], grid%active )
    call exch%ordered_sum ( size(act), grid%owner(act), pvol, tvol, status )
    if ( .not. status%ok() ) return
    call exch%ordered_sum ( size(act), grid%owner(act), pback, tback, status )
    if ( .not. status%ok() ) return
    ntouch = ktouch
    ngone  = kgone
    dvol   = tvol
    nback  = nint(tback, I4)
    if ( present(groups) ) then
      groups%n    = size(gch)
      groups%ch   = gch
      groups%off  = goff
      groups%node = gnode
    endif
  end subroutine Morph_LS_Checks_Fluid


  !> No group: n = 0, the arrays allocated empty.
  pure subroutine no_groups ( groups )
    type(morph_ls_groups_t), intent(out) :: groups
    allocate( groups%ch(0), groups%off(1), groups%node(2,0) )
    groups%off(1) = 0
  end subroutine no_groups


  !> True where psi_prev has an infinite value, or a slot with a NaN and a
  !> value that is not.
  pure logical function bad_prev ( p ) result ( bad )
    real(R8), intent(in) :: p(:,:,:)
    integer(I4) :: s, nnan
    bad = .false.
    do s = 1, size(p,3)
      nnan = count( p(:,:,s) /= p(:,:,s) )
      if ( any( p(:,:,s) == p(:,:,s) .and. .not. abs(p(:,:,s)) <= huge(1.0_R8) ) ) bad = .true.
      if ( nnan > 0 .and. nnan < size(p,1)*size(p,2) ) bad = .true.
    enddo
  end function bad_prev


  !> block_terms of every slot: rec the changed nodes of this rank's blocks,
  !> one block after the other.
  subroutine all_terms ( grid, w0, w1, c0, c1, axisym, rec, pvol, pback )
    type(morph_ls_grid_t), intent(in)  :: grid
    real(R8),              intent(in)  :: w0(1-NG:, 1-NG:, :), w1(1-NG:, 1-NG:, :)
    real(R8),              intent(in)  :: c0(:), c1(:)
    logical,               intent(in)  :: axisym
    real(R8), allocatable, intent(out) :: rec(:)
    real(R8),              intent(out) :: pvol(:), pback(:)
    type(changes_t), allocatable :: chg(:)
    integer(I4) :: s, k

    allocate( chg(size(grid%blk)) )
    !$omp parallel do private(s)
    do s = 1, size(chg)
      call block_terms ( grid, s, w0, w1, c0, c1, axisym, chg(s)%r, pvol(s), pback(s) )
    enddo
    !$omp end parallel do
    k = 0
    do s = 1, size(chg)
      k = k + size(chg(s)%r)
    enddo
    allocate( rec(k) )
    k = 0
    do s = 1, size(chg)
      rec(k+1:k+size(chg(s)%r)) = chg(s)%r
      k = k + size(chg(s)%r)
    enddo
  end subroutine all_terms


  !> The partials of slot s (module header): rec the nodes whose sign changed
  !> with the change of chi given to them, three numbers each (sum_groups);
  !> pvol the change of the volume, pback the nodes back to solid; w0, w1 the
  !> two fields with their ghosts, c0, c1 the first node of every active
  !> block.
  subroutine block_terms ( grid, s, w0, w1, c0, c1, axisym, rec, pvol, pback )
    type(morph_ls_grid_t), intent(in)  :: grid
    integer(I4),           intent(in)  :: s
    real(R8),              intent(in)  :: w0(1-NG:, 1-NG:, :), w1(1-NG:, 1-NG:, :)
    real(R8),              intent(in)  :: c0(:), c1(:)
    logical,               intent(in)  :: axisym
    real(R8), allocatable, intent(out) :: rec(:)
    real(R8),              intent(out) :: pvol, pback
    real(R8)    :: f0(4), f1(4), h, ra
    logical     :: east, north, nest, have(4)
    logical     :: turn(grid%nbn+1, grid%nbn+1)       ! the nodes with a record: the block's, the column east, the row north
    integer(I4) :: give(grid%nbn+1, grid%nbn+1), alone(grid%nbn*grid%nbn), acell(grid%nbn*grid%nbn)
    integer(I4) :: n, b, ib, jb, j0, li, lj, j, ne, kback, d, k, nal, m
    integer(I4), parameter :: CI(4) = [ 0, 1, 1, 0 ], CJ(4) = [ 0, 0, 1, 1 ]      ! the corners a, b, c, d

    n  = grid%nbn
    h  = grid%h
    b  = grid%blk(s)
    ib = mod(b-1, grid%nblk(1)) + 1
    jb = (b-1)/grid%nblk(1) + 1
    j0 = (jb-1)*n
    east  = grid%nbr(2,s) /= 0                ! 0 at the edge of the grid and of the band
    north = grid%nbr(4,s) /= 0
    nest  = .false.
    ne    = 0
    if ( ib < grid%nblk(1) .and. jb < grid%nblk(2) ) then
      ne   = b + 1 + grid%nblk(1)
      nest = grid%active(ne)
    endif
    turn  = .false.
    give  = 0
    nal   = 0
    kback = 0
    pvol  = 0.0_R8
    do lj = 1, n
      j = j0 + lj
      do li = 1, n
        ! the node
        if ( fin2(w0(li,lj,s), w1(li,lj,s)) ) then
          d = ind(w1(li,lj,s) > 0.0_R8) - ind(w0(li,lj,s) > 0.0_R8)
          if ( d /= 0 ) turn(li,lj) = .true.          ! with a record even where its terms sum to 0: it joins its neighbours
          give(li,lj) = give(li,lj) + d
          if ( d < 0 ) kback = kback + 1
        endif
        ! the east edge
        if ( li < n .or. east ) then
          if ( fin2(w0(li,lj,s), w1(li,lj,s)) .and. fin2(w0(li+1,lj,s), w1(li+1,lj,s)) ) then
            d = ind(w0(li,lj,s) > 0.0_R8 .and. w0(li+1,lj,s) > 0.0_R8) &
              - ind(w1(li,lj,s) > 0.0_R8 .and. w1(li+1,lj,s) > 0.0_R8)
            k = 1
            if ( turned(w0(li,lj,s), w1(li,lj,s)) ) k = 0
            give(li+k,lj) = give(li+k,lj) + d
          endif
        endif
        ! the north edge
        if ( lj < n .or. north ) then
          if ( fin2(w0(li,lj,s), w1(li,lj,s)) .and. fin2(w0(li,lj+1,s), w1(li,lj+1,s)) ) then
            d = ind(w0(li,lj,s) > 0.0_R8 .and. w0(li,lj+1,s) > 0.0_R8) &
              - ind(w1(li,lj,s) > 0.0_R8 .and. w1(li,lj+1,s) > 0.0_R8)
            k = 1
            if ( turned(w0(li,lj,s), w1(li,lj,s)) ) k = 0
            give(li,lj+k) = give(li,lj+k) + d
          endif
        endif
        ! the cell (none beyond the last node of the grid: east or north is then false)
        f0(1) = w0(li,lj,s)
        f1(1) = w1(li,lj,s)
        have(1) = .true.
        f0(2) = w0(li+1,lj,s)
        f1(2) = w1(li+1,lj,s)
        have(2) = li < n .or. east
        f0(4) = w0(li,lj+1,s)
        f1(4) = w1(li,lj+1,s)
        have(4) = lj < n .or. north
        if ( li < n .and. lj < n ) then
          f0(3) = w0(li+1,lj+1,s)
          f1(3) = w1(li+1,lj+1,s)
          have(3) = .true.
        else if ( li == n .and. lj == n ) then
          have(3) = nest
          f0(3) = 0.0_R8
          f1(3) = 0.0_R8
          if ( nest ) then
            f0(3) = c0(ne)
            f1(3) = c1(ne)
          endif
        else if ( li == n ) then
          f0(3) = w0(li+1,lj+1,s)
          f1(3) = w1(li+1,lj+1,s)
          have(3) = east
        else
          f0(3) = w0(li+1,lj+1,s)
          f1(3) = w1(li+1,lj+1,s)
          have(3) = north
        endif
        if ( .not. all(have) ) cycle
        if ( .not. ( all( abs(f0) <= huge(1.0_R8) ) .and. all( abs(f1) <= huge(1.0_R8) ) ) ) cycle
        d = cell_term(f1) - cell_term(f0)
        if ( d /= 0 ) then
          do k = 1, 4
            if ( turned(f0(k), f1(k)) ) exit
          enddo
          if ( k <= 4 ) then
            give(li+CI(k),lj+CJ(k)) = give(li+CI(k),lj+CJ(k)) + d
          else
            nal = nal + 1
            alone(nal) = d
            acell(nal) = li + (lj - 1)*n
          endif
        endif
        ra   = grid%x0(2) + real(j-1, R8)*h
        pvol = pvol + ( cell_volume(f1, h, ra, axisym) - cell_volume(f0, h, ra, axisym) )
      enddo
    enddo
    pback = real(kback, R8)
    ! a node of the column east or of the row north has its own record in its block: here only what this block gave it
    turn(n+1,:) = give(n+1,:) /= 0
    turn(:,n+1) = give(:,n+1) /= 0
    allocate( rec(3*(count(turn) + nal)) )
    m = 0
    do lj = 1, n+1
      do li = 1, n+1
        if ( .not. turn(li,lj) ) cycle
        rec(m+1) = real(b + (li-1)/n + ((lj-1)/n)*grid%nblk(1), R8)
        rec(m+2) = real(modulo(li-1, n) + 1 + modulo(lj-1, n)*n, R8)
        rec(m+3) = real(give(li,lj), R8)
        m = m + 3
      enddo
    enddo
    do k = 1, nal
      rec(m+1) = real(b, R8)
      rec(m+2) = real(-acell(k), R8)                   ! a saddle alone: minus its cell, the node of its corner a
      rec(m+3) = real(alone(k), R8)
      m = m + 3
    enddo
  end subroutine block_terms


  !> ntouch and ngone (module header) from the changed nodes of every rank,
  !> three numbers each: the block; the node in it, li + (lj - 1) nbn, or
  !> -(li + (lj - 1) nbn) for a saddle whose centre alone changed side, its
  !> corner a; the change given to it. A node comes again where a block
  !> beside its own gave it an edge or a cell. gch, goff and gnode: the
  !> groups whose change is not 0 (morph_ls_groups_t), saddles alone first.
  pure subroutine sum_groups ( rec, nbn, nblk, ntouch, ngone, gch, goff, gnode )
    real(R8),    intent(in)  :: rec(:)
    integer(I4), intent(in)  :: nbn, nblk(2)
    integer(I4), intent(out) :: ntouch, ngone
    integer(I4), allocatable, intent(out) :: gch(:), goff(:), gnode(:,:)
    integer(I4), allocatable :: tab(:), num(:,:), chg(:), blk(:), loc(:), todo(:), tch(:), tnn(:), tnode(:,:)
    logical,     allocatable :: seen(:)
    integer(I4) :: nrec, nk, m, k, b, l, q, r, top, d, di, dj, ii, jj, ib, jb, ngp, nt, gs

    ntouch = 0
    ngone  = 0
    nrec   = size(rec)/3
    allocate( tab(nblk(1)*nblk(2)), tch(nrec), tnn(nrec), tnode(2,nrec) )
    tab = 0
    nk  = 0
    ngp = 0
    nt  = 0
    do k = 1, nrec                              ! the blocks with a changed node
      b = nint(rec(3*k-2), I4)
      if ( tab(b) > 0 .or. nint(rec(3*k-1), I4) < 0 ) cycle
      nk = nk + 1
      tab(b) = nk
    enddo
    allocate( num(nbn*nbn, nk), chg(nrec), blk(nrec), loc(nrec), todo(nrec), seen(nrec) )
    num = 0
    m   = 0
    do k = 1, nrec                              ! the changed nodes, each once, with the sum of its changes
      b = nint(rec(3*k-2), I4)
      l = nint(rec(3*k-1), I4)
      d = nint(rec(3*k), I4)
      if ( l < 0 ) then                         ! a saddle alone: a group by itself, at its corner a
        ntouch = ntouch + max(-d, 0)
        ngone  = ngone + max(d, 0)
        ngp = ngp + 1
        nt = nt + 1
        tch(ngp) = d
        tnn(ngp) = 1
        tnode(1,nt) = modulo(b-1, nblk(1))*nbn + modulo(-l-1, nbn)
        tnode(2,nt) = ((b-1)/nblk(1))*nbn + (-l-1)/nbn
        cycle
      endif
      if ( num(l,tab(b)) == 0 ) then
        m = m + 1
        num(l,tab(b)) = m
        blk(m) = b
        loc(m) = l
        chg(m) = 0
      endif
      q = num(l,tab(b))
      chg(q) = chg(q) + d
    enddo
    seen = .false.
    do k = 1, m                                 ! the groups, each from its first node
      if ( seen(k) ) cycle
      seen(k) = .true.
      todo(1) = k
      top = 1
      d   = 0
      gs  = nt
      do while ( top > 0 )
        q   = todo(top)
        top = top - 1
        d   = d + chg(q)
        nt  = nt + 1
        tnode(1,nt) = modulo(blk(q)-1, nblk(1))*nbn + modulo(loc(q)-1, nbn)
        tnode(2,nt) = ((blk(q)-1)/nblk(1))*nbn + (loc(q)-1)/nbn
        do dj = -1, 1
          do di = -1, 1
            ! the node of the whole grid, from 0; its block and its place in it
            ii = tnode(1,nt) + di
            jj = tnode(2,nt) + dj
            if ( ii < 0 .or. ii >= nblk(1)*nbn .or. jj < 0 .or. jj >= nblk(2)*nbn ) cycle
            ib = ii/nbn
            jb = jj/nbn
            b  = ib + jb*nblk(1) + 1
            if ( tab(b) == 0 ) cycle
            r = num( ii - ib*nbn + (jj - jb*nbn)*nbn + 1, tab(b) )
            if ( r == 0 ) cycle
            if ( seen(r) ) cycle
            seen(r) = .true.
            top = top + 1
            todo(top) = r
          enddo
        enddo
      enddo
      ntouch = ntouch + max(-d, 0)
      ngone  = ngone + max(d, 0)
      if ( d /= 0 ) then
        ngp = ngp + 1
        tch(ngp) = d
        tnn(ngp) = nt - gs
      else
        nt = gs                                 ! a group whose change is 0 is not given
      endif
    enddo
    allocate( gch(ngp), goff(ngp+1), gnode(2,nt) )
    gch     = tch(1:ngp)
    goff(1) = 0
    do k = 1, ngp
      goff(k+1) = goff(k) + tnn(k)
    enddo
    gnode = tnode(:,1:nt)
  end subroutine sum_groups


  !> True where a node finite in both fields changed sign.
  pure logical function turned ( a, b ) result ( t )
    real(R8), intent(in) :: a, b
    t = ( a > 0.0_R8 ) .neqv. ( b > 0.0_R8 )
  end function turned


  pure logical function fin2 ( a, b ) result ( ok )
    real(R8), intent(in) :: a, b
    ok = abs(a) <= huge(1.0_R8) .and. abs(b) <= huge(1.0_R8)
  end function fin2


  pure integer(I4) function ind ( t ) result ( k )
    logical, intent(in) :: t
    k = 0
    if ( t ) k = 1
  end function ind


  !> The cell's terms of chi: +1 with four fluid corners, -1 for a joined
  !> saddle, else 0; f the corners a, b, c, d.
  pure integer(I4) function cell_term ( f ) result ( t )
    real(R8), intent(in) :: f(4)
    logical :: p(4)
    p = f > 0.0_R8
    t = 0
    if ( all(p) ) then
      t = 1
    else if ( ( p(1) .eqv. p(3) ) .and. ( p(2) .eqv. p(4) ) ) then      ! a saddle (four solid: centre <= 0)
      if ( (((f(1) + f(2)) + f(3)) + f(4)) / 4.0_R8 > 0.0_R8 ) t = -1
    endif
  end function cell_term


  !> The volume of the fluid of a cell (module header); f the corners a, b,
  !> c, d, h the spacing, ra the radius of a.
  pure real(R8) function cell_volume ( f, h, ra, axisym ) result ( v )
    real(R8), intent(in) :: f(4), h, ra
    logical,  intent(in) :: axisym
    real(R8) :: px(8), py(8), t(0:3), sm, mm, area, mom
    logical  :: p(4), cross(0:3)
    integer(I4) :: np

    v = 0.0_R8
    p = f > 0.0_R8
    if ( .not. any(p) ) return
    cross(0) = p(1) .neqv. p(2)
    cross(1) = p(2) .neqv. p(3)
    cross(2) = p(3) .neqv. p(4)
    cross(3) = p(4) .neqv. p(1)
    t = 0.0_R8
    if ( cross(0) ) t(0) = Morph_LS_Edge_Cross(f(1), f(2), 0.0_R8, h, h)     ! a -> b, along x from a
    if ( cross(1) ) t(1) = Morph_LS_Edge_Cross(f(2), f(3), 0.0_R8, h, h)     ! b -> c, along y from b
    if ( cross(2) ) t(2) = Morph_LS_Edge_Cross(f(4), f(3), 0.0_R8, h, h)     ! d -> c, along x from d
    if ( cross(3) ) t(3) = Morph_LS_Edge_Cross(f(1), f(4), 0.0_R8, h, h)     ! a -> d, along y from a
    sm = 0.0_R8
    mm = 0.0_R8
    if ( ( p(1) .eqv. p(3) ) .and. ( p(2) .eqv. p(4) ) &                ! four fluid: centre > 0
         .and. .not. ( (((f(1) + f(2)) + f(3)) + f(4)) / 4.0_R8 > 0.0_R8 ) ) then
      if ( p(1) ) then              ! the triangles of a and of c
        px(1:3) = [ 0.0_R8, t(0), 0.0_R8 ]
        py(1:3) = [ 0.0_R8, 0.0_R8, t(3) ]
        call shoelace ( 3, px, py, sm, mm )
        px(1:3) = [ h, t(2), h ]
        py(1:3) = [ h, h, t(1) ]
        call shoelace ( 3, px, py, sm, mm )
      else                          ! the triangles of b and of d
        px(1:3) = [ h, h, t(0) ]
        py(1:3) = [ 0.0_R8, t(1), 0.0_R8 ]
        call shoelace ( 3, px, py, sm, mm )
        px(1:3) = [ 0.0_R8, 0.0_R8, t(2) ]
        py(1:3) = [ h, t(3), h ]
        call shoelace ( 3, px, py, sm, mm )
      endif
    else                            ! one polygon, counter-clockwise from a
      np = 0
      if ( p(1) ) then
        np = np + 1
        px(np) = 0.0_R8
        py(np) = 0.0_R8
      endif
      if ( cross(0) ) then
        np = np + 1
        px(np) = t(0)
        py(np) = 0.0_R8
      endif
      if ( p(2) ) then
        np = np + 1
        px(np) = h
        py(np) = 0.0_R8
      endif
      if ( cross(1) ) then
        np = np + 1
        px(np) = h
        py(np) = t(1)
      endif
      if ( p(3) ) then
        np = np + 1
        px(np) = h
        py(np) = h
      endif
      if ( cross(2) ) then
        np = np + 1
        px(np) = t(2)
        py(np) = h
      endif
      if ( p(4) ) then
        np = np + 1
        px(np) = 0.0_R8
        py(np) = h
      endif
      if ( cross(3) ) then
        np = np + 1
        px(np) = 0.0_R8
        py(np) = t(3)
      endif
      call shoelace ( np, px, py, sm, mm )
    endif
    area = sm / 2.0_R8
    mom  = mm / 6.0_R8
    if ( axisym ) then
      v = TWOPI*((ra*area) + mom)
    else
      v = area
    endif
  end function cell_volume


  !> Adds the shoelace sums of the polygon (px(k), py(k)), k = 1 .. np, to sm
  !> and mm (module header).
  pure subroutine shoelace ( np, px, py, sm, mm )
    integer(I4), intent(in)    :: np
    real(R8),    intent(in)    :: px(:), py(:)
    real(R8),    intent(inout) :: sm, mm
    integer(I4) :: k, kn
    real(R8)    :: cr
    do k = 1, np
      kn = k + 1
      if ( kn > np ) kn = 1
      cr = px(k)*py(kn) - px(kn)*py(k)
      sm = sm + cr
      mm = mm + cr*(py(k) + py(kn))
    enddo
  end subroutine shoelace


  !> The volume the burning wall faces swept in a sub-step (module header):
  !> the nodes at its start x_prev(2, nn) and end x(2, nn), the chains
  !> first(nch + 1) and closed(nch) as Morph_LS_Nodes_Init takes them, per
  !> side burning and disp, the displacement of the face in the sub-step;
  !> axisym the meridian plane (the second coordinate the radius). Refused,
  !> swept 0: x_prev and x not (2, nn) both, first not nch + 1 values, burning
  !> or disp not one per side (MORPH_ERR_SHAPE); no chain, chains that do not
  !> cover 1..nn in order, an open chain of fewer than 2 nodes or a closed one
  !> of fewer than 3, a place not finite, a displacement negative or not
  !> finite, a radius below 0 in the meridian plane (MORPH_ERR_INPUT).
  subroutine Morph_LS_Checks_Swept ( x_prev, x, first, closed, burning, disp, axisym, swept, status )
    real(R8),             intent(in)  :: x_prev(:,:), x(:,:)
    integer(I4),          intent(in)  :: first(:)
    logical,              intent(in)  :: closed(:), burning(:)
    real(R8),             intent(in)  :: disp(:)
    logical,              intent(in)  :: axisym
    real(R8),             intent(out) :: swept
    type(morph_status_t), intent(out) :: status
    integer(I4) :: nn, nch, nside, c, k, kb, sd
    real(R8)    :: ap, a, sw
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    swept = 0.0_R8
    nn  = size(x,2)
    nch = size(closed)
    if ( size(x,1) /= 2 .or. size(x_prev,1) /= 2 .or. size(x_prev,2) /= nn .or. size(first) /= nch + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'swept volume: places ', size(x_prev,1), ' x ', size(x_prev,2), &
            ' and ', size(x,1), ' x ', nn, ', ', size(first), ' chain starts for ', nch, ' chains'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( nch < 1 ) then
      call status%fail ( MORPH_ERR_INPUT, 'swept volume: no chain' )
      return
    endif
    if ( first(1) /= 1 .or. first(nch+1) /= nn + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'swept volume: the chains start at ', first(1), ' and end before ', &
            first(nch+1), ', not 1 and ', nn + 1, ''
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    nside = 0
    do c = 1, nch
      k = first(c+1) - first(c)
      if ( k < 2 .or. ( closed(c) .and. k < 3 ) ) then
        write(msg,'(A,I0,A,I0,A)') 'swept volume: chain ', c, ' has ', max(k, 0), ' nodes'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
      nside = nside + k - 1
      if ( closed(c) ) nside = nside + 1
    enddo
    if ( size(burning) /= nside .or. size(disp) /= nside ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'swept volume: ', size(burning), ' burning flags and ', size(disp), &
            ' displacements for ', nside, ' sides'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( .not. ( all( abs(x) <= huge(1.0_R8) ) .and. all( abs(x_prev) <= huge(1.0_R8) ) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'swept volume: a place that is not finite' )
      return
    endif
    if ( .not. all( disp >= 0.0_R8 .and. disp <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'swept volume: a displacement negative or not finite' )
      return
    endif
    if ( axisym .and. ( any( x(2,:) < 0.0_R8 ) .or. any( x_prev(2,:) < 0.0_R8 ) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'swept volume: in the meridian plane a node below the axis (r < 0)' )
      return
    endif

    sw = 0.0_R8
    sd = 0
    do c = 1, nch
      do k = first(c), first(c+1) - 1
        if ( k < first(c+1) - 1 ) then
          kb = k + 1
        else if ( closed(c) ) then
          kb = first(c)
        else
          exit
        endif
        sd = sd + 1
        if ( .not. burning(sd) ) cycle
        ap = side_area ( x_prev, k, kb, axisym )
        a  = side_area ( x, k, kb, axisym )
        sw = sw + disp(sd)*((ap + a)/2.0_R8)
      enddo
    enddo
    swept = sw
  end subroutine Morph_LS_Checks_Swept


  !> The length of the side k -> kb, times 2 pi rbar in the meridian plane.
  pure real(R8) function side_area ( x, k, kb, axisym ) result ( a )
    real(R8),    intent(in) :: x(:,:)
    integer(I4), intent(in) :: k, kb
    logical,     intent(in) :: axisym
    real(R8) :: dx, dy, l
    dx = x(1,kb) - x(1,k)
    dy = x(2,kb) - x(2,k)
    l  = sqrt(dx*dx + dy*dy)
    if ( axisym ) then
      a = TWOPI*(((x(2,k) + x(2,kb))/2.0_R8)*l)
    else
      a = l
    endif
  end function side_area


  !> The spans next to the held anchors at the end of a sub-step (module
  !> header): x (2, nn) the wall nodes' places, x_ref (2, nn) their places
  !> at the start or at the last remeshing, first (nch + 1) and closed (nch)
  !> the chains as Morph_LS_Nodes_Init takes them, anchor and hold (nn) the
  !> anchors and the held nodes as Morph_LS_Nodes_Step takes them, stroke the
  !> accumulated stroke. Appended to events. Refused, events untouched: x or
  !> x_ref not (2, nn) both, first not nch + 1 values, anchor or hold not
  !> one per node (MORPH_ERR_SHAPE); no chain, chains that do not cover
  !> 1..nn in order, an open chain of fewer than 2 nodes or a closed one of
  !> fewer than 3, an anchor or hold at an open chain's end, a place not
  !> finite, a stroke not finite (MORPH_ERR_INPUT).
  subroutine Morph_LS_Checks_Spans ( x, x_ref, first, closed, anchor, hold, stroke, events, status )
    real(R8),                 intent(in)    :: x(:,:), x_ref(:,:)
    integer(I4),              intent(in)    :: first(:)
    logical,                  intent(in)    :: closed(:), anchor(:), hold(:)
    real(R8),                 intent(in)    :: stroke
    type(morph_event_list_t), intent(inout) :: events
    type(morph_status_t),     intent(out)   :: status
    integer(I4) :: nn, nch, c, m, p, pa, pb, last, j0, j1, k, sd0, ncol, face
    real(R8)    :: l, lr
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    nn  = size(x,2)
    nch = size(closed)
    if ( size(x,1) /= 2 .or. size(x_ref,1) /= 2 .or. size(x_ref,2) /= nn .or. size(first) /= nch + 1 &
         .or. size(anchor) /= nn .or. size(hold) /= nn ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'block-edge spans: places ', size(x,1), ' x ', nn, &
            ' and ', size(x_ref,1), ' x ', size(x_ref,2), ' at the reference, ', size(first), ' chain starts for ', &
            nch, ' chains, ', size(anchor), ' anchor and ', size(hold), ' hold flags'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( nch < 1 ) then
      call status%fail ( MORPH_ERR_INPUT, 'block-edge spans: no chain' )
      return
    endif
    if ( first(1) /= 1 .or. first(nch+1) /= nn + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'block-edge spans: the chains start at ', first(1), ' and end before ', &
            first(nch+1), ', not 1 and ', nn + 1, ''
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    do c = 1, nch
      m = first(c+1) - first(c)
      if ( m < 2 .or. ( closed(c) .and. m < 3 ) ) then
        write(msg,'(A,I0,A,I0,A)') 'block-edge spans: chain ', c, ' has ', max(m, 0), ' nodes'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    do c = 1, nch
      if ( .not. closed(c) ) then
        if ( anchor(first(c)) .or. anchor(first(c+1)-1) ) then
          write(msg,'(A,I0,A)') 'block-edge spans: an anchor at an open end of chain ', c, ''
          call status%fail ( MORPH_ERR_INPUT, msg )
          return
        endif
        if ( hold(first(c)) .or. hold(first(c+1)-1) ) then
          write(msg,'(A,I0,A)') 'block-edge spans: hold at an open end of chain ', c, ''
          call status%fail ( MORPH_ERR_INPUT, msg )
          return
        endif
      endif
    enddo
    if ( .not. ( all( abs(x) <= huge(1.0_R8) ) .and. all( abs(x_ref) <= huge(1.0_R8) ) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'block-edge spans: a place that is not finite' )
      return
    endif
    if ( .not. abs(stroke) <= huge(1.0_R8) ) then
      call status%fail ( MORPH_ERR_INPUT, 'block-edge spans: the stroke is not finite' )
      return
    endif

    ncol = 0
    face = 0
    sd0  = 0
    do c = 1, nch
      m = first(c+1) - first(c)
      if ( closed(c) ) then
        pa = -1
        do p = 0, m - 1
          if ( anchor(first(c) + p) ) then
            pa = p
            exit
          endif
        enddo
        if ( pa < 0 ) then                     ! a closed chain without anchors: no span
          sd0 = sd0 + m
          cycle
        endif
        last = pa + m
      else
        pa   = 0
        last = m - 1
      endif
      do while ( pa < last )
        pb = pa + 1
        do while ( pb < last )
          if ( anchor(first(c) + modulo(pb, m)) ) exit
          pb = pb + 1
        enddo
        j0 = first(c) + modulo(pa, m)
        j1 = first(c) + modulo(pb, m)
        if ( hold(j0) .or. hold(j1) ) then
          l  = 0.0_R8
          lr = 0.0_R8
          do k = pa, pb - 1
            l  = l  + side_area ( x,     first(c) + modulo(k, m), first(c) + modulo(k+1, m), .false. )
            lr = lr + side_area ( x_ref, first(c) + modulo(k, m), first(c) + modulo(k+1, m), .false. )
          enddo
          if ( l < 0.25_R8*lr ) then
            ncol = ncol + 1
            if ( ncol == 1 ) face = sd0 + modulo(pa, m) + 1
          endif
        endif
        pa = pb
      enddo
      sd0 = sd0 + m - 1
      if ( closed(c) ) sd0 = sd0 + 1
    enddo
    if ( ncol > 0 ) then
      write(msg,'(A,I0,A)') 'block edge: ', ncol, ' span(s) next to a held anchor below a quarter of the reference length'
      call events%add ( MORPH_EV_SPAN_BLOCKEDGE, msg, face = face, count = ncol, stroke = stroke )
    endif
  end subroutine Morph_LS_Checks_Spans


  !> The faces that became inert in a sub-step (module header): inert_prev
  !> and inert (nn) the wall nodes' flags at its start and at its end, first
  !> (nch + 1) and closed (nch) the chains as Morph_LS_Nodes_Init takes them,
  !> stroke the accumulated stroke. Appended to events. Refused, events
  !> untouched: the two flags not of one size, first not nch + 1 values
  !> (MORPH_ERR_SHAPE); no chain, chains that do not cover 1..nn in order, an
  !> open chain of fewer than 2 nodes or a closed one of fewer than 3, a
  !> stroke not finite (MORPH_ERR_INPUT).
  subroutine Morph_LS_Checks_Inert ( inert_prev, inert, first, closed, stroke, events, status )
    logical,                  intent(in)    :: inert_prev(:), inert(:)
    integer(I4),              intent(in)    :: first(:)
    logical,                  intent(in)    :: closed(:)
    real(R8),                 intent(in)    :: stroke
    type(morph_event_list_t), intent(inout) :: events
    type(morph_status_t),     intent(out)   :: status
    integer(I4) :: nn, nch, c, nk, k, kn, sd, nnew, face
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    nn  = size(inert)
    nch = size(closed)
    if ( size(inert_prev) /= nn .or. size(first) /= nch + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'inert faces: ', size(inert_prev), ' flags at the start and ', nn, &
            ' at the end, ', size(first), ' chain starts for ', nch, ' chains'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( nch < 1 ) then
      call status%fail ( MORPH_ERR_INPUT, 'inert faces: no chain' )
      return
    endif
    if ( first(1) /= 1 .or. first(nch+1) /= nn + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'inert faces: the chains start at ', first(1), ' and end before ', &
            first(nch+1), ', not 1 and ', nn + 1, ''
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    do c = 1, nch
      nk = first(c+1) - first(c)
      if ( nk < 2 .or. ( closed(c) .and. nk < 3 ) ) then
        write(msg,'(A,I0,A,I0,A)') 'inert faces: chain ', c, ' has ', max(nk, 0), ' nodes'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    if ( .not. abs(stroke) <= huge(1.0_R8) ) then
      call status%fail ( MORPH_ERR_INPUT, 'inert faces: the stroke is not finite' )
      return
    endif

    nnew = 0
    face = 0
    sd   = 0
    do c = 1, nch
      do k = first(c), first(c+1) - 1
        if ( k < first(c+1) - 1 ) then
          kn = k + 1
        else if ( closed(c) ) then
          kn = first(c)
        else
          exit
        endif
        sd = sd + 1
        if ( .not. ( inert(k) .and. inert(kn) ) ) cycle         ! a side is inert where both its nodes are
        if ( inert_prev(k) .and. inert_prev(kn) ) cycle         ! and was not at the start
        nnew = nnew + 1
        if ( nnew == 1 ) face = sd
      enddo
    enddo
    if ( nnew > 0 ) then
      write(msg,'(A,I0,A)') 'faces turned inert: ', nnew, ' side(s) of the wall with both nodes on a bare inert body'
      call events%add ( MORPH_EV_FACE_INERT, msg, face = face, count = nnew, stroke = stroke )
    endif
  end subroutine Morph_LS_Checks_Inert


  !> The pairs of runs of the wall of the start (module header, THE FINS
  !> THAT VANISH AT ONCE): x (2, nn) the wall nodes' places, first (nch + 1)
  !> and closed (nch) the chains as Morph_LS_Nodes_Init takes them, plane_p
  !> and plane_n (2, npl) the planes' points and normals, plane_mirror (npl)
  !> true at a symmetry plane, h the grid's spacing. Out: for pair p,
  !> pa(:,p) the first side of its run A and its number of sides (the sides
  !> numbered as the swept volume's), pb(:,p) those of B (0 for a plane),
  !> gap(p) and half(p). Refused, the outputs of no pair: x not (2, nn),
  !> first not nch + 1 values, plane_p and plane_n not (2, npl) both,
  !> plane_mirror not one per plane (MORPH_ERR_SHAPE); no chain, chains that
  !> do not cover 1..nn in order, an open chain of fewer than 2 nodes or a
  !> closed one of fewer than 3, a place, a plane's point or normal not
  !> finite, h not finite and positive (MORPH_ERR_INPUT).
  subroutine Morph_LS_Checks_Fin_Pairs ( x, first, closed, plane_p, plane_n, plane_mirror, h, pa, pb, gap, half, status )
    real(R8),                 intent(in)  :: x(:,:), plane_p(:,:), plane_n(:,:), h
    integer(I4),              intent(in)  :: first(:)
    logical,                  intent(in)  :: closed(:), plane_mirror(:)
    integer(I4), allocatable, intent(out) :: pa(:,:), pb(:,:)
    real(R8),    allocatable, intent(out) :: gap(:), half(:)
    type(morph_status_t),     intent(out) :: status
    integer(I4), allocatable :: rc(:), rj(:), rm(:), sd0(:), nsc(:), ta(:,:), tb(:,:)
    real(R8),    allocatable :: rl(:), tg(:), th(:)
    integer(I4) :: nn, nch, npl, c, m, j, js, q, mr, j0, j1, nr, r, s, k, np
    real(R8)    :: lj, l1, ax, ay, ex, ey, bx, by, fx, fy, dax, day, dbx, dby, la, lb, amx, amy, bmx, bmy, hf
    real(R8)    :: s1, s2, lo, hi, px, py, t, ux, uy, un, v, g
    character(len=MORPH_MSGLEN) :: msg

    allocate( pa(2,0), pb(2,0), gap(0), half(0) )
    nn  = size(x,2)
    nch = size(closed)
    npl = size(plane_p,2)
    if ( size(x,1) /= 2 .or. size(first) /= nch + 1 .or. size(plane_p,1) /= 2 .or. size(plane_n,1) /= 2 &
         .or. size(plane_n,2) /= npl .or. size(plane_mirror) /= npl ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'fin pairs: places ', size(x,1), ' x ', nn, ', ', &
            size(first), ' chain starts for ', nch, ' chains, plane points ', size(plane_p,1), ' x ', npl, &
            ' and normals ', size(plane_n,1), ' x ', size(plane_n,2), ', ', size(plane_mirror), ' mirror flags'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( nch < 1 ) call status%fail ( MORPH_ERR_INPUT, 'fin pairs: no chain' )   ! nothing below pairs without a chain
    if ( first(1) /= 1 .or. first(nch+1) /= nn + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'fin pairs: the chains start at ', first(1), ' and end before ', &
            first(nch+1), ', not 1 and ', nn + 1, ''
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    allocate( sd0(nch), nsc(nch) )
    s = 0
    do c = 1, nch
      m = first(c+1) - first(c)
      if ( m < 2 .or. ( closed(c) .and. m < 3 ) ) then
        write(msg,'(A,I0,A,I0,A)') 'fin pairs: chain ', c, ' has ', max(m, 0), ' nodes'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
      nsc(c) = m - 1
      if ( closed(c) ) nsc(c) = m
      sd0(c) = s
      s = s + nsc(c)
    enddo
    if ( .not. ( all( abs(x) <= huge(1.0_R8) ) .and. all( abs(plane_p) <= huge(1.0_R8) ) .and. &
                 all( abs(plane_n) <= huge(1.0_R8) ) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'fin pairs: a place, or a plane''s point or normal, that is not finite' )
      return
    endif
    if ( .not. ( h > 0.0_R8 .and. h <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'fin pairs: the spacing h is not finite and positive' )
      return
    endif

    allocate( rc(s), rj(s), rm(s), rl(s) )
    nr = 0
    do c = 1, nch                                          ! the runs
      js = 0
      if ( closed(c) ) then
        do j = 0, nsc(c) - 1
          if ( side_len ( c, j ) > 0.0_R8 .and. ( side_len ( c, modulo(j-1, nsc(c)) ) == 0.0_R8 .or. &
               turn ( c, modulo(j-1, nsc(c)), j ) > FIN_STRAIGHT ) ) then
            js = j
            exit
          endif
        enddo
      endif
      q = 0
      do while ( q < nsc(c) )
        j0 = modulo(js + q, nsc(c))
        l1 = side_len ( c, j0 )
        if ( l1 == 0.0_R8 ) then
          q = q + 1
          cycle
        endif
        mr = 1
        do while ( q + mr < nsc(c) )
          j1 = modulo(js + q + mr, nsc(c))
          lj = side_len ( c, j1 )
          if ( lj == 0.0_R8 ) exit
          if ( turn ( c, j0, j1 ) > FIN_STRAIGHT ) exit
          l1 = l1 + lj
          mr = mr + 1
        enddo
        if ( l1 >= FIN_LMIN*h ) then
          nr = nr + 1
          rc(nr) = c
          rj(nr) = j0
          rm(nr) = mr
          rl(nr) = l1
        endif
        q = q + mr
      enddo
    enddo

    np = 0
    allocate( ta(2,8), tb(2,8), tg(8), th(8) )
    do r = 1, nr                                           ! the pairs, A = run r
      call chord ( r, ax, ay, ex, ey, dax, day, la )
      amx = 0.5_R8*(ax + ex)
      amy = 0.5_R8*(ay + ey)
      do k = r + 1, nr
        if ( rc(k) /= rc(r) ) cycle
        call chord ( k, bx, by, fx, fy, dbx, dby, lb )
        bmx = 0.5_R8*(bx + fx)
        bmy = 0.5_R8*(by + fy)
        hf = 0.5_R8*atan2(abs(dax*dby - day*dbx), -(dax*dbx + day*dby))
        if ( hf > MORPH_LS_FIN_FACE ) cycle
        if ( (bmx - amx)*day - (bmy - amy)*dax <= 0.0_R8 ) cycle
        if ( (amx - bmx)*dby - (amy - bmy)*dbx <= 0.0_R8 ) cycle
        s1 = (bx - ax)*dax + (by - ay)*day
        s2 = (fx - ax)*dax + (fy - ay)*day
        lo = max( 0.0_R8, min( s1, s2 ) )
        hi = min( la, max( s1, s2 ) )
        if ( hi - lo < FIN_LMIN*h ) cycle
        px = ax + (0.5_R8*(lo + hi))*dax
        py = ay + (0.5_R8*(lo + hi))*day
        t  = min( max( (px - bx)*dbx + (py - by)*dby, 0.0_R8 ), lb )
        if ( crossed ( px, py, bx + t*dbx, by + t*dby, r, k ) ) cycle
        g = seg_gap ( ax + lo*dax, ay + lo*day, ax + hi*dax, ay + hi*day, bx, by, fx, fy )
        call keep ( r, k, g, hf )
      enddo
      do k = 1, npl
        if ( .not. plane_mirror(k) ) cycle
        un = sqrt(plane_n(1,k)*plane_n(1,k) + plane_n(2,k)*plane_n(2,k))
        if ( un == 0.0_R8 ) cycle                          ! no direction, as the start reads such a plane
        ux = plane_n(1,k)/un
        uy = plane_n(2,k)/un
        hf = atan2(abs(dax*ux + day*uy), abs(day*ux - dax*uy))
        if ( hf > MORPH_LS_FIN_FACE ) cycle
        v = (amx - plane_p(1,k))*ux + (amy - plane_p(2,k))*uy
        if ( (-v*ux)*day - (-v*uy)*dax <= 0.0_R8 ) cycle
        if ( crossed ( amx, amy, amx - v*ux, amy - v*uy, r, 0 ) ) cycle
        g = min( abs((ax - plane_p(1,k))*ux + (ay - plane_p(2,k))*uy), abs((ex - plane_p(1,k))*ux + (ey - plane_p(2,k))*uy) )
        call keep ( r, 0, g, hf )
      enddo
    enddo
    pa  = ta(:,1:np)
    pb  = tb(:,1:np)
    gap = tg(1:np)
    half = th(1:np)

  contains

    !> Wall node k of chain c's local side j, its start (e = 0) or its end.
    pure integer(I4) function node_of ( c, j, e )
      integer(I4), intent(in) :: c, j, e
      node_of = first(c) + modulo(j + e, first(c+1) - first(c))
    end function node_of

    pure real(R8) function side_len ( c, j )
      integer(I4), intent(in) :: c, j
      real(R8) :: dx, dy
      dx = x(1,node_of(c, j, 1)) - x(1,node_of(c, j, 0))
      dy = x(2,node_of(c, j, 1)) - x(2,node_of(c, j, 0))
      side_len = sqrt(dx*dx + dy*dy)
    end function side_len

    !> The angle between the directions of chain c's sides j0 and j1, both of
    !> nonzero length.
    pure real(R8) function turn ( c, j0, j1 )
      integer(I4), intent(in) :: c, j0, j1
      real(R8) :: ux0, uy0, ux1, uy1
      ux0 = x(1,node_of(c, j0, 1)) - x(1,node_of(c, j0, 0))
      uy0 = x(2,node_of(c, j0, 1)) - x(2,node_of(c, j0, 0))
      ux1 = x(1,node_of(c, j1, 1)) - x(1,node_of(c, j1, 0))
      uy1 = x(2,node_of(c, j1, 1)) - x(2,node_of(c, j1, 0))
      turn = atan2(abs(ux0*uy1 - uy0*ux1), ux0*ux1 + uy0*uy1)
    end function turn

    !> Run r: its first node (px, py), its last (qx, qy), the unit direction
    !> of its chord (dx, dy), its length (the sum of its sides).
    subroutine chord ( r, px, py, qx, qy, dx, dy, ls )
      integer(I4), intent(in)  :: r
      real(R8),    intent(out) :: px, py, qx, qy, dx, dy, ls
      real(R8) :: lc
      px = x(1,node_of(rc(r), rj(r), 0))
      py = x(2,node_of(rc(r), rj(r), 0))
      qx = x(1,node_of(rc(r), rj(r) + rm(r) - 1, 1))
      qy = x(2,node_of(rc(r), rj(r) + rm(r) - 1, 1))
      lc = sqrt((qx - px)*(qx - px) + (qy - py)*(qy - py))
      dx = (qx - px)/lc
      dy = (qy - py)/lc
      ls = rl(r)
    end subroutine chord

    !> True when the segment (px, py)-(qx, qy) crosses a side of a chain but
    !> those of runs r and k (k = 0: none) and the side next to each of
    !> their ends (module header).
    logical function crossed ( px, py, qx, qy, r, k )
      real(R8),    intent(in) :: px, py, qx, qy
      integer(I4), intent(in) :: r, k
      integer(I4) :: cc, jj, ka, kb
      real(R8)    :: den, tt, uu, sx, sy
      crossed = .false.
      do cc = 1, nch
        do jj = 0, nsc(cc) - 1
          if ( next_to ( cc, jj, r ) ) cycle
          if ( k > 0 ) then
            if ( next_to ( cc, jj, k ) ) cycle
          endif
          ka = node_of ( cc, jj, 0 )
          kb = node_of ( cc, jj, 1 )
          sx = x(1,kb) - x(1,ka)
          sy = x(2,kb) - x(2,ka)
          den = (qx - px)*sy - (qy - py)*sx
          if ( den == 0.0_R8 ) cycle
          tt = ((x(1,ka) - px)*sy - (x(2,ka) - py)*sx)/den
          uu = ((x(1,ka) - px)*(qy - py) - (x(2,ka) - py)*(qx - px))/den
          if ( tt > FIN_TOL .and. tt < 1.0_R8 - FIN_TOL .and. uu >= -FIN_TOL .and. uu <= 1.0_R8 + FIN_TOL ) crossed = .true.
        enddo
      enddo
    end function crossed

    !> True when chain cc's side jj is one of run r's or next to one of its
    !> ends.
    pure logical function next_to ( cc, jj, r )
      integer(I4), intent(in) :: cc, jj, r
      next_to = .false.
      if ( cc /= rc(r) ) return
      if ( closed(cc) ) then
        next_to = modulo(jj - (rj(r) - 1), nsc(cc)) <= rm(r) + 1
      else
        next_to = jj >= rj(r) - 1 .and. jj <= rj(r) + rm(r)
      endif
    end function next_to

    !> The least distance between the segments p0-p1 and q0-q1 that do not
    !> cross: the least of each end's distance from the other segment.
    pure real(R8) function seg_gap ( p0x, p0y, p1x, p1y, q0x, q0y, q1x, q1y )
      real(R8), intent(in) :: p0x, p0y, p1x, p1y, q0x, q0y, q1x, q1y
      seg_gap = min( min( to_seg ( p0x, p0y, q0x, q0y, q1x, q1y ), to_seg ( p1x, p1y, q0x, q0y, q1x, q1y ) ), &
                     min( to_seg ( q0x, q0y, p0x, p0y, p1x, p1y ), to_seg ( q1x, q1y, p0x, p0y, p1x, p1y ) ) )
    end function seg_gap

    pure real(R8) function to_seg ( zx, zy, ax_, ay_, bx_, by_ )
      real(R8), intent(in) :: zx, zy, ax_, ay_, bx_, by_
      real(R8) :: ex, ey, ee, tt, fx, fy
      ex = bx_ - ax_
      ey = by_ - ay_
      ee = ex*ex + ey*ey                                   ! > 0: an overlap or a run's chord, >= FIN_LMIN h
      tt = min( max( ((zx - ax_)*ex + (zy - ay_)*ey)/ee, 0.0_R8 ), 1.0_R8 )
      fx = zx - (ax_ + tt*ex)
      fy = zy - (ay_ + tt*ey)
      to_seg = sqrt(fx*fx + fy*fy)
    end function to_seg

    !> Pair (r, k) kept (k = 0: a plane), the arrays doubled when full.
    subroutine keep ( r, k, g, hf )
      integer(I4), intent(in) :: r, k
      real(R8),    intent(in) :: g, hf
      integer(I4), allocatable :: ia(:,:), ib(:,:)
      real(R8),    allocatable :: rg(:), rh(:)
      if ( np == size(tg) ) then
        allocate( ia(2,2*np), ib(2,2*np), rg(2*np), rh(2*np) )
        ia(:,1:np) = ta(:,1:np)
        ib(:,1:np) = tb(:,1:np)
        rg(1:np)   = tg(1:np)
        rh(1:np)   = th(1:np)
        call move_alloc ( ia, ta )
        call move_alloc ( ib, tb )
        call move_alloc ( rg, tg )
        call move_alloc ( rh, th )
      endif
      np = np + 1
      ta(:,np) = [ sd0(rc(r)) + rj(r) + 1, rm(r) ]
      tb(:,np) = 0
      if ( k > 0 ) tb(:,np) = [ sd0(rc(k)) + rj(k) + 1, rm(k) ]
      tg(np) = g
      th(np) = hf
    end subroutine keep

  end subroutine Morph_LS_Checks_Fin_Pairs


  !> The fins at the end of a sub-step (module header): pa, pb, gap and
  !> half the pairs of the start (Morph_LS_Checks_Fin_Pairs), first (nch +
  !> 1) and closed (nch) the chains, disp the accumulated displacement of
  !> each side (the sides numbered as the swept volume's), fin_angle the
  !> largest half-angle of a fin, h the grid's spacing, stroke the
  !> accumulated stroke. Appended to events. Refused, events untouched: pa
  !> and pb not (2, np) both, gap or half not np values, first not nch + 1
  !> values, disp not one per side (MORPH_ERR_SHAPE); no chain, chains that
  !> do not start at node 1, an open chain of fewer than 2 nodes or a closed
  !> one of fewer than 3, a run that is not one of the chains' sides, a gap,
  !> a half-angle or a displacement negative or not finite, fin_angle not
  !> finite or outside [0, MORPH_LS_FIN_FACE], h not finite and positive, a stroke not
  !> finite (MORPH_ERR_INPUT).
  subroutine Morph_LS_Checks_Fins ( pa, pb, gap, half, first, closed, disp, fin_angle, h, stroke, events, status )
    integer(I4),              intent(in)    :: pa(:,:), pb(:,:), first(:)
    real(R8),                 intent(in)    :: gap(:), half(:), disp(:), fin_angle, h, stroke
    logical,                  intent(in)    :: closed(:)
    type(morph_event_list_t), intent(inout) :: events
    type(morph_status_t),     intent(out)   :: status
    integer(I4), allocatable :: sd0(:), nsc(:)
    integer(I4) :: np, nch, c, m, s, p, nfire, face
    real(R8)    :: sa, b
    character(len=MORPH_MSGLEN) :: msg

    np  = size(gap)
    nch = size(closed)
    if ( size(pa,1) /= 2 .or. size(pa,2) /= np .or. size(pb,1) /= 2 .or. size(pb,2) /= np .or. size(half) /= np &
         .or. size(first) /= nch + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'fins: runs A ', size(pa,1), ' x ', size(pa,2), &
            ' and B ', size(pb,1), ' x ', size(pb,2), ', ', np, ' gaps, ', size(half), ' half-angles, ', size(first), &
            ' chain starts for ', nch, ' chains'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( nch < 1 ) call status%fail ( MORPH_ERR_INPUT, 'fins: no chain' )   ! no run below is one of no chain's sides
    if ( first(1) /= 1 ) then
      write(msg,'(A,I0,A)') 'fins: the chains start at ', first(1), ', not 1'
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    allocate( sd0(nch), nsc(nch) )
    s = 0
    do c = 1, nch
      m = first(c+1) - first(c)
      if ( m < 2 .or. ( closed(c) .and. m < 3 ) ) then
        write(msg,'(A,I0,A,I0,A)') 'fins: chain ', c, ' has ', max(m, 0), ' nodes'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
      nsc(c) = m - 1
      if ( closed(c) ) nsc(c) = m
      sd0(c) = s
      s = s + nsc(c)
    enddo
    if ( size(disp) /= s ) then
      write(msg,'(A,I0,A,I0,A)') 'fins: ', size(disp), ' displacements for ', s, ' sides'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    do p = 1, np
      if ( .not. ( run_of ( pa(:,p) ) .and. ( all( pb(:,p) == 0 ) .or. run_of ( pb(:,p) ) ) ) ) then
        write(msg,'(A,I0,A)') 'fins: pair ', p, ' has a run that is not one of the chains'' sides'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    if ( .not. ( all( gap >= 0.0_R8 .and. gap <= huge(1.0_R8) ) .and. all( half >= 0.0_R8 .and. half <= huge(1.0_R8) ) &
                 .and. all( disp >= 0.0_R8 .and. disp <= huge(1.0_R8) ) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'fins: a gap, a half-angle or a displacement negative or not finite' )
      return
    endif
    if ( .not. ( fin_angle >= 0.0_R8 .and. fin_angle <= MORPH_LS_FIN_FACE ) ) then
      write(msg,'(A,ES10.3,A)') 'fins: the fin angle is ', fin_angle, ' rad (finite, >= 0 and <= pi/4)'
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    if ( .not. ( h > 0.0_R8 .and. h <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'fins: the spacing h is not finite and positive' )
      return
    endif
    if ( .not. abs(stroke) <= huge(1.0_R8) ) then
      call status%fail ( MORPH_ERR_INPUT, 'fins: the stroke is not finite' )
      return
    endif

    nfire = 0
    do p = 1, np
      if ( half(p) > fin_angle + FIN_MARGIN ) cycle
      sa = run_max ( pa(:,p) )
      if ( pb(1,p) > 0 ) then
        sa = (sa + run_max ( pb(:,p) ))/2.0_R8
        b  = gap(p)/2.0_R8
      else
        b  = gap(p)
      endif
      if ( .not. ( sa >= b - FIN_EARLY*h ) ) cycle
      nfire = nfire + 1
      if ( nfire == 1 ) face = pa(1,p)
    enddo
    if ( nfire > 0 ) then
      write(msg,'(A,I0,A)') 'fin: ', nfire, ' piece(s) of propellant between faces parallel within the fin angle, ' // &
            'within half a cell of vanishing at once'
      call events%add ( MORPH_EV_FIN_CONSUMED, msg, face = face, count = nfire, stroke = stroke )
    endif

  contains

    !> True when run q (its first side, its number of sides) lies in one
    !> chain's sides.
    pure logical function run_of ( q )
      integer(I4), intent(in) :: q(2)
      integer(I4) :: cc
      run_of = .false.
      do cc = 1, nch
        if ( q(1) > sd0(cc) .and. q(1) <= sd0(cc) + nsc(cc) ) then
          run_of = q(2) >= 1 .and. q(2) <= nsc(cc)
          if ( .not. closed(cc) ) run_of = run_of .and. q(1) - sd0(cc) - 1 + q(2) <= nsc(cc)
        endif
      enddo
    end function run_of

    !> The largest displacement over run q's sides.
    pure real(R8) function run_max ( q )
      integer(I4), intent(in) :: q(2)
      integer(I4) :: cc, kk
      run_max = 0.0_R8
      cc = count( sd0 < q(1) )
      do kk = 0, q(2) - 1
        run_max = max( run_max, disp(sd0(cc) + modulo(q(1) - sd0(cc) - 1 + kk, nsc(cc)) + 1) )
      enddo
    end function run_max

  end subroutine Morph_LS_Checks_Fins


  !> The contacts of a sub-step (module header, THE CONTACTS): groups from
  !> Morph_LS_Checks_Fluid; x0 and h the grid's first node and spacing; x
  !> and x_ref (2, nn) the wall nodes' places now and at the start; first
  !> (nch + 1) and closed (nch) the chains as Morph_LS_Nodes_Init takes
  !> them; disp the accumulated displacement of each side and slope its
  !> slope along the chain (the sides numbered as the swept volume's).
  !> Out: ntouch and ngone, the sum over the contacts of -change of
  !> those below 0 and of the change of those above; nfalse the groups that
  !> are no contact; keep, opening and feet, one per group where given: the
  !> verdict, the least half-angle of the sides and that of the feet (rad,
  !> -1 where there is none). Refused, the outputs 0: groups not allocated,
  !> or not n changes and n + 1 offsets with nodes of 2 indices, x and
  !> x_ref not both (2, nn), first not nch + 1 values, keep, opening or feet
  !> not one per group, disp or slope not one per side (MORPH_ERR_SHAPE);
  !> offsets that do not start at 0, do not grow or do not end at the nodes,
  !> a change of 0, no chain, chains that do not cover 1..nn in order, an
  !> open chain of fewer than 2 nodes or a closed one of fewer than 3, a
  !> place or x0 that is not finite, h not finite and positive, a
  !> displacement negative or not finite, a slope not finite
  !> (MORPH_ERR_INPUT).
  subroutine Morph_LS_Checks_Contacts ( groups, x0, h, x, x_ref, first, closed, disp, slope, ntouch, ngone, nfalse, &
                                        status, keep, opening, feet )
    type(morph_ls_groups_t), intent(in)  :: groups
    real(R8),                intent(in)  :: x0(2), h, x(:,:), x_ref(:,:)
    integer(I4),             intent(in)  :: first(:)
    logical,                 intent(in)  :: closed(:)
    real(R8),                intent(in)  :: disp(:), slope(:)
    integer(I4),             intent(out) :: ntouch, ngone, nfalse
    type(morph_status_t),    intent(out) :: status
    logical,  optional,      intent(out) :: keep(:)
    real(R8), optional,      intent(out) :: opening(:), feet(:)
    real(R8), allocatable :: p(:,:), t(:,:), dm(:), fm(:,:), dd(:), ff(:,:), sd(:), sm(:)
    integer(I4), allocatable :: at(:)
    logical,  allocatable :: isle(:), sees(:)
    integer(I4) :: nn, nch, ngr, ns, g, c, k, kn, j, i, nt, it, nbad
    real(R8)    :: rg, cmin, op, ft, v, qx, qy, mx, my, f1(2), f2(2), vx, vy, lr, ar, s1, s2, l, off, mv
    logical     :: near, kp, hasop, hasft, found
    character(len=MORPH_MSGLEN) :: msg

    ntouch = 0
    ngone  = 0
    nfalse = 0
    nn  = size(x,2)
    nch = size(closed)
    if ( .not. ( allocated(groups%ch) .and. allocated(groups%off) .and. allocated(groups%node) ) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'contacts: the groups are not allocated' )
      return
    endif
    ngr  = groups%n
    nbad = 0
    if ( present(keep) )    nbad = nbad + abs(size(keep) - ngr)
    if ( present(opening) ) nbad = nbad + abs(size(opening) - ngr)
    if ( present(feet) )    nbad = nbad + abs(size(feet) - ngr)
    if ( size(groups%ch) /= ngr .or. size(groups%off) /= ngr + 1 .or. size(groups%node,1) /= 2 .or. nbad > 0 ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'contacts: ', size(groups%ch), ' changes and ', size(groups%off), &
            ' offsets for ', ngr, ' groups, nodes of ', size(groups%node,1), ' indices, or outputs not one per group'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( size(x,1) /= 2 .or. size(x_ref,1) /= 2 .or. size(x_ref,2) /= nn .or. size(first) /= nch + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'contacts: places ', size(x,1), ' x ', nn, ' now and ', &
            size(x_ref,1), ' x ', size(x_ref,2), ' at the start, ', size(first), ' chain starts for ', nch, ' chains'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( groups%off(1) /= 0 .or. any( groups%off(2:) <= groups%off(:ngr) ) .or. groups%off(ngr+1) /= size(groups%node,2) ) then
      call status%fail ( MORPH_ERR_INPUT, 'contacts: a group of no node, or offsets that do not cover the nodes' )
      return
    endif
    if ( any( groups%ch == 0 ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'contacts: a group whose change is 0' )
      return
    endif
    if ( nch < 1 ) then
      call status%fail ( MORPH_ERR_INPUT, 'contacts: no chain' )
      return
    endif
    if ( first(1) /= 1 .or. first(nch+1) /= nn + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'contacts: the chains start at ', first(1), ' and end before ', &
            first(nch+1), ', not 1 and ', nn + 1, ''
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    do c = 1, nch
      k = first(c+1) - first(c)
      if ( k < 2 .or. ( closed(c) .and. k < 3 ) ) then
        write(msg,'(A,I0,A,I0,A)') 'contacts: chain ', c, ' has ', max(k, 0), ' nodes'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    if ( .not. ( all( abs(x) <= huge(1.0_R8) ) .and. all( abs(x_ref) <= huge(1.0_R8) ) .and. &
                 all( abs(x0) <= huge(1.0_R8) ) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'contacts: a place that is not finite' )
      return
    endif
    if ( .not. ( h > 0.0_R8 .and. h <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'contacts: h is not finite and positive' )
      return
    endif

    rg = CONTACT_R*h
    ns = nn - nch + count(closed)                                  ! the sides, in the order of the swept volume's
    if ( size(disp) /= ns .or. size(slope) /= ns ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'contacts: ', size(disp), ' displacements and ', size(slope), ' slopes for ', ns, ' sides'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( .not. ( all( disp >= 0.0_R8 .and. disp <= huge(1.0_R8) ) .and. all( abs(slope) <= huge(1.0_R8) ) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'contacts: a displacement negative or not finite, or a slope not finite' )
      return
    endif
    allocate( p(2, size(groups%node,2)), t(2,ns), dm(ns), fm(2,ns), dd(ns), ff(2,ns), sd(ns), sm(ns), at(ns), &
              sees(ns), isle(nch) )
    do c = 1, nch                                                  ! an island's wall: closed, clockwise at the start
      ar = 0.0_R8
      do k = first(c), first(c+1) - 1
        kn = k + 1
        if ( k == first(c+1) - 1 ) kn = first(c)
        ar = ar + ( x_ref(1,k)*x_ref(2,kn) - x_ref(1,kn)*x_ref(2,k) )
      enddo
      isle(c) = closed(c) .and. ar < 0.0_R8
    enddo
    do k = 1, size(groups%node,2)
      p(1,k) = x0(1) + real(groups%node(1,k), R8)*h
      p(2,k) = x0(2) + real(groups%node(2,k), R8)*h
    enddo
    do g = 1, ngr
      ! an island beside an island's wall: one of its nodes now within rg of a node of the group
      near = .false.
      do c = 1, nch
        if ( .not. isle(c) ) cycle
        do k = first(c), first(c+1) - 1
          do j = groups%off(g) + 1, groups%off(g+1)
            if ( sqrt( (x(1,k) - p(1,j))*(x(1,k) - p(1,j)) + (x(2,k) - p(2,j))*(x(2,k) - p(2,j)) ) <= rg ) near = .true.
          enddo
        enddo
      enddo
      ! the sides whose middle now is within rg of a node, their directions at the start
      nt = 0
      do c = 1, nch
        do k = first(c), first(c+1) - 1
          if ( k < first(c+1) - 1 ) then
            kn = k + 1
          else if ( closed(c) ) then
            kn = first(c)
          else
            exit
          endif
          ! the exit: an open chain's last node starts no side; with it the compiler sees kn set before every read
          vx = x_ref(1,kn) - x_ref(1,k)
          vy = x_ref(2,kn) - x_ref(2,k)
          lr = hypot(vx, vy)
          if ( .not. lr > 0.0_R8 ) cycle
          mx = (x(1,k) + x(1,kn))/2.0_R8
          my = (x(2,k) + x(2,kn))/2.0_R8
          do j = groups%off(g) + 1, groups%off(g+1)
            if ( sqrt( (mx - p(1,j))*(mx - p(1,j)) + (my - p(2,j))*(my - p(2,j)) ) <= rg ) then
              nt = nt + 1
              t(1,nt) = vx/lr
              t(2,nt) = vy/lr
              exit
            endif
          enddo
        enddo
      enddo
      hasop = nt >= 2
      op    = -1.0_R8
      if ( hasop ) then
        cmin = 1.0_R8
        do i = 1, nt - 1
          do j = i + 1, nt
            cmin = min( cmin, max( -1.0_R8, min( 1.0_R8, t(1,i)*t(1,j) + t(2,i)*t(2,j) ) ) )
          enddo
        enddo
        op = (PI - acos(cmin))/2.0_R8
      endif
      ! the feet on the wall of the start, from each node and from the place between its feet where their fronts meet
      hasft = .false.
      ft    = -1.0_R8
      do j = groups%off(g) + 1, groups%off(g+1)
        qx = p(1,j)
        qy = p(2,j)
        do it = 0, CONTACT_MOVES
          call feet_of ( qx, qy, v, f1, f2, s1, s2, found )
          if ( .not. found ) exit
          if ( v >= 0.0_R8 .and. ( .not. hasft .or. v < ft ) ) then
            ft    = v
            hasft = .true.
          endif
          l   = hypot(f2(1) - f1(1), f2(2) - f1(2))                ! at least h/2
          off = min( CONTACT_OFF*h/l, 0.5_R8 )
          mv  = min( 1.0_R8 - off, max( off, 0.5_R8*((l + s1) - s2)/l ) )
          mx  = f1(1) + (f2(1) - f1(1))*mv
          my  = f1(2) + (f2(2) - f1(2))*mv
          if ( hypot(mx - p(1,j), my - p(2,j)) > CONTACT_REACH*h ) exit
          qx  = mx
          qy  = my
        enddo
      enddo
      kp = ( groups%ch(g) > 0 .and. near ) .or. ( hasop .and. op <= CONTACT_ANGLE ) .or. &
           ( hasft .and. ft <= CONTACT_ANGLE )
      if ( kp ) then
        ntouch = ntouch + max( -groups%ch(g), 0 )
        ngone  = ngone + max( groups%ch(g), 0 )
      else
        nfalse = nfalse + 1
      endif
      if ( present(keep) )    keep(g)    = kp
      if ( present(opening) ) opening(g) = op
      if ( present(feet) )    feet(g)    = ft
    enddo

  contains

    !> The two feet of (qx, qy) on the wall of the start (module header), the
    !> displacements s1 and s2 there and the half-angle v between the ways
    !> to them, -1 where the point is on a foot; found false where there is
    !> no second foot.
    subroutine feet_of ( qx, qy, v, f1, f2, s1, s2, found )
      real(R8), intent(in)  :: qx, qy
      real(R8), intent(out) :: v, f1(2), f2(2), s1, s2
      logical,  intent(out) :: found
      integer(I4) :: c, k, kn, s, sn, sp, js, nsd, nm, a, b
      real(R8)    :: ax, ay, ls, tx, ty, sg, sb, ss, lim, ux, uy, wx, wy, nu, nw
      logical     :: foot

      found = .false.
      nm    = 0
      js    = 0
      do c = 1, nch
        nsd = 0
        do k = first(c), first(c+1) - merge(1, 2, closed(c))
          kn = k + 1
          if ( k == first(c+1) - 1 ) kn = first(c)
          js = js + 1
          ax = x_ref(1,k)
          ay = x_ref(2,k)
          ls = hypot(x_ref(1,kn) - ax, x_ref(2,kn) - ay)
          if ( .not. ls > 0.0_R8 ) cycle
          nsd = nsd + 1
          tx  = (x_ref(1,kn) - ax)/ls
          ty  = (x_ref(2,kn) - ay)/ls
          sg  = max( -CONTACT_SLOPE, min( CONTACT_SLOPE, slope(js) ) )
          sb  = (qx - ax)*ty - (qy - ay)*tx                        ! above 0 on its propellant's side
          sees(nsd) = sb >= 0.0_R8 - CONTACT_ON*h
          ss  = ((qx - ax)*tx + (qy - ay)*ty) + max( sb, 0.0_R8 )*(sg/sqrt(1.0_R8 - sg*sg))
          if ( ss <= 0.0_R8 ) then                                 ! at its first node, at its second one or inside
            at(nsd)   = -1
            ss        = 0.0_R8
            ff(:,nsd) = x_ref(:,k)
          else if ( ss >= ls ) then
            at(nsd)   = 1
            ss        = ls
            ff(:,nsd) = x_ref(:,kn)
          else
            at(nsd)   = 0
            ff(1,nsd) = ax + ss*tx
            ff(2,nsd) = ay + ss*ty
          endif
          sd(nsd) = disp(js) + sg*(ss - 0.5_R8*ls)
          dd(nsd) = hypot(ff(1,nsd) - qx, ff(2,nsd) - qy) - sd(nsd)
        enddo
        do s = 1, nsd
          sp = s - 1
          if ( s == 1 ) sp = nsd
          sn = s + 1
          if ( s == nsd ) sn = 1
          foot = sees(s)
          if ( at(s) == -1 .and. ( s > 1 .or. closed(c) ) )  foot = foot .and. at(sp) == 1
          if ( at(s) == 1 .and. ( s < nsd .or. closed(c) ) ) foot = foot .and. at(sn) == -1
          if ( foot ) then
            nm = nm + 1
            dm(nm)   = dd(s)
            fm(:,nm) = ff(:,s)
            sm(nm)   = sd(s)
          endif
        enddo
      enddo
      if ( nm < 1 ) return
      a = 1
      do k = 2, nm
        if ( dm(k) < dm(a) ) a = k
      enddo
      f1  = fm(:,a)
      s1  = sm(a)
      ux  = f1(1) - qx
      uy  = f1(2) - qy
      nu  = hypot(ux, uy)
      lim = max( nu, 0.5_R8*h ) - CONTACT_ON*h
      b   = 0
      do k = 1, nm
        if ( hypot(fm(1,k) - f1(1), fm(2,k) - f1(2)) < lim ) cycle
        if ( b == 0 ) then
          b = k
        else if ( dm(k) < dm(b) ) then
          b = k
        endif
      enddo
      if ( b == 0 ) return
      f2 = fm(:,b)
      s2 = sm(b)
      wx = f2(1) - qx
      wy = f2(2) - qy
      nw = hypot(wx, wy)
      v  = -1.0_R8
      if ( min( nu, nw ) > CONTACT_ON*h ) v = (PI - acos( max( -1.0_R8, min( 1.0_R8, ((ux*wx + uy*wy)/nu)/nw ) ) ))/2.0_R8
      found = .true.
    end subroutine feet_of

  end subroutine Morph_LS_Checks_Contacts
  !> The events of a sub-step (module header): ntouch and ngone from
  !> Morph_LS_Checks_Contacts (or Morph_LS_Checks_Fluid); alive_prev and
  !> alive (2, nch) the two ends of
  !> each open chain at the start and the end of the sub-step (the nodes'
  !> alive); end_face (2, nch) the wall face at each end; stroke the
  !> accumulated stroke. Appended to events. Refused, events untouched:
  !> alive_prev not (2, nch), alive or end_face not of its shape
  !> (MORPH_ERR_SHAPE); ntouch or ngone below 0, an end dead at the start and
  !> alive at the end, a stroke not finite (MORPH_ERR_INPUT).
  subroutine Morph_LS_Checks_Events ( ntouch, ngone, alive_prev, alive, end_face, stroke, events, status )
    integer(I4),              intent(in)    :: ntouch, ngone
    logical,                  intent(in)    :: alive_prev(:,:), alive(:,:)
    integer(I4),              intent(in)    :: end_face(:,:)
    real(R8),                 intent(in)    :: stroke
    type(morph_event_list_t), intent(inout) :: events
    type(morph_status_t),     intent(out)   :: status
    integer(I4) :: c, e, nd, face, fc, fe
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    if ( size(alive_prev,1) /= 2 .or. size(alive,1) /= 2 .or. size(alive,2) /= size(alive_prev,2) &
         .or. size(end_face,1) /= 2 .or. size(end_face,2) /= size(alive_prev,2) ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'sub-step events: ends ', size(alive_prev,1), ' x ', &
            size(alive_prev,2), ' at the start, ', size(alive,1), ' x ', size(alive,2), ' at the end, ', &
            size(end_face,1), ' x ', size(end_face,2), ' faces'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( ntouch < 0 .or. ngone < 0 ) then
      write(msg,'(A,I0,A,I0,A)') 'sub-step events: ', ntouch, ' walls that touched and ', ngone, ' islands gone (below 0)'
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    if ( any( alive .and. .not. alive_prev ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'sub-step events: an end dead at the start of the sub-step is alive at its end' )
      return
    endif
    if ( .not. abs(stroke) <= huge(1.0_R8) ) then
      call status%fail ( MORPH_ERR_INPUT, 'sub-step events: the stroke is not finite' )
      return
    endif
    if ( ntouch > 0 ) then
      write(msg,'(A,I0,A)') 'the fluid region joined: two walls became one (', ntouch, ' joined)'
      call events%add ( MORPH_EV_FRONTS_MERGE, msg, count = ntouch, stroke = stroke )
    endif
    if ( ngone > 0 ) then
      write(msg,'(A,I0,A)') 'the closed wall of an island of propellant burnt out (', ngone, ' gone)'
      call events%add ( MORPH_EV_PATCH_CONSUMED, msg, face = 0, count = ngone, stroke = stroke )
    endif
    nd   = count( alive_prev .and. .not. alive )
    face = 0
    fc   = 0
    fe   = 0
    do c = size(alive_prev,2), 1, -1
      do e = 2, 1, -1
        if ( alive_prev(e,c) .and. .not. alive(e,c) ) then
          face = end_face(e,c)
          fc   = c
          fe   = e
        endif
      enddo
    enddo
    if ( nd > 0 ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'contact node without a root: ', nd, ' end(s) consumed, the first of chain ', &
            fc, ' (end ', fe, ')'
      call events%add ( MORPH_EV_PATCH_CONSUMED, msg, face = face, count = nd, stroke = stroke )
    endif
  end subroutine Morph_LS_Checks_Events

end module Morph_LS_Checks

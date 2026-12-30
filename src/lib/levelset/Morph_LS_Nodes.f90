!>@brief The wall nodes of the regression in 2-D: chains of nodes kept on the
!> zero level of phi, slid along the bodies, spread along each span by their
!> arc coordinate, with anchors at the sharp edges of the solid.
!>
!> THE NODES (morph_ls_nodes_t). Chains of nodes in order, chain c from node
!> first(c) to first(c+1) - 1, open or closed. An open chain's two ends are
!> its contact nodes, on a body, alive until the front is gone from the
!> mirror plane they slide on (rule 9). Anchors, never at an open end, split
!> a chain into spans: an open chain from end to anchor, anchor to anchor
!> and anchor to end; a closed chain from anchor to the next, through the
!> end of the list, or without anchors from its first node round to it. Each
!> node keeps u, its arc coordinate in its span, from 0 to 1, set at the
!> start (Morph_LS_Nodes_Init). For the crests (rule 8) the nodes keep h, the
!> grid's spacing, and each anchor its two bends, d0 and kp: with x, u, r0,
!> alive and inert, what a restart keeps.
!>
!> THE BODIES. The casing and the planes; phi_I the least of the signed
!> distances from them, > 0 on the propellant's side (Morph_LS_Inert_Value).
!> A plane is inert, as the casing, or, where the caller flags it, a mirror:
!> a symmetry plane, beyond which the propellant goes on mirrored. A node is
!> inert when it lies on the casing or on an inert plane, the propellant
!> gone there (it moves only with its span); on a mirror plane never.
!>
!> PHI AT A POINT. The bicubic of the gathered phi (Morph_LS_Fill_Gather,
!> Morph_LS_Fill_Eval), the same on every rank. Where it reads a node not
!> gathered, far from the zero level, phi takes the signed distance from the
!> front (Morph_LS_Distance; phi only grows at a fixed point, so its sign
!> there is the front's): used only to tell inert nodes. Where the gather
!> carries a field known at every point (its exact, morph_ls_field_t: the
!> start's stroke), phi and its gradient are that field's at the point, and
!> no stencil is missing; the front given to the step is still the zero
!> level of the gathered phi.
!>
!> A STEP (Morph_LS_Nodes_Step), ds the stroke since the last step, h the
!> grid's spacing:
!>  1. each node neither inert nor an open end: Newton on phi from S, its
!>     place X (an anchor: kp, its K of the step before), 5 steps
!>     p = p - (v/g2) g, g2 = gx gx + gy gy, a step skipped where
!>     g2 <= 1e-14; Y the result, the node on the level. A stencil not
!>     gathered: Y = X, counted (missing). |Y - S| > 3 ds: Y = S + (Y - S)
!>     (3 ds / |Y - S|), counted (capped). Then the lost nodes (rule 9);
!>  2. each open end alive and not inert: Newton along the tangent t of the
!>     body that gives phi_I there (the casing's segment, a plane's
!>     (-uy, ux)): q = X + s t, s = s - v/(g.t) where |g.t| > 1e-7, s kept in
!>     [-3 ds, 3 ds], 6 steps; found where then |v| < 1e-3 h. Not found (a
!>     stencil not gathered: counted, missing), on the casing and on an inert
!>     plane it stays at X, on a mirror plane rule 9 holds. Found, it stops
!>     where its way from X first leaves the propellant's side of another
!>     body, counted (stopped);
!> 2a. the lost anchors (rule 9);
!> 2b. the thin tips (rule 9), then the crests (rule 8): each anchor on the
!>     level after step 2a, or capped in step 1 and not behind a mirror
!>     plane, may take the crossing of its two sides' lines; then each of
!>     them takes kp = its Y of steps 1 to 2a (K), cut as in step 3;
!>  3. the cut: each node with phi_I < 0 goes to its nearest point on the body
!>     that gives phi_I;
!>  4. each span: its inner nodes to the points u S of the polyline of its
!>     nodes (but those left out by rule 9), S its length, by linear
!>     interpolation along the cumulated arc (sqrt(dx dx + dy dy) per side;
!>     between the arcs a and b of a side from p to q, the point
!>     ((qx - px)/(b - a))(t - a) + px, likewise y, as numpy.interp; the side
!>     is the first whose end arc is >= t; a side of length zero gives p);
!>     the span's two ends stay;
!>  5. an inner node where phi > 1e-3 h, with phi_I (here of the casing and
!>     the inert planes alone) <= 1e-3 h or <= phi, nearer to them than to
!>     the front, goes to its nearest point on that body; else a node near a
!>     crossed anchor (rule 8) goes to its foot P on its side's line, unless
!>     |P - Z|^2 > |Y - Z|^2 (Z its place after the spread, Y the anchor's);
!>     else a node on the chord of a thin tip (rule 9) stays; the others,
!>     Newton, 2 steps; the cut again; the ends of the spans (anchors, open
!>     ends, the first node of a closed chain without anchors) take Y of
!>     steps 1 to 3;
!>  6. a node is inert if at its final place phi > 1e-3 h and the same phi_I
!>     <= 1e-3 h;
!>  7. with merge, during step 4, after the spread of each chain: at each
!>     anchor in chain order (an open chain's anchors from the first; a
!>     closed chain's from the end of its first span, the last one at the
!>     start of the first span), A the span before, B the one after, na and
!>     nb their sides, LA and LB their lengths from the spread: the contact
!>     sides dA = (1 - u of A's last inner node) LA (LA with one side),
!>     dB = (u of B's first inner node) LB (LB with one side); R = dA/dB
!>     against the anchor's reference r0 (from the places at the start, or
!>     at its last passing). With gA = (na/(na+1))((max(nb-1,1))/max(nb,2))
!>     and gB = (nb/(nb+1))((max(na-1,1))/max(na,2)): R/r0 > 1/gA passes a
!>     node from B to A, R/r0 < gB from A to B, repeated in one direction
!>     only, R recomputed after each; a passing shifts the anchor by one
!>     place in the chain and resamples both spans: the node k of n' sides
!>     takes the old u at t = (k n)/n' (linear between the old nodes j and
!>     j+1, j = int(t)); counted (passed). Where the giver has one side
!>     (before any passing at that anchor in this step) the anchor goes
!>     instead, counted (merged), its last node passing too: the other
!>     span's u resampled on one side more, the merged span spread again
!>     from Y; the chain's other anchors wait for the next step. Kept at its
!>     place that node would stay a sliver beside the anchor or the end
!>     there, and beside a plane it could land on it on the gas side and
!>     fold the chain. It keeps it only where the giver ends at a finished
!>     end of the chain: A's inner u become (u LA)/(LA + LB), the anchor
!>     LA/(LA + LB), B's (LA + u LB)/(LA + LB). After passings: the anchor's
!>     reference is the last R; the new anchor and the nodes passed take the
!>     old anchor's Y, the anchor flags and the fixed nodes follow, and the
!>     two spans are spread again from Y. An anchor whose dA or dB is not
!>     > 0 is skipped; a reference not > 0 is set to R, no passing. The new
!>     anchor takes the old one's bends, d0, kp and lines (rule 8), and is as
!>     thin (rule 9). At a union, the anchor at the far end of A takes the
!>     removed anchor's bend after it where it has none, likewise the anchor
!>     at the far end of B its bend before it; where A has one side, the
!>     anchor at its far end takes the removed anchor's d0 and bend after it,
!>     likewise where B has one side (d0 and bend before it); the anchor
!>     where the giver ends takes its reference anew (set to 0); the removed
!>     anchor keeps none.
!>     Hold is an optional flag per node (a corner of the caller's mesh
!>     blocks), refused at an open end. An anchor on a held node stays on it:
!>     no node passes across it, and it does not go (no union there). A held
!>     node that is not an anchor moves with its span like the others, until
!>     a passing brings an anchor onto it: the passing stops there;
!>  8. THE CRESTS (step 2b; lengths in h). Each anchor keeps, per side
!>     (before it, after it), a bend: the first vertex of the wall at the
!>     start, walking from the anchor before the span's other end, where it
!>     turns by more than 0.45 degrees (atan2(|a x b|, a.b), a and b the
!>     unit directions in and out of the vertex; a vertex with a side of
!>     length zero is none), V its place; its line through V has the normal
!>     n = a where the vertex is concave for the solid (s (a x b) > 0,
!>     s = -1 before, +1 after: a chain runs with the fluid on its left, the
!>     solid on its right, as the wall of Morph_Regression), else
!>     n = (a + b)/|a + b| (convex; a + b of length zero: as concave). And
!>     d0, a unit direction, at the start the principal direction of the
!>     anchor, its first neighbour and the next nodes within an arc of 8h, up
!>     to the span's other end and the bend (both included); (0, 0) where they
!>     have none. The principal direction of points: their mean c, the sums
!>     sxx, sxy, syy of their products about it,
!>     lam = (sxx + syy)/2 + sqrt(hd hd + sxy sxy), hd = (sxx - syy)/2, the
!>     longer of (sxy, lam - sxx) and (lam - syy, sxy) (the first where as
!>     long) over its length; none where that length squared is not > 0 or
!>     not finite.
!>     The window of a side: walking from the anchor, the nodes on the level
!>     after step 1 with |Y - K| in [3h, 8h] (K the anchor's Y after step
!>     2), the walk ending at the first node beyond 8h, or with
!>     (Y - V).n >= 0 (>= -3h where the bend is convex), or at the span's
!>     other end; a node within 3h of the other end's Y left out where that
!>     end is an anchor. A window whose nodes extend >= 3h along their
!>     principal direction gives the line through their mean along it, and
!>     that direction becomes d0 (turned where its dot product with d0 is
!>     < 0); a shorter one, the line through its mean along d0 (no line
!>     where d0 is (0, 0)). An empty window on either side: K stays, not
!>     counted. A side without a line, lines turning by less than 0.45
!>     degrees (|det| < sin 0.45 degrees, det = dB x dA), or their crossing
!>     X = cA + sa dA, sa = (dB x (cB - cA))/det, beyond 3h of K: K stays,
!>     counted (uncrossed); else Y = X, counted (crossed). After step 4,
!>     walking each span from a crossed anchor (its Y), the inner nodes
!>     with |Z - Y| < 3h, the walk ending on or past the bend's line
!>     ((Z - V).n >= 0): near it, and near the nearest one where two reach
!>     a node (the first visited where as near); the foot of step 5 on that
!>     side's line, P = c + ((Z - c).d) d;
!>  9. THE END OF A WALL. The front leaves a symmetry plane, or a tip of half
!>     angle a, at 1/sin a strokes per stroke: no node follows it by Newton.
!>     Lost, counted, is a node of step 1 whose Y is behind a mirror plane
!>     (its distance from it < 0) or farther than h/2 from the front, and an
!>     anchor not on the level after step 1 (missing, capped). A lost inner
!>     node is left out of its span's polyline in step 4 and goes where its
!>     u puts it.
!>     An open end on a mirror plane not found by Newton (step 2): from the
!>     first node from that end neither inert nor lost, the front is walked
!>     from its point nearest to that node's Y toward the end (backward for
!>     the first, forward for the last) to its crossing with the plane, the
!>     place p where it first is not on the plane's propellant side; then
!>     Newton along the plane from p's foot on the plane's line through X,
!>     6 steps, kept within h of it, or that foot where it does not close (a
!>     stencil not gathered there is not counted); counted (walked), and
!>     stopped as in step 2.
!>     Where the walk ends before (the front's end, its start again, a vertex
!>     that not one segment enters and one leaves), or where no node is left
!>     to walk from, the end is finished: it stays at X, dead, counted
!>     (consumed).
!>     The lost anchors (step 2a). Behind a mirror plane, from each open end
!>     inward, the first before the last, while the next anchor is behind one
!>     (from the first, where every anchor up to the last end is: while its Y
!>     is not nearer to the last end's): it goes, counted (merged), the nodes
!>     of its side toward that end passing to the other span, whose u is
!>     resampled; a held one takes the end's Y instead. Elsewhere, in
!>     chain order, a lost anchor goes to the tip of the front: A and B the
!>     next nodes not lost before and after it, M the middle of their Y, K
!>     the anchor's kp, b = M - K; the front walked forward from its point
!>     nearest to A's Y to the one nearest to B's, p the place of these two
!>     and of the vertices between with the least (p - K).b, the first of
!>     equal ones; then Newton along the line through M and along b from p's
!>     foot on it, 6 steps, kept within h, or p where it does not close (a
!>     stencil not gathered is not counted) or where b has length zero;
!>     counted (tips). Where the walk does not arrive, or where on a closed
!>     piece of the front it is longer than (f + 1/2) times the piece (it
!>     went round, past B's point), f the arc of the places X from A to B
!>     over the chain's (a closed one's with its last side; f = 0 where that
!>     is not > 0), A and B move out by one node, to the next not lost, and
!>     again, until none is left: then it stays lost. Of the anchors between
!>     A and B the held ones take the place, or where none is held the lost
!>     one; the others go as above,
!>     each with its side toward the first one that stays, and the nodes between
!>     are lost. Where an anchor goes, the anchor at the far end of its side
!>     takes its d0 and bend beyond it, and its reference anew.
!>     A tip is thin where the sine of its half angle, |e1 - e2|/2 with e1
!>     and e2 its two d0 each turned toward the anchor's neighbour at X, is
!>     below 0.55: within 3h of it the bicubic reads both sides of the tip.
!>     From a thin tip along each side, the nodes whose Y is within 3h of its
!>     Y, and the lost ones among and after them, are left out of the
!>     polyline (inert nodes are not); after the spread, the nodes within 3h
!>     stay on the chord (step 5), unless the anchor is crossed (rule 8).
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ. Nothing here talks to another rank: with the same gather on
!> every rank, every rank moves the nodes to the same bits; every node is
!> computed on its own within a step, so they do not depend on the threads.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE or
!> MORPH_ERR_INPUT in the status, and leave the nodes and the counts
!> untouched.
module Morph_LS_Nodes
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Signed_Value, Morph_LS_Nearest_Brute
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Nearest
  use Morph_LS_Fill,     only: morph_ls_fill_gather_t, Morph_LS_Fill_Eval, MORPH_LS_FILL_MISSING
  use Morph_LS_Inert,    only: Morph_LS_Inert_Value, Morph_LS_Inert_Unit

  implicit none
  private

  integer(I4), parameter :: NEWTON1 = 5, NEWTON2 = 2, NCONTACT = 6
  real(R8),    parameter :: G2MIN = 1.0e-14_R8, GTMIN = 1.0e-7_R8
  ! rule 8: the turn of a bend (0.45 degrees in radians) and its sine, the radii (in h)
  real(R8),    parameter :: BEND = 7.853981633974483e-03_R8, SBEND = 7.853900888711334e-03_R8
  real(R8),    parameter :: RIN = 3.0_R8, ROUT = 8.0_R8, RGATE = 3.0_R8, RCVX = 3.0_R8, RLSQ = 3.0_R8, RARC = 8.0_R8
  ! rule 9: a lost node's distance from the front, the neighbourhood of a thin tip (in h), the sine of its half angle
  real(R8),    parameter :: RLOST = 0.5_R8, RTHIN = 3.0_R8, THINSIN = 0.55_R8
  real(R8),    parameter :: ONBODY = 1.0e-3_R8                          ! on the level, or on a body: within this (in h)
  real(R8),    parameter :: TSTOP = 1.0e-9_R8                           ! a casing segment's ends, a way's start: as shares of them

  type, public :: morph_ls_nodes_t
    integer(I4) :: nn = 0                       !> nodes
    integer(I4) :: nch = 0                      !> chains
    real(R8)    :: h = 0.0_R8                   !> the grid's spacing (rule 8)
    real(R8),    allocatable :: x(:,:)          !> (2, nn) the places
    integer(I4), allocatable :: first(:)        !> (nch + 1) chain c: nodes first(c) .. first(c+1) - 1
    logical,     allocatable :: closed(:)       !> (nch)
    logical,     allocatable :: anchor(:)       !> (nn)
    logical,     allocatable :: inert(:)        !> (nn)
    real(R8),    allocatable :: u(:)            !> (nn) the arc coordinate in its span
    real(R8),    allocatable :: r0(:)           !> (nn) at an anchor, the reference ratio of its contact sides
    logical,     allocatable :: alive(:,:)      !> (2, nch) the two ends of an open chain
    real(R8),    allocatable :: d0(:,:)         !> (4, nn) at an anchor, d0 of its side before (1:2) and after (3:4)
    real(R8),    allocatable :: kp(:,:)         !> (2, nn) at an anchor, its K of the last step (the start of step 1)
    logical,     allocatable :: bend_on(:,:)    !> (2, nn) at an anchor, a bend on its side before (1), after (2)
    logical,     allocatable :: bend_cvx(:,:)   !> (2, nn) that bend convex for the solid
    real(R8),    allocatable :: bend_x(:,:,:)   !> (2, 2, nn) its place V, per side
    real(R8),    allocatable :: bend_n(:,:,:)   !> (2, 2, nn) the unit normal n of its line, per side
  end type morph_ls_nodes_t

  !> What fired in a step (added to by each call).
  type, public :: morph_ls_nodes_count_t
    integer(I4) :: missing = 0, capped = 0, consumed = 0, merged = 0, passed = 0, crossed = 0, uncrossed = 0
    integer(I4) :: lost = 0, tips = 0, walked = 0, stopped = 0
  end type morph_ls_nodes_count_t

  public :: Morph_LS_Nodes_Init, Morph_LS_Nodes_Step, Morph_LS_Nodes_Newton, Morph_LS_Nodes_Spread

contains

  !> The nodes from places x(2, nn), chains first(nch + 1), closed(nch),
  !> anchors(nn) and h, the spacing of the grids whose gathers the steps will
  !> take; u from the places (each span: the cumulated arc over its length;
  !> j/m for a span of length zero, m its sides); every open end alive, no
  !> node inert; at each anchor its bends and d0 (rule 8), and kp = x.
  !> Refused, nodes untouched: shapes that do not match (MORPH_ERR_SHAPE); a
  !> place not finite, h not finite and positive, chains that do not cover
  !> 1..nn in order, an open chain of fewer than 2 nodes or a closed one of
  !> fewer than 3, an anchor at an open end (MORPH_ERR_INPUT).
  subroutine Morph_LS_Nodes_Init ( nodes, x, first, closed, anchor, h, status )
    type(morph_ls_nodes_t), intent(inout) :: nodes
    real(R8),               intent(in)    :: x(:,:)
    integer(I4),            intent(in)    :: first(:)
    logical,                intent(in)    :: closed(:), anchor(:)
    real(R8),               intent(in)    :: h
    type(morph_status_t),   intent(out)   :: status
    type(morph_ls_nodes_t) :: w
    integer(I4) :: nn, nch, c, a, b
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    nn  = size(x,2)
    nch = size(closed)
    if ( size(x,1) /= 2 .or. size(first) /= nch + 1 .or. size(anchor) /= nn ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'wall nodes: places ', size(x,1), ' x ', nn, ', ', size(first), &
            ' chain starts for ', nch, ' chains, ', size(anchor), ' anchor flags'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( .not. all(abs(x) <= huge(1.0_R8)) ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: a place that is not finite' )
      return
    endif
    if ( .not. ( h > 0.0_R8 .and. h <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: the spacing h is not finite and positive' )
      return
    endif
    if ( nch < 1 ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: no chain' )
      return
    endif
    if ( first(1) /= 1 .or. first(nch+1) /= nn + 1 ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'wall nodes: the chains start at ', first(1), ' and end before ', &
            first(nch+1), ', not 1 and ', nn + 1, ''
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    do c = 1, nch
      a = first(c)
      b = first(c+1) - 1
      if ( b - a + 1 < 2 .or. ( closed(c) .and. b - a + 1 < 3 ) ) then
        write(msg,'(A,I0,A,I0,A)') 'wall nodes: chain ', c, ' has ', max(b - a + 1, 0), ' nodes'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
      if ( .not. closed(c) .and. ( anchor(a) .or. anchor(b) ) ) then
        write(msg,'(A,I0,A)') 'wall nodes: an anchor at an open end of chain ', c, ''
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    w%nn  = nn
    w%nch = nch
    w%h   = h
    w%x      = x
    w%first  = first
    w%closed = closed
    w%anchor = anchor
    allocate( w%inert(nn), w%u(nn), w%alive(2,nch), w%r0(nn) )
    w%inert = .false.
    w%alive = .true.
    w%u     = 0.0_R8
    w%r0    = 0.0_R8
    allocate( w%d0(4,nn), w%bend_on(2,nn), w%bend_cvx(2,nn), w%bend_x(2,2,nn), w%bend_n(2,2,nn) )
    w%kp       = x
    w%d0       = 0.0_R8
    w%bend_on  = .false.
    w%bend_cvx = .false.
    w%bend_x   = 0.0_R8
    w%bend_n   = 0.0_R8
    do c = 1, nch
      call set_crest ( w, c )
      call set_u ( w, c )
      call set_r0 ( w, c )
    enddo
    nodes = w
  end subroutine Morph_LS_Nodes_Init


  !> The anchors of chain c in chain order (an open chain's from the first, a
  !> closed chain's from position 0): na of them, at positions ka(i), the
  !> other ends of their spans before and after at k0(i) and k1(i) (k0 may be
  !> negative and k1 may pass m on a closed chain: at() wraps).
  pure subroutine anchors_of ( nodes, c, ka, k0, k1, na )
    type(morph_ls_nodes_t),   intent(in)  :: nodes
    integer(I4),              intent(in)  :: c
    integer(I4), allocatable, intent(out) :: ka(:), k0(:), k1(:)
    integer(I4),              intent(out) :: na
    integer(I4), allocatable :: ks(:)
    integer(I4) :: ns, q, m
    m = nodes%first(c+1) - nodes%first(c)
    call spans ( nodes, c, ks, ns )
    if ( .not. any(nodes%anchor(nodes%first(c):nodes%first(c+1)-1)) ) then
      na = 0
    else if ( .not. nodes%closed(c) ) then
      na = ns - 1
    else
      na = ns
    endif
    allocate( ka(na), k0(na), k1(na) )
    do q = 1, na
      if ( nodes%closed(c) ) then
        ka(q) = ks(q)
        if ( q > 1 ) then
          k0(q) = ks(q-1)
        else
          k0(q) = ks(ns) - m
        endif
        k1(q) = ks(q+1)
      else
        ka(q) = ks(q+1)
        k0(q) = ks(q)
        k1(q) = ks(q+2)
      endif
    enddo
  end subroutine anchors_of


  !> The bends and d0 of every anchor of chain c from the places (rule 8).
  pure subroutine set_crest ( nodes, c )
    type(morph_ls_nodes_t), intent(inout) :: nodes
    integer(I4),            intent(in)    :: c
    integer(I4), allocatable :: ka(:), k0(:), k1(:)
    integer(I4) :: na, i, j, e, sgn, kend, kb
    logical     :: on, cvx
    real(R8)    :: v(2), n(2), ux, uy
    call anchors_of ( nodes, c, ka, k0, k1, na )
    do i = 1, na
      j = at(nodes, c, ka(i))
      do e = 1, 2
        sgn  = 2*e - 3
        kend = k0(i)
        if ( e == 2 ) kend = k1(i)
        call first_bend ( nodes, c, ka(i), sgn, kend, on, cvx, v, n, kb )
        call d0_side ( nodes, c, ka(i), sgn, kend, on, kb, ux, uy )
        nodes%bend_on(e,j)  = on
        nodes%bend_cvx(e,j) = cvx
        nodes%bend_x(:,e,j) = v
        nodes%bend_n(:,e,j) = n
        nodes%d0(2*e-1,j)   = ux
        nodes%d0(2*e,j)     = uy
      enddo
    enddo
  end subroutine set_crest


  !> The bend of the side sgn (-1 before, +1 after) of the anchor at
  !> position ka of chain c, the span's other end at kend (rule 8): on, its
  !> convexity, place, normal and position kb (unwrapped) where there is one.
  pure subroutine first_bend ( nodes, c, ka, sgn, kend, on, cvx, v, n, kb )
    type(morph_ls_nodes_t), intent(in)  :: nodes
    integer(I4),            intent(in)  :: c, ka, sgn, kend
    logical,                intent(out) :: on, cvx
    real(R8),               intent(out) :: v(2), n(2)
    integer(I4),            intent(out) :: kb
    integer(I4) :: k, i, j, o
    real(R8)    :: ax, ay, bx, by, la, lb, cr, dt, nx, ny, nl
    on  = .false.
    cvx = .false.
    v   = 0.0_R8
    n   = 0.0_R8
    kb  = 0
    k   = ka + sgn
    do while ( k /= kend )
      j  = at(nodes, c, k)
      i  = at(nodes, c, k - sgn)
      o  = at(nodes, c, k + sgn)
      ax = nodes%x(1,j) - nodes%x(1,i)
      ay = nodes%x(2,j) - nodes%x(2,i)
      la = sqrt(ax*ax + ay*ay)
      bx = nodes%x(1,o) - nodes%x(1,j)
      by = nodes%x(2,o) - nodes%x(2,j)
      lb = sqrt(bx*bx + by*by)
      if ( la > 0.0_R8 .and. lb > 0.0_R8 ) then
        ax = ax/la
        ay = ay/la
        bx = bx/lb
        by = by/lb
        cr = ax*by - ay*bx
        dt = ax*bx + ay*by
        if ( atan2(abs(cr), dt) > BEND ) then
          on = .true.
          v  = nodes%x(:,j)
          kb = k
          n  = [ ax, ay ]
          if ( .not. ( real(sgn, R8)*cr > 0.0_R8 ) ) then
            nx = ax + bx
            ny = ay + by
            nl = sqrt(nx*nx + ny*ny)
            if ( nl > 0.0_R8 ) then
              cvx = .true.
              n   = [ nx/nl, ny/nl ]
            endif
          endif
          return
        endif
      endif
      k = k + sgn
    enddo
  end subroutine first_bend


  !> d0 at the start of the side sgn of the anchor at position ka of chain c
  !> (rule 8): the principal direction of the anchor, its first neighbour and
  !> the next nodes within an arc of 8h, up to kend and to the bend at kb
  !> (where hasb), both included; (0, 0) where they have none.
  pure subroutine d0_side ( nodes, c, ka, sgn, kend, hasb, kb, ux, uy )
    type(morph_ls_nodes_t), intent(in)  :: nodes
    integer(I4),            intent(in)  :: c, ka, sgn, kend, kb
    logical,                intent(in)  :: hasb
    real(R8),               intent(out) :: ux, uy
    real(R8), allocatable :: px(:), py(:)
    real(R8)    :: arc, reach, dx, dy, cx, cy
    integer(I4) :: n, k, a, b
    logical     :: ok
    allocate( px(abs(kend - ka) + 1), py(abs(kend - ka) + 1) )
    a     = at(nodes, c, ka)
    n     = 1
    px(1) = nodes%x(1,a)
    py(1) = nodes%x(2,a)
    arc   = 0.0_R8
    reach = RARC*nodes%h
    k     = ka
    do while ( k /= kend )
      a   = at(nodes, c, k)
      k   = k + sgn
      b   = at(nodes, c, k)
      dx  = nodes%x(1,b) - nodes%x(1,a)
      dy  = nodes%x(2,b) - nodes%x(2,a)
      arc = arc + sqrt(dx*dx + dy*dy)
      if ( arc > reach .and. n > 1 ) exit
      n     = n + 1
      px(n) = nodes%x(1,b)
      py(n) = nodes%x(2,b)
      if ( hasb .and. k == kb ) exit
    enddo
    call pdir ( n, px, py, cx, cy, ux, uy, ok )
  end subroutine d0_side


  !> The mean (cx, cy) and the unit principal direction (dx, dy) of the n
  !> points px, py (rule 8); ok false where they have none, and there
  !> (dx, dy) = (0, 0).
  pure subroutine pdir ( n, px, py, cx, cy, dx, dy, ok )
    integer(I4), intent(in)  :: n
    real(R8),    intent(in)  :: px(:), py(:)
    real(R8),    intent(out) :: cx, cy, dx, dy
    logical,     intent(out) :: ok
    integer(I4) :: k
    real(R8)    :: sxx, sxy, syy, ex, ey, hd, lam, v1x, v1y, v2x, v2y, n1, n2, vx, vy, nv, r
    cx = 0.0_R8
    cy = 0.0_R8
    do k = 1, n
      cx = cx + px(k)
      cy = cy + py(k)
    enddo
    cx  = cx/real(n, R8)
    cy  = cy/real(n, R8)
    sxx = 0.0_R8
    sxy = 0.0_R8
    syy = 0.0_R8
    do k = 1, n
      ex  = px(k) - cx
      ey  = py(k) - cy
      sxx = sxx + ex*ex
      sxy = sxy + ex*ey
      syy = syy + ey*ey
    enddo
    hd  = 0.5_R8*(sxx - syy)
    lam = 0.5_R8*(sxx + syy) + sqrt(hd*hd + sxy*sxy)
    v1x = sxy
    v1y = lam - sxx
    v2x = lam - syy
    v2y = sxy
    n1  = v1x*v1x + v1y*v1y
    n2  = v2x*v2x + v2y*v2y
    if ( n1 >= n2 ) then
      vx = v1x
      vy = v1y
      nv = n1
    else
      vx = v2x
      vy = v2y
      nv = n2
    endif
    dx = 0.0_R8
    dy = 0.0_R8
    ok = nv > 0.0_R8 .and. nv <= huge(1.0_R8)
    if ( .not. ok ) return
    r  = sqrt(nv)
    dx = vx/r
    dy = vy/r
  end subroutine pdir


  !> The least-squares line ln = (cx, cy, dx, dy) of the n points wx, wy: their
  !> mean and principal direction, ok where they extend at least smin along
  !> it (rule 8).
  pure subroutine lsq_window ( n, wx, wy, smin, ln, ok )
    integer(I4), intent(in)  :: n
    real(R8),    intent(in)  :: wx(:), wy(:), smin
    real(R8),    intent(out) :: ln(4)
    logical,     intent(out) :: ok
    integer(I4) :: k
    real(R8)    :: s, lo, hi
    ln = 0.0_R8
    call pdir ( n, wx, wy, ln(1), ln(2), ln(3), ln(4), ok )
    if ( .not. ok ) return
    lo = 0.0_R8
    hi = 0.0_R8
    do k = 1, n
      s = (wx(k) - ln(1))*ln(3) + (wy(k) - ln(2))*ln(4)
      if ( k == 1 .or. s < lo ) lo = s
      if ( k == 1 .or. s > hi ) hi = s
    enddo
    if ( hi - lo < smin ) ok = .false.
  end subroutine lsq_window


  !> The line ln = (cx, cy, dx, dy) through the mean of the n points wx, wy
  !> along (dx, dy) (rule 8).
  pure subroutine line_mean ( n, wx, wy, dx, dy, ln )
    integer(I4), intent(in)  :: n
    real(R8),    intent(in)  :: wx(:), wy(:), dx, dy
    real(R8),    intent(out) :: ln(4)
    integer(I4) :: k
    real(R8)    :: cx, cy
    cx = 0.0_R8
    cy = 0.0_R8
    do k = 1, n
      cx = cx + wx(k)
      cy = cy + wy(k)
    enddo
    ln = [ cx/real(n, R8), cy/real(n, R8), dx, dy ]
  end subroutine line_mean


  !> The crossing xc of the lines a and b (rule 8); ok false where they turn
  !> by less than 0.45 degrees (|det| < sin 0.45 degrees, a NaN too).
  pure subroutine cross_lines ( a, b, xc, ok )
    real(R8), intent(in)  :: a(4), b(4)
    real(R8), intent(out) :: xc(2)
    logical,  intent(out) :: ok
    real(R8) :: det, rx, ry, sa
    xc  = 0.0_R8
    det = b(3)*a(4) - a(3)*b(4)
    ok  = abs(det) >= SBEND
    if ( .not. ok ) return
    rx = b(1) - a(1)
    ry = b(2) - a(2)
    sa = (b(3)*ry - rx*b(4))/det
    xc = [ a(1) + sa*a(3), a(2) + sa*a(4) ]
  end subroutine cross_lines


  !> The node at position k (0-based, wrapping on a closed chain) of chain c.
  pure integer(I4) function at ( nodes, c, k )
    type(morph_ls_nodes_t), intent(in) :: nodes
    integer(I4),            intent(in) :: c, k
    integer(I4) :: m
    m  = nodes%first(c+1) - nodes%first(c)
    at = nodes%first(c) + modulo(k, m)
  end function at


  !> The spans of chain c as positions (0-based, in chain order, the last of
  !> a closed chain may pass m): span q from ks(q) to ks(q+1), ns of them.
  pure subroutine spans ( nodes, c, ks, ns )
    type(morph_ls_nodes_t),   intent(in)  :: nodes
    integer(I4),              intent(in)  :: c
    integer(I4), allocatable, intent(out) :: ks(:)
    integer(I4),              intent(out) :: ns
    integer(I4) :: m, k, na, j
    m  = nodes%first(c+1) - nodes%first(c)
    na = count( nodes%anchor(nodes%first(c):nodes%first(c+1)-1) )
    if ( .not. nodes%closed(c) ) then
      ns = na + 1
      allocate( ks(ns+1) )
      ks(1) = 0
      j = 1
      do k = 1, m - 2
        if ( nodes%anchor(nodes%first(c)+k) ) then
          j = j + 1
          ks(j) = k
        endif
      enddo
      ks(ns+1) = m - 1
    else if ( na == 0 ) then
      ns = 1
      allocate( ks(2) )
      ks = [ 0, m ]
    else
      ns = na
      allocate( ks(ns+1) )
      j = 0
      do k = 0, m - 1
        if ( nodes%anchor(nodes%first(c)+k) ) then
          j = j + 1
          ks(j) = k
        endif
      enddo
      ks(ns+1) = ks(1) + m
    endif
  end subroutine spans


  !> u of every node of chain c from the places.
  pure subroutine set_u ( nodes, c )
    type(morph_ls_nodes_t), intent(inout) :: nodes
    integer(I4),            intent(in)    :: c
    integer(I4), allocatable :: ks(:)
    real(R8),    allocatable :: s(:)
    integer(I4) :: ns, q, k, m
    call spans ( nodes, c, ks, ns )
    do q = 1, ns
      m = ks(q+1) - ks(q)
      call arcs ( nodes%x, nodes, c, ks(q), ks(q+1), s )
      do k = 0, m - 1
        if ( s(m) > 0.0_R8 ) then
          nodes%u(at(nodes, c, ks(q)+k)) = s(k) / s(m)
        else
          nodes%u(at(nodes, c, ks(q)+k)) = real(k, R8) / real(m, R8)
        endif
      enddo
    enddo
  end subroutine set_u


  !> r0 at every anchor of chain c from the places: the side before it over
  !> the side after it; 0 where either has length zero.
  pure subroutine set_r0 ( nodes, c )
    type(morph_ls_nodes_t), intent(inout) :: nodes
    integer(I4),            intent(in)    :: c
    integer(I4) :: k, m, j, a, b
    real(R8)    :: da, db
    m = nodes%first(c+1) - nodes%first(c)
    do k = 0, m - 1
      j = at(nodes, c, k)
      if ( .not. nodes%anchor(j) ) cycle
      a  = at(nodes, c, k-1)
      b  = at(nodes, c, k+1)
      da = sqrt((nodes%x(1,j) - nodes%x(1,a))**2 + (nodes%x(2,j) - nodes%x(2,a))**2)
      db = sqrt((nodes%x(1,b) - nodes%x(1,j))**2 + (nodes%x(2,b) - nodes%x(2,j))**2)
      if ( da > 0.0_R8 .and. db > 0.0_R8 ) nodes%r0(j) = da/db
    enddo
  end subroutine set_r0


  !> The cumulated arc s(0:k1-k0) of the places p along chain c from position
  !> k0 to k1.
  pure subroutine arcs ( p, nodes, c, k0, k1, s )
    real(R8),               intent(in)  :: p(:,:)
    type(morph_ls_nodes_t), intent(in)  :: nodes
    integer(I4),            intent(in)  :: c, k0, k1
    real(R8), allocatable,  intent(out) :: s(:)
    integer(I4) :: k, a, b
    real(R8)    :: dx, dy
    allocate( s(0:k1-k0) )
    s(0) = 0.0_R8
    do k = 1, k1 - k0
      a  = at(nodes, c, k0+k-1)
      b  = at(nodes, c, k0+k)
      dx = p(1,b) - p(1,a)
      dy = p(2,b) - p(2,a)
      s(k) = s(k-1) + sqrt(dx*dx + dy*dy)
    enddo
  end subroutine arcs


  !> phi and its gradient at (px, py) from the gather; miss when a stencil
  !> node is not gathered (or the point is far, or the gather empty). With a
  !> field in the gather (its exact), that field's, and never a miss.
  pure subroutine phi_at ( gath, px, py, v, gx, gy, miss )
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: px, py
    real(R8),                     intent(out) :: v, gx, gy
    logical,                      intent(out) :: miss
    integer(I4) :: why
    if ( associated(gath%exact) ) then
      call gath%exact%at ( px, py, v, gx, gy )
      miss = .false.
      return
    endif
    call Morph_LS_Fill_Eval ( gath, px, py, v, gx, gy, why )
    miss = why /= 0
  end subroutine phi_at


  !> Newton on the bicubic's zero level from (px, py), nit steps
  !> p = p - (v/g2) g, a step skipped where g2 <= 1e-14; miss: a stencil not
  !> gathered (the point is then the one reached before).
  pure subroutine Morph_LS_Nodes_Newton ( gath, px, py, nit, miss )
    type(morph_ls_fill_gather_t), intent(in)    :: gath
    real(R8),                     intent(inout) :: px, py
    integer(I4),                  intent(in)    :: nit
    logical,                      intent(out)   :: miss
    integer(I4) :: it
    real(R8)    :: v, gx, gy, g2, c
    miss = .false.
    do it = 1, nit
      call phi_at ( gath, px, py, v, gx, gy, miss )
      if ( miss ) return
      g2 = gx*gx + gy*gy
      if ( g2 > G2MIN ) then
        c  = v / g2
        px = px - c*gx
        py = py - c*gy
      endif
    enddo
  end subroutine Morph_LS_Nodes_Newton


  !> The inner nodes of the span from position k0 to k1 of chain c: from the
  !> places y to the points u S of their polyline, written to z (step 4).
  !> Also its length, sl. With skip (a flag per node), the polyline leaves out
  !> the inner nodes it marks; they take their points on it like the others.
  pure subroutine Morph_LS_Nodes_Spread ( nodes, c, k0, k1, y, z, sl, skip )
    type(morph_ls_nodes_t), intent(in)           :: nodes
    integer(I4),            intent(in)           :: c, k0, k1
    real(R8),               intent(in)           :: y(:,:)
    real(R8),               intent(inout)        :: z(:,:)
    real(R8),               intent(out)          :: sl
    logical,                intent(in), optional :: skip(:)
    integer(I4), allocatable :: q(:)
    real(R8),    allocatable :: s(:)
    integer(I4) :: k, j, a, b, n
    real(R8)    :: t, dx, dy
    allocate( q(0:k1-k0), s(0:k1-k0) )
    q(0) = at(nodes, c, k0)
    s(0) = 0.0_R8
    n    = 0
    do k = k0 + 1, k1
      b = at(nodes, c, k)
      if ( present(skip) .and. k < k1 ) then
        if ( skip(b) ) cycle
      endif
      a    = q(n)
      dx   = y(1,b) - y(1,a)
      dy   = y(2,b) - y(2,a)
      n    = n + 1
      q(n) = b
      s(n) = s(n-1) + sqrt(dx*dx + dy*dy)
    enddo
    sl = s(n)
    j  = 0
    do k = k0 + 1, k1 - 1
      t = nodes%u(at(nodes, c, k)) * sl
      do while ( j < n - 1 .and. s(j+1) < t )
        j = j + 1
      enddo
      a = q(j)
      b = q(j+1)
      if ( s(j+1) > s(j) ) then
        z(1, at(nodes, c, k)) = ((y(1,b) - y(1,a))/(s(j+1) - s(j)))*(t - s(j)) + y(1,a)
        z(2, at(nodes, c, k)) = ((y(2,b) - y(2,a))/(s(j+1) - s(j)))*(t - s(j)) + y(2,a)
      else
        z(:, at(nodes, c, k)) = y(:,a)
      endif
    enddo
  end subroutine Morph_LS_Nodes_Spread


  !> One step of the wall nodes (the header's rules). gath the gather of phi,
  !> front and tree its zero level and the tree built from it, ds > 0 the
  !> stroke since the last step, merge the passing of nodes across the
  !> anchors (rule 7); the bodies as in Morph_LS_Inert_Field, plane_mirror(n)
  !> true at the planes that are symmetry planes (without it every plane is
  !> inert); hold(nn) marks the nodes an anchor stays on once there (rule 7).
  !> Refused, nodes and cnt untouched: nodes not initialised, plane points
  !> without normals or the other way round, mirror flags without planes,
  !> planes that are not (2, n) of the same size, not one mirror flag per
  !> plane, hold not one flag per node (MORPH_ERR_SHAPE); ds not finite or
  !> not positive, a gather whose h is not the nodes' h, an empty front, a
  !> tree not built from a front of its size, an empty casing, a plane point
  !> or normal not finite, a normal of length zero, an open chain without
  !> casing or planes, hold set at an open end (MORPH_ERR_INPUT).
  subroutine Morph_LS_Nodes_Step ( nodes, gath, front, tree, ds, merge, cnt, status, casing, plane_p, plane_n, &
                                   plane_mirror, hold )
    type(morph_ls_nodes_t),       intent(inout)        :: nodes
    type(morph_ls_fill_gather_t), intent(in)           :: gath
    type(morph_ls_front_t),       intent(in)           :: front
    type(morph_aabb_t),           intent(in)           :: tree
    real(R8),                     intent(in)           :: ds
    logical,                      intent(in)           :: merge
    type(morph_ls_nodes_count_t), intent(inout)        :: cnt
    type(morph_status_t),         intent(out)          :: status
    type(morph_ls_front_t),       intent(in), optional :: casing
    real(R8),                     intent(in), optional :: plane_p(:,:), plane_n(:,:)
    logical,                      intent(in), optional :: plane_mirror(:), hold(:)
    type(morph_ls_nodes_t) :: w
    type(morph_ls_nodes_count_t) :: cw
    real(R8),    allocatable :: pp(:,:), un(:,:), ppi(:,:), uni(:,:), y(:,:), z(:,:), sl(:), yk(:,:), crv(:,:,:), neard2(:)
    logical,     allocatable :: mir(:), endn(:), fixed(:), onlev(:), capv(:), hascrv(:)
    logical,     allocatable :: lost(:), behind(:), thin(:), skip(:), chord(:)
    integer(I4), allocatable :: ks(:), nearj(:), neare(:)
    integer(I4) :: np, bad, c, j, ns, q, nmiss, ncap, ncons, nlost
    real(R8)    :: lim, h
    logical     :: hb, hbi, fm, fc
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    if ( .not. allocated(nodes%x) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'wall nodes: not initialised' )
      return
    endif
    if ( present(plane_p) .neqv. present(plane_n) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'wall nodes: plane points and normals go together' )
      return
    endif
    if ( present(plane_mirror) .and. .not. present(plane_p) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'wall nodes: mirror flags without planes' )
      return
    endif
    np = 0
    if ( present(plane_p) ) then
      if ( size(plane_p,1) /= 2 .or. size(plane_n,1) /= 2 .or. size(plane_p,2) /= size(plane_n,2) ) then
        write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'wall nodes: plane points ', size(plane_p,1), ' x ', &
              size(plane_p,2), ' and normals ', size(plane_n,1), ' x ', size(plane_n,2), ', not (2, n) and (2, n)'
        call status%fail ( MORPH_ERR_SHAPE, msg )
        return
      endif
      np = size(plane_p,2)
      if ( present(plane_mirror) ) then
        if ( size(plane_mirror) /= np ) then
          write(msg,'(A,I0,A,I0,A)') 'wall nodes: ', size(plane_mirror), ' mirror flags for ', np, ' planes'
          call status%fail ( MORPH_ERR_SHAPE, msg )
          return
        endif
      endif
      if ( .not. all(abs(plane_p) <= huge(1.0_R8)) .or. .not. all(abs(plane_n) <= huge(1.0_R8)) ) then
        call status%fail ( MORPH_ERR_INPUT, 'wall nodes: a plane point or normal that is not finite' )
        return
      endif
    endif
    if ( present(hold) ) then
      if ( size(hold) /= nodes%nn ) then
        write(msg,'(A,I0,A,I0,A)') 'wall nodes: ', size(hold), ' hold flags for ', nodes%nn, ' nodes'
        call status%fail ( MORPH_ERR_SHAPE, msg )
        return
      endif
      do c = 1, nodes%nch
        if ( nodes%closed(c) ) cycle
        if ( hold(nodes%first(c)) .or. hold(nodes%first(c+1)-1) ) then
          write(msg,'(A,I0,A)') 'wall nodes: hold at an open end of chain ', c, ''
          call status%fail ( MORPH_ERR_INPUT, msg )
          return
        endif
      enddo
    endif
    if ( .not. ( ds > 0.0_R8 .and. ds <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: the stroke ds is not finite and positive' )
      return
    endif
    if ( .not. ( gath%h == nodes%h ) ) then
      write(msg,'(A,ES24.16E3,A,ES24.16E3)') 'wall nodes: a gather of spacing ', gath%h, ' for nodes of spacing ', nodes%h
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    if ( front%ns == 0 ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: the front is empty' )
      return
    endif
    if ( .not. allocated(tree%perm) ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: the tree is not built' )
      return
    endif
    if ( size(tree%perm) /= front%ns ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: the tree is not of this front''s size' )
      return
    endif
    if ( present(casing) ) then
      if ( casing%ns == 0 ) then
        call status%fail ( MORPH_ERR_INPUT, 'wall nodes: the casing is empty' )
        return
      endif
    endif
    allocate( pp(2,np), un(2,np) )
    if ( np > 0 ) then
      pp = plane_p
      call Morph_LS_Inert_Unit ( plane_n, un, bad )
      if ( bad > 0 ) then
        write(msg,'(A,I0,A)') 'wall nodes: plane ', bad, ' has a normal of length zero'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    endif
    allocate( mir(np) )
    mir = .false.
    if ( present(plane_mirror) ) mir = plane_mirror
    ppi = pp(:, pack([(j, j = 1, np)], .not. mir))                      ! the inert planes
    uni = un(:, pack([(j, j = 1, np)], .not. mir))
    hbi = present(casing) .or. size(ppi,2) > 0
    hb  = present(casing) .or. np > 0
    if ( .not. hb .and. .not. all(nodes%closed) ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: an open chain needs the casing or a plane for its ends' )
      return
    endif

    w   = nodes
    cw  = cnt
    lim = 3.0_R8*ds
    h   = gath%h
    allocate( y(2,w%nn), z(2,w%nn), endn(w%nn), fixed(w%nn), onlev(w%nn), capv(w%nn) )
    allocate( lost(w%nn), behind(w%nn), thin(w%nn), skip(w%nn), chord(w%nn) )
    allocate( yk(2,w%nn), crv(4,2,w%nn), hascrv(w%nn), nearj(w%nn), neare(w%nn), neard2(w%nn) )
    endn = .false.
    do c = 1, w%nch
      if ( .not. w%closed(c) ) then
        endn(w%first(c))     = .true.
        endn(w%first(c+1)-1) = .true.
      endif
    enddo
    fixed = w%anchor .or. endn
    do c = 1, w%nch
      if ( w%closed(c) .and. .not. any(w%anchor(w%first(c):w%first(c+1)-1)) ) fixed(w%first(c)) = .true.
    enddo

    ! 1. Newton from X (an anchor from kp), then the nodes lost (rule 9)
    y = w%x
    onlev  = .false.
    capv   = .false.
    lost   = .false.
    behind = .false.
    nmiss  = 0
    ncap   = 0
    nlost  = 0
    !$omp parallel do private(j,fm,fc) reduction(+:nmiss,ncap,nlost)
    do j = 1, w%nn
      if ( .not. w%inert(j) .and. .not. endn(j) ) then
        call first_newton ( j, fm, fc )
        if ( fm ) nmiss = nmiss + 1
        if ( fc ) ncap = ncap + 1
        behind(j) = is_behind ( y(:,j) )
        lost(j)   = behind(j) .or. off_front ( y(:,j) ) .or. ( w%anchor(j) .and. .not. onlev(j) )
        if ( lost(j) ) nlost = nlost + 1
      endif
    enddo
    !$omp end parallel do
    ! 2. the open ends
    ncons = 0
    do c = 1, w%nch
      if ( w%closed(c) ) cycle
      call contact ( c, 1, w%first(c) )
      call contact ( c, 2, w%first(c+1)-1 )
    enddo
    ! 2a. the anchors lost (rule 9), 2b. the thin tips, the crests (rule 8), then kp
    do c = 1, w%nch
      call finish ( c )
      call recover ( c )
    enddo
    thin  = .false.
    onlev = onlev .and. .not. lost
    capv  = capv .and. .not. behind
    yk     = y
    hascrv = .false.
    crv    = 0.0_R8
    do c = 1, w%nch
      call thin_tips ( c )
      call crests ( c )
    enddo
    do j = 1, w%nn
      if ( w%anchor(j) .and. ( onlev(j) .or. capv(j) ) ) then
        w%kp(:,j) = yk(:,j)
        call cut ( w%kp(:,j) )
      endif
    enddo
    skip = lost
    do c = 1, w%nch
      call near_thin ( c )
    enddo
    ! 3. the cut
    !$omp parallel do private(j)
    do j = 1, w%nn
      call cut ( y(:,j) )
    enddo
    !$omp end parallel do
    ! 4. the spans
    z = y
    allocate( sl(0) )
    do c = 1, w%nch
      call spans ( w, c, ks, ns )
      deallocate( sl )
      allocate( sl(ns) )
      do q = 1, ns
        call Morph_LS_Nodes_Spread ( w, c, ks(q), ks(q+1), y, z, sl(q), skip )
      enddo
      if ( merge ) call pass_nodes ( c, ks, ns, sl )
    enddo
    ! the inner nodes near a crossed anchor (rule 8), and those on the chord of a thin tip (rule 9)
    nearj  = 0
    neare  = 0
    neard2 = 0.0_R8
    chord  = .false.
    do c = 1, w%nch
      call nearby ( c )
      call on_chord ( c )
    enddo
    ! 5. inner nodes after the spread
    !$omp parallel do private(j,fm) reduction(+:nmiss)
    do j = 1, w%nn
      if ( fixed(j) ) cycle
      call after_spread ( j, fm )
      if ( fm ) nmiss = nmiss + 1
    enddo
    !$omp end parallel do
    do j = 1, w%nn
      if ( fixed(j) ) z(:,j) = y(:,j)
    enddo
    ! 6. inert at the final places
    !$omp parallel do private(j)
    do j = 1, w%nn
      w%inert(j) = is_inert ( z(:,j), .false. )
    enddo
    !$omp end parallel do
    w%x = z
    cw%missing  = cw%missing + nmiss
    cw%capped   = cw%capped + ncap
    cw%consumed = cw%consumed + ncons
    cw%lost     = cw%lost + nlost
    nodes = w
    cnt   = cw

  contains

    subroutine first_newton ( j, miss, capd )
      integer(I4), intent(in)  :: j
      logical,     intent(out) :: miss, capd
      real(R8) :: sx, sy, px, py, dx, dy, d
      capd = .false.
      if ( w%anchor(j) ) then
        sx = w%kp(1,j)
        sy = w%kp(2,j)
      else
        sx = w%x(1,j)
        sy = w%x(2,j)
      endif
      px = sx
      py = sy
      call Morph_LS_Nodes_Newton ( gath, px, py, NEWTON1, miss )
      if ( miss ) return
      dx = px - sx
      dy = py - sy
      d  = sqrt(dx*dx + dy*dy)
      if ( d > lim ) then
        capd = .true.
        px = sx + dx*(lim/d)
        py = sy + dy*(lim/d)
      endif
      y(1,j)   = px
      y(2,j)   = py
      onlev(j) = .not. capd
      capv(j)  = capd
    end subroutine first_newton

    !> Rule 8 at the anchors of chain c, in chain order.
    subroutine crests ( c )
      integer(I4), intent(in) :: c
      integer(I4), allocatable :: ka(:), k0(:), k1(:)
      real(R8), allocatable :: wx(:), wy(:)
      real(R8)    :: ln(4,2), xc(2), dx, dy, g2
      integer(I4) :: na, i, j, e, kend, nw
      logical     :: has(2), empty, ok
      g2 = (RGATE*h)*(RGATE*h)
      allocate( wx(w%nn), wy(w%nn) )
      call anchors_of ( w, c, ka, k0, k1, na )
      do i = 1, na
        j = at(w, c, ka(i))
        if ( .not. ( onlev(j) .or. capv(j) ) ) cycle
        empty = .false.
        ln    = 0.0_R8
        do e = 1, 2
          kend = k0(i)
          if ( e == 2 ) kend = k1(i)
          call window ( c, ka(i), 2*e - 3, kend, e, j, wx, wy, nw )
          has(e) = .false.
          if ( nw == 0 ) then
            empty = .true.
            cycle
          endif
          call lsq_window ( nw, wx, wy, RLSQ*h, ln(:,e), ok )
          if ( ok ) then
            dx = ln(3,e)
            dy = ln(4,e)
            if ( dx*w%d0(2*e-1,j) + dy*w%d0(2*e,j) < 0.0_R8 ) then
              dx = -dx
              dy = -dy
            endif
            w%d0(2*e-1,j) = dx
            w%d0(2*e,j)   = dy
            has(e) = .true.
          else if ( .not. ( w%d0(2*e-1,j) == 0.0_R8 .and. w%d0(2*e,j) == 0.0_R8 ) ) then
            call line_mean ( nw, wx, wy, w%d0(2*e-1,j), w%d0(2*e,j), ln(:,e) )
            has(e) = .true.
          endif
        enddo
        if ( empty ) cycle
        ok = has(1) .and. has(2)
        if ( ok ) call cross_lines ( ln(:,1), ln(:,2), xc, ok )
        if ( ok ) then
          dx = xc(1) - yk(1,j)
          dy = xc(2) - yk(2,j)
          ok = dx*dx + dy*dy <= g2
        endif
        if ( ok ) then
          y(:,j)     = xc
          crv(:,:,j) = ln
          hascrv(j)  = .true.
          cw%crossed = cw%crossed + 1
        else
          cw%uncrossed = cw%uncrossed + 1
        endif
      enddo
    end subroutine crests

    !> The window of the side e (sgn -1 before, +1 after) of the anchor j at
    !> position ka of chain c, the span's other end at kend (rule 8): its nw
    !> nodes' places wx, wy, from yk.
    subroutine window ( c, ka, sgn, kend, e, j, wx, wy, nw )
      integer(I4), intent(in)  :: c, ka, sgn, kend, e, j
      real(R8),    intent(out) :: wx(:), wy(:)
      integer(I4), intent(out) :: nw
      integer(I4) :: k, jj, o
      real(R8)    :: kx, ky, ox, oy, w3, w8, mg, ro, dx, dy, d2, ex, ey
      logical     :: oa
      kx = yk(1,j)
      ky = yk(2,j)
      o  = at(w, c, kend)
      oa = w%anchor(o)
      ox = yk(1,o)
      oy = yk(2,o)
      w3 = (RIN*h)*(RIN*h)
      w8 = (ROUT*h)*(ROUT*h)
      mg = 0.0_R8
      if ( w%bend_on(e,j) .and. w%bend_cvx(e,j) ) mg = RCVX*h
      ro = 0.0_R8
      if ( oa ) ro = RIN
      nw = 0
      k  = ka + sgn
      do while ( k /= kend )
        jj = at(w, c, k)
        dx = yk(1,jj) - kx
        dy = yk(2,jj) - ky
        d2 = dx*dx + dy*dy
        if ( d2 > w8 ) exit
        if ( w%bend_on(e,j) ) then
          if ( (yk(1,jj) - w%bend_x(1,e,j))*w%bend_n(1,e,j) + (yk(2,jj) - w%bend_x(2,e,j))*w%bend_n(2,e,j) >= -mg ) exit
        endif
        if ( d2 >= w3 .and. onlev(jj) ) then
          ex = yk(1,jj) - ox
          ey = yk(2,jj) - oy
          if ( .not. oa .or. ex*ex + ey*ey >= (ro*h)*(ro*h) ) then
            nw = nw + 1
            wx(nw) = yk(1,jj)
            wy(nw) = yk(2,jj)
          endif
        endif
        k = k + sgn
      enddo
    end subroutine window

    !> The inner nodes near the crossed anchors of chain c (rule 8): nearj the
    !> anchor, neare its side, neard2 the squared distance from its Y.
    subroutine nearby ( c )
      integer(I4), intent(in) :: c
      integer(I4), allocatable :: ka(:), k0(:), k1(:)
      integer(I4) :: na, i, j, e, k, jj, kend
      real(R8)    :: w3, dx, dy, d2
      w3 = (RIN*h)*(RIN*h)
      call anchors_of ( w, c, ka, k0, k1, na )
      do i = 1, na
        j = at(w, c, ka(i))
        if ( .not. hascrv(j) ) cycle
        do e = 1, 2
          kend = k0(i)
          if ( e == 2 ) kend = k1(i)
          k = ka(i) + 2*e - 3
          do while ( k /= kend )
            jj = at(w, c, k)
            dx = z(1,jj) - y(1,j)
            dy = z(2,jj) - y(2,j)
            d2 = dx*dx + dy*dy
            if ( d2 >= w3 ) exit
            if ( w%bend_on(e,j) ) then
              if ( (z(1,jj) - w%bend_x(1,e,j))*w%bend_n(1,e,j) + (z(2,jj) - w%bend_x(2,e,j))*w%bend_n(2,e,j) >= 0.0_R8 ) exit
            endif
            if ( nearj(jj) == 0 .or. d2 < neard2(jj) ) then
              nearj(jj)  = j
              neare(jj)  = e
              neard2(jj) = d2
            endif
            k = k + 2*e - 3
          enddo
        enddo
      enddo
    end subroutine nearby

    subroutine body ( qx, qy, v, kb, bx, by, tx, ty )
      real(R8),    intent(in)  :: qx, qy
      real(R8),    intent(out) :: v, bx, by, tx, ty
      integer(I4), intent(out) :: kb
      integer(I4) :: s
      real(R8)    :: t, cx, cy, d2
      logical     :: beyond
      if ( present(casing) ) then
        call Morph_LS_Inert_Value ( qx, qy, pp, un, v, kb, bx, by, beyond, casing )
      else
        call Morph_LS_Inert_Value ( qx, qy, pp, un, v, kb, bx, by, beyond )
      endif
      tx = 0.0_R8
      ty = 0.0_R8
      if ( kb == 1 ) then
        call Morph_LS_Nearest_Brute ( casing, qx, qy, s, t, cx, cy, d2 )
        tx = casing%tu(1,s)
        ty = casing%tu(2,s)
      else if ( kb > 1 ) then
        tx = -un(2,kb-1)
        ty = un(1,kb-1)
      endif
    end subroutine body

    !> Is the point p behind a mirror plane?
    logical function is_behind ( p )
      real(R8), intent(in) :: p(2)
      integer(I4) :: k
      is_behind = .false.
      do k = 1, np
        if ( mir(k) .and. side(p, k) < 0.0_R8 ) is_behind = .true.
      enddo
    end function is_behind

    !> The distance of p from plane k, > 0 on the propellant's side.
    real(R8) function side ( p, k )
      real(R8),    intent(in) :: p(2)
      integer(I4), intent(in) :: k
      side = (p(1) - pp(1,k))*un(1,k) + (p(2) - pp(2,k))*un(2,k)
    end function side

    !> Is the point p farther than h/2 from the front?
    logical function off_front ( p )
      real(R8), intent(in) :: p(2)
      integer(I4) :: s
      real(R8)    :: t, qx, qy, d2
      call Morph_AABB_Nearest ( tree, front, p(1), p(2), s, t, qx, qy, d2 )
      off_front = .not. ( d2 <= (RLOST*h)*(RLOST*h) )
    end function off_front

    !> The open end j of chain c (e 1 the first, 2 the last), step 2.
    subroutine contact ( c, e, j )
      integer(I4), intent(in) :: c, e, j
      real(R8)    :: v, bx, by, tx, ty, s, s0, x0(2), p(2), t
      integer(I4) :: kb, i, k, m
      logical     :: ok, miss
      if ( .not. w%alive(e,c) .or. w%inert(j) ) return
      x0 = w%x(:,j)
      call body ( x0(1), x0(2), v, kb, bx, by, tx, ty )
      if ( kb == 0 ) return
      s = 0.0_R8
      call slide ( x0(1), x0(2), tx, ty, s, -lim, lim, ok, miss )
      if ( miss ) nmiss = nmiss + 1
      if ( .not. ok ) then
        if ( kb == 1 ) return                         ! the casing: it stays
        if ( .not. mir(kb-1) ) return                 ! an inert plane: it stays
        m = w%first(c+1) - w%first(c)
        do k = 1, m - 2                               ! the first node from this end neither inert nor lost
          i = at(w, c, k)
          if ( e == 2 ) i = at(w, c, m - 1 - k)
          if ( w%inert(i) .or. lost(i) ) cycle
          call crossing ( y(:,i), kb-1, e, p, ok )
          exit
        enddo
        if ( .not. ok ) then
          w%alive(e,c) = .false.
          ncons = ncons + 1
          return
        endif
        cw%walked = cw%walked + 1
        s0 = (p(1) - x0(1))*tx + (p(2) - x0(2))*ty
        s  = s0
        call slide ( x0(1), x0(2), tx, ty, s, s0 - h, s0 + h, ok, miss )
        if ( .not. ok ) s = s0
      endif
      p = [ x0(1) + s*tx, x0(2) + s*ty ]
      t = leaves ( kb, x0, p )
      if ( t <= 1.0_R8 ) then
        cw%stopped = cw%stopped + 1
        p = [ x0(1) + t*(p(1) - x0(1)), x0(2) + t*(p(2) - x0(2)) ]
      endif
      y(:,j) = p
    end subroutine contact

    !> Newton for the zero of phi on the line (ox, oy) + s (tx, ty) from s,
    !> kept in [lo, hi]: ok where it closes, miss where a stencil is not
    !> gathered.
    subroutine slide ( ox, oy, tx, ty, s, lo, hi, ok, miss )
      real(R8), intent(in)    :: ox, oy, tx, ty, lo, hi
      real(R8), intent(inout) :: s
      logical,  intent(out)   :: ok, miss
      integer(I4) :: it
      real(R8)    :: v, gx, gy, gt
      ok = .false.
      do it = 1, NCONTACT
        call phi_at ( gath, ox + s*tx, oy + s*ty, v, gx, gy, miss )
        if ( miss ) return
        gt = gx*tx + gy*ty
        if ( abs(gt) > GTMIN ) s = s - v/gt
        s = min( max( s, lo ), hi )
      enddo
      call phi_at ( gath, ox + s*tx, oy + s*ty, v, gx, gy, miss )
      if ( miss ) return
      ok = abs(v) < ONBODY*h
    end subroutine slide

    !> The front's crossing p with plane k, walked from its point nearest to g
    !> toward the chain's end e (1 backward, 2 forward): the first vertex not
    !> beyond the plane ends the walk; not ok where the front ends, or comes
    !> round, before it.
    subroutine crossing ( g, k, e, p, ok )
      real(R8),    intent(in)  :: g(2)
      integer(I4), intent(in)  :: k, e
      real(R8),    intent(out) :: p(2)
      logical,     intent(out) :: ok
      integer(I4) :: s, n
      real(R8)    :: t, d2, dp, da, a(2)
      call Morph_AABB_Nearest ( tree, front, g(1), g(2), s, t, p(1), p(2), d2 )
      dp = side(p, k)
      ok = .not. ( dp > 0.0_R8 )
      if ( ok ) return
      do n = 1, front%ns
        a  = front%x(:,front%seg(e,s))
        da = side(a, k)
        if ( .not. ( da > 0.0_R8 ) ) then
          t  = dp/(dp - da)
          p  = [ p(1) + t*(a(1) - p(1)), p(2) + t*(a(2) - p(2)) ]
          ok = .true.
          return
        endif
        p  = a
        dp = da
        if ( e == 1 ) then
          s = front%prev(s)
        else
          s = front%next(s)
        endif
        if ( s == 0 ) return
      enddo
    end subroutine crossing

    !> Where the way of an open end from a to b, along the body kb, first
    !> leaves the propellant's side of another body: the share of it, 2 for
    !> nowhere.
    real(R8) function leaves ( kb, a, b )
      integer(I4), intent(in) :: kb
      real(R8),    intent(in) :: a(2), b(2)
      integer(I4) :: k
      real(R8)    :: dx, dy, ex, ey, wx, wy, det, t, r
      leaves = 2.0_R8
      dx = b(1) - a(1)
      dy = b(2) - a(2)
      if ( present(casing) .and. kb /= 1 ) then
        do k = 1, casing%ns
          ex  = casing%x(1,casing%seg(2,k)) - casing%x(1,casing%seg(1,k))
          ey  = casing%x(2,casing%seg(2,k)) - casing%x(2,casing%seg(1,k))
          det = dx*ey - dy*ex
          if ( .not. ( det > 0.0_R8 ) ) cycle         ! along the segment, or back to its left, the propellant
          wx = casing%x(1,casing%seg(1,k)) - a(1)
          wy = casing%x(2,casing%seg(1,k)) - a(2)
          t  = (wx*ey - wy*ex)/det
          r  = (wx*dy - wy*dx)/det
          if ( t >= -TSTOP .and. t <= 1.0_R8 .and. r >= -TSTOP .and. r <= 1.0_R8 + TSTOP ) leaves = min( leaves, max(t, 0.0_R8) )
        enddo
      endif
      do k = 1, np
        if ( k + 1 == kb ) cycle
        t = side(a, k)
        r = side(b, k)
        if ( r < 0.0_R8 .and. r < t ) leaves = min( leaves, max(t/(t - r), 0.0_R8) )
      enddo
    end function leaves

    !> Does an anchor stay on the node j, held by the caller?
    logical function is_held ( j )
      integer(I4), intent(in) :: j
      is_held = .false.
      if ( present(hold) ) is_held = hold(j)
    end function is_held

    !> Rule 9 behind a mirror plane: from each end of the open chain c inward.
    subroutine finish ( c )
      integer(I4), intent(in) :: c
      integer(I4), allocatable :: ks(:)
      integer(I4) :: ns, e, i, j, je, jo, k, ka
      if ( w%closed(c) ) return
      do e = 1, 2
        je = w%first(c)
        jo = w%first(c+1) - 1
        if ( e == 2 ) then
          jo = je
          je = w%first(c+1) - 1
        endif
        i = 1                                         ! the anchors from this end already held at its place, + 1
        do
          call spans ( w, c, ks, ns )
          if ( i > ns - 1 ) exit
          ka = ks(i+1)
          if ( e == 2 ) ka = ks(ns+1-i)
          j = at(w, c, ka)
          if ( .not. behind(j) ) exit
          if ( e == 1 .and. all( [(behind(at(w, c, ks(k))), k = i + 1, ns)] ) ) then  ! all to the last end: the nearer end's
            if ( (y(1,j) - y(1,je))**2 + (y(2,j) - y(2,je))**2 > (y(1,j) - y(1,jo))**2 + (y(2,j) - y(2,jo))**2 ) exit
          endif
          if ( is_held(j) ) then
            y(:,j)    = y(:,je)
            behind(j) = .false.
            lost(j)   = .false.
            i = i + 1
          else
            call drop ( c, ka, e == 1 )
          endif
        enddo
      enddo
    end subroutine finish

    !> Rule 9 at the lost anchors of chain c not behind a mirror plane, in
    !> chain order: each to the tip of the front.
    subroutine recover ( c )
      integer(I4), intent(in) :: c
      logical, allocatable :: stays(:)
      integer(I4) :: m, k, j, a, b, i, ik
      real(R8)    :: p(2)
      logical     :: ok
      m = w%first(c+1) - w%first(c)
      do k = 0, m - 1
        j = at(w, c, k)
        if ( .not. w%anchor(j) .or. .not. lost(j) .or. behind(j) ) cycle
        call tip ( c, k, a, b, p, ok )
        if ( .not. ok ) cycle
        cw%tips = cw%tips + 1
        if ( allocated(stays) ) deallocate( stays )
        allocate( stays(a+1:b-1) )
        do i = a + 1, b - 1                           ! the held anchors there stay, where there is none the lost one
          stays(i) = w%anchor(at(w, c, i)) .and. is_held(at(w, c, i))
        enddo
        if ( .not. any(stays) ) stays(k) = .true.
        ik = b
        do i = b - 1, a + 1, -1
          j = at(w, c, i)
          if ( stays(i) ) then
            ik        = i
            y(:,j)    = p
            onlev(j)  = .true.
            capv(j)   = .false.
            lost(j)   = .false.
            behind(j) = .false.
          else
            lost(j) = .true.
          endif
        enddo
        do i = a + 1, b - 1
          if ( w%anchor(at(w, c, i)) .and. .not. stays(i) ) call drop ( c, modulo(i, m), ik < i )
        enddo
      enddo
    end subroutine recover

    !> The tip p of the front at the lost anchor at position k of chain c
    !> (rule 9), and the two nodes around it, at a and b (a negative one, or
    !> one past the chain's nodes, wraps: at()).
    subroutine tip ( c, k, a, b, p, ok )
      integer(I4), intent(in)  :: c, k
      integer(I4), intent(out) :: a, b
      real(R8),    intent(out) :: p(2)
      logical,     intent(out) :: ok
      integer(I4) :: m
      real(R8)    :: mx, my, bx, by, bn, s, s0, q(2)
      logical     :: more, zero, miss
      m  = w%first(c+1) - w%first(c)
      p  = 0.0_R8
      ok = .false.
      a  = k - 1
      do while ( k - a < m .and. lost(at(w, c, a)) )
        a = a - 1
      enddo
      b = k + 1
      do while ( b - a < m .and. lost(at(w, c, b)) )
        b = b + 1
      enddo
      do while ( b - a < m )
        mx = 0.5_R8*(y(1,at(w, c, a)) + y(1,at(w, c, b)))
        my = 0.5_R8*(y(2,at(w, c, a)) + y(2,at(w, c, b)))
        bx = mx - w%kp(1,at(w, c, k))
        by = my - w%kp(2,at(w, c, k))
        call farthest ( y(:,at(w, c, a)), y(:,at(w, c, b)), w%kp(1,at(w, c, k)), w%kp(2,at(w, c, k)), bx, by, &
                        share(c, a, b), p, ok )
        if ( ok ) then
          bn = sqrt(bx*bx + by*by)
          if ( .not. ( bn > 0.0_R8 ) ) return
          bx = bx/bn
          by = by/bn
          s0 = (p(1) - mx)*bx + (p(2) - my)*by
          s  = s0
          call slide ( mx, my, bx, by, s, s0 - h, s0 + h, zero, miss )
          q  = [ mx + s*bx, my + s*by ]
          if ( zero ) p = q
          return
        endif
        more = .false.                                ! the front does not join the two: one node farther out
        if ( w%closed(c) .or. a > 0 ) then
          a    = a - 1
          more = .true.
          do while ( k - a < m .and. lost(at(w, c, a)) )
            a = a - 1
          enddo
        endif
        if ( w%closed(c) .or. b < m - 1 ) then
          b    = b + 1
          more = .true.
          do while ( b - a < m .and. lost(at(w, c, b)) )
            b = b + 1
          enddo
        endif
        if ( .not. more ) return
      enddo
    end subroutine tip

    !> The front walked forward from its point nearest to g1 to the one
    !> nearest to g2: the place p of these two and of the vertices between
    !> with the least (p - k).b, the first of equal ones; not ok where the
    !> walk does not arrive, or where on a closed piece of the front it is
    !> longer than (fab + 1/2) times the piece, fab the share of the chain
    !> from A to B: it went round, past g2.
    subroutine farthest ( g1, g2, kx, ky, bx, by, fab, p, ok )
      real(R8), intent(in)  :: g1(2), g2(2), kx, ky, bx, by, fab
      real(R8), intent(out) :: p(2)
      logical,  intent(out) :: ok
      integer(I4) :: s, s1, s2, n, i
      real(R8)    :: t1, t2, d2, q(2), v(2), f, fp, wl, lc
      call Morph_AABB_Nearest ( tree, front, g1(1), g1(2), s, t1, p(1), p(2), d2 )
      call Morph_AABB_Nearest ( tree, front, g2(1), g2(2), s2, t2, q(1), q(2), d2 )
      fp = (p(1) - kx)*bx + (p(2) - ky)*by
      ok = .false.
      s1 = s
      wl = -t1*front%slen(s)
      do n = 1, front%ns + 1
        ok = s == s2 .and. ( n > 1 .or. t1 <= t2 )
        v  = q
        if ( .not. ok ) v = front%x(:,front%seg(2,s))
        f  = (v(1) - kx)*bx + (v(2) - ky)*by
        if ( f < fp ) then
          fp = f
          p  = v
        endif
        if ( ok ) then
          wl = wl + t2*front%slen(s)
          lc = 0.0_R8                                 ! the piece of the front the walk is on, if closed
          s  = s1
          do i = 1, front%ns
            lc = lc + front%slen(s)
            s  = front%next(s)
            if ( s == 0 .or. s == s1 ) exit
          enddo
          if ( s == s1 .and. wl > (fab + 0.5_R8)*lc ) ok = .false.
          return
        endif
        wl = wl + front%slen(s)
        s = front%next(s)
        if ( s == 0 ) return
      enddo
    end subroutine farthest

    !> The share of chain c from its position a to b (a negative one, or one
    !> past its nodes, wraps: at()) by the arc of the places X, over the
    !> chain's (a closed one's with its last side); 0 where that is not > 0.
    real(R8) function share ( c, a, b )
      integer(I4), intent(in) :: c, a, b
      real(R8), allocatable :: sab(:), sch(:)
      integer(I4) :: m
      m = w%first(c+1) - w%first(c) - 1               ! the last position; a closed chain's goes round to the first
      if ( w%closed(c) ) m = m + 1
      call arcs ( w%x, w, c, a, b, sab )
      call arcs ( w%x, w, c, 0, m, sch )
      share = 0.0_R8
      if ( sch(m) > 0.0_R8 ) share = sab(b-a)/sch(m)
    end function share

    !> The anchor at position ka of chain c goes with its side before it (or
    !> after it), counted (merged): the nodes of that side pass to the other
    !> span, whose u stretch over both; the anchor at the far end of the side
    !> takes the gone one's d0 and bend beyond, its reference ratio anew.
    subroutine drop ( c, ka, before )
      integer(I4), intent(in) :: c, ka
      logical,     intent(in) :: before
      integer(I4), allocatable :: kas(:), k0s(:), k1s(:)
      integer(I4) :: na, i, k0, k1, ja, j0, j1
      call anchors_of ( w, c, kas, k0s, k1s, na )
      i  = findloc( kas, ka, 1 )
      k0 = k0s(i)
      k1 = k1s(i)
      ja = at(w, c, ka)
      j0 = at(w, c, k0)
      j1 = at(w, c, k1)
      if ( before ) then
        call resample ( c, ka, k1-ka, k0, k1-k0 )
        if ( w%anchor(j0) ) then
          w%d0(3:4,j0) = w%d0(3:4,ja)
          call take_bend ( ja, 2, j0 )
          w%r0(j0) = 0.0_R8
        endif
      else
        call resample ( c, k0, ka-k0, k0, k1-k0 )
        if ( w%anchor(j1) ) then
          w%d0(1:2,j1) = w%d0(1:2,ja)
          call take_bend ( ja, 1, j1 )
          w%r0(j1) = 0.0_R8
        endif
      endif
      call no_anchor ( ja )
      fixed(ja) = .false.
      cw%merged = cw%merged + 1
    end subroutine drop

    !> The node j is an anchor no more.
    subroutine no_anchor ( j )
      integer(I4), intent(in) :: j
      w%anchor(j) = .false.
      w%r0(j)     = 0.0_R8
      w%d0(:,j)   = 0.0_R8
      call no_bend ( j, 1 )
      call no_bend ( j, 2 )
    end subroutine no_anchor

    !> The thin tips of chain c (rule 9): the half angle from the two
    !> directions d0, each turned toward its first neighbour at X.
    subroutine thin_tips ( c )
      integer(I4), intent(in) :: c
      integer(I4), allocatable :: ka(:), k0(:), k1(:)
      integer(I4) :: na, i, j, e, jj
      real(R8)    :: g(2), ex, ey
      call anchors_of ( w, c, ka, k0, k1, na )
      do i = 1, na
        j = at(w, c, ka(i))
        if ( w%inert(j) .or. behind(j) ) cycle
        do e = 1, 2
          jj   = at(w, c, ka(i) + 2*e - 3)
          g(e) = w%d0(2*e-1,j)*(w%x(1,jj) - w%x(1,j)) + w%d0(2*e,j)*(w%x(2,jj) - w%x(2,j))
        enddo
        if ( .not. ( abs(g(1)) > 0.0_R8 .and. abs(g(2)) > 0.0_R8 ) ) cycle
        ex = sign(1.0_R8, g(1))*w%d0(1,j) - sign(1.0_R8, g(2))*w%d0(3,j)
        ey = sign(1.0_R8, g(1))*w%d0(2,j) - sign(1.0_R8, g(2))*w%d0(4,j)
        thin(j) = 0.5_R8*sqrt(ex*ex + ey*ey) < THINSIN
      enddo
    end subroutine thin_tips

    !> Rule 9 before the spread: the nodes within 3h of a thin tip of chain c,
    !> and the lost ones beyond them, leave the polyline.
    subroutine near_thin ( c )
      integer(I4), intent(in) :: c
      integer(I4), allocatable :: ka(:), k0(:), k1(:)
      integer(I4) :: na, i, j, jj, e, k, kend
      call anchors_of ( w, c, ka, k0, k1, na )
      do i = 1, na
        j = at(w, c, ka(i))
        if ( .not. thin(j) ) cycle
        do e = 1, 2
          kend = k0(i)
          if ( e == 2 ) kend = k1(i)
          k = ka(i) + 2*e - 3
          do while ( k /= kend )
            jj = at(w, c, k)
            if ( .not. within ( y(:,jj), y(:,j) ) .and. .not. lost(jj) ) exit
            if ( .not. w%inert(jj) ) skip(jj) = .true.
            k = k + 2*e - 3
          enddo
        enddo
      enddo
    end subroutine near_thin

    !> Rule 9 after the spread: the nodes within 3h of a thin tip of chain c
    !> without lines stay on the chord.
    subroutine on_chord ( c )
      integer(I4), intent(in) :: c
      integer(I4), allocatable :: ka(:), k0(:), k1(:)
      integer(I4) :: na, i, j, jj, e, k, kend
      call anchors_of ( w, c, ka, k0, k1, na )
      do i = 1, na
        j = at(w, c, ka(i))
        if ( .not. thin(j) .or. hascrv(j) ) cycle
        do e = 1, 2
          kend = k0(i)
          if ( e == 2 ) kend = k1(i)
          k = ka(i) + 2*e - 3
          do while ( k /= kend )
            jj = at(w, c, k)
            if ( .not. within ( z(:,jj), y(:,j) ) ) exit
            chord(jj) = .true.
            k = k + 2*e - 3
          enddo
        enddo
      enddo
    end subroutine on_chord

    !> Is p within 3h of q?
    logical function within ( p, q )
      real(R8), intent(in) :: p(2), q(2)
      real(R8) :: dx, dy
      dx = p(1) - q(1)
      dy = p(2) - q(2)
      within = dx*dx + dy*dy < (RTHIN*h)*(RTHIN*h)
    end function within

    subroutine cut ( p )
      real(R8), intent(inout) :: p(2)
      real(R8)    :: v, bx, by, tx, ty
      integer(I4) :: kb
      if ( .not. hb ) return
      call body ( p(1), p(2), v, kb, bx, by, tx, ty )
      if ( v < 0.0_R8 ) then
        p(1) = bx
        p(2) = by
      endif
    end subroutine cut

    !> Is the place q on the bare part of an inert body (the propellant gone
    !> there), or with near nearer to it than to the front? bp its nearest
    !> point on the body.
    logical function is_inert ( q, near, bp )
      real(R8), intent(in)            :: q(2)
      logical,  intent(in)            :: near
      real(R8), intent(out), optional :: bp(2)
      real(R8)    :: v, bx, by, f, gx, gy
      integer(I4) :: kb
      logical     :: miss, beyond
      is_inert = .false.
      if ( present(bp) ) bp = q
      if ( .not. hbi ) return
      if ( present(casing) ) then
        call Morph_LS_Inert_Value ( q(1), q(2), ppi, uni, v, kb, bx, by, beyond, casing )
      else
        call Morph_LS_Inert_Value ( q(1), q(2), ppi, uni, v, kb, bx, by, beyond )
      endif
      if ( .not. near .and. .not. ( v <= ONBODY*h ) ) return
      call phi_at ( gath, q(1), q(2), f, gx, gy, miss )
      if ( miss ) f = far_phi ( q(1), q(2) )
      is_inert = f > ONBODY*h .and. ( v <= ONBODY*h .or. v <= f )
      if ( present(bp) .and. is_inert ) bp = [ bx, by ]
    end function is_inert

    real(R8) function far_phi ( qx, qy )
      real(R8), intent(in) :: qx, qy
      integer(I4) :: s
      real(R8)    :: t, px, py, d2
      call Morph_AABB_Nearest ( tree, front, qx, qy, s, t, px, py, d2 )
      far_phi = Morph_LS_Signed_Value ( front, qx, qy, s, t, px, py, d2 )
    end function far_phi

    subroutine after_spread ( j, miss )
      integer(I4), intent(in)  :: j
      logical,     intent(out) :: miss
      real(R8)    :: px, py, s, dp, da, bp(2)
      integer(I4) :: a, e
      logical     :: foot
      miss = .false.
      foot = .false.
      if ( nearj(j) > 0 ) then
        a  = nearj(j)
        e  = neare(j)
        s  = (z(1,j) - crv(1,e,a))*crv(3,e,a) + (z(2,j) - crv(2,e,a))*crv(4,e,a)
        px = crv(1,e,a) + s*crv(3,e,a)
        py = crv(2,e,a) + s*crv(4,e,a)
        dp = (px - z(1,j))**2 + (py - z(2,j))**2
        da = (y(1,a) - z(1,j))**2 + (y(2,a) - z(2,j))**2
        foot = .not. ( dp > da )
      endif
      if ( is_inert ( z(:,j), .true., bp ) ) then
        z(:,j) = bp
      else if ( foot ) then
        z(1,j) = px
        z(2,j) = py
      else if ( .not. chord(j) ) then
        px = z(1,j)
        py = z(2,j)
        call Morph_LS_Nodes_Newton ( gath, px, py, NEWTON2, miss )
        if ( .not. miss ) then
          z(1,j) = px
          z(2,j) = py
        endif
      endif
      call cut ( z(:,j) )
    end subroutine after_spread

    subroutine pass_nodes ( c, ks, ns, sl )
      integer(I4), intent(in)    :: c, ns
      integer(I4), intent(inout) :: ks(:)
      real(R8),    intent(inout) :: sl(:)
      integer(I4) :: m, nq, q, qb, k0, ka, k1, ka0, na, nb, k, dir, jold, jnew
      real(R8)    :: la, lb, da, db, r, r0, rl, ga, gb
      if ( ns < 2 ) return
      m  = w%first(c+1) - w%first(c)
      nq = ns - 1
      if ( w%closed(c) ) nq = ns
      do q = 1, nq
        qb = modulo(q, ns) + 1
        k0 = ks(q)
        ka = ks(q+1)
        if ( q < ns ) then
          k1 = ks(q+2)
        else
          k1 = ks(2) + m
        endif
        la   = sl(q)
        lb   = sl(qb)
        ka0  = ka
        jold = at(w, c, ka)
        r0   = w%r0(jold)
        rl   = 0.0_R8
        dir  = 0
        do
          na = ka - k0
          nb = k1 - ka
          da = la
          if ( na > 1 ) da = (1.0_R8 - w%u(at(w, c, ka-1)))*la
          db = lb
          if ( nb > 1 ) db = w%u(at(w, c, ka+1))*lb
          if ( .not. ( da > 0.0_R8 .and. db > 0.0_R8 ) ) exit
          r  = da/db
          rl = r
          if ( is_held(at(w, c, ka)) ) exit          ! the anchor stays on a held node
          if ( .not. ( r0 > 0.0_R8 ) ) then
            w%r0(jold) = r
            exit
          endif
          ga = (real(na, R8)/real(na+1, R8))*(real(max(nb-1, 1), R8)/real(max(nb, 2), R8))
          gb = (real(nb, R8)/real(nb+1, R8))*(real(max(na-1, 1), R8)/real(max(na, 2), R8))
          if ( dir >= 0 .and. r/r0 > 1.0_R8/ga ) then
            if ( nb == 1 ) then
              if ( ka == ka0 ) then
                call unite ( c, k0, ka, k1, la, lb, k1 )
                return
              endif
              exit
            endif
            call resample ( c, ka, nb, ka+1, nb-1 )
            call resample ( c, k0, na, k0, na+1 )
            ka = ka + 1
            w%u(at(w, c, ka)) = 0.0_R8
            dir = 1
            cycle
          endif
          if ( dir <= 0 .and. r/r0 < gb ) then
            if ( na == 1 ) then
              if ( ka == ka0 ) then
                call unite ( c, k0, ka, k1, la, lb, k0 )
                return
              endif
              exit
            endif
            call resample ( c, k0, na, k0, na-1 )
            call resample ( c, ka, nb, ka-1, nb+1 )
            ka = ka - 1
            w%u(at(w, c, ka)) = 0.0_R8
            dir = -1
            cycle
          endif
          exit
        enddo
        if ( ka /= ka0 ) then
          jnew = at(w, c, ka)
          w%anchor(jnew) = .true.
          fixed(jnew)    = .true.
          fixed(jold)    = .false.
          w%r0(jnew)     = rl
          w%d0(:,jnew)   = w%d0(:,jold)
          call take_bend ( jold, 1, jnew )
          call take_bend ( jold, 2, jnew )
          call no_anchor ( jold )
          w%kp(:,jnew)       = w%kp(:,jold)
          crv(:,:,jnew)      = crv(:,:,jold)
          hascrv(jnew)       = hascrv(jold)
          thin(jnew)         = thin(jold)
          do k = min(ka, ka0), max(ka, ka0)
            y(:, at(w, c, k)) = y(:, jold)
            skip(at(w, c, k)) = .false.
          enddo
          cw%passed = cw%passed + abs(ka - ka0)
          ks(q+1) = ka                                ! the next anchor's span starts here
          call Morph_LS_Nodes_Spread ( w, c, k0, ka, y, z, sl(q), skip )
          call Morph_LS_Nodes_Spread ( w, c, ka, k1, y, z, sl(qb), skip )
        endif
      enddo
    end subroutine pass_nodes

    !> The span of chain c from position ka0 with n sides, to the span from
    !> kb0 with n2 sides: its inner nodes take the old u at t = (k n)/n2.
    subroutine resample ( c, ka0, n, kb0, n2 )
      integer(I4), intent(in) :: c, ka0, n, kb0, n2
      real(R8), allocatable :: uo(:)
      integer(I4) :: k, j
      real(R8)    :: t
      allocate( uo(0:n) )
      uo(0) = 0.0_R8
      do k = 1, n - 1
        uo(k) = w%u(at(w, c, ka0+k))
      enddo
      uo(n) = 1.0_R8
      do k = 1, n2 - 1
        t = (real(k, R8)*real(n, R8))/real(n2, R8)       ! k <= n2 - 1: t <= n - n/n2, j + 1 <= n
        j = int(t)
        w%u(at(w, c, kb0+k)) = uo(j) + (uo(j+1) - uo(j))*(t - real(j, R8))
      enddo
    end subroutine resample

    !> The anchor at position ka of chain c goes (counted, merged), the side
    !> toward position kf having vanished: the last node passes too, or keeps
    !> its place where kf is a finished end; its bends and d0 pass as rule 7
    !> says.
    subroutine unite ( c, k0, ka, k1, la, lb, kf )
      integer(I4), intent(in) :: c, k0, ka, k1, kf
      real(R8),    intent(in) :: la, lb
      integer(I4) :: k, ja, j0, j1
      real(R8)    :: sm
      logical     :: last
      last = .true.
      if ( .not. w%closed(c) ) then
        if ( kf == 0 ) last = w%alive(1,c)
        if ( kf == w%first(c+1) - w%first(c) - 1 ) last = w%alive(2,c)
      endif
      ja = at(w, c, ka)
      j0 = at(w, c, k0)
      j1 = at(w, c, k1)
      if ( .not. last ) then
        do k = 1, ka - k0 - 1
          w%u(at(w, c, k0+k)) = (w%u(at(w, c, k0+k))*la)/(la + lb)
        enddo
        w%u(ja) = la/(la + lb)
        do k = 1, k1 - ka - 1
          w%u(at(w, c, ka+k)) = (la + w%u(at(w, c, ka+k))*lb)/(la + lb)
        enddo
      else if ( kf == k0 ) then
        call resample ( c, ka, k1-ka, k0, k1-k0 )
        w%r0(j0) = 0.0_R8
      else
        call resample ( c, k0, ka-k0, k0, k1-k0 )
        w%r0(j1) = 0.0_R8
      endif
      if ( w%anchor(j0) .and. .not. w%bend_on(2,j0) ) call take_bend ( ja, 2, j0 )
      if ( w%anchor(j1) .and. .not. w%bend_on(1,j1) ) call take_bend ( ja, 1, j1 )
      if ( ka - k0 == 1 .and. w%anchor(j0) ) then
        w%d0(3:4,j0) = w%d0(3:4,ja)
        call take_bend ( ja, 2, j0 )
      endif
      if ( k1 - ka == 1 .and. w%anchor(j1) ) then
        w%d0(1:2,j1) = w%d0(1:2,ja)
        call take_bend ( ja, 1, j1 )
      endif
      call no_anchor ( ja )
      cw%merged = cw%merged + 1
      if ( last ) then
        fixed(ja) = .false.                           ! it moves with the merged span in this step
        call Morph_LS_Nodes_Spread ( w, c, k0, k1, y, z, sm, skip )
      endif
    end subroutine unite

    !> The node j2 takes the bend of side e of the node j1 as its own bend of
    !> side e.
    subroutine take_bend ( j1, e, j2 )
      integer(I4), intent(in) :: j1, e, j2
      w%bend_on(e,j2)  = w%bend_on(e,j1)
      w%bend_cvx(e,j2) = w%bend_cvx(e,j1)
      w%bend_x(:,e,j2) = w%bend_x(:,e,j1)
      w%bend_n(:,e,j2) = w%bend_n(:,e,j1)
    end subroutine take_bend

    !> No bend on side e of the node j.
    subroutine no_bend ( j, e )
      integer(I4), intent(in) :: j, e
      w%bend_on(e,j)  = .false.
      w%bend_cvx(e,j) = .false.
      w%bend_x(:,e,j) = 0.0_R8
      w%bend_n(:,e,j) = 0.0_R8
    end subroutine no_bend

  end subroutine Morph_LS_Nodes_Step

end module Morph_LS_Nodes

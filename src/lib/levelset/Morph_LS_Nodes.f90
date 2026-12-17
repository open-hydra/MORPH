!>@brief The wall nodes of the regression in 2-D: chains of nodes kept on the
!> zero level of phi, slid along the inert bodies, spread along each span by
!> their arc coordinate, with anchors at the sharp edges of the solid.
!>
!> THE NODES (morph_ls_nodes_t). Chains of nodes in order, chain c from node
!> first(c) to first(c+1) - 1, open or closed. An open chain's two ends are
!> its contact nodes, on an inert body (the casing or a plane), alive until
!> their patch is consumed. Anchors, never at an open end, split a chain
!> into spans: an open chain from end to anchor, anchor to anchor and anchor
!> to end; a closed chain from anchor to the next, through the end of the
!> list, or without anchors from its first node round to it. Each node keeps
!> u, its arc coordinate in its span, from 0 to 1, set at the start
!> (Morph_LS_Nodes_Init). A node is inert when it lies on an inert body where
!> the propellant is gone (it moves only with its span). For the crests
!> (rule 8) the nodes keep h, the grid's spacing, and each anchor its two
!> bends, d0 and kp: with x, u, r0, alive and inert, what a restart keeps.
!>
!> PHI AT A POINT. The bicubic of the gathered phi (Morph_LS_Fill_Gather,
!> Morph_LS_Fill_Eval), the same on every rank. Where it reads a node not
!> gathered, far from the zero level, phi takes the signed distance from the
!> front (Morph_LS_Distance; phi only grows at a fixed point, so its sign
!> there is the front's): used only to tell inert nodes.
!>
!> A STEP (Morph_LS_Nodes_Step), ds the stroke since the last step, h the
!> grid's spacing:
!>  1. each node neither inert nor an open end: Newton on phi from S, its
!>     place X (an anchor: kp, its K of the step before), 5 steps
!>     p = p - (v/g2) g, g2 = gx gx + gy gy, a step skipped where
!>     g2 <= 1e-14; Y the result, the node on the level. A stencil not
!>     gathered: Y = X, counted (missing). |Y - S| > 3 ds: Y = S + (Y - S)
!>     (3 ds / |Y - S|), counted (capped);
!>  2. each alive open end: Newton along the tangent t of the body that gives
!>     phi_I there (Morph_LS_Inert_Value; the casing's segment, a plane's
!>     (-uy, ux)): q = X + s t, s = s - v/(g.t) where |g.t| > 1e-7, s kept in
!>     [-3 ds, 3 ds], 6 steps; alive if then |v| < 1e-3 h, else it stays at
!>     X and dies (consumed, counted); a stencil not gathered: it stays,
!>     counted (missing);
!> 2b. the crests (rule 8): each anchor on the level or capped after step 1
!>     may take the crossing of its two sides' lines; then each of them
!>     takes kp = its Y of steps 1 and 2 (K), cut as in step 3;
!>  3. the cut: each node with phi_I < 0 goes to its nearest point on the body
!>     that gives phi_I;
!>  4. each span: its inner nodes to the points u S of the polyline of its
!>     nodes, S its length, by linear interpolation along the cumulated arc
!>     (sqrt(dx dx + dy dy) per side; between the arcs a and b of a side from
!>     p to q, the point ((qx - px)/(b - a))(t - a) + px, likewise y, as
!>     numpy.interp; the side is the first whose end arc is >= t; a side of
!>     length zero gives p); the span's two ends stay;
!>  5. an inner node is inert if phi_I <= 1e-3 h and phi > 1e-3 h there: it
!>     goes to its nearest point on the body; else a node near a crossed
!>     anchor (rule 8) goes to its foot P on its side's line, unless
!>     |P - Z|^2 > |Y - Z|^2 (Z its place after the spread, Y the anchor's);
!>     the others, Newton, 2 steps; the cut again; the ends of the spans
!>     (anchors, open ends, the first node of a closed chain without
!>     anchors) take Y of steps 1 to 3;
!>  6. inert recomputed at the final places;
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
!>     instead: A's inner u become (u LA)/(LA + LB), the anchor LA/(LA + LB),
!>     B's (LA + u LB)/(LA + LB), counted (merged), and the chain's other
!>     anchors wait for the next step. After passings: the anchor's
!>     reference is the last R; the new anchor and the nodes passed take the
!>     old anchor's Y, the anchor flags and the fixed nodes follow, and the
!>     two spans are spread again from Y. An anchor whose dA or dB is not
!>     > 0 is skipped; a reference not > 0 is set to R, no passing. The new
!>     anchor takes the old one's bends, d0, kp and lines (rule 8). At a
!>     union, the anchor at the far end of A takes the removed anchor's bend
!>     after it where it has none, likewise the anchor at the far end of B
!>     its bend before it; where A has one side, the anchor at its far end
!>     takes the removed anchor's d0 and bend after it, likewise where B
!>     has one side (d0 and bend before it); the removed anchor keeps none.
!>     Hold is an optional flag per node (a corner of the caller's mesh
!>     blocks), refused at an open end. An anchor on a held node stays on it:
!>     no node passes across it, and it does not go (no union there). A held
!>     node that is not an anchor moves with its span like the others, until
!>     a passing brings an anchor onto it: the passing stops there. A union
!>     whose giver ends on a held node, or at an open end of the chain still
!>     alive after step 2, passes the last node too: the other span's u
!>     resampled on one side more, the merged span spread again from Y. Kept
!>     at its place it would stay a sliver beside that node or end, across
!>     which no node passes, and beside a plane it can land on it on the gas
!>     side, where it is taken as inert, and fold the chain;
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
!>     side's line, P = c + ((Z - c).d) d.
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
  !> node is not gathered (or the point is far, or the gather empty).
  pure subroutine phi_at ( gath, px, py, v, gx, gy, miss )
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: px, py
    real(R8),                     intent(out) :: v, gx, gy
    logical,                      intent(out) :: miss
    integer(I4) :: why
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
  !> Also its length, sl.
  pure subroutine Morph_LS_Nodes_Spread ( nodes, c, k0, k1, y, z, sl )
    type(morph_ls_nodes_t), intent(in)    :: nodes
    integer(I4),            intent(in)    :: c, k0, k1
    real(R8),               intent(in)    :: y(:,:)
    real(R8),               intent(inout) :: z(:,:)
    real(R8),               intent(out)   :: sl
    real(R8), allocatable :: s(:)
    integer(I4) :: k, j, a, b, m
    real(R8)    :: t
    m = k1 - k0
    call arcs ( y, nodes, c, k0, k1, s )
    sl = s(m)
    j  = 0
    do k = 1, m - 1
      t = nodes%u(at(nodes, c, k0+k)) * sl
      do while ( j < m - 1 .and. s(j+1) < t )
        j = j + 1
      enddo
      a = at(nodes, c, k0+j)
      b = at(nodes, c, k0+j+1)
      if ( s(j+1) > s(j) ) then
        z(1, at(nodes, c, k0+k)) = ((y(1,b) - y(1,a))/(s(j+1) - s(j)))*(t - s(j)) + y(1,a)
        z(2, at(nodes, c, k0+k)) = ((y(2,b) - y(2,a))/(s(j+1) - s(j)))*(t - s(j)) + y(2,a)
      else
        z(:, at(nodes, c, k0+k)) = y(:,a)
      endif
    enddo
  end subroutine Morph_LS_Nodes_Spread


  !> One step of the wall nodes (the header's rules). gath the gather of phi,
  !> front and tree its zero level and the tree built from it (the sign far
  !> from it), ds > 0 the stroke since the last step, merge the passing of
  !> nodes across the anchors (rule 7); the inert bodies as in Morph_LS_Inert_Field; hold(nn) marks
  !> the nodes an anchor stays on once there (rule 7). Refused, nodes
  !> and cnt untouched: nodes not initialised, plane points without normals
  !> or the other way round, planes that are not (2, n) of the same size,
  !> hold not one flag per node (MORPH_ERR_SHAPE); ds not finite or not positive, a gather whose h is
  !> not the nodes' h, an empty front, a tree not built from a front of its
  !> size, an empty casing, a plane point or normal not finite, a normal of
  !> length zero, an open chain without casing or planes, hold set at an
  !> open end (MORPH_ERR_INPUT).
  subroutine Morph_LS_Nodes_Step ( nodes, gath, front, tree, ds, merge, cnt, status, casing, plane_p, plane_n, hold )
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
    logical,                      intent(in), optional :: hold(:)
    type(morph_ls_nodes_t) :: w
    type(morph_ls_nodes_count_t) :: cw
    real(R8),    allocatable :: pp(:,:), un(:,:), y(:,:), z(:,:), sl(:), yk(:,:), crv(:,:,:), neard2(:)
    logical,     allocatable :: endn(:), iq(:), fixed(:), onlev(:), capv(:), hascrv(:)
    integer(I4), allocatable :: ks(:), nearj(:), neare(:)
    integer(I4) :: np, bad, c, j, ns, q, nmiss, ncap, ncons
    real(R8)    :: lim, h
    logical     :: hb, fm, fc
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
    np = 0
    if ( present(plane_p) ) then
      if ( size(plane_p,1) /= 2 .or. size(plane_n,1) /= 2 .or. size(plane_p,2) /= size(plane_n,2) ) then
        write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'wall nodes: plane points ', size(plane_p,1), ' x ', &
              size(plane_p,2), ' and normals ', size(plane_n,1), ' x ', size(plane_n,2), ', not (2, n) and (2, n)'
        call status%fail ( MORPH_ERR_SHAPE, msg )
        return
      endif
      np = size(plane_p,2)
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
    hb = present(casing) .or. np > 0
    if ( .not. hb .and. .not. all(nodes%closed) ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: an open chain needs the casing or a plane for its ends' )
      return
    endif

    w   = nodes
    cw  = cnt
    lim = 3.0_R8*ds
    h   = gath%h
    allocate( y(2,w%nn), z(2,w%nn), endn(w%nn), iq(w%nn), fixed(w%nn), onlev(w%nn), capv(w%nn) )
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

    ! 1. Newton from X (an anchor from kp)
    y = w%x
    onlev = .false.
    capv  = .false.
    nmiss = 0
    ncap  = 0
    !$omp parallel do private(j,fm,fc) reduction(+:nmiss,ncap)
    do j = 1, w%nn
      if ( .not. w%inert(j) .and. .not. endn(j) ) then
        call first_newton ( j, fm, fc )
        if ( fm ) nmiss = nmiss + 1
        if ( fc ) ncap = ncap + 1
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
    ! 2b. the crests (rule 8), then kp
    yk     = y
    hascrv = .false.
    crv    = 0.0_R8
    do c = 1, w%nch
      call crests ( c )
    enddo
    do j = 1, w%nn
      if ( w%anchor(j) .and. ( onlev(j) .or. capv(j) ) ) then
        w%kp(:,j) = yk(:,j)
        call cut ( w%kp(:,j) )
      endif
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
        call Morph_LS_Nodes_Spread ( w, c, ks(q), ks(q+1), y, z, sl(q) )
      enddo
      if ( merge ) call pass_nodes ( c, ks, ns, sl )
    enddo
    ! the inner nodes near a crossed anchor (rule 8)
    nearj  = 0
    neare  = 0
    neard2 = 0.0_R8
    do c = 1, w%nch
      call nearby ( c )
    enddo
    ! 5. inner nodes after the spread
    iq = .false.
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
      w%inert(j) = is_inert ( z(1,j), z(2,j) )
    enddo
    !$omp end parallel do
    w%x = z
    cw%missing  = cw%missing + nmiss
    cw%capped   = cw%capped + ncap
    cw%consumed = cw%consumed + ncons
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

    subroutine contact ( c, e, j )
      integer(I4), intent(in) :: c, e, j
      real(R8)    :: v, bx, by, tx, ty, s, qx, qy, gx, gy, gt
      integer(I4) :: kb, it
      logical     :: miss
      y(:,j) = w%x(:,j)
      if ( .not. w%alive(e,c) ) return
      call body ( w%x(1,j), w%x(2,j), v, kb, bx, by, tx, ty )
      if ( kb == 0 ) return
      s  = 0.0_R8
      qx = w%x(1,j)
      qy = w%x(2,j)
      do it = 1, NCONTACT
        call phi_at ( gath, qx, qy, v, gx, gy, miss )
        if ( miss ) then
          nmiss = nmiss + 1
          return
        endif
        gt = gx*tx + gy*ty
        if ( abs(gt) > GTMIN ) s = s - v/gt
        s  = min( max( s, -lim ), lim )
        qx = w%x(1,j) + s*tx
        qy = w%x(2,j) + s*ty
      enddo
      call phi_at ( gath, qx, qy, v, gx, gy, miss )
      if ( miss ) then
        nmiss = nmiss + 1
        return
      endif
      if ( abs(v) < 1.0e-3_R8*h ) then
        y(1,j) = qx
        y(2,j) = qy
      else
        w%alive(e,c) = .false.
        ncons = ncons + 1
      endif
    end subroutine contact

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

    logical function is_inert ( qx, qy )
      real(R8), intent(in) :: qx, qy
      real(R8)    :: v, bx, by, tx, ty, f, gx, gy
      integer(I4) :: kb
      logical     :: miss
      is_inert = .false.
      if ( .not. hb ) return
      call body ( qx, qy, v, kb, bx, by, tx, ty )
      if ( .not. ( v <= 1.0e-3_R8*h ) ) return
      call phi_at ( gath, qx, qy, f, gx, gy, miss )
      if ( miss ) f = far_phi ( qx, qy )
      is_inert = f > 1.0e-3_R8*h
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
      real(R8)    :: v, bx, by, tx, ty, px, py, s, dp, da
      integer(I4) :: kb, a, e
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
      if ( is_inert ( z(1,j), z(2,j) ) ) then
        call body ( z(1,j), z(2,j), v, kb, bx, by, tx, ty )
        z(1,j) = bx
        z(2,j) = by
      else if ( foot ) then
        z(1,j) = px
        z(2,j) = py
      else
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
          if ( present(hold) ) then
            if ( hold(at(w, c, ka)) ) exit          ! the anchor stays on a held node
          endif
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
          w%anchor(jold) = .false.
          fixed(jold)    = .false.
          w%anchor(jnew) = .true.
          fixed(jnew)    = .true.
          w%r0(jold)     = 0.0_R8
          w%r0(jnew)     = rl
          w%d0(:,jnew)       = w%d0(:,jold)
          w%d0(:,jold)       = 0.0_R8
          w%bend_on(:,jnew)  = w%bend_on(:,jold)
          w%bend_cvx(:,jnew) = w%bend_cvx(:,jold)
          w%bend_x(:,:,jnew) = w%bend_x(:,:,jold)
          w%bend_n(:,:,jnew) = w%bend_n(:,:,jold)
          call no_bend ( jold, 1 )
          call no_bend ( jold, 2 )
          w%kp(:,jnew)       = w%kp(:,jold)
          crv(:,:,jnew)      = crv(:,:,jold)
          hascrv(jnew)       = hascrv(jold)
          do k = min(ka, ka0), max(ka, ka0)
            y(:, at(w, c, k)) = y(:, jold)
          enddo
          cw%passed = cw%passed + abs(ka - ka0)
          ks(q+1) = ka                                ! the next anchor's span starts here
          call Morph_LS_Nodes_Spread ( w, c, k0, ka, y, z, sl(q) )
          call Morph_LS_Nodes_Spread ( w, c, ka, k1, y, z, sl(qb) )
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
        t = (real(k, R8)*real(n, R8))/real(n2, R8)       ! k <= n2 - 1 and n2 = n +- 1: t <= n - 1/2
        j = int(t)
        w%u(at(w, c, kb0+k)) = uo(j) + (uo(j+1) - uo(j))*(t - real(j, R8))
      enddo
    end subroutine resample

    !> The anchor at position ka of chain c goes; the u of the two spans
    !> keep their places, or the last node passes too where the giver's
    !> other end (position kf) is held or an open end alive (counted,
    !> merged); its bends and d0 pass as rule 7 says.
    subroutine unite ( c, k0, ka, k1, la, lb, kf )
      integer(I4), intent(in) :: c, k0, ka, k1, kf
      real(R8),    intent(in) :: la, lb
      integer(I4) :: k, ja, j0, j1
      real(R8)    :: sm
      logical     :: last
      last = .false.
      if ( present(hold) ) last = hold(at(w, c, kf))
      if ( .not. w%closed(c) ) then                                      ! an open end: no hold there
        if ( kf == 0 ) last = w%alive(1,c)
        if ( kf == w%first(c+1) - w%first(c) - 1 ) last = w%alive(2,c)
      endif
      if ( .not. last ) then
        do k = 1, ka - k0 - 1
          w%u(at(w, c, k0+k)) = (w%u(at(w, c, k0+k))*la)/(la + lb)
        enddo
        w%u(at(w, c, ka)) = la/(la + lb)
        do k = 1, k1 - ka - 1
          w%u(at(w, c, ka+k)) = (la + w%u(at(w, c, ka+k))*lb)/(la + lb)
        enddo
      else if ( kf == k0 ) then
        call resample ( c, ka, k1-ka, k0, k1-k0 )
      else
        call resample ( c, k0, ka-k0, k0, k1-k0 )
      endif
      w%anchor(at(w, c, ka)) = .false.
      w%r0(at(w, c, ka))     = 0.0_R8
      cw%merged = cw%merged + 1
      ja = at(w, c, ka)
      j0 = at(w, c, k0)
      j1 = at(w, c, k1)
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
      w%d0(:,ja) = 0.0_R8
      call no_bend ( ja, 1 )
      call no_bend ( ja, 2 )
      if ( last ) then
        fixed(ja) = .false.                           ! it moves with the merged span in this step
        call Morph_LS_Nodes_Spread ( w, c, k0, k1, y, z, sm )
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

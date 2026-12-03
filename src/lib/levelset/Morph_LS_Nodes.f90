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
!> the propellant is gone (it moves only with its span).
!>
!> PHI AT A POINT. The bicubic of the gathered phi (Morph_LS_Fill_Gather,
!> Morph_LS_Fill_Eval), the same on every rank. Where it reads a node not
!> gathered, far from the zero level, phi takes the signed distance from the
!> front (Morph_LS_Distance; phi only grows at a fixed point, so its sign
!> there is the front's): used only to tell inert nodes.
!>
!> A STEP (Morph_LS_Nodes_Step), ds the stroke since the last step, h the
!> grid's spacing:
!>  1. each node neither inert nor an open end: Newton on phi from its place
!>     X, 5 steps p = p - (v/g2) g, g2 = gx gx + gy gy, a step skipped where
!>     g2 <= 1e-14; Y the result. A stencil not gathered: Y = X, counted
!>     (missing). |Y - X| > 3 ds: Y = X + (Y - X) (3 ds / |Y - X|), counted
!>     (capped);
!>  2. each alive open end: Newton along the tangent t of the body that gives
!>     phi_I there (Morph_LS_Inert_Value; the casing's segment, a plane's
!>     (-uy, ux)): q = X + s t, s = s - v/(g.t) where |g.t| > 1e-7, s kept in
!>     [-3 ds, 3 ds], 6 steps; alive if then |v| < 1e-3 h, else it stays at
!>     X and dies (consumed, counted); a stencil not gathered: it stays,
!>     counted (missing);
!>  3. the cut: each node with phi_I < 0 goes to its nearest point on the body
!>     that gives phi_I;
!>  4. each span: its inner nodes to the points u S of the polyline of its
!>     nodes, S its length, by linear interpolation along the cumulated arc
!>     (sqrt(dx dx + dy dy) per side; between the arcs a and b of a side from
!>     p to q, the point ((qx - px)/(b - a))(t - a) + px, likewise y, as
!>     numpy.interp; the side is the first whose end arc is >= t; a side of
!>     length zero gives p); the span's two ends stay;
!>  5. an inner node is inert if phi_I <= 1e-3 h and phi > 1e-3 h there: it
!>     goes to its nearest point on the body; the others, Newton, 2 steps; the
!>     cut again; the ends of the spans (anchors, open ends, the first node of
!>     a closed chain without anchors) take Y of steps 1 to 3;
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
!>     > 0 is skipped; a reference not > 0 is set to R, no passing.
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

  type, public :: morph_ls_nodes_t
    integer(I4) :: nn = 0                       !> nodes
    integer(I4) :: nch = 0                      !> chains
    real(R8),    allocatable :: x(:,:)          !> (2, nn) the places
    integer(I4), allocatable :: first(:)        !> (nch + 1) chain c: nodes first(c) .. first(c+1) - 1
    logical,     allocatable :: closed(:)       !> (nch)
    logical,     allocatable :: anchor(:)       !> (nn)
    logical,     allocatable :: inert(:)        !> (nn)
    real(R8),    allocatable :: u(:)            !> (nn) the arc coordinate in its span
    real(R8),    allocatable :: r0(:)           !> (nn) at an anchor, the reference ratio of its contact sides
    logical,     allocatable :: alive(:,:)      !> (2, nch) the two ends of an open chain
  end type morph_ls_nodes_t

  !> What fired in a step (added to by each call).
  type, public :: morph_ls_nodes_count_t
    integer(I4) :: missing = 0, capped = 0, consumed = 0, merged = 0, passed = 0
  end type morph_ls_nodes_count_t

  public :: Morph_LS_Nodes_Init, Morph_LS_Nodes_Step, Morph_LS_Nodes_Newton, Morph_LS_Nodes_Spread

contains

  !> The nodes from places x(2, nn), chains first(nch + 1), closed(nch) and
  !> anchors(nn); u from the places (each span: the cumulated arc over its
  !> length; j/m for a span of length zero, m its sides); every open end
  !> alive, no node inert. Refused, nodes untouched: shapes that do not match
  !> (MORPH_ERR_SHAPE); a place not finite, chains that do not cover 1..nn in
  !> order, an open chain of fewer than 2 nodes or a closed one of fewer than
  !> 3, an anchor at an open end (MORPH_ERR_INPUT).
  subroutine Morph_LS_Nodes_Init ( nodes, x, first, closed, anchor, status )
    type(morph_ls_nodes_t), intent(inout) :: nodes
    real(R8),               intent(in)    :: x(:,:)
    integer(I4),            intent(in)    :: first(:)
    logical,                intent(in)    :: closed(:), anchor(:)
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
    w%x      = x
    w%first  = first
    w%closed = closed
    w%anchor = anchor
    allocate( w%inert(nn), w%u(nn), w%alive(2,nch), w%r0(nn) )
    w%inert = .false.
    w%alive = .true.
    w%u     = 0.0_R8
    w%r0    = 0.0_R8
    do c = 1, nch
      call set_u ( w, c )
      call set_r0 ( w, c )
    enddo
    nodes = w
  end subroutine Morph_LS_Nodes_Init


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
  !> nodes across the anchors (rule 7); the inert bodies as in Morph_LS_Inert_Field. Refused, nodes
  !> and cnt untouched: nodes not initialised, plane points without normals
  !> or the other way round, planes that are not (2, n) of the same size
  !> (MORPH_ERR_SHAPE); ds not finite or not positive, an empty front, a tree
  !> not built from a front of its size, an empty casing, a plane point or
  !> normal not finite, a normal of length zero, an open chain without
  !> casing or planes (MORPH_ERR_INPUT).
  subroutine Morph_LS_Nodes_Step ( nodes, gath, front, tree, ds, merge, cnt, status, casing, plane_p, plane_n )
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
    type(morph_ls_nodes_t) :: w
    type(morph_ls_nodes_count_t) :: cw
    real(R8),    allocatable :: pp(:,:), un(:,:), y(:,:), z(:,:), sl(:)
    logical,     allocatable :: endn(:), iq(:), fixed(:)
    integer(I4), allocatable :: ks(:)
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
    if ( .not. ( ds > 0.0_R8 .and. ds <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'wall nodes: the stroke ds is not finite and positive' )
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
    allocate( y(2,w%nn), z(2,w%nn), endn(w%nn), iq(w%nn), fixed(w%nn) )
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

    ! 1. Newton from X
    y = w%x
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
      real(R8) :: px, py, dx, dy, d
      capd = .false.
      px = w%x(1,j)
      py = w%x(2,j)
      call Morph_LS_Nodes_Newton ( gath, px, py, NEWTON1, miss )
      if ( miss ) return
      dx = px - w%x(1,j)
      dy = py - w%x(2,j)
      d  = sqrt(dx*dx + dy*dy)
      if ( d > lim ) then
        capd = .true.
        px = w%x(1,j) + dx*(lim/d)
        py = w%x(2,j) + dy*(lim/d)
      endif
      y(1,j) = px
      y(2,j) = py
    end subroutine first_newton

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
      real(R8)    :: v, bx, by, tx, ty, px, py
      integer(I4) :: kb
      miss = .false.
      if ( is_inert ( z(1,j), z(2,j) ) ) then
        call body ( z(1,j), z(2,j), v, kb, bx, by, tx, ty )
        z(1,j) = bx
        z(2,j) = by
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
          if ( .not. ( r0 > 0.0_R8 ) ) then
            w%r0(jold) = r
            exit
          endif
          ga = (real(na, R8)/real(na+1, R8))*(real(max(nb-1, 1), R8)/real(max(nb, 2), R8))
          gb = (real(nb, R8)/real(nb+1, R8))*(real(max(na-1, 1), R8)/real(max(na, 2), R8))
          if ( dir >= 0 .and. r/r0 > 1.0_R8/ga ) then
            if ( nb == 1 ) then
              if ( ka == ka0 ) then
                call unite ( c, k0, ka, k1, la, lb )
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
                call unite ( c, k0, ka, k1, la, lb )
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
    !> keep their places (counted, merged).
    subroutine unite ( c, k0, ka, k1, la, lb )
      integer(I4), intent(in) :: c, k0, ka, k1
      real(R8),    intent(in) :: la, lb
      integer(I4) :: k
      do k = 1, ka - k0 - 1
        w%u(at(w, c, k0+k)) = (w%u(at(w, c, k0+k))*la)/(la + lb)
      enddo
      w%u(at(w, c, ka)) = la/(la + lb)
      do k = 1, k1 - ka - 1
        w%u(at(w, c, ka+k)) = (la + w%u(at(w, c, ka+k))*lb)/(la + lb)
      enddo
      w%anchor(at(w, c, ka)) = .false.
      w%r0(at(w, c, ka))     = 0.0_R8
      cw%merged = cw%merged + 1
    end subroutine unite

  end subroutine Morph_LS_Nodes_Step

end module Morph_LS_Nodes

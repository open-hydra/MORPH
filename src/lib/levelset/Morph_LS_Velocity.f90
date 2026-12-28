!>@brief The speed of the level set in the band, from a speed carried by the
!> segments of a front (Morph_LS_Distance): linear along each segment, its
!> slope from the neighbours or from the sides of a wall, extended to the
!> nodes of the band from their nearest point on the front.
!>
!> THE SPEED ON THE FRONT. Each segment s carries a value val(s), the mean of
!> the speed along it, and a slope g(s) along the arc
!> (Morph_LS_Velocity_Slopes). With both neighbours, prev(s) and next(s),
!>   g(s) = (val(next) - val(prev)) / ((0.5 L(prev) + L(s)) + 0.5 L(next)),
!> the difference of their values over the arc between their centres; with
!> one, (val(next) - val(s)) / (0.5 L(s) + 0.5 L(next)) or
!> (val(s) - val(prev)) / (0.5 L(prev) + 0.5 L(s)); with none, 0. A neighbour
!> across a break vertex does not count: a slope never crosses an anchor, the
!> edge of a patch or an interface between materials. At the point of
!> parameter t on s the speed is val(s) + g(s) ((t - 0.5) L(s))
!> (Morph_LS_Velocity_At), whose mean along s is val(s); with bounds, raised
!> to lo(s) where below it, then lowered to hi(s) where above it (a bound
!> that is a NaN does not bind).
!>
!> THE SPEED FROM A WALL (Morph_LS_Velocity_Wall). The wall is chains of
!> nodes xw(2, nn), chain c the nodes first(c) .. first(c+1) - 1; its sides
!> in chain order, chain after chain: of an open chain node k to k+1, of a
!> closed one also its last node to its first. Side k carries V(k), the
!> speed at its middle; e is its vector and L = sqrt(e.e) its length. A side
!> with L = 0 (its two nodes coincide) is left out of all that follows: the
!> sides before and after it are neighbours of each other. With p and n the
!> sides before and after a side in its chain (around a closed one; a side
!> is not its own neighbour), dp = 0.5 (L(p) + L) and dn = 0.5 (L + L(n))
!> the arcs between the middles,
!>   ql = (V - V(p)) / dp,  qr = (V(n) - V) / dn,
!>   qc = (V(n) - V(p)) / (dp + dn),
!> the side's slope sl is: with both neighbours, where ql and qr are > 0
!> the least of 2 ql, 2 qr and qc, where both are < 0 the largest of them,
!> else 0 (flat at an extremum and beside a jump); with one neighbour or
!> none 0 (a chain's end side is flat: one difference cannot tell a slope
!> from a jump). Its bounds wlo and whi are the least and the largest of V
!> and its neighbours' values. The side's line at the parameter t is
!> V + sl ((t - 0.5) L), raised to wlo where below it, then lowered to whi
!> where above it: it never leaves the values of the side and its
!> neighbours.
!> A segment s of the front takes the side nearest to its middle
!> 0.5 (a + b) (Morph_LS_Seg_Closest: the least d2, the first among equal
!> ones), t the foot's parameter on it: val(s) is the side's line at t;
!> g(s) = sl (tu(s).(e/L)), the slope seen along the segment, where
!> 0 < t < 1, and 0 where the foot is an end of the side; lo(s) = wlo and
!> hi(s) = whi, the bounds of the speed read on s. A segment that finds no
!> side (no side with a length, or a distance that is not finite) is refused.
!> Every segment is computed on its own, so the bits do not depend on the
!> number of threads.
!>
!> THE LIMITED SLOPES (limited = .true.), for values that may jump from one
!> segment to the next without a break vertex between them; a value is
!> taken at its segment's middle. With both neighbours, dl = val(s) -
!> val(prev) and dr = val(next) - val(s): the slope of THE SPEED ON THE
!> FRONT, 0 where dl and dr have not the same sign (an extremum, a segment
!> beside a jump), else at most 2 min(|dl|, |dr|)/L(s) in size: the line on
!> the segment does not leave the values of its two neighbours. THE END
!> SIDES, with one neighbour j: one difference cannot tell a slope from a
!> jump. With m the other neighbour of j (not across a break vertex), d1
!> and d2 the arcs between the middles of s and j and of j and m,
!>   q1 = (val(s) - val(j))/d1,  q2 = (val(j) - val(m))/d2,
!>   q  = q1 + (q1 - q2) (d1/(d1 + d2)),
!> the slope at the middle of s, toward the end, of the parabola through the
!> three values: 0 where there is no m or q1, q2 and q have not the same
!> sign (a jump after a flat stretch, a parabola that turns), and at most
!> 2 min(|q2|, |val(s) - val(j)|/L(s), |val(s)|/L(s)) in size: no more than
!> twice the slope before it (a jump after a slope is cut to that), the
!> line's inner end between val(j) and val(s), and no value of the line of
!> the other sign than val(s) (but for the rounding). Toward the end the
!> line leaves val(s) by |val(s) - val(j)| at most.
!>
!> THE VERTEX RULE (Morph_LS_Velocity_Vertex). A nearest point at a vertex v
!> where the segment si comes in and so goes out (t = 1 on si with a next, or
!> t = 0 on so with a prev) goes to the side of the bisector:
!>   q' = (qx - vx) (tu1(si) + tu1(so)) + (qy - vy) (tu2(si) + tu2(so)),
!> so with t = 0 when q' > 0, si with t = 1 when q' < 0, the smaller of the two
!> indices when q' = 0. Where two segments carry different speeds, a node takes
!> the speed of the one on its side. Elsewhere (an open end, a vertex without
!> exactly one segment in and one out) the point stays where it is.
!>
!> THE EXTENSION (Morph_LS_Velocity_Extend). At each node of this rank's
!> active blocks, node (i, j) at x0 + (i-1, j-1) h as in Morph_LS_Contour: the
!> nearest point on the front from the tree (Morph_AABB_Nearest, the brute
!> force's to the bit, ties included), the vertex rule, and V = -(the speed
!> there, within the bounds where they are given), the level set's speed of
!> Morph_LS_HJ_Step. The tree must be built
!> from this front (Morph_AABB_Build): a tree of another size is refused, one
!> of another front of the same size is not seen. Every node is computed on
!> its own, so the bits do not depend on the split among ranks or threads.
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ: a build without fused multiply-adds gives the bits of any
!> implementation of the same formulas in the same order.
!>
!> THE OTHER RANKS. Nothing here talks to another rank. The front and its
!> values are the same on every rank (the front of Morph_LS_Contour is), so
!> every verdict that depends on them is the same on every rank; a vls of
!> another shape is refused on its rank only (the step checks the shapes of
!> all the ranks together).
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE or
!> MORPH_ERR_INPUT in the status, and leave the results untouched.
module Morph_LS_Velocity
  use iso_fortran_env,   only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_LS_Grid,     only: morph_ls_grid_t
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Seg_Closest
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Nearest

  implicit none
  private

  !> A quiet NaN from its IEEE 754 bits, 0x7FF8000000000000, as Morph_LS_Grid.
  real(R8), parameter :: QNAN = transfer( 9221120237041090560_I8, 0.0_R8 )

  public :: Morph_LS_Velocity_Slopes, Morph_LS_Velocity_Vertex, Morph_LS_Velocity_At
  public :: Morph_LS_Velocity_Extend, Morph_LS_Velocity_Wall

contains

  pure logical function finite ( a )
    real(R8), intent(in) :: a(:)
    finite = all( abs(a) <= huge(1.0_R8) )
  end function finite


  !> The slopes g(ns) of the values val(ns) of the front's segments (THE SPEED
  !> ON THE FRONT), with limited present and true THE LIMITED SLOPES. Refused,
  !> g untouched: val or g not as long as the front (MORPH_ERR_SHAPE), a value
  !> that is not finite (MORPH_ERR_INPUT). An empty front has nothing to do.
  subroutine Morph_LS_Velocity_Slopes ( front, val, g, status, limited )
    type(morph_ls_front_t), intent(in)    :: front
    real(R8),               intent(in)    :: val(:)
    real(R8),               intent(inout) :: g(:)
    type(morph_status_t),   intent(out)   :: status
    logical, optional,      intent(in)    :: limited
    integer(I4) :: s, p, n, m
    logical     :: hp, hn, lim
    real(R8)    :: gm
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    if ( size(val) /= front%ns .or. size(g) /= front%ns ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'level-set speed slopes: ', size(val), ' values and ', size(g), &
            ' slopes for ', front%ns, ' segments'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( .not. finite(val) ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set speed slopes: a value that is not finite' )
      return
    endif
    lim = .false.
    if ( present(limited) ) lim = limited
    do s = 1, front%ns
      p  = front%prev(s)
      n  = front%next(s)
      hp = p /= 0
      if ( hp ) hp = .not. front%brk(front%seg(1,s))
      hn = n /= 0
      if ( hn ) hn = .not. front%brk(front%seg(2,s))
      if ( hp .and. hn ) then
        g(s) = (val(n) - val(p)) / ((0.5_R8*front%slen(p) + front%slen(s)) + 0.5_R8*front%slen(n))
      else if ( hn ) then
        g(s) = (val(n) - val(s)) / (0.5_R8*front%slen(s) + 0.5_R8*front%slen(n))
      else if ( hp ) then
        g(s) = (val(s) - val(p)) / (0.5_R8*front%slen(p) + 0.5_R8*front%slen(s))
      else
        g(s) = 0.0_R8
      endif
      if ( .not. lim ) cycle
      if ( hp .and. hn ) then
        gm = 0.0_R8
        if ( same_sign ( val(s) - val(p), val(n) - val(s) ) ) &
          gm = 2.0_R8*(min( abs(val(s) - val(p)), abs(val(n) - val(s)) )/front%slen(s))
        if ( abs(g(s)) > gm ) g(s) = sign( gm, g(s) )
        if ( gm == 0.0_R8 ) g(s) = 0.0_R8
      else if ( hp ) then
        m = front%prev(p)
        if ( front%brk(front%seg(1,p)) ) m = 0
        g(s) = end_slope ( val, front%slen, s, p, m )
      else if ( hn ) then
        m = front%next(n)
        if ( front%brk(front%seg(2,n)) ) m = 0
        g(s) = 0.0_R8 - end_slope ( val, front%slen, s, n, m )
      endif
    enddo
  end subroutine Morph_LS_Velocity_Slopes


  !> a and b are both > 0 or both < 0.
  pure logical function same_sign ( a, b )
    real(R8), intent(in) :: a, b
    same_sign = ( a > 0.0_R8 .and. b > 0.0_R8 ) .or. ( a < 0.0_R8 .and. b < 0.0_R8 )
  end function same_sign


  !> The slope, toward the end, of side k that ends a chain (THE END SIDES):
  !> j its one neighbour, m the other neighbour of j, 0 for none.
  pure real(R8) function end_slope ( V, len, k, j, m ) result ( q )
    real(R8),    intent(in) :: V(:), len(:)
    integer(I4), intent(in) :: k, j, m
    real(R8) :: d1, d2, q1, q2, qm

    q = 0.0_R8
    if ( m == 0 ) return
    d1 = 0.5_R8*len(j) + 0.5_R8*len(k)
    d2 = 0.5_R8*len(m) + 0.5_R8*len(j)
    q1 = (V(k) - V(j))/d1
    q2 = (V(j) - V(m))/d2
    if ( .not. same_sign ( q1, q2 ) ) return
    q  = q1 + (q1 - q2)*(d1/(d1 + d2))
    if ( .not. same_sign ( q, q1 ) ) q = 0.0_R8
    qm = 2.0_R8*min( abs(q2), abs(V(k) - V(j))/len(k), abs(V(k))/len(k) )
    if ( abs(q) > qm ) q = sign( qm, q )
    if ( qm == 0.0_R8 ) q = 0.0_R8
  end function end_slope


  !> The vertex rule (module header) at the nearest point, segment s and
  !> parameter t, of (qx, qy): s and t moved to the segment on the side of the
  !> bisector; unchanged elsewhere, and for s outside 1..ns (an empty front
  !> gives s = 0).
  pure subroutine Morph_LS_Velocity_Vertex ( front, qx, qy, s, t )
    type(morph_ls_front_t), intent(in)    :: front
    real(R8),               intent(in)    :: qx, qy
    integer(I4),            intent(inout) :: s
    real(R8),               intent(inout) :: t
    integer(I4) :: si, so, v
    real(R8)    :: q

    if ( s < 1 .or. s > front%ns ) return
    if ( t == 1.0_R8 .and. front%next(s) /= 0 ) then
      si = s
      so = front%next(s)
      v  = front%seg(2,s)
    else if ( t == 0.0_R8 .and. front%prev(s) /= 0 ) then
      si = front%prev(s)
      so = s
      v  = front%seg(1,s)
    else
      return
    endif
    q = (qx - front%x(1,v))*(front%tu(1,si) + front%tu(1,so)) + (qy - front%x(2,v))*(front%tu(2,si) + front%tu(2,so))
    if ( q > 0.0_R8 .or. ( q == 0.0_R8 .and. so < si ) ) then
      s = so
      t = 0.0_R8
    else
      s = si
      t = 1.0_R8
    endif
  end subroutine Morph_LS_Velocity_Vertex


  !> The speed at the point of parameter t on segment s, val(s) + g(s)
  !> ((t - 0.5) L(s)), with lo not below lo(s) and with hi not above hi(s)
  !> (THE SPEED ON THE FRONT); a NaN for s outside 1..ns (an empty front gives
  !> s = 0), which shows wherever it is used. val, g and the bounds as long
  !> as the front.
  pure real(R8) function Morph_LS_Velocity_At ( front, val, g, s, t, lo, hi ) result ( v )
    type(morph_ls_front_t), intent(in) :: front
    real(R8),               intent(in) :: val(:), g(:)
    integer(I4),            intent(in) :: s
    real(R8),               intent(in) :: t
    real(R8), optional,     intent(in) :: lo(:), hi(:)

    v = QNAN
    if ( s < 1 .or. s > front%ns ) return
    v = val(s) + g(s)*((t - 0.5_R8)*front%slen(s))
    if ( present(lo) ) then
      if ( v < lo(s) ) v = lo(s)
    endif
    if ( present(hi) ) then
      if ( v > hi(s) ) v = hi(s)
    endif
  end function Morph_LS_Velocity_At


  !> The values val(ns), the slopes g(ns) and the bounds lo(ns), hi(ns) of
  !> the front's segments from the values V of the sides of a wall (THE SPEED
  !> FROM A WALL): its nodes xw(2, nn) in chains, first(nch + 1) and
  !> closed(nch). Refused, the results untouched: val, g, lo or hi not as
  !> long as the front; a wall whose arrays do not agree (xw not 2 x nn,
  !> first not nch + 1 values from 1 to nn + 1 that never decrease, V not
  !> one value per side) (MORPH_ERR_SHAPE); a node or a value that is not
  !> finite, a segment of the front that finds no side of the wall
  !> (MORPH_ERR_INPUT). An empty front has nothing to do.
  subroutine Morph_LS_Velocity_Wall ( front, first, closed, xw, V, val, g, lo, hi, status )
    type(morph_ls_front_t), intent(in)    :: front
    integer(I4),            intent(in)    :: first(:)
    logical,                intent(in)    :: closed(:)
    real(R8),               intent(in)    :: xw(:,:), V(:)
    real(R8),               intent(inout) :: val(:), g(:), lo(:), hi(:)
    type(morph_status_t),   intent(out)   :: status
    integer(I4), allocatable :: na(:), nb(:), kp(:), kn(:), kb(:)
    real(R8),    allocatable :: len(:), tw(:,:), sl(:), wlo(:), whi(:), tbs(:)
    integer(I4) :: nch, nn, nsd, c, j, k, m, kf, last, s, best, p, n, ns
    real(R8)    :: ex, ey, dp, dn, ql, qr, qc, mx, my, t, px, py, d2, least, tb, v1
    logical     :: bad, lost
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    if ( size(val) /= front%ns .or. size(g) /= front%ns .or. size(lo) /= front%ns .or. size(hi) /= front%ns ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set speed from a wall: ', size(val), ' values, ', size(g), &
            ' slopes and ', size(lo), ' and ', size(hi), ' bounds for ', front%ns, ' segments'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    nch = size(closed)
    nn  = size(xw,2)
    nsd = 0
    bad = size(xw,1) /= 2 .or. size(first) /= nch + 1
    if ( .not. bad ) bad = first(1) /= 1 .or. first(nch+1) /= nn + 1
    if ( .not. bad ) bad = any( first(2:) < first(:nch) )
    if ( .not. bad ) then
      do c = 1, nch
        m = first(c+1) - first(c)
        if ( .not. closed(c) ) m = max( m - 1, 0 )
        nsd = nsd + m
      enddo
      bad = size(V) /= nsd
    endif
    if ( bad ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set speed from a wall: nodes ', size(xw,1), ' x ', nn, ', ', &
            size(first), ' chain starts for ', nch, ' chains, ', size(V), ' values (one per side)'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( .not. finite(V) .or. .not. finite(xw(1,:)) .or. .not. finite(xw(2,:)) ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set speed from a wall: a node or a value that is not finite' )
      return
    endif
    allocate( na(nsd), nb(nsd), kp(nsd), kn(nsd), len(nsd), tw(2,nsd), sl(nsd), wlo(nsd), whi(nsd) )
    k = 0
    do c = 1, nch
      m    = first(c+1) - first(c)
      kf   = 0
      last = 0
      do j = 1, m
        if ( j == m .and. .not. closed(c) ) exit
        k = k + 1
        na(k) = first(c) + j - 1
        nb(k) = na(k) + 1
        if ( j == m ) nb(k) = first(c)
        ex = xw(1,nb(k)) - xw(1,na(k))
        ey = xw(2,nb(k)) - xw(2,na(k))
        len(k) = sqrt( ex*ex + ey*ey )
        kp(k)  = 0
        kn(k)  = 0
        tw(:,k) = 0.0_R8
        if ( .not. len(k) > 0.0_R8 ) cycle
        tw(1,k) = ex/len(k)
        tw(2,k) = ey/len(k)
        if ( last /= 0 ) then
          kp(k)    = last
          kn(last) = k
        else
          kf = k
        endif
        last = k
      enddo
      if ( closed(c) .and. last /= kf ) then
        kp(kf)   = last
        kn(last) = kf
      endif
    enddo
    do k = 1, nsd
      p = kp(k)
      n = kn(k)
      sl(k)  = 0.0_R8
      wlo(k) = V(k)
      whi(k) = V(k)
      if ( p /= 0 ) then
        if ( V(p) < wlo(k) ) wlo(k) = V(p)
        if ( V(p) > whi(k) ) whi(k) = V(p)
      endif
      if ( n /= 0 ) then
        if ( V(n) < wlo(k) ) wlo(k) = V(n)
        if ( V(n) > whi(k) ) whi(k) = V(n)
      endif
      if ( p /= 0 .and. n /= 0 ) then
        dp = 0.5_R8*(len(p) + len(k))
        dn = 0.5_R8*(len(k) + len(n))
        ql = (V(k) - V(p))/dp
        qr = (V(n) - V(k))/dn
        qc = (V(n) - V(p))/(dp + dn)
        if ( ql > 0.0_R8 .and. qr > 0.0_R8 ) then
          sl(k) = 2.0_R8*ql
          if ( 2.0_R8*qr < sl(k) ) sl(k) = 2.0_R8*qr
          if ( qc < sl(k) ) sl(k) = qc
        else if ( ql < 0.0_R8 .and. qr < 0.0_R8 ) then
          sl(k) = 2.0_R8*ql
          if ( 2.0_R8*qr > sl(k) ) sl(k) = 2.0_R8*qr
          if ( qc > sl(k) ) sl(k) = qc
        endif
      endif
    enddo
    ns = front%ns
    allocate( kb(ns), tbs(ns) )
    lost = .false.
    !$omp parallel do private(s,k,mx,my,t,px,py,d2,best,least,tb) reduction(.or.:lost)
    do s = 1, ns
      mx = 0.5_R8*(front%x(1,front%seg(1,s)) + front%x(1,front%seg(2,s)))
      my = 0.5_R8*(front%x(2,front%seg(1,s)) + front%x(2,front%seg(2,s)))
      best  = 0
      least = huge(1.0_R8)
      tb    = 0.0_R8
      do k = 1, nsd
        if ( .not. len(k) > 0.0_R8 ) cycle
        call Morph_LS_Seg_Closest ( mx, my, xw(1,na(k)), xw(2,na(k)), xw(1,nb(k)), xw(2,nb(k)), t, px, py, d2 )
        if ( d2 < least ) then
          least = d2
          best  = k
          tb    = t
        endif
      enddo
      kb(s)  = best
      tbs(s) = tb
      if ( best == 0 ) lost = .true.
    enddo
    !$omp end parallel do
    if ( lost ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set speed from a wall: a segment of the front finds no side of ' // &
                         'the wall (no side with a length, or a distance that is not finite)' )
      return
    endif
    do s = 1, ns
      best = kb(s)
      tb   = tbs(s)
      v1 = V(best) + sl(best)*((tb - 0.5_R8)*len(best))
      if ( v1 < wlo(best) ) v1 = wlo(best)
      if ( v1 > whi(best) ) v1 = whi(best)
      val(s) = v1
      g(s)   = 0.0_R8
      if ( tb > 0.0_R8 .and. tb < 1.0_R8 ) g(s) = sl(best)*(front%tu(1,s)*tw(1,best) + front%tu(2,s)*tw(2,best))
      lo(s) = wlo(best)
      hi(s) = whi(best)
    enddo
  end subroutine Morph_LS_Velocity_Wall


  !> V at every node of this rank's active blocks (THE EXTENSION), vls(nbn,
  !> nbn, slot) as phi, from the values val and slopes g of the front's
  !> segments and the tree built from the front. Refused, vls untouched: a
  !> grid not initialised, a vls that is not the grid's on this rank, val, g
  !> or a bound given (lo, hi: each on its own) not as long as the front
  !> (MORPH_ERR_SHAPE); an empty front, a tree not built or of another size,
  !> a value or a slope that is not finite (MORPH_ERR_INPUT).
  subroutine Morph_LS_Velocity_Extend ( grid, front, tree, val, g, vls, status, lo, hi )
    type(morph_ls_grid_t),  intent(in)    :: grid
    type(morph_ls_front_t), intent(in)    :: front
    type(morph_aabb_t),     intent(in)    :: tree
    real(R8),               intent(in)    :: val(:), g(:)
    real(R8),               intent(inout) :: vls(:,:,:)
    type(morph_status_t),   intent(out)   :: status
    real(R8), optional,     intent(in)    :: lo(:), hi(:)
    integer(I4) :: n, k, b, i0, j0, i, j, s, nlo, nhi
    real(R8)    :: qx, qy, t, px, py, d2
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    if ( .not. allocated(grid%blk) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'level-set speed: the grid is not initialised' )
      return
    endif
    n = grid%nbn
    if ( size(vls,1) /= n .or. size(vls,2) /= n .or. size(vls,3) /= size(grid%blk) ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set speed: V is ', size(vls,1), ' x ', size(vls,2), &
            ' x ', size(vls,3), ' (the grid: ', n, ' nodes per block side, ', size(grid%blk), ' blocks here)'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( size(val) /= front%ns .or. size(g) /= front%ns ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'level-set speed: ', size(val), ' values and ', size(g), &
            ' slopes for ', front%ns, ' segments'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( front%ns == 0 ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set speed: the front is empty' )
      return
    endif
    nlo = front%ns
    nhi = front%ns
    if ( present(lo) ) nlo = size(lo)
    if ( present(hi) ) nhi = size(hi)
    if ( nlo /= front%ns .or. nhi /= front%ns ) then
      write(msg,'(A,I0,A,I0,A,I0,A)') 'level-set speed: ', nlo, ' lower and ', nhi, ' upper bounds for ', &
            front%ns, ' segments'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( .not. allocated(tree%perm) ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set speed: the tree is not built' )
      return
    endif
    if ( size(tree%perm) /= front%ns ) then
      write(msg,'(A,I0,A,I0,A)') 'level-set speed: a tree of ', size(tree%perm), ' segments for a front of ', &
            front%ns, ' (build it from this front)'
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    if ( .not. finite(val) .or. .not. finite(g) ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set speed: a value or a slope that is not finite' )
      return
    endif
    do k = 1, size(grid%blk)
      b  = grid%blk(k)
      i0 = mod(b-1, grid%nblk(1)) * n
      j0 = ((b-1)/grid%nblk(1)) * n
      !$omp parallel do private(i,j,qx,qy,s,t,px,py,d2)
      do j = 1, n
        do i = 1, n
          qx = grid%x0(1) + real(i0+i-1, R8)*grid%h
          qy = grid%x0(2) + real(j0+j-1, R8)*grid%h
          call Morph_AABB_Nearest ( tree, front, qx, qy, s, t, px, py, d2 )
          call Morph_LS_Velocity_Vertex ( front, qx, qy, s, t )
          vls(i,j,k) = -Morph_LS_Velocity_At ( front, val, g, s, t, lo, hi )
        enddo
      enddo
      !$omp end parallel do
    enddo
  end subroutine Morph_LS_Velocity_Extend

end module Morph_LS_Velocity

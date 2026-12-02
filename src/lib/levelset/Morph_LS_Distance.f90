!>@brief The front of a 2-D level-set field: a set of oriented segments, the
!> zero level of phi on the active blocks of a grid of blocks (Morph_LS_Grid)
!> or a wall given by the caller; the nearest point on it and the signed
!> distance from it.
!>
!> THE FRONT. Vertices x(2, nv) and segments seg(2, ns), each from its first
!> vertex to its second, phi > 0 (the fluid) on its left; prev and next, the
!> segment before and after along the front (0 where a vertex has not exactly
!> one segment in and one out); brk, the vertices across which a quantity
!> carried by the segments has no slope (for its extension from the front).
!> Derived: the length and the unit tangent of each segment, and at each
!> vertex the sum, in segment order, of the unit left normals (-ty, tx) of
!> the segments that start or end there (the pseudo-normal). No segment has
!> length zero.
!>
!> THE ZERO LEVEL (Morph_LS_Contour). The cell (i, j) of the whole grid has
!> the corners a = (i, j), b = (i+1, j), c = (i+1, j+1), d = (i, j+1); it
!> belongs to the block of a, and enters when its four corners are in active
!> blocks. phi > 0 is the fluid, phi <= 0 the solid (-0.0 too). A grid edge
!> from node p to node q (the next along the axis) whose ends differ in sign
!> holds one point (Morph_LS_Edge_Cross): p itself when phi_p = 0, q itself
!> when phi_q = 0, else p + (h phi_p)/(phi_p - phi_q) along the edge, the
!> same bits from both cells that share the edge. The edges of a cell
!> counter-clockwise are e0 a->b, e1 b->c, e2 c->d, e3 d->a; a segment runs
!> from the edge where the boundary goes from phi > 0 to phi <= 0 to the edge
!> where it goes back, so phi > 0 is on its left. A saddle (a and c of one
!> sign, b and d of the other) is split by the centre value
!> (((a+b)+c)+d)/4: with a, c > 0, centre > 0 gives e0->e1 and e2->e3, else
!> e0->e3 and e2->e1; with b, d > 0, centre <= 0 gives e1->e0 and e3->e2,
!> else e1->e2 and e3->e0. The segments in order of block, then cell within
!> the block (i fastest), then the two of a saddle in the order above; a
!> segment whose two ends coincide (at a node with phi = 0) is dropped; the
!> vertices are the distinct end points (equal coordinates, the same vertex:
!> -0.0 and +0.0 alike, with the bits of the first appearance) numbered in
!> order of first appearance. A cell with a corner in an
!> inactive block does not enter; if its other corners differ in sign, the
!> front has reached the edge of the band, and the contour is refused. Only
!> the corners in active blocks decide: a zero level that lies wholly between
!> the last active nodes and the next is not seen (the band's margin keeps the
!> front away from its edge).
!>
!> THE NEAREST POINT on the segment a -> b from q (Morph_LS_Seg_Closest):
!> tt = (w.e)/(e.e), e = b - a, w = q - a; tt <= 0 gives a itself (t = 0),
!> tt >= 1 gives b itself (t = 1), else a + tt e; d2 = |q - p|^2. On a
!> front: the least d2, and the least segment index among equal ones; two
!> segments that meet at a vertex give there the same d2, bit for bit.
!>
!> THE SIGNED DISTANCE: sqrt(d2), negative when the test is negative: at a
!> point inside a segment (q - p).(-ey, ex), at a vertex (q - v).pn(v).
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ: a build without fused multiply-adds gives the bits of any
!> implementation of the same formulas in the same order.
!>
!> THE OTHER RANKS. Morph_LS_Contour is a collective: every rank calls it, in
!> the same order, outside any OpenMP region; the ranks share their verdicts,
!> so either every rank refuses or none does, and every rank ends with the
!> same front, bit for bit, for any split of the blocks. The rest talks to no
!> other rank.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE,
!> MORPH_ERR_INPUT or MORPH_ERR_EXCHANGE in the status.
module Morph_LS_Distance
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,  only: morph_exchange_t
  use Morph_LS_HJ,     only: MORPH_LS_NG
  use Morph_LS_Grid,   only: morph_ls_grid_t, Morph_LS_Halo_Fill

  implicit none
  private

  integer(I4), parameter :: NG = MORPH_LS_NG
  !> Values per segment in the gather of the contour: its block, its two ends.
  integer(I4), parameter :: NREC = 5

  type, public :: morph_ls_front_t
    integer(I4) :: nv = 0                         !> vertices
    integer(I4) :: ns = 0                         !> segments
    real(R8),    allocatable :: x(:,:)            !> (2, nv) the vertices
    integer(I4), allocatable :: seg(:,:)          !> (2, ns) first and second vertex; phi > 0 on the left
    integer(I4), allocatable :: prev(:), next(:)  !> (ns) the segment before and after, 0 if none or not one
    logical,     allocatable :: brk(:)            !> (nv) no slope across the vertex
    real(R8),    allocatable :: slen(:)           !> (ns) length
    real(R8),    allocatable :: tu(:,:)           !> (2, ns) unit tangent
    real(R8),    allocatable :: pn(:,:)           !> (2, nv) pseudo-normal
  end type morph_ls_front_t

  public :: Morph_LS_Seg_Closest, Morph_LS_Edge_Cross
  public :: Morph_LS_Front_Init, Morph_LS_Front_From_Points
  public :: Morph_LS_Nearest_Brute, Morph_LS_Signed_Value
  public :: Morph_LS_Contour
  public :: Morph_LS_Sort_Pairs
  public :: Morph_LS_Share_Verdict

contains

  !> The nearest point (px, py) to (qx, qy) on the segment from (ax, ay) to
  !> (bx, by), its parameter t in [0, 1] and the squared distance d2.
  elemental subroutine Morph_LS_Seg_Closest ( qx, qy, ax, ay, bx, by, t, px, py, d2 )
    real(R8), intent(in)  :: qx, qy, ax, ay, bx, by
    real(R8), intent(out) :: t, px, py, d2
    real(R8) :: ex, ey, wx, wy, tt, dx, dy

    ex = bx - ax
    ey = by - ay
    wx = qx - ax
    wy = qy - ay
    tt = (wx*ex + wy*ey) / (ex*ex + ey*ey)
    if ( tt <= 0.0_R8 ) then
      t  = 0.0_R8
      px = ax
      py = ay
    else if ( tt >= 1.0_R8 ) then
      t  = 1.0_R8
      px = bx
      py = by
    else
      t  = tt
      px = ax + tt*ex
      py = ay + tt*ey
    endif
    dx = qx - px
    dy = qy - py
    d2 = dx*dx + dy*dy
  end subroutine Morph_LS_Seg_Closest


  !> The point of the zero level on a grid edge whose ends p, q differ in
  !> sign (phi_p, phi_q, at coordinates cp and cq = cp + h along the edge).
  elemental real(R8) function Morph_LS_Edge_Cross ( fp, fq, cp, cq, h ) result ( c )
    real(R8), intent(in) :: fp, fq, cp, cq, h
    if ( fp == 0.0_R8 ) then
      c = cp
    else if ( fq == 0.0_R8 ) then
      c = cq
    else
      c = cp + (h*fp)/(fp - fq)
    endif
  end function Morph_LS_Edge_Cross


  !> True when every value is finite.
  pure logical function finite ( a )
    real(R8), intent(in) :: a(:,:)
    finite = all( abs(a) <= huge(1.0_R8) )
  end function finite


  !> prev, next, lengths, tangents and pseudo-normals of a front whose x, seg
  !> and brk are set.
  subroutine derive ( f )
    type(morph_ls_front_t), intent(inout) :: f
    integer(I4), allocatable :: nin(:), nout(:), fin(:), fout(:)
    integer(I4) :: k, v
    real(R8)    :: ex, ey

    allocate( nin(f%nv), nout(f%nv), fin(f%nv), fout(f%nv) )
    nin  = 0
    nout = 0
    fin  = 0
    fout = 0
    do k = 1, f%ns                          ! fout and fin are read only where they are unique
      nout(f%seg(1,k)) = nout(f%seg(1,k)) + 1
      nin(f%seg(2,k))  = nin(f%seg(2,k)) + 1
      fout(f%seg(1,k)) = k
      fin(f%seg(2,k))  = k
    enddo
    allocate( f%prev(f%ns), f%next(f%ns), f%slen(f%ns), f%tu(2,f%ns), f%pn(2,f%nv) )
    do k = 1, f%ns
      f%next(k) = 0
      v = f%seg(2,k)
      if ( nout(v) == 1 .and. nin(v) == 1 ) f%next(k) = fout(v)
      f%prev(k) = 0
      v = f%seg(1,k)
      if ( nin(v) == 1 .and. nout(v) == 1 ) f%prev(k) = fin(v)
      ex = f%x(1,f%seg(2,k)) - f%x(1,f%seg(1,k))
      ey = f%x(2,f%seg(2,k)) - f%x(2,f%seg(1,k))
      f%slen(k) = sqrt(ex*ex + ey*ey)
      f%tu(1,k) = ex / f%slen(k)
      f%tu(2,k) = ey / f%slen(k)
    enddo
    f%pn = 0.0_R8
    do k = 1, f%ns                          ! in segment order: the bits of the sum are fixed
      v = f%seg(1,k)
      f%pn(1,v) = f%pn(1,v) + (-f%tu(2,k))
      f%pn(2,v) = f%pn(2,v) + f%tu(1,k)
      v = f%seg(2,k)
      f%pn(1,v) = f%pn(1,v) + (-f%tu(2,k))
      f%pn(2,v) = f%pn(2,v) + f%tu(1,k)
    enddo
  end subroutine derive


  !> A front from its vertices x(2, nv), segments seg(2, ns) and break
  !> vertices brk(nv) (none when absent). Refused, the front empty: shapes
  !> that do not match (MORPH_ERR_SHAPE); a vertex index out of 1..nv, a
  !> vertex that is not finite, a segment from a vertex to itself or between
  !> two vertices at the same point (MORPH_ERR_INPUT).
  subroutine Morph_LS_Front_Init ( x, seg, front, status, brk )
    real(R8),               intent(in)  :: x(:,:)
    integer(I4),            intent(in)  :: seg(:,:)
    type(morph_ls_front_t), intent(out) :: front
    type(morph_status_t),   intent(out) :: status
    logical, optional,      intent(in)  :: brk(:)
    integer(I4) :: k, nv
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    nv = size(x,2)
    if ( size(x,1) /= 2 .or. size(seg,1) /= 2 ) then
      call status%fail ( MORPH_ERR_SHAPE, 'level-set front: vertices and segments are not (2, n) arrays' )
      return
    endif
    if ( present(brk) ) then
      if ( size(brk) /= nv ) then
        write(msg,'(A,I0,A,I0,A)') 'level-set front: ', size(brk), ' break flags for ', nv, ' vertices'
        call status%fail ( MORPH_ERR_SHAPE, msg )
        return
      endif
    endif
    if ( .not. finite(x) ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set front: a vertex that is not a finite point' )
      return
    endif
    do k = 1, size(seg,2)
      if ( any( seg(:,k) < 1 .or. seg(:,k) > nv ) ) then
        write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'level-set front: segment ', k, ' joins vertices ', seg(1,k), &
              ' and ', seg(2,k), ' of ', nv
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
      if ( x(1,seg(1,k)) == x(1,seg(2,k)) .and. x(2,seg(1,k)) == x(2,seg(2,k)) ) then
        write(msg,'(A,I0,A)') 'level-set front: segment ', k, ' has length zero'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    front%nv  = nv
    front%ns  = size(seg,2)
    front%x   = x
    front%seg = seg
    allocate( front%brk(nv) )
    front%brk = .false.
    if ( present(brk) ) front%brk = brk
    call derive ( front )
  end subroutine Morph_LS_Front_Init


  !> Stable merge sort of 1..n by the pairs (k1, k2), lexicographic.
  subroutine Morph_LS_Sort_Pairs ( k1, k2, perm )
    real(R8),    intent(in)  :: k1(:), k2(:)
    integer(I4), intent(out) :: perm(:)
    integer(I4), allocatable :: tmp(:)
    integer(I4) :: n, w, lo, mid, hi, i, j, k

    n = size(k1)
    perm = [ (i, i = 1, n) ]
    allocate( tmp(n) )
    w = 1
    do while ( w < n )
      lo = 1
      do while ( lo <= n )
        mid = min(lo + w - 1, n)
        hi  = min(lo + 2*w - 1, n)
        i = lo
        j = mid + 1
        k = lo
        do while ( i <= mid .and. j <= hi )
          if ( less(perm(j), perm(i)) ) then          ! j first only when strictly less: stable
            tmp(k) = perm(j)
            j = j + 1
          else
            tmp(k) = perm(i)
            i = i + 1
          endif
          k = k + 1
        enddo
        do while ( i <= mid )
          tmp(k) = perm(i)
          i = i + 1
          k = k + 1
        enddo
        do while ( j <= hi )
          tmp(k) = perm(j)
          j = j + 1
          k = k + 1
        enddo
        lo = hi + 1
      enddo
      perm = tmp
      w = 2*w
    enddo
  contains
    logical function less ( a, b )
      integer(I4), intent(in) :: a, b
      less = k1(a) < k1(b) .or. ( k1(a) == k1(b) .and. k2(a) < k2(b) )
    end function less
  end subroutine Morph_LS_Sort_Pairs


  !> A front from the end points of its segments, p(2, n) to q(2, n): the
  !> segments whose ends coincide dropped, the vertices the distinct end points
  !> in order of first appearance, no break vertex. Refused, the front empty:
  !> shapes that do not match (MORPH_ERR_SHAPE), a point that is not finite
  !> (MORPH_ERR_INPUT).
  subroutine Morph_LS_Front_From_Points ( p, q, front, status )
    real(R8),               intent(in)  :: p(:,:), q(:,:)
    type(morph_ls_front_t), intent(out) :: front
    type(morph_status_t),   intent(out) :: status
    real(R8),    allocatable :: pts(:,:), firstpos(:), dummy(:)
    integer(I4), allocatable :: keep(:), perm(:), grp(:), gfirst(:), gperm(:), vid(:)
    integer(I4) :: n, m, k, g, ng

    call status%clear()
    if ( size(p,1) /= 2 .or. size(q,1) /= 2 .or. size(p,2) /= size(q,2) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'level-set front: end points that are not two (2, n) arrays' )
      return
    endif
    if ( .not. ( finite(p) .and. finite(q) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set front: an end point that is not a finite point' )
      return
    endif
    n = size(p,2)
    keep = pack( [ (k, k = 1, n) ], .not. ( p(1,:) == q(1,:) .and. p(2,:) == q(2,:) ) )
    m = size(keep)
    allocate( pts(2, 2*m), perm(2*m), grp(2*m) )
    do k = 1, m
      pts(:,2*k-1) = p(:,keep(k))
      pts(:,2*k)   = q(:,keep(k))
    enddo
    ! the distinct points: sorted by (x, y), equal neighbours one group, each
    ! group the position of its first appearance (the least, the sort is stable)
    call Morph_LS_Sort_Pairs ( pts(1,:), pts(2,:), perm )
    allocate( gfirst(2*m) )
    ng = 0
    do k = 1, 2*m
      if ( k == 1 ) then
        ng = 1
        gfirst(1) = perm(1)
      else if ( .not. ( pts(1,perm(k)) == pts(1,perm(k-1)) .and. pts(2,perm(k)) == pts(2,perm(k-1)) ) ) then
        ng = ng + 1
        gfirst(ng) = perm(k)
      endif
      grp(perm(k)) = ng
    enddo
    ! vertex numbers in order of first appearance
    firstpos = real(gfirst(1:ng), R8)
    allocate( dummy(ng), gperm(ng), vid(ng) )
    dummy = 0.0_R8
    call Morph_LS_Sort_Pairs ( firstpos, dummy, gperm )
    do g = 1, ng
      vid(gperm(g)) = g
    enddo
    front%nv = ng
    front%ns = m
    allocate( front%x(2,ng), front%seg(2,m), front%brk(ng) )
    do g = 1, ng
      front%x(:,vid(g)) = pts(:,gfirst(g))
    enddo
    do k = 1, m
      front%seg(1,k) = vid(grp(2*k-1))
      front%seg(2,k) = vid(grp(2*k))
    enddo
    front%brk = .false.
    call derive ( front )
  end subroutine Morph_LS_Front_From_Points


  !> The nearest point of the front to (qx, qy), segment by segment: the
  !> segment s (0 for an empty front, d2 then huge), t, the point and d2.
  pure subroutine Morph_LS_Nearest_Brute ( front, qx, qy, s, t, px, py, d2 )
    type(morph_ls_front_t), intent(in)  :: front
    real(R8),               intent(in)  :: qx, qy
    integer(I4),            intent(out) :: s
    real(R8),               intent(out) :: t, px, py, d2
    integer(I4) :: k
    real(R8)    :: tk, xk, yk, dk

    s  = 0
    t  = 0.0_R8
    px = qx
    py = qy
    d2 = huge(1.0_R8)
    do k = 1, front%ns
      call Morph_LS_Seg_Closest ( qx, qy, front%x(1,front%seg(1,k)), front%x(2,front%seg(1,k)), &
                                  front%x(1,front%seg(2,k)), front%x(2,front%seg(2,k)), tk, xk, yk, dk )
      if ( dk < d2 ) then
        s  = k
        t  = tk
        px = xk
        py = yk
        d2 = dk
      endif
    enddo
  end subroutine Morph_LS_Nearest_Brute


  !> The signed distance of (qx, qy) from the front, given its nearest point
  !> (segment s, parameter t, point (px, py), d2) from Morph_LS_Nearest_Brute
  !> or Morph_AABB_Nearest; s = 0 (an empty front) gives huge(1.0_R8).
  pure real(R8) function Morph_LS_Signed_Value ( front, qx, qy, s, t, px, py, d2 ) result ( val )
    type(morph_ls_front_t), intent(in) :: front
    real(R8),               intent(in) :: qx, qy, t, px, py, d2
    integer(I4),            intent(in) :: s
    real(R8)    :: d, dx, dy, ex, ey, test
    integer(I4) :: v

    val = huge(1.0_R8)
    if ( s == 0 ) return
    d  = sqrt(d2)
    dx = qx - px
    dy = qy - py
    if ( t > 0.0_R8 .and. t < 1.0_R8 ) then
      ex = front%x(1,front%seg(2,s)) - front%x(1,front%seg(1,s))
      ey = front%x(2,front%seg(2,s)) - front%x(2,front%seg(1,s))
      test = dx*(-ey) + dy*ex
    else
      v = front%seg(1,s)
      if ( t == 1.0_R8 ) v = front%seg(2,s)
      test = dx*front%pn(1,v) + dy*front%pn(2,v)
    endif
    val = d
    if ( test < 0.0_R8 ) val = -d
  end function Morph_LS_Signed_Value


  !> This rank's verdict shared with all the ranks: ok when no rank refuses;
  !> else refused on every rank (its own message on the refusing rank, the
  !> first refusing rank's code elsewhere). A collective (an allgather): got
  !> holds, rank by rank, its code and then its mine.
  subroutine Morph_LS_Share_Verdict ( exch, what, code, msg, mine, got, status, ok )
    class(morph_exchange_t), intent(inout) :: exch
    character(len=*),        intent(in)    :: what
    integer(I4),             intent(in)    :: code
    character(len=*),        intent(in)    :: msg
    real(R8),                intent(in)    :: mine(:)
    real(R8), allocatable,   intent(out)   :: got(:)
    type(morph_status_t),    intent(out)   :: status
    logical,                 intent(out)   :: ok
    integer(I4), allocatable :: counts(:)
    integer(I4) :: nr, m, p
    character(len=MORPH_MSGLEN) :: txt

    ok = .false.
    nr = exch%nranks()
    m  = 1 + size(mine)
    allocate( counts(0:nr-1), got(m*nr) )
    counts = m
    call exch%allgather ( [ real(code,R8), mine ], got, counts, status )
    if ( .not. status%ok() ) return
    if ( code /= MORPH_OK ) then
      call status%fail ( code, msg )
      return
    endif
    do p = 0, nr-1
      if ( got(m*p+1) /= 0.0_R8 ) then
        write(txt,'(A,A,I0,A,I0,A)') what, ': refused on rank ', p, ' (status ', nint(got(m*p+1)), ')'
        call status%fail ( nint(got(m*p+1), I4), txt )
        return
      endif
    enddo
    ok = .true.
  end subroutine Morph_LS_Share_Verdict


  !> The zero level of this rank's blocks phi(nbn, nbn, slot) on the grid of
  !> blocks, gathered on every rank (THE ZERO LEVEL). A collective. Refused on
  !> every rank, the front empty, when one rank refuses: a grid not
  !> initialised or shapes that are not the grid's (MORPH_ERR_SHAPE), an
  !> exchange that is not the grid's (MORPH_ERR_EXCHANGE), a value that is not
  !> finite on an active block, or the zero level at the edge of the band
  !> (MORPH_ERR_INPUT); an exchange that fails returns its status.
  subroutine Morph_LS_Contour ( grid, exch, phi, front, status )
    type(morph_ls_grid_t),   intent(in)    :: grid
    class(morph_exchange_t), intent(inout) :: exch
    real(R8),                intent(in)    :: phi(:,:,:)
    type(morph_ls_front_t),  intent(out)   :: front
    type(morph_status_t),    intent(out)   :: status
    real(R8), allocatable :: w(:,:,:), corner(:), got(:), cg(:), mine(:), recs(:), p(:,:), q(:,:)
    integer(I4), allocatable :: counts(:), cnt(:), start(:), order(:)
    integer(I4) :: n, ns, code, nr, pr, k, s, b, nseg, ntot, nb
    logical :: ok
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    code = MORPH_OK
    msg  = ''
    if ( .not. allocated(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      msg  = 'level-set contour: the grid is not initialised'
    else if ( size(phi,1) /= grid%nbn .or. size(phi,2) /= grid%nbn .or. size(phi,3) /= size(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set contour: phi is ', size(phi,1), ' x ', size(phi,2), &
            ' x ', size(phi,3), ' (the grid: ', grid%nbn, ' nodes per block side, ', size(grid%blk), ' blocks here)'
    else if ( exch%rank() /= grid%me .or. exch%nranks() /= grid%nranks ) then
      code = MORPH_ERR_EXCHANGE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'level-set contour: the exchange is rank ', exch%rank(), ' of ', &
            exch%nranks(), ', the grid rank ', grid%me, ' of ', grid%nranks
    else if ( .not. all( abs(phi) <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set contour: a value of phi that is not finite on an active block'
    endif
    call Morph_LS_Share_Verdict ( exch, 'level-set contour', code, msg, [ real(R8) :: ], got, status, ok )
    if ( .not. ok ) return

    n  = grid%nbn
    ns = size(grid%blk)
    nb = size(grid%owner)
    nr = grid%nranks
    ! the ghosts toward the active neighbours, and the first node of every active block
    allocate( w(1-NG:n+NG, 1-NG:n+NG, ns) )
    w = 0.0_R8
    w(1:n,1:n,:) = phi
    call Morph_LS_Halo_Fill ( grid, exch, w, status )
    if ( .not. status%ok() ) return
    allocate( counts(0:nr-1) )
    do pr = 0, nr-1
      counts(pr) = 2*count( grid%owner == pr .and. grid%active )
    enddo
    allocate( mine(2*ns), cg(sum(counts)) )
    do s = 1, ns
      mine(2*s-1) = real(grid%blk(s), R8)
      mine(2*s)   = phi(1,1,s)
    enddo
    call exch%allgather ( mine, cg, counts, status )
    if ( .not. status%ok() ) return
    allocate( corner(nb) )
    corner = 0.0_R8
    do k = 1, size(cg)/2
      corner(nint(cg(2*k-1))) = cg(2*k)
    enddo

    ! this rank's segments, in slot (block) order, then cell, then k
    call scan_blocks ( grid, w, corner, mine, nseg, code, msg )
    call Morph_LS_Share_Verdict ( exch, 'level-set contour', code, msg, [ real(nseg,R8) ], got, status, ok )
    if ( .not. ok ) return
    do pr = 0, nr-1
      counts(pr) = NREC*nint(got(2*pr+2), I4)
    enddo
    ntot = sum(counts) / NREC
    allocate( recs(NREC*ntot) )
    call exch%allgather ( mine(1:NREC*nseg), recs, counts, status )
    if ( .not. status%ok() ) return

    ! block order: a block lives on one rank, its records in order there
    allocate( cnt(nb), start(nb+1), order(ntot) )
    cnt = 0
    do k = 1, ntot
      b = nint(recs(NREC*(k-1)+1), I4)
      cnt(b) = cnt(b) + 1
    enddo
    start(1) = 1
    do b = 1, nb
      start(b+1) = start(b) + cnt(b)
    enddo
    cnt = 0
    do k = 1, ntot
      b = nint(recs(NREC*(k-1)+1), I4)
      order(start(b) + cnt(b)) = k
      cnt(b) = cnt(b) + 1
    enddo
    allocate( p(2,ntot), q(2,ntot) )
    do k = 1, ntot
      p(1,k) = recs(NREC*(order(k)-1)+2)
      p(2,k) = recs(NREC*(order(k)-1)+3)
      q(1,k) = recs(NREC*(order(k)-1)+4)
      q(2,k) = recs(NREC*(order(k)-1)+5)
    enddo
    call Morph_LS_Front_From_Points ( p, q, front, status )
  end subroutine Morph_LS_Contour


  !> The segments of this rank's blocks, in slot order, then cell (i
  !> fastest), then the two of a saddle: mine(NREC*nseg) as records (block,
  !> start x, y, end x, y); code and msg: the zero level at the edge of the
  !> band.
  subroutine scan_blocks ( grid, w, corner, mine, nseg, code, msg )
    type(morph_ls_grid_t),    intent(in)    :: grid
    real(R8),                 intent(in)    :: w(1-NG:, 1-NG:, :)
    real(R8),                 intent(in)    :: corner(:)
    real(R8), allocatable,    intent(out)   :: mine(:)
    integer(I4),              intent(out)   :: nseg
    integer(I4),              intent(out)   :: code
    character(len=*),         intent(out)   :: msg
    real(R8) :: f(4), xi, xi1, yj, yj1, e(2,0:3), cen, h
    logical  :: have(4), pos(4), cross(0:3), anyp, anyn
    integer(I4) :: n, s, b, ib, jb, i0, j0, li, lj, i, j, ne, sc, k, np, pr(2,2), npair
    logical :: east, north, nest

    n = grid%nbn
    h = grid%h
    nseg = 0
    code = MORPH_OK
    msg  = ''
    allocate( mine(NREC*16) )
    do s = 1, size(grid%blk)
      b  = grid%blk(s)
      ib = mod(b-1, grid%nblk(1)) + 1
      jb = (b-1)/grid%nblk(1) + 1
      i0 = (ib-1)*n
      j0 = (jb-1)*n
      east  = grid%nbr(2,s) /= 0
      north = grid%nbr(4,s) /= 0
      nest  = .false.
      if ( ib < grid%nblk(1) .and. jb < grid%nblk(2) ) then
        ne   = b + 1 + grid%nblk(1)
        nest = grid%active(ne)
      endif
      do lj = 1, n
        j = j0 + lj
        if ( j >= grid%nblk(2)*n ) cycle                  ! no cell beyond the last row of nodes
        do li = 1, n
          i = i0 + li
          if ( i >= grid%nblk(1)*n ) cycle
          ! the corners a, b, c, d and whether each is in an active block
          f(1) = w(li, lj, s)
          have(1) = .true.
          f(2) = w(li+1, lj, s)
          have(2) = li < n .or. east
          f(4) = w(li, lj+1, s)
          have(4) = lj < n .or. north
          if ( li < n .and. lj < n ) then
            f(3) = w(li+1, lj+1, s)
            have(3) = .true.
          else if ( li == n .and. lj == n ) then
            have(3) = nest
            f(3) = 0.0_R8
            if ( nest ) f(3) = corner(ne)
          else if ( li == n ) then
            f(3) = w(li+1, lj+1, s)
            have(3) = east
          else
            f(3) = w(li+1, lj+1, s)
            have(3) = north
          endif
          pos = f > 0.0_R8
          if ( .not. all(have) ) then
            anyp = any( have .and. pos )
            anyn = any( have .and. .not. pos )
            if ( anyp .and. anyn .and. code == MORPH_OK ) then
              code = MORPH_ERR_INPUT
              write(msg,'(A,I0,A,I0,A)') 'level-set contour: the zero level reaches the edge of the band at cell ', &
                    i, ', ', j, ' of the whole grid'
            endif
            cycle
          endif
          sc = 0
          if ( pos(1) ) sc = sc + 1
          if ( pos(2) ) sc = sc + 2
          if ( pos(3) ) sc = sc + 4
          if ( pos(4) ) sc = sc + 8
          if ( sc == 0 .or. sc == 15 ) cycle
          xi  = grid%x0(1) + real(i-1, R8)*h
          xi1 = grid%x0(1) + real(i, R8)*h
          yj  = grid%x0(2) + real(j-1, R8)*h
          yj1 = grid%x0(2) + real(j, R8)*h
          ! the edges counter-clockwise: e0 a->b, e1 b->c, e2 c->d, e3 d->a (by their start corners)
          cross(0) = pos(1) .neqv. pos(2)
          cross(1) = pos(2) .neqv. pos(3)
          cross(2) = pos(3) .neqv. pos(4)
          cross(3) = pos(4) .neqv. pos(1)
          if ( cross(0) ) e(:,0) = [ Morph_LS_Edge_Cross(f(1), f(2), xi, xi1, h), yj ]
          if ( cross(1) ) e(:,1) = [ xi1, Morph_LS_Edge_Cross(f(2), f(3), yj, yj1, h) ]
          if ( cross(2) ) e(:,2) = [ Morph_LS_Edge_Cross(f(4), f(3), xi, xi1, h), yj1 ]
          if ( cross(3) ) e(:,3) = [ xi, Morph_LS_Edge_Cross(f(1), f(4), yj, yj1, h) ]
          if ( sc == 5 .or. sc == 10 ) then
            cen = (((f(1) + f(2)) + f(3)) + f(4)) / 4.0_R8
            npair = 2
            if ( sc == 5 ) then
              if ( cen > 0.0_R8 ) then
                pr = reshape( [0,1, 2,3], [2,2] )
              else
                pr = reshape( [0,3, 2,1], [2,2] )
              endif
            else
              if ( cen <= 0.0_R8 ) then
                pr = reshape( [1,0, 3,2], [2,2] )
              else
                pr = reshape( [1,2, 3,0], [2,2] )
              endif
            endif
          else
            npair = 1
            do k = 0, 3                               ! from phi > 0 to phi <= 0 counter-clockwise
              if ( cross(k) .and. pos(k+1) ) pr(1,1) = k
              if ( cross(k) .and. .not. pos(k+1) ) pr(2,1) = k
            enddo
          endif
          do np = 1, npair                            ! those of length zero go in Morph_LS_Front_From_Points
            if ( NREC*(nseg+1) > size(mine) ) call grow ( mine )
            mine(NREC*nseg+1:NREC*nseg+NREC) = [ real(b,R8), e(1,pr(1,np)), e(2,pr(1,np)), &
                                                 e(1,pr(2,np)), e(2,pr(2,np)) ]
            nseg = nseg + 1
          enddo
        enddo
      enddo
    enddo
  end subroutine scan_blocks


  subroutine grow ( a )
    real(R8), allocatable, intent(inout) :: a(:)
    real(R8), allocatable :: b(:)
    allocate( b(2*size(a)) )
    b(1:size(a)) = a
    call move_alloc ( b, a )
  end subroutine grow

end module Morph_LS_Distance

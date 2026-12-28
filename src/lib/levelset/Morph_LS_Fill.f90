!>@brief The fill of the blocks that the band activates: the signed distance
!> of each of their nodes from the zero level of the Catmull-Rom bicubic
!> interpolant of phi, read from phi as it was before the band's update.
!>
!> THE BICUBIC (Morph_LS_Bicubic). From the values f(a, b) of a 4 x 4 block of
!> nodes (a along x, b along y) and a position (sx, sy) in units of h from
!> the node (2, 2), with s2 = s s and s3 = s2 s along each axis:
!>   w1 = ((-0.5 s3) + s2) - 0.5 s       d1 = ((-1.5 s2) + 2 s) - 0.5
!>   w2 = ((1.5 s3) - 2.5 s2) + 1        d2 = (4.5 s2) - 5 s
!>   w3 = ((-1.5 s3) + 2 s2) + 0.5 s     d3 = ((-4.5 s2) + 4 s) + 0.5
!>   w4 = (0.5 s3) - 0.5 s2              d4 = (1.5 s2) - s
!> and, summed from 0 with a outside and b inside, v the sum of
!> (f(a,b) wx(a)) wy(b), the derivatives along sx and sy those of
!> (f(a,b) dx(a)) wy(b) and (f(a,b) wx(a)) dy(b). It reproduces any
!> polynomial of degree 2 or less along each axis, inside the cell and out.
!>
!> THE CELL of a point p (Morph_LS_Fill_Eval): along each axis
!> c = floor((p - x0)/h), limited to [1, n - 3] with n the nodes of the whole
!> grid along the axis, node i at x0 + (i-1) h. The bicubic reads the nodes
!> c .. c+3 and s = (p - x0)/h - c, the place of p from the node c+1: in
!> [0, 1) inside the grid, beyond it in its first and last cells, where the 4
!> nodes stay in the grid. A point on a grid line, as a vertex of the zero
!> level is, falls in one cell. The gradient is the derivatives over h.
!>
!> THE DISTANCE (Morph_LS_Fill_Value). For the node q, from p0, its nearest
!> point on the front (the piecewise-linear zero level of Morph_LS_Contour),
!> and its signed distance sd from it: p0 onto the bicubic's zero level by
!> Newton along the gradient, 4 steps (p = p - (v/g2) g, g2 = gx gx + gy gy);
!> there the unit tangent t0 = (-ny, nx) of the normal n = g/sqrt(g2) and the
!> tangential residual r = (qx - px) tx + (qy - py) ty; then the point of the
!> level where q - p is normal to it: p(s) = the projection of pa + s t0, s the
!> root of the residual by the secant method from s = 0 and s = r(pa), 8
!> steps (sc = sb - (rb (sb - sa))/(rb - ra), or sb when rb = ra). The value
!> is sqrt(ex ex + ey ey), e = q - p, with the sign of sd (+ when sd > 0, the
!> fluid; - otherwise, the solid). The numbers of steps are fixed, so the
!> bits are the same on every rank. A FALLBACK gives sd itself, and its
!> cause: a node of a 4 x 4 block not gathered (1), g2 zero in a Newton step
!> or a tangent (2: the gradient zero, or its squares below the least
!> number), a point with |(p - x0)/h| > 1e9 or not finite (3).
!>
!> THE GATHER (Morph_LS_Fill_Gather). The cells cut by the zero level are
!> those of Morph_LS_Contour: the four corners in active blocks, phi > 0 at
!> some and phi <= 0 at others. A cell with a corner in an inactive block is
!> not cut, and nothing here refuses it: the contour has refused the zero
!> level at the edge of the band first. Every active node within
!> MORPH_LS_FILL_RADIUS nodes (along each axis) of a corner of a cut cell is
!> gathered on every rank with its phi. The iterations read within 1 node of
!> those corners on the fronts measured; a cell limited at the edge of the
!> grid reads one node further (its 4 x 4 nodes shifted inward by one): the
!> radius leaves one to spare. Reading only the gather, no filled block
!> reads another filled in the same update, and the gather can be made before
!> the update (Morph_LS_Grid_Update keeps the blocks, the spacing and the
!> first node): Fill_Gather on the grid and phi of before, then Update, Remap
!> and Fill_Blocks on the new grid.
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ: a build without fused multiply-adds gives the bits of any
!> implementation of the same formulas in the same order.
!>
!> THE OTHER RANKS. Morph_LS_Fill_Gather and Morph_LS_Fill_Blocks are
!> collectives: every rank calls them, in the same order, outside any OpenMP
!> region; the ranks share their verdicts, so either every rank refuses or
!> none does. Every rank ends with the same gather, and for any split of
!> the blocks with the same nodes and values (the places of the blocks in
!> it follow the order of the ranks), so the fill of a node has the same
!> bits on any rank and thread; the fallbacks are counted over all the
!> ranks. The rest talks to no other rank.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE,
!> MORPH_ERR_INPUT or MORPH_ERR_EXCHANGE in the status. A fallback compares
!> the NaN of a node not gathered, or divides by a zero gradient (the value
!> computed then is not used): a build that traps invalid operations or
!> divisions by zero (-ffpe-trap) stops there; no build of this repository
!> traps them.
module Morph_LS_Fill
  use iso_fortran_env,   only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_t
  use Morph_LS_HJ,       only: MORPH_LS_NG
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Halo_Fill
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Signed_Value, Morph_LS_Share_Verdict
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Nearest

  implicit none
  private

  integer(I4), parameter :: NG = MORPH_LS_NG
  !> The nodes gathered around the corners of the cut cells (THE GATHER).
  integer(I4), parameter, public :: MORPH_LS_FILL_RADIUS = 3
  !> The causes of a fallback (THE DISTANCE).
  integer(I4), parameter, public :: MORPH_LS_FILL_MISSING = 1, MORPH_LS_FILL_FLAT = 2, MORPH_LS_FILL_FAR = 3
  integer(I4), parameter :: NEWTON = 4, SECANT = 8
  real(R8),    parameter :: FAR = 1.0e9_R8
  !> A quiet NaN from its IEEE 754 bits, 0x7FF8000000000000, as Morph_LS_Grid.
  real(R8),    parameter :: QNAN = transfer( 9221120237041090560_I8, 0.0_R8 )

  !> A field given at a point: its value v and its gradient (gx, gy) at
  !> (px, py). The wall nodes read one in place of the bicubic of the gathered
  !> phi where the gather carries it (exact, below). at is pure: the nodes'
  !> loops call it from every thread.
  type, abstract, public :: morph_ls_field_t
  contains
    procedure(field_at_i), deferred :: at
  end type morph_ls_field_t

  abstract interface
    pure subroutine field_at_i ( this, px, py, v, gx, gy )
      import :: morph_ls_field_t, R8
      class(morph_ls_field_t), intent(in)  :: this
      real(R8),                intent(in)  :: px, py
      real(R8),                intent(out) :: v, gx, gy
    end subroutine field_at_i
  end interface

  !> The gathered phi: the grid's blocks, spacing and first node; tab(b) the
  !> place of block b in v, 0 when none of its nodes is gathered; v(nbn, nbn,
  !> place) phi at the gathered nodes, a NaN at the others (a gathered value
  !> is finite: Morph_LS_Fill_Gather refuses the others). Made by
  !> Morph_LS_Fill_Gather: the routines that read it check its grid, not its
  !> arrays. exact, none after Morph_LS_Fill_Gather: the field that the
  !> caller knows at every point and associates here for the wall nodes to
  !> read in place of the bicubic (Morph_LS_Nodes); the fill never reads it.
  type, public :: morph_ls_fill_gather_t
    integer(I4) :: nbn = 0
    integer(I4) :: nblk(2) = 0
    real(R8)    :: h = 0.0_R8
    real(R8)    :: x0(2) = 0.0_R8
    integer(I4), allocatable :: tab(:)
    real(R8),    allocatable :: v(:,:,:)
    class(morph_ls_field_t), pointer :: exact => null()
  end type morph_ls_fill_gather_t

  public :: Morph_LS_Bicubic, Morph_LS_Fill_Eval, Morph_LS_Fill_Value
  public :: Morph_LS_Fill_Gather, Morph_LS_Fill_Blocks

contains

  !> The weights of the value and of the derivative at s (THE BICUBIC).
  pure subroutine weights ( s, w, d )
    real(R8), intent(in)  :: s
    real(R8), intent(out) :: w(4), d(4)
    real(R8) :: s2, s3
    s2 = s*s
    s3 = s2*s
    w(1) = ((-0.5_R8*s3) + s2) - (0.5_R8*s)
    w(2) = ((1.5_R8*s3) - (2.5_R8*s2)) + 1.0_R8
    w(3) = ((-1.5_R8*s3) + (2.0_R8*s2)) + (0.5_R8*s)
    w(4) = (0.5_R8*s3) - (0.5_R8*s2)
    d(1) = ((-1.5_R8*s2) + (2.0_R8*s)) - 0.5_R8
    d(2) = (4.5_R8*s2) - (5.0_R8*s)
    d(3) = ((-4.5_R8*s2) + (4.0_R8*s)) + 0.5_R8
    d(4) = (1.5_R8*s2) - s
  end subroutine weights


  !> The value v and the derivatives gx, gy along sx and sy (per unit of s) of
  !> the Catmull-Rom bicubic of f(4, 4) at (sx, sy) (THE BICUBIC).
  pure subroutine Morph_LS_Bicubic ( f, sx, sy, v, gx, gy )
    real(R8), intent(in)  :: f(4,4), sx, sy
    real(R8), intent(out) :: v, gx, gy
    real(R8)    :: wx(4), dx(4), wy(4), dy(4)
    integer(I4) :: a, b

    call weights ( sx, wx, dx )
    call weights ( sy, wy, dy )
    v  = 0.0_R8
    gx = 0.0_R8
    gy = 0.0_R8
    do a = 1, 4
      do b = 1, 4
        v  = v  + ((f(a,b)*wx(a))*wy(b))
        gx = gx + ((f(a,b)*dx(a))*wy(b))
        gy = gy + ((f(a,b)*wx(a))*dy(b))
      enddo
    enddo
  end subroutine Morph_LS_Bicubic


  !> The bicubic of the gathered phi at (px, py) (THE CELL): the value v and
  !> the gradient (gx, gy); why = 0, or a fallback's cause with v, gx, gy
  !> zero: MORPH_LS_FILL_MISSING for a gather not made, then
  !> MORPH_LS_FILL_FAR, then MORPH_LS_FILL_MISSING for a node not gathered.
  pure subroutine Morph_LS_Fill_Eval ( gath, px, py, v, gx, gy, why )
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: px, py
    real(R8),                     intent(out) :: v, gx, gy
    integer(I4),                  intent(out) :: why
    real(R8)    :: qx, qy, f(4,4)
    integer(I4) :: n, ic, jc, a, b, i, j, ib, jb, p

    v   = 0.0_R8
    gx  = 0.0_R8
    gy  = 0.0_R8
    why = 0
    if ( .not. allocated(gath%tab) ) then                         ! nothing gathered (and no spacing)
      why = MORPH_LS_FILL_MISSING
      return
    endif
    qx = (px - gath%x0(1)) / gath%h
    qy = (py - gath%x0(2)) / gath%h
    if ( .not. ( abs(qx) <= FAR .and. abs(qy) <= FAR ) ) then     ! false for a NaN too
      why = MORPH_LS_FILL_FAR
      return
    endif
    n  = gath%nbn
    ic = min( max( floor(qx), 1 ), gath%nblk(1)*n - 3 )
    jc = min( max( floor(qy), 1 ), gath%nblk(2)*n - 3 )
    do a = 1, 4
      i  = ic + a - 1
      ib = (i-1)/n + 1
      do b = 1, 4
        j  = jc + b - 1
        jb = (j-1)/n + 1
        p  = gath%tab(ib + (jb-1)*gath%nblk(1))
        if ( p == 0 ) then
          why = MORPH_LS_FILL_MISSING
          return
        endif
        f(a,b) = gath%v(i - (ib-1)*n, j - (jb-1)*n, p)
        if ( .not. ( abs(f(a,b)) <= huge(1.0_R8) ) ) then
          why = MORPH_LS_FILL_MISSING
          return
        endif
      enddo
    enddo
    call Morph_LS_Bicubic ( f, qx - real(ic, R8), qy - real(jc, R8), v, gx, gy )
    gx = gx / gath%h
    gy = gy / gath%h
  end subroutine Morph_LS_Fill_Eval


  !> The bicubic at (px, py) and g2 = gx gx + gy gy; a fallback when g2 is
  !> zero (MORPH_LS_FILL_FLAT). A fallback of Morph_LS_Fill_Eval keeps its
  !> cause (its gradient, and so g2, zero).
  pure subroutine eval_g2 ( gath, px, py, v, gx, gy, g2, why )
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: px, py
    real(R8),                     intent(out) :: v, gx, gy, g2
    integer(I4),                  intent(out) :: why

    call Morph_LS_Fill_Eval ( gath, px, py, v, gx, gy, why )
    g2 = (gx*gx) + (gy*gy)
    if ( why == 0 .and. g2 == 0.0_R8 ) why = MORPH_LS_FILL_FLAT
  end subroutine eval_g2


  !> (px, py) moved onto the bicubic's zero level by Newton (THE DISTANCE); on
  !> a fallback (rx, ry) is the point where it fell back.
  pure subroutine project ( gath, px, py, rx, ry, why )
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: px, py
    real(R8),                     intent(out) :: rx, ry
    integer(I4),                  intent(out) :: why
    real(R8)    :: v, gx, gy, g2, c
    integer(I4) :: k

    rx = px
    ry = py
    do k = 1, NEWTON
      call eval_g2 ( gath, rx, ry, v, gx, gy, g2, why )
      if ( why /= 0 ) return
      c  = v / g2
      rx = rx - (c*gx)
      ry = ry - (c*gy)
    enddo
  end subroutine project


  !> The tangential residual r of q at the point p of the level, and the unit
  !> tangent (tx, ty) there (THE DISTANCE); on a fallback they are not used.
  pure subroutine tangential ( gath, qx, qy, px, py, r, tx, ty, why )
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: qx, qy, px, py
    real(R8),                     intent(out) :: r, tx, ty
    integer(I4),                  intent(out) :: why
    real(R8) :: v, gx, gy, g2, gn

    call eval_g2 ( gath, px, py, v, gx, gy, g2, why )
    gn = sqrt(g2)
    tx = -(gy/gn)
    ty = gx/gn
    r  = ((qx - px)*tx) + ((qy - py)*ty)
  end subroutine tangential


  !> The signed distance val of the node (qx, qy) from the bicubic's zero
  !> level, from its nearest point (p0x, p0y) on the front and its signed
  !> distance sd from it (THE DISTANCE); why = 0, or a fallback's cause with
  !> val = sd.
  pure subroutine Morph_LS_Fill_Value ( gath, qx, qy, p0x, p0y, sd, val, why )
    type(morph_ls_fill_gather_t), intent(in)  :: gath
    real(R8),                     intent(in)  :: qx, qy, p0x, p0y, sd
    real(R8),                     intent(out) :: val
    integer(I4),                  intent(out) :: why
    real(R8)    :: pax, pay, t0x, t0y, pbx, pby, tx, ty, ra, rb, sa, sb, sc, den, ex, ey, d
    integer(I4) :: k

    val = sd
    ! A projection that falls back stops at the point where it did, and the
    ! tangent there falls back the same way: one check, after each tangent.
    call project ( gath, p0x, p0y, pax, pay, why )
    call tangential ( gath, qx, qy, pax, pay, ra, t0x, t0y, why )
    if ( why /= 0 ) return
    sa = 0.0_R8
    sb = ra
    do k = 0, SECANT                                       ! SECANT steps: the last update is not used
      call project ( gath, pax + (sb*t0x), pay + (sb*t0y), pbx, pby, why )
      call tangential ( gath, qx, qy, pbx, pby, rb, tx, ty, why )
      if ( why /= 0 ) return
      den = rb - ra
      if ( abs(den) > 0.0_R8 ) then
        sc = sb - ((rb*(sb - sa)) / den)
      else
        sc = sb
      endif
      sa = sb
      ra = rb
      sb = sc
    enddo
    ex = qx - pbx
    ey = qy - pby
    d  = sqrt((ex*ex) + (ey*ey))
    if ( sd > 0.0_R8 ) then
      val = d
    else
      val = -d
    endif
  end subroutine Morph_LS_Fill_Value


  !> The gather of this rank's blocks phi(nbn, nbn, slot) on the grid of
  !> blocks, made on every rank (THE GATHER). A collective. Refused on every
  !> rank, the gather empty, when one rank refuses: a grid not initialised,
  !> shapes that are not the grid's or fewer than 4 nodes along an axis of the
  !> grid (MORPH_ERR_SHAPE), an exchange that is not the grid's
  !> (MORPH_ERR_EXCHANGE), a value that is not finite on an active block
  !> (MORPH_ERR_INPUT); an exchange that fails returns its status.
  subroutine Morph_LS_Fill_Gather ( grid, exch, phi, gath, status )
    type(morph_ls_grid_t),        intent(in)    :: grid
    class(morph_exchange_t),      intent(inout) :: exch
    real(R8),                     intent(in)    :: phi(:,:,:)
    type(morph_ls_fill_gather_t), intent(out)   :: gath
    type(morph_status_t),         intent(out)   :: status
    real(R8),    allocatable :: w(:,:,:), corner(:), got(:), cg(:), mine(:), cuts(:), recs(:)
    integer(I4), allocatable :: counts(:)
    logical,     allocatable :: mark(:,:,:)
    integer(I4) :: n, ns, nb, nr, pr, k, s, b, code, ncut, nrec, np, i, j, ib, jb
    logical :: ok
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    code = MORPH_OK
    msg  = ''
    if ( .not. allocated(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      msg  = 'level-set fill gather: the grid is not initialised'
    else if ( size(phi,1) /= grid%nbn .or. size(phi,2) /= grid%nbn .or. size(phi,3) /= size(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set fill gather: phi is ', size(phi,1), ' x ', &
            size(phi,2), ' x ', size(phi,3), ' (the grid: ', grid%nbn, ' nodes per block side, ', &
            size(grid%blk), ' blocks here)'
    else if ( grid%nblk(1)*grid%nbn < 4 .or. grid%nblk(2)*grid%nbn < 4 ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A)') 'level-set fill gather: a grid of ', grid%nblk(1)*grid%nbn, ' x ', &
            grid%nblk(2)*grid%nbn, ' nodes (the bicubic reads 4 along each axis)'
    else if ( exch%rank() /= grid%me .or. exch%nranks() /= grid%nranks ) then
      code = MORPH_ERR_EXCHANGE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'level-set fill gather: the exchange is rank ', exch%rank(), &
            ' of ', exch%nranks(), ', the grid rank ', grid%me, ' of ', grid%nranks
    else if ( .not. all( abs(phi) <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set fill gather: a value of phi that is not finite on an active block'
    endif
    call Morph_LS_Share_Verdict ( exch, 'level-set fill gather', code, msg, [ real(R8) :: ], got, status, ok )
    if ( .not. ok ) return

    n  = grid%nbn
    ns = size(grid%blk)
    nb = size(grid%owner)
    nr = grid%nranks
    ! the ghosts toward the active neighbours, and the first node of every active block
    allocate( w(1-NG:n+NG, 1-NG:n+NG, ns) )                ! the corners of the ghosts are not read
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
    allocate( corner(nb) )                                  ! read for the active blocks only
    do k = 1, size(cg)/2
      corner(nint(cg(2*k-1))) = cg(2*k)
    enddo

    ! the cut cells of every rank
    call cut_cells ( grid, w, corner, mine, ncut )
    counts = 1
    deallocate( got )
    allocate( got(nr) )
    call exch%allgather ( [ real(ncut, R8) ], got, counts, status )
    if ( .not. status%ok() ) return
    do pr = 0, nr-1
      counts(pr) = 2*nint(got(pr+1), I4)
    enddo
    allocate( cuts(sum(counts)) )
    call exch%allgather ( mine(1:2*ncut), cuts, counts, status )
    if ( .not. status%ok() ) return

    ! this rank's active nodes near a corner of a cut cell, gathered with their phi
    allocate( mark(n, n, ns) )
    mark = .false.
    do k = 1, size(cuts)/2
      call mark_box ( grid, nint(cuts(2*k-1), I4), nint(cuts(2*k), I4), mark )
    enddo
    nrec = count(mark)
    deallocate( mine )
    allocate( mine(3*nrec) )
    k = 0
    do s = 1, ns
      b  = grid%blk(s)
      ib = mod(b-1, grid%nblk(1))
      jb = (b-1)/grid%nblk(1)
      do j = 1, n
        do i = 1, n
          if ( .not. mark(i,j,s) ) cycle
          mine(3*k+1:3*k+3) = [ real(ib*n + i, R8), real(jb*n + j, R8), phi(i,j,s) ]
          k = k + 1
        enddo
      enddo
    enddo
    counts = 1
    call exch%allgather ( [ real(nrec, R8) ], got, counts, status )
    if ( .not. status%ok() ) return
    do pr = 0, nr-1
      counts(pr) = 3*nint(got(pr+1), I4)
    enddo
    allocate( recs(sum(counts)) )
    call exch%allgather ( mine, recs, counts, status )
    if ( .not. status%ok() ) return

    ! the table: the same on every rank; for another split, the same nodes in other places
    gath%nbn  = n
    gath%nblk = grid%nblk
    gath%h    = grid%h
    gath%x0   = grid%x0
    allocate( gath%tab(nb) )
    gath%tab = 0
    np = 0
    do k = 1, size(recs)/3
      b = block_of ( grid, nint(recs(3*k-2), I4), nint(recs(3*k-1), I4) )
      if ( gath%tab(b) == 0 ) then
        np = np + 1
        gath%tab(b) = np
      endif
    enddo
    allocate( gath%v(n, n, np) )
    gath%v = QNAN
    do k = 1, size(recs)/3
      i = nint(recs(3*k-2), I4)
      j = nint(recs(3*k-1), I4)
      b = block_of ( grid, i, j )
      gath%v(i - mod(b-1, grid%nblk(1))*n, j - ((b-1)/grid%nblk(1))*n, gath%tab(b)) = recs(3*k)
    enddo
  end subroutine Morph_LS_Fill_Gather


  !> The block of the node (i, j) of the whole grid.
  pure integer(I4) function block_of ( grid, i, j ) result ( b )
    type(morph_ls_grid_t), intent(in) :: grid
    integer(I4),           intent(in) :: i, j
    b = (i-1)/grid%nbn + 1 + ((j-1)/grid%nbn)*grid%nblk(1)
  end function block_of


  !> The cells of this rank's blocks cut by the zero level (THE GATHER), as
  !> the pairs (i, j) of their corner a in the whole grid: cut(2*ncut).
  subroutine cut_cells ( grid, w, corner, cut, ncut )
    type(morph_ls_grid_t), intent(in)  :: grid
    real(R8),              intent(in)  :: w(1-NG:, 1-NG:, :)
    real(R8),              intent(in)  :: corner(:)
    real(R8), allocatable, intent(out) :: cut(:)
    integer(I4),           intent(out) :: ncut
    real(R8)    :: f(4)
    logical     :: pos(4), east, north
    integer(I4) :: n, s, b, ib, jb, li, lj, i, j

    n    = grid%nbn
    ncut = 0
    allocate( cut(32) )
    do s = 1, size(grid%blk)
      b  = grid%blk(s)
      ib = mod(b-1, grid%nblk(1)) + 1
      jb = (b-1)/grid%nblk(1) + 1
      east  = grid%nbr(2,s) /= 0                            ! false toward an inactive block and at the edge
      north = grid%nbr(4,s) /= 0                            ! of the grid: no cell beyond its last row of nodes
      do lj = 1, n
        if ( lj == n .and. .not. north ) cycle
        j = (jb-1)*n + lj
        do li = 1, n
          if ( li == n .and. .not. east ) cycle
          i = (ib-1)*n + li
          f(1) = w(li, lj, s)
          f(2) = w(li+1, lj, s)
          f(4) = w(li, lj+1, s)
          if ( li == n .and. lj == n ) then                 ! east and north: the block across c is in the grid
            if ( .not. grid%active(b + 1 + grid%nblk(1)) ) cycle
            f(3) = corner(b + 1 + grid%nblk(1))
          else
            f(3) = w(li+1, lj+1, s)
          endif
          pos = f > 0.0_R8
          if ( all(pos) .or. .not. any(pos) ) cycle
          if ( 2*(ncut+1) > size(cut) ) call grow ( cut )
          cut(2*ncut+1:2*ncut+2) = [ real(i, R8), real(j, R8) ]
          ncut = ncut + 1
        enddo
      enddo
    enddo
  end subroutine cut_cells


  !> The nodes of this rank's active blocks within MORPH_LS_FILL_RADIUS of a
  !> corner of the cut cell (ci, cj) marked.
  subroutine mark_box ( grid, ci, cj, mark )
    type(morph_ls_grid_t), intent(in)    :: grid
    integer(I4),           intent(in)    :: ci, cj
    logical,               intent(inout) :: mark(:,:,:)
    integer(I4) :: n, i, j, b, s

    n = grid%nbn
    do j = max( cj - MORPH_LS_FILL_RADIUS, 1 ), min( cj + 1 + MORPH_LS_FILL_RADIUS, grid%nblk(2)*n )
      do i = max( ci - MORPH_LS_FILL_RADIUS, 1 ), min( ci + 1 + MORPH_LS_FILL_RADIUS, grid%nblk(1)*n )
        b = block_of ( grid, i, j )
        s = grid%slot(b)
        if ( s == 0 ) cycle                                 ! inactive, or on another rank
        mark(i - mod(b-1, grid%nblk(1))*n, j - ((b-1)/grid%nblk(1))*n, s) = .true.
      enddo
    enddo
  end subroutine mark_box


  subroutine grow ( a )
    real(R8), allocatable, intent(inout) :: a(:)
    real(R8), allocatable :: b(:)
    allocate( b(2*size(a)) )
    b(1:size(a)) = a
    call move_alloc ( b, a )
  end subroutine grow


  !> The fill of this rank's slots s with which(s) true in phi(nbn, nbn,
  !> slot) (THE DISTANCE, from the front, the tree built from it and the
  !> gather); the other slots untouched. nfall: the nodes of all the ranks
  !> that fell back. A collective. Refused on every rank, phi untouched and
  !> nfall 0, when one rank refuses: a grid not initialised, a phi or a which
  !> that is not the grid's on this rank (MORPH_ERR_SHAPE), an exchange that
  !> is not the grid's (MORPH_ERR_EXCHANGE), a gather not made or of another
  !> grid, an empty front, a tree not built or of another size
  !> (MORPH_ERR_INPUT). An exchange that fails in the count of the fallbacks
  !> returns its status, the slots filled and nfall 0.
  subroutine Morph_LS_Fill_Blocks ( grid, exch, front, tree, gath, which, phi, nfall, status )
    type(morph_ls_grid_t),        intent(in)    :: grid
    class(morph_exchange_t),      intent(inout) :: exch
    type(morph_ls_front_t),       intent(in)    :: front
    type(morph_aabb_t),           intent(in)    :: tree
    type(morph_ls_fill_gather_t), intent(in)    :: gath
    logical,                      intent(in)    :: which(:)
    real(R8),                     intent(inout) :: phi(:,:,:)
    integer(I4),                  intent(out)   :: nfall
    type(morph_status_t),         intent(out)   :: status
    real(R8),    allocatable :: got(:)
    integer(I4), allocatable :: counts(:)
    integer(I4) :: n, k, b, i0, j0, i, j, s, why, mine, code
    real(R8)    :: qx, qy, t, px, py, d2, sd, val
    logical     :: ok
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    nfall = 0
    code  = MORPH_OK
    msg   = ''
    if ( .not. allocated(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      msg  = 'level-set fill: the grid is not initialised'
    else if ( size(phi,1) /= grid%nbn .or. size(phi,2) /= grid%nbn .or. size(phi,3) /= size(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set fill: phi is ', size(phi,1), ' x ', size(phi,2), &
            ' x ', size(phi,3), ' (the grid: ', grid%nbn, ' nodes per block side, ', size(grid%blk), ' blocks here)'
    else if ( size(which) /= size(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A)') 'level-set fill: ', size(which), ' flags for ', size(grid%blk), ' blocks here'
    else if ( exch%rank() /= grid%me .or. exch%nranks() /= grid%nranks ) then
      code = MORPH_ERR_EXCHANGE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'level-set fill: the exchange is rank ', exch%rank(), ' of ', &
            exch%nranks(), ', the grid rank ', grid%me, ' of ', grid%nranks
    else if ( .not. allocated(gath%tab) ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set fill: the gather is not made'
    else if ( gath%nbn /= grid%nbn .or. any( gath%nblk /= grid%nblk ) .or. .not. ( gath%h == grid%h ) .or. &
              .not. all( gath%x0 == grid%x0 ) ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set fill: a gather of another grid'
    else if ( front%ns == 0 ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set fill: the front is empty'
    else if ( .not. allocated(tree%perm) ) then
      code = MORPH_ERR_INPUT
      msg  = 'level-set fill: the tree is not built'
    else if ( size(tree%perm) /= front%ns ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,I0,A,I0,A)') 'level-set fill: a tree of ', size(tree%perm), ' segments for a front of ', &
            front%ns, ' (build it from this front)'
    endif
    call Morph_LS_Share_Verdict ( exch, 'level-set fill', code, msg, [ real(R8) :: ], got, status, ok )
    if ( .not. ok ) return

    n    = grid%nbn
    mine = 0
    do k = 1, size(grid%blk)
      if ( .not. which(k) ) cycle
      b  = grid%blk(k)
      i0 = mod(b-1, grid%nblk(1)) * n
      j0 = ((b-1)/grid%nblk(1)) * n
      !$omp parallel do private(i,j,qx,qy,s,t,px,py,d2,sd,val,why) reduction(+:mine)
      do j = 1, n
        do i = 1, n
          qx = grid%x0(1) + real(i0+i-1, R8)*grid%h
          qy = grid%x0(2) + real(j0+j-1, R8)*grid%h
          call Morph_AABB_Nearest ( tree, front, qx, qy, s, t, px, py, d2 )
          sd = Morph_LS_Signed_Value ( front, qx, qy, s, t, px, py, d2 )
          call Morph_LS_Fill_Value ( gath, qx, qy, px, py, sd, val, why )
          phi(i,j,k) = val
          if ( why /= 0 ) mine = mine + 1
        enddo
      enddo
      !$omp end parallel do
    enddo

    allocate( counts(0:grid%nranks-1) )
    counts = 1
    deallocate( got )
    allocate( got(grid%nranks) )
    call exch%allgather ( [ real(mine, R8) ], got, counts, status )
    if ( .not. status%ok() ) return
    nfall = nint(sum(got), I4)
  end subroutine Morph_LS_Fill_Blocks

end module Morph_LS_Fill

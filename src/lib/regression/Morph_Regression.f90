!>@brief The regression of a 2-D wall: its start (Morph_Regression_Init) on a
!> wall given by the caller, a polyline of faces with the fluid on the left.
!>
!> THE WALL (morph_wall2d_t). Vertices x(2, nv), segments seg(2, ns) (first
!> and second vertex, fluid on the left), per segment its kind,
!> MORPH_FACE_BURNING or MORPH_FACE_INHIBITED, and its material, > 0. The
!> wall's vertices are the wall nodes.
!>
!> THE START, in this order:
!>  1. refused: a kind that is not BURNING or INHIBITED, a material <= 0;
!>  2. the chains: segments joined at shared vertices, refused where a vertex
!>     has more than one segment in or out. Taken in segment order: a segment
!>     not yet in a chain starts one, walked back to its open start (an open
!>     chain); a closed chain starts at its least segment;
!>  3. the extension: at each open end of a chain whose end segment is
!>     BURNING, a segment on its line, outward, of length
!>     Lext = (|p - c| + R) + (m_off + t0), p the end, c the centre and R the
!>     half diagonal of the grid's box: it ends beyond the box by more than
!>     m_off + t0. front0 = the BURNING segments in segment order; the
!>     extended front = front0, then the extensions in chain order (the start
!>     before the end); a vertex between two segments of different materials
!>     breaks the slope; the wall front = every segment;
!>  4. refused: a wall vertex outside [x0 + 3 h, x0 + (N - 4) h] on an axis;
!>  5. the band: block b active when Morph_LS_Band_Block on the extended
!>     front with thr = M h + t0 wants it (every rank decides every block);
!>  6. at each node of this rank's active blocks: phi0 the signed distance
!>     from the extended front (refused, on every rank, when the nearest point
!>     of a node is the open end of an extension); cp0 = (cps, cpt) the
!>     nearest point on front0 and the vertex rule; phiP0 the signed distance
!>     from the wall front; phi_I (Morph_LS_Inert_Field); nmat = material_at;
!>  7. the anchors: an inner vertex of a chain (every vertex of a closed one)
!>     where cross(t_in, t_out) < 0 (a convex edge of the solid) and
!>     atan2(|cross|, t_in.t_out) > anchor_angle;
!>  8. the nodes on psi0 = 0: the wall vertices as nodes (Morph_LS_Nodes_Init),
!>     one Morph_LS_Nodes_Step on the gather of phi0 with ds = h, merge off,
!>     the extended front for the far sign; refused when a stencil was not
!>     gathered; then Morph_LS_Nodes_Init at the new places (u, r0). A chain
!>     with an INHIBITED segment is refused (the rule for their nodes is still to come).
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ: an emulation in that order gives the same bits.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE or
!> MORPH_ERR_INPUT in the status (an exchange that fails, its own), and
!> leave reg not ready.
module Morph_Regression
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_t
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Grid_Init
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init, Morph_LS_Signed_Value, Morph_LS_Share_Verdict
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Build, Morph_AABB_Nearest
  use Morph_LS_Band,     only: Morph_LS_Band_Block
  use Morph_LS_Velocity, only: Morph_LS_Velocity_Vertex
  use Morph_LS_Inert,    only: Morph_LS_Inert_Field
  use Morph_LS_Fill,     only: morph_ls_fill_gather_t, Morph_LS_Fill_Gather
  use Morph_LS_Nodes,    only: morph_ls_nodes_t, morph_ls_nodes_count_t, Morph_LS_Nodes_Init, Morph_LS_Nodes_Step

  implicit none
  private

  integer(I4), parameter, public :: MORPH_FACE_BURNING   = 1
  integer(I4), parameter, public :: MORPH_FACE_INHIBITED = 2

  type, public :: morph_wall2d_t
    real(R8),    allocatable :: x(:,:)      !> (2, nv)
    integer(I4), allocatable :: seg(:,:)    !> (2, ns) fluid on the left
    integer(I4), allocatable :: kind(:)     !> (ns) MORPH_FACE_*
    integer(I4), allocatable :: mat(:)      !> (ns) > 0
  end type morph_wall2d_t

  type, public :: morph_reg_params_t
    real(R8) :: M            = 4.0_R8      !> the band's half width in h at the start
    real(R8) :: t0           = 0.0_R8      !> [m] the start's stroke
    real(R8) :: m_off        = 0.0_R8      !> [m] the band's off margin
    real(R8) :: anchor_angle = 0.5235987755982988_R8   !> [rad] (30 degrees)
  end type morph_reg_params_t

  type, public :: morph_regression_t
    type(morph_ls_grid_t)    :: grid
    type(morph_ls_front_t)   :: front0, frontE, frontW
    type(morph_aabb_t)       :: treeE
    type(morph_ls_nodes_t)   :: nodes
    real(R8),    allocatable :: phi(:,:,:), phi0(:,:,:), phiP0(:,:,:), phiI(:,:,:), cpt(:,:,:)
    integer(I4), allocatable :: cps(:,:,:), nmat(:,:,:)
    integer(I4), allocatable :: face_kind(:), face_mat(:)
    real(R8),    allocatable :: D(:)        !> accumulated displacement per wall segment
    type(morph_reg_params_t) :: par
    real(R8)    :: move = 0.0_R8            !> the largest move of a node onto psi0 = 0
    logical     :: ready = .false.
  end type morph_regression_t

  abstract interface
    pure integer(I4) function morph_material_at_i ( x, y )
      import :: I4, R8
      real(R8), intent(in) :: x, y
    end function morph_material_at_i
  end interface
  public :: morph_material_at_i

  public :: Morph_Regression_Init, Morph_Regression_Free

contains

  !> The start (module header) on the grid of nblk blocks of nbn x nbn nodes,
  !> spacing h, first node x0, owner(b) the rank of block b; casing and
  !> planes as Morph_LS_Inert_Field. A collective.
  subroutine Morph_Regression_Init ( reg, wall, nbn, nblk, h, x0, owner, par, material_at, exch, status, &
                                     casing, plane_p, plane_n )
    type(morph_regression_t),       intent(inout)        :: reg
    type(morph_wall2d_t),           intent(in)           :: wall
    integer(I4),                    intent(in)           :: nbn, nblk(2), owner(:)
    real(R8),                       intent(in)           :: h, x0(2)
    type(morph_reg_params_t),       intent(in)           :: par
    procedure(morph_material_at_i)                       :: material_at
    class(morph_exchange_t),        intent(inout)        :: exch
    type(morph_status_t),           intent(out)          :: status
    type(morph_ls_front_t),         intent(in), optional :: casing
    real(R8),                       intent(in), optional :: plane_p(:,:), plane_n(:,:)
    integer(I4), allocatable :: cfirst(:), cseg(:), ext_end(:), ext_seg(:), vmap(:), sg(:,:), smat(:), nfirst(:)
    logical,     allocatable :: cclosed(:), want(:), anc(:), nclosed(:)
    real(R8),    allocatable :: xv(:,:), got(:), xn(:,:), xold(:,:)
    type(morph_ls_grid_t)    :: g0
    type(morph_aabb_t)       :: tree0, treeW
    type(morph_ls_fill_gather_t) :: gath
    type(morph_ls_nodes_count_t) :: cnt
    type(morph_status_t)     :: st
    integer(I4) :: nv, ns, nch, nb, nx(2), a, b, c, k, e, ks, nbs, ne, i, j, i0, j0, s, si, so, nn, nbad, code
    real(R8)    :: bx, by, cx, cy, rr, ex, ey, el, tx, ty, px, py, dpx, dpy, le, thr, qx, qy, t, d2, cr, dt
    real(R8)    :: tix, tiy, tox, toy, pxq, pyq
    logical     :: wanted, exact, ok
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    reg%ready = .false.
    nv = size(wall%x,2)
    ns = size(wall%seg,2)
    if ( size(wall%x,1) /= 2 .or. size(wall%seg,1) /= 2 .or. size(wall%kind) /= ns .or. size(wall%mat) /= ns &
         .or. ns < 1 ) then
      call status%fail ( MORPH_ERR_SHAPE, 'regression start: the wall is not x(2, nv), seg(2, ns), kind(ns), mat(ns)' )
      return
    endif
    if ( any( wall%seg < 1 .or. wall%seg > nv ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'regression start: a segment joins a vertex that does not exist' )
      return
    endif
    do k = 1, ns                                                       ! 1
      if ( wall%kind(k) /= MORPH_FACE_BURNING .and. wall%kind(k) /= MORPH_FACE_INHIBITED ) then
        write(msg,'(A,I0,A,I0,A)') 'regression start: segment ', k, ' of kind ', wall%kind(k), &
              ' (BURNING or INHIBITED)'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
      if ( wall%mat(k) <= 0 ) then
        write(msg,'(A,I0,A,I0,A)') 'regression start: segment ', k, ' of material ', wall%mat(k), ' (> 0)'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo

    call chains ( wall%seg, nv, cfirst, cseg, cclosed, nch, ok )       ! 2
    if ( .not. ok ) then
      call status%fail ( MORPH_ERR_INPUT, 'regression start: a vertex with more than one segment in or out' )
      return
    endif

    nx = nblk*nbn                                                      ! 4
    do k = 1, nv
      do a = 1, 2
        if ( .not. ( x0(a) + 3.0_R8*h <= wall%x(a,k) .and. wall%x(a,k) <= x0(a) + real(nx(a)-4, R8)*h ) ) then
          write(msg,'(A,I0,A)') 'regression start: wall vertex ', k, ' within 3 nodes of the grid''s edge or beyond'
          call status%fail ( MORPH_ERR_INPUT, msg )
          return
        endif
      enddo
    enddo

    bx = x0(1) + real(nx(1)-1, R8)*h                                    ! 3
    by = x0(2) + real(nx(2)-1, R8)*h
    cx = x0(1) + 0.5_R8*(bx - x0(1))
    cy = x0(2) + 0.5_R8*(by - x0(2))
    rr = 0.5_R8*sqrt((bx - x0(1))*(bx - x0(1)) + (by - x0(2))*(by - x0(2)))
    allocate( ext_end(2*nch), ext_seg(2*nch) )
    ne = 0
    do c = 1, nch
      if ( cclosed(c) ) cycle
      do e = 0, 1
        if ( e == 0 ) then
          ks = cseg(cfirst(c))
        else
          ks = cseg(cfirst(c+1)-1)
        endif
        if ( wall%kind(ks) /= MORPH_FACE_BURNING ) cycle
        ne = ne + 1
        ext_end(ne) = e
        ext_seg(ne) = ks
      enddo
    enddo
    nbs = count( wall%kind == MORPH_FACE_BURNING )
    ! the extended front's vertices: the wall's, then one per extension
    allocate( xv(2, nv + ne), sg(2, nbs + ne), smat(nbs + ne) )
    xv(:,1:nv) = wall%x
    s = 0
    do k = 1, ns
      if ( wall%kind(k) /= MORPH_FACE_BURNING ) cycle
      s = s + 1
      sg(:,s) = wall%seg(:,k)
      smat(s) = wall%mat(k)
    enddo
    do k = 1, ne
      ks = ext_seg(k)
      ex = wall%x(1,wall%seg(2,ks)) - wall%x(1,wall%seg(1,ks))
      ey = wall%x(2,wall%seg(2,ks)) - wall%x(2,wall%seg(1,ks))
      el = sqrt(ex*ex + ey*ey)
      tx = ex/el
      ty = ey/el
      if ( ext_end(k) == 0 ) then
        a = wall%seg(1,ks)
        tx = -tx
        ty = -ty
      else
        a = wall%seg(2,ks)
      endif
      px  = wall%x(1,a)
      py  = wall%x(2,a)
      dpx = px - cx
      dpy = py - cy
      le  = (sqrt(dpx*dpx + dpy*dpy) + rr) + (par%m_off + par%t0)
      xv(1,nv+k) = px + le*tx
      xv(2,nv+k) = py + le*ty
      if ( ext_end(k) == 0 ) then
        sg(:,nbs+k) = [ nv+k, a ]
      else
        sg(:,nbs+k) = [ a, nv+k ]
      endif
      smat(nbs+k) = wall%mat(ks)
    enddo
    call compact_front ( xv, sg(:,1:nbs), smat(1:nbs), reg%front0, st )
    if ( st%ok() ) call compact_front ( xv, sg, smat, reg%frontE, st )
    if ( st%ok() ) call compact_front ( wall%x, wall%seg, wall%mat, reg%frontW, st )
    if ( .not. st%ok() ) then
      status = st
      return
    endif
    call Morph_AABB_Build ( reg%treeE, reg%frontE, st )
    call Morph_AABB_Build ( tree0, reg%front0, st )
    call Morph_AABB_Build ( treeW, reg%frontW, st )

    nb = nblk(1)*nblk(2)                                               ! 5
    call Morph_LS_Grid_Init ( g0, nbn, nblk, h, owner, exch, st, x0=x0 )
    if ( .not. st%ok() ) then
      status = st
      return
    endif
    thr = par%M*h + par%t0
    allocate( want(nb) )
    do b = 1, nb
      call Morph_LS_Band_Block ( g0, reg%frontE, reg%treeE, b, thr, wanted, exact )
      want(b) = wanted
    enddo
    call Morph_LS_Grid_Init ( reg%grid, nbn, nblk, h, owner, exch, st, active=want, x0=x0 )
    if ( .not. st%ok() ) then
      status = st
      return
    endif

    nn = size(reg%grid%blk)                                            ! 6
    allocate( reg%phi0(nbn,nbn,nn), reg%phiP0(nbn,nbn,nn), reg%phiI(nbn,nbn,nn), reg%cps(nbn,nbn,nn), &
              reg%cpt(nbn,nbn,nn), reg%nmat(nbn,nbn,nn) )
    nbad = 0
    do k = 1, nn
      b  = reg%grid%blk(k)
      i0 = mod(b-1, nblk(1))*nbn
      j0 = ((b-1)/nblk(1))*nbn
      !$omp parallel do private(i,j,qx,qy,s,t,pxq,pyq,d2) reduction(+:nbad)
      do j = 1, nbn
        do i = 1, nbn
          qx = x0(1) + real(i0+i-1, R8)*h
          qy = x0(2) + real(j0+j-1, R8)*h
          call Morph_AABB_Nearest ( reg%treeE, reg%frontE, qx, qy, s, t, pxq, pyq, d2 )
          if ( ( t == 0.0_R8 .and. reg%frontE%prev(s) == 0 ) .or. ( t == 1.0_R8 .and. reg%frontE%next(s) == 0 ) ) then
            if ( s > reg%front0%ns ) nbad = nbad + 1
          endif
          reg%phi0(i,j,k) = Morph_LS_Signed_Value ( reg%frontE, qx, qy, s, t, pxq, pyq, d2 )
          call Morph_AABB_Nearest ( tree0, reg%front0, qx, qy, s, t, pxq, pyq, d2 )
          call Morph_LS_Velocity_Vertex ( reg%front0, qx, qy, s, t )
          reg%cps(i,j,k) = s
          reg%cpt(i,j,k) = t
          call Morph_AABB_Nearest ( treeW, reg%frontW, qx, qy, s, t, pxq, pyq, d2 )
          reg%phiP0(i,j,k) = Morph_LS_Signed_Value ( reg%frontW, qx, qy, s, t, pxq, pyq, d2 )
          reg%nmat(i,j,k) = material_at ( qx, qy )
        enddo
      enddo
      !$omp end parallel do
    enddo
    code = MORPH_OK
    msg  = ''
    if ( nbad > 0 ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,I0,A)') 'regression start: ', nbad, ' nodes whose nearest point is the open end of an extension'
    endif
    call Morph_LS_Share_Verdict ( exch, 'regression start', code, msg, [ real(nbad, R8) ], got, st, ok )
    if ( .not. ok ) then
      status = st
      return
    endif
    reg%phiI = huge(1.0_R8)
    if ( present(casing) .and. present(plane_p) ) then
      call Morph_LS_Inert_Field ( reg%grid, reg%phiI, st, casing=casing, plane_p=plane_p, plane_n=plane_n )
    else if ( present(casing) ) then
      call Morph_LS_Inert_Field ( reg%grid, reg%phiI, st, casing=casing )
    else if ( present(plane_p) .or. present(plane_n) ) then
      call Morph_LS_Inert_Field ( reg%grid, reg%phiI, st, plane_p=plane_p, plane_n=plane_n )
    endif
    code = st%code
    msg  = st%message
    call Morph_LS_Share_Verdict ( exch, 'regression start, inert field', code, msg, [ 0.0_R8 ], got, st, ok )
    if ( .not. ok ) then
      status = st
      return
    endif

    allocate( anc(nv) )                                                ! 7
    anc = .false.
    do c = 1, nch
      do k = cfirst(c), cfirst(c+1) - 1
        if ( k < cfirst(c+1) - 1 ) then
          si = cseg(k)
          so = cseg(k+1)
        else if ( cclosed(c) ) then
          si = cseg(k)
          so = cseg(cfirst(c))
        else
          cycle
        endif
        call unit_tangent ( wall, si, tix, tiy )
        call unit_tangent ( wall, so, tox, toy )
        cr = tix*toy - tiy*tox
        dt = tix*tox + tiy*toy
        if ( cr < 0.0_R8 .and. atan2(abs(cr), dt) > par%anchor_angle ) anc(wall%seg(2,si)) = .true.
      enddo
    enddo

    do c = 1, nch                                                      ! 8
      do k = cfirst(c), cfirst(c+1) - 1
        if ( wall%kind(cseg(k)) /= MORPH_FACE_BURNING ) then
          write(msg,'(A,I0,A)') 'regression start: chain ', c, ' has an INHIBITED segment (no rule yet for its nodes)'
          call status%fail ( MORPH_ERR_INPUT, msg )
          return
        endif
      enddo
    enddo
    allocate( nfirst(nch+1), nclosed(nch) )
    nn = 0
    nfirst(1) = 1
    do c = 1, nch
      nn = nn + (cfirst(c+1) - cfirst(c))
      if ( .not. cclosed(c) ) nn = nn + 1
      nfirst(c+1) = nn + 1
      nclosed(c) = cclosed(c)
    enddo
    allocate( xn(2,nn), vmap(nn) )
    j = 0
    do c = 1, nch
      do k = cfirst(c), cfirst(c+1) - 1
        j = j + 1
        vmap(j) = wall%seg(1,cseg(k))
      enddo
      if ( .not. cclosed(c) ) then
        j = j + 1
        vmap(j) = wall%seg(2,cseg(cfirst(c+1)-1))
      endif
    enddo
    xn = wall%x(:,vmap)
    call Morph_LS_Nodes_Init ( reg%nodes, xn, nfirst, nclosed, anc(vmap), st )
    if ( .not. st%ok() ) then
      status = st
      return
    endif
    reg%phi = reg%phi0
    call Morph_LS_Fill_Gather ( reg%grid, exch, reg%phi0, gath, st )
    if ( .not. st%ok() ) then
      status = st
      return
    endif
    xold = reg%nodes%x
    if ( present(casing) .and. present(plane_p) ) then
      call Morph_LS_Nodes_Step ( reg%nodes, gath, reg%frontE, reg%treeE, h, .false., cnt, st, casing=casing, &
                                 plane_p=plane_p, plane_n=plane_n )
    else if ( present(casing) ) then
      call Morph_LS_Nodes_Step ( reg%nodes, gath, reg%frontE, reg%treeE, h, .false., cnt, st, casing=casing )
    else if ( present(plane_p) .or. present(plane_n) ) then
      call Morph_LS_Nodes_Step ( reg%nodes, gath, reg%frontE, reg%treeE, h, .false., cnt, st, &
                                 plane_p=plane_p, plane_n=plane_n )
    else
      call Morph_LS_Nodes_Step ( reg%nodes, gath, reg%frontE, reg%treeE, h, .false., cnt, st )
    endif
    if ( .not. st%ok() ) then
      status = st
      return
    endif
    if ( cnt%missing > 0 ) then
      write(msg,'(A,I0,A)') 'regression start: ', cnt%missing, ' wall nodes whose stencil was not gathered'
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    reg%move = 0.0_R8
    do j = 1, nn
      ex = reg%nodes%x(1,j) - xold(1,j)
      ey = reg%nodes%x(2,j) - xold(2,j)
      reg%move = max( reg%move, sqrt(ex*ex + ey*ey) )
    enddo
    xn = reg%nodes%x
    call Morph_LS_Nodes_Init ( reg%nodes, xn, nfirst, nclosed, anc(vmap), st )
    if ( .not. st%ok() ) then
      status = st
      return
    endif

    reg%face_kind = wall%kind
    reg%face_mat  = wall%mat
    allocate( reg%D(ns) )
    reg%D   = 0.0_R8
    reg%par = par
    reg%ready = .true.
  end subroutine Morph_Regression_Init


  !> The chains of the wall's segments (module header, step 2): chain c is
  !> cseg(cfirst(c) .. cfirst(c+1) - 1); ok false where a vertex has more than
  !> one segment in or out.
  subroutine chains ( seg, nv, cfirst, cseg, cclosed, nch, ok )
    integer(I4),              intent(in)  :: seg(:,:), nv
    integer(I4), allocatable, intent(out) :: cfirst(:), cseg(:)
    logical,     allocatable, intent(out) :: cclosed(:)
    integer(I4),              intent(out) :: nch
    logical,                  intent(out) :: ok
    integer(I4), allocatable :: nin(:), nout(:), out_of(:), in_of(:)
    logical,     allocatable :: seen(:)
    integer(I4) :: ns, k0, k, pk, n, m
    logical     :: closed

    ns = size(seg,2)
    allocate( nin(nv), nout(nv), out_of(nv), in_of(nv), seen(ns), cfirst(ns+1), cseg(ns), cclosed(ns) )
    nin = 0
    nout = 0
    out_of = 0
    in_of = 0
    do k = 1, ns
      nout(seg(1,k)) = nout(seg(1,k)) + 1
      nin(seg(2,k))  = nin(seg(2,k)) + 1
      out_of(seg(1,k)) = k
      in_of(seg(2,k))  = k
    enddo
    ok = all( nin <= 1 ) .and. all( nout <= 1 )
    nch = 0
    if ( .not. ok ) return
    seen = .false.
    m = 0
    cfirst(1) = 1
    do k0 = 1, ns
      if ( seen(k0) ) cycle
      k = k0
      closed = .false.
      do n = 1, ns
        pk = in_of(seg(1,k))
        if ( pk == 0 ) exit
        if ( pk == k0 ) then
          closed = .true.
          exit
        endif
        k = pk
      enddo
      if ( closed ) k = k0
      nch = nch + 1
      pk = k
      do
        m = m + 1
        cseg(m) = k
        seen(k) = .true.
        k = out_of(seg(2,k))
        if ( k == 0 .or. k == pk ) exit
      enddo
      cfirst(nch+1) = m + 1
      cclosed(nch) = closed
    enddo
  end subroutine chains


  !> A front of the segments sg of the vertices xv, compacted to the vertices
  !> it uses in order of first appearance; a vertex between two segments of
  !> different materials (along the front's links) breaks the slope.
  subroutine compact_front ( xv, sg, smat, front, status )
    real(R8),               intent(in)  :: xv(:,:)
    integer(I4),            intent(in)  :: sg(:,:), smat(:)
    type(morph_ls_front_t), intent(out) :: front
    type(morph_status_t),   intent(out) :: status
    integer(I4), allocatable :: id(:), s2(:,:)
    real(R8),    allocatable :: x2(:,:)
    logical,     allocatable :: brk(:)
    type(morph_ls_front_t) :: f1
    integer(I4) :: k, e, n

    allocate( id(size(xv,2)), s2(2,size(sg,2)), x2(2,2*size(sg,2)) )
    id = 0
    n = 0
    do k = 1, size(sg,2)
      do e = 1, 2
        if ( id(sg(e,k)) == 0 ) then
          n = n + 1
          id(sg(e,k)) = n
          x2(:,n) = xv(:,sg(e,k))
        endif
        s2(e,k) = id(sg(e,k))
      enddo
    enddo
    call Morph_LS_Front_Init ( x2(:,1:n), s2, f1, status )
    if ( .not. status%ok() ) return
    allocate( brk(n) )
    brk = .false.
    do k = 1, f1%ns
      if ( f1%next(k) /= 0 ) then
        if ( smat(f1%next(k)) /= smat(k) ) brk(s2(2,k)) = .true.
      endif
    enddo
    call Morph_LS_Front_Init ( x2(:,1:n), s2, front, status, brk )
  end subroutine compact_front


  pure subroutine unit_tangent ( wall, k, tx, ty )
    type(morph_wall2d_t), intent(in)  :: wall
    integer(I4),          intent(in)  :: k
    real(R8),             intent(out) :: tx, ty
    real(R8) :: ex, ey, el
    ex = wall%x(1,wall%seg(2,k)) - wall%x(1,wall%seg(1,k))
    ey = wall%x(2,wall%seg(2,k)) - wall%x(2,wall%seg(1,k))
    el = sqrt(ex*ex + ey*ey)
    tx = ex/el
    ty = ey/el
  end subroutine unit_tangent


  !> Free every allocatable component, the nested ones first (ifx 2023.1 with
  !> -fiopenmp, MORPH README).
  subroutine Morph_Regression_Free ( reg )
    type(morph_regression_t), intent(inout) :: reg
    type(morph_regression_t) :: empty
    if ( allocated(reg%phi) )       deallocate( reg%phi )
    if ( allocated(reg%phi0) )      deallocate( reg%phi0 )
    if ( allocated(reg%phiP0) )     deallocate( reg%phiP0 )
    if ( allocated(reg%phiI) )      deallocate( reg%phiI )
    if ( allocated(reg%cps) )       deallocate( reg%cps )
    if ( allocated(reg%cpt) )       deallocate( reg%cpt )
    if ( allocated(reg%nmat) )      deallocate( reg%nmat )
    if ( allocated(reg%face_kind) ) deallocate( reg%face_kind )
    if ( allocated(reg%face_mat) )  deallocate( reg%face_mat )
    if ( allocated(reg%D) )         deallocate( reg%D )
    reg = empty
  end subroutine Morph_Regression_Free

end module Morph_Regression

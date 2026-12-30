!>@brief The regression of a 2-D wall: its start (Morph_Regression_Init) on a
!> wall given by the caller, a polyline of faces with the fluid on the left.
!>
!> THE WALL (morph_wall2d_t). Vertices x(2, nv), segments seg(2, ns) (first
!> and second vertex, fluid on the left), per segment its kind,
!> MORPH_FACE_BURNING or MORPH_FACE_INHIBITED, and its material, > 0. The
!> wall's vertices are the wall nodes.
!>
!> THE START, in this order (a regression already started, or left by a
!> refused start, is freed first: Morph_Regression_Free):
!>  1. refused: a kind that is not BURNING or INHIBITED, a material <= 0;
!>     plane_mirror without planes or not one flag per plane, hold_vertex
!>     not one flag per wall vertex;
!>  2. the chains: segments joined at shared vertices, refused where a vertex
!>     has more than one segment in or out. Taken in segment order: a segment
!>     not yet in a chain starts one, walked back to its open start (an open
!>     chain); a closed chain starts at its least segment. Refused:
!>     hold_vertex set at an open end of a chain (as Morph_LS_Nodes_Step
!>     refuses a held node there);
!>  3. the extension: at each open end of a chain whose end segment is
!>     BURNING, a segment from the end p along e (below), of length
!>     Lext = (|p - c| + R) + (m_off + t0), c the centre and R the
!>     half diagonal of the grid's box: it ends beyond the box by more than
!>     m_off + t0. front0 = the BURNING segments in segment order; the
!>     extended front = front0, then the extensions in chain order (the start
!>     before the end); a vertex between two segments of different materials
!>     breaks the slope; the wall front = every segment;
!>     THE DIRECTION e. d = the end segment's unit tangent, outward. e = d,
!>     the segment's line, unless the propellant's wedge between the wall
!>     and the inert body the end sits on is wider than 90 degrees: there
!>     the line would run nearer to the propellant beside the body than the
!>     end itself (its distance sin(angle) times the true one), and e = the
!>     body's unit normal out of the propellant's region, which leaves the
!>     end the nearest point of the front for every point of that region.
!>     With rp the unit normal of the end segment toward the propellant
!>     (the right of its own direction), a body gives directions w from p
!>     along its surface:
!>      * a casing segment a -> b (the propellant on its left) within
!>        ONBODY h of p (Morph_LS_Seg_Closest, d2 <= (ONBODY h)^2):
!>        w = tu where |p - b|^2 > (ONBODY h)^2, w = -tu where
!>        |p - a|^2 > (ONBODY h)^2; its normal out, (tu_y, -tu_x);
!>      * a plane k with |(p - p_k).u_k| <= ONBODY h, u_k its unit normal
!>        (Morph_LS_Inert_Unit): w = (-u_y, u_x), then (u_y, -u_x); its
!>        normal out, -u_k.
!>     w is on the propellant's side when w.rp > OBTUSE, or |w.rp| <= OBTUSE
!>     and w.d > 0 (the body goes on along the wall's line: a burning face
!>     flush with an inert one). Of those, in the order casing segments then
!>     planes, the one of least w.d bounds the wedge (the first among equal
!>     ones): cos(angle) = -w.d. e = its body's normal out when
!>     w.d > OBTUSE, else d. Without a body on the end, e = d; planes whose
!>     shapes step 6 will refuse are not read, and a plane without a unit
!>     normal (of length zero, or after one) gives no direction;
!>  4. refused, before the extensions of step 3 are made: a wall vertex
!>     outside [x0 + 3 h, x0 + (N - 4) h] on an axis;
!>  5. the band: block b active when Morph_LS_Band_Block on the extended
!>     front with thr = M h + t0 wants it (every rank decides every block);
!>  6. at each node of this rank's active blocks: phi0 the signed distance
!>     from the extended front (no node has an extension's open end as its
!>     nearest point: its projection on the extension's line is within
!>     |p - c| + R < Lext of p); cp0 = (cps, cpt) the
!>     nearest point on front0 and the vertex rule; phiP0 the signed distance
!>     from the wall front; phi_I (Morph_LS_Inert_Field); nmat = material_at;
!>  7. the anchors: an inner vertex of a chain (every vertex of a closed one)
!>     where cross(t_in, t_out) < 0 (a convex edge of the solid) and
!>     atan2(|cross|, t_in.t_out) > anchor_angle;
!>  8. the nodes: the wall vertices in chain order, with the anchors of
!>     step 7 (Morph_LS_Nodes_Init with h: u, r0, the crest rule's bends,
!>     d0 and kp), on the front by construction
!>     and not moved. A chain with an INHIBITED segment is refused (the
!>     rule for their nodes is still to come);
!>  9. the fin pairs (Morph_LS_Checks_Fin_Pairs) on x_ref, the chains and
!>     the planes with their mirror flags: the runs of the wall that face
!>     each other across the propellant, or face a symmetry plane, within
!>     45 degrees, each with its gap and its half-angle.
!>
!> KEPT FOR THE STEPS THAT FOLLOW, beside the fields of step 6 and the nodes:
!> the chains (nch; chain c is the wall segments
!> cseg(cfirst(c) .. cfirst(c+1) - 1), cclosed(c) true where it closes);
!> vmap(n), the wall vertex node n starts on; end_face(2, nch), the wall
!> segment at the start and at the end of an open chain (0 on a closed
!> one); x_ref(2, nn), the nodes' places at the start; tree0 and treeW,
!> the trees of front0 and of the wall front; the casing (has_casing) and
!> the planes plane_p, plane_n as given, with plane_mirror(n) true at a
!> plane that is a symmetry plane (without the argument false: inert, as
!> the casing); hold(n) true at the nodes of the wall vertices marked in
!> hold_vertex, the nodes an anchor stays on (Morph_LS_Nodes, rule 7; none
!> without the argument); fin_a, fin_b, fin_gap and fin_half, the pairs of
!> step 9, made again from the wall by the start of a restart. Every
!> segment of a started regression is BURNING
!> (step 8): segment s of front0 is the wall's segment s.
!>
!> FOR A RESTART (Morph_Regression_State) the regression also keeps what the
!> start was given and does not need afterwards: the wall's vertices and
!> segments (wall_x, wall_seg) and its parameters (par0).
!>
!> THE SUB-STEPS (Morph_Regression_Substep) read the parameters ds_sub, t0,
!> reinit_band, reinit_thr, reinit_iters, reinit_beta, axisym and fin_angle,
!> and update
!> the fields, the nodes, D and the sums vol_fluid, vol_swept, nsub, nreinit,
!> nfall, nback, nfell, nfalse, e_last and cnt, all 0 at the start.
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
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init, Morph_LS_Signed_Value, Morph_LS_Share_Verdict, &
                               Morph_LS_Seg_Closest
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Build, Morph_AABB_Nearest
  use Morph_LS_Band,     only: Morph_LS_Band_Block
  use Morph_LS_Velocity, only: Morph_LS_Velocity_Vertex
  use Morph_LS_Inert,    only: Morph_LS_Inert_Field, Morph_LS_Inert_Unit
  use Morph_LS_Nodes,    only: morph_ls_nodes_t, morph_ls_nodes_count_t, Morph_LS_Nodes_Init
  use Morph_LS_Checks,   only: Morph_LS_Checks_Fin_Pairs

  implicit none
  private

  integer(I4), parameter, public :: MORPH_FACE_BURNING   = 1
  integer(I4), parameter, public :: MORPH_FACE_INHIBITED = 2

  real(R8), parameter :: ONBODY = 1.0e-3_R8        ! an end on a body: within this (in h), as Morph_LS_Nodes
  real(R8), parameter :: OBTUSE = 2.0_R8**(-26)    ! a wedge wider than 90 degrees: w.d above this; under it the line of
                                                   ! the end segment is wrong by less than a rounding, 1 - cos < 2**(-53)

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
    real(R8)    :: ds_sub       = 0.3_R8   !> the largest stroke of a sub-step, in h
    real(R8)    :: reinit_band  = 2.0_R8   !> the reinitialisation: its measure E over |phi| <= this, in h
    real(R8)    :: reinit_thr   = 0.03_R8  !> E above this reinitialises
    integer(I4) :: reinit_iters = 4        !> its iterations
    real(R8)    :: reinit_beta  = 0.5_R8   !> its beta
    logical     :: axisym       = .false.  !> the volumes of the checks in the meridian plane (x, r)
    real(R8)    :: fin_angle    = 0.03490658503988659_R8   !> [rad] (2 degrees) the largest half-angle of a fin
  end type morph_reg_params_t

  type, public :: morph_regression_t
    type(morph_ls_grid_t)    :: grid
    type(morph_ls_front_t)   :: front0, frontE, frontW
    type(morph_aabb_t)       :: treeE, tree0, treeW
    type(morph_ls_nodes_t)   :: nodes
    real(R8),    allocatable :: phi(:,:,:), phi0(:,:,:), phiP0(:,:,:), phiI(:,:,:), cpt(:,:,:)
    integer(I4), allocatable :: cps(:,:,:), nmat(:,:,:)
    integer(I4), allocatable :: face_kind(:), face_mat(:)
    real(R8),    allocatable :: D(:)        !> accumulated displacement per wall segment
    integer(I4)              :: nch = 0     !> the chains (module header, kept for the steps that follow)
    integer(I4), allocatable :: cfirst(:), cseg(:), vmap(:), end_face(:,:)
    logical,     allocatable :: cclosed(:), hold(:), plane_mirror(:)
    real(R8),    allocatable :: x_ref(:,:), plane_p(:,:), plane_n(:,:)
    integer(I4), allocatable :: fin_a(:,:), fin_b(:,:)   !> the fin pairs (module header, step 9)
    real(R8),    allocatable :: fin_gap(:), fin_half(:)
    type(morph_ls_front_t)   :: casing
    logical                  :: has_casing = .false.
    real(R8)    :: vol_fluid = 0.0_R8       !> the sums of the sub-steps: the fluid's volume gained,
    real(R8)    :: vol_swept = 0.0_R8       !> the volume the burning sides swept,
    integer(I4) :: nsub = 0, nreinit = 0    !> the sub-steps, those that reinitialised,
    integer(I4) :: nfall = 0, nback = 0     !> the fill's fallbacks, the nodes gone back from fluid to solid,
    integer(I4) :: nfell = 0                !> the fallbacks of the start's field (a material with no segment of the front),
    integer(I4) :: nfalse = 0               !> the groups of the fluid that were no contact (Morph_LS_Checks_Contacts),
    real(R8)    :: e_last = 0.0_R8          !> the E of the last sub-step,
    type(morph_ls_nodes_count_t) :: cnt     !> what fired in the nodes' steps
    type(morph_reg_params_t) :: par
    type(morph_reg_params_t) :: par0        !> for a restart (Morph_Regression_State), what the start was given and
    real(R8),    allocatable :: wall_x(:,:) !> does not keep otherwise: its parameters (par is read at every call,
    integer(I4), allocatable :: wall_seg(:,:)  !> and the caller may change it), the wall's vertices and segments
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
  !> planes as Morph_LS_Inert_Field; plane_mirror(n) true at the planes that
  !> are symmetry planes, hold_vertex(nv) true at the wall vertices an
  !> anchor stays on. A collective. No argument may be a part of reg (its
  !> casing, its planes): reg is freed on entry, before they are read.
  subroutine Morph_Regression_Init ( reg, wall, nbn, nblk, h, x0, owner, par, material_at, exch, status, &
                                     casing, plane_p, plane_n, plane_mirror, hold_vertex )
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
    logical,                        intent(in), optional :: plane_mirror(:), hold_vertex(:)
    integer(I4), allocatable :: cfirst(:), cseg(:), ext_end(:), ext_seg(:), vmap(:), sg(:,:), smat(:), nfirst(:)
    logical,     allocatable :: cclosed(:), want(:), anc(:), nclosed(:)
    real(R8),    allocatable :: xv(:,:), got(:), xn(:,:), ppl(:,:), un(:,:)
    type(morph_ls_grid_t)    :: g0
    type(morph_status_t)     :: st
    integer(I4) :: nv, ns, nch, nb, nx(2), a, b, c, k, e, ks, nbs, ne, i, j, i0, j0, s, si, so, nn, code, npl, bad
    real(R8)    :: bx, by, cx, cy, rr, ex, ey, el, tx, ty, px, py, dpx, dpy, le, thr, qx, qy, t, d2, cr, dt
    real(R8)    :: rpx, rpy, dex, dey
    real(R8)    :: tix, tiy, tox, toy, pxq, pyq
    logical     :: wanted, exact, ok
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    call Morph_Regression_Free ( reg )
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
    if ( present(plane_mirror) ) then
      if ( .not. present(plane_p) ) then
        call status%fail ( MORPH_ERR_SHAPE, 'regression start: plane_mirror without planes' )
        return
      endif
      if ( size(plane_mirror) /= size(plane_p,2) ) then
        write(msg,'(A,I0,A,I0,A)') 'regression start: ', size(plane_mirror), ' mirror flags for ', size(plane_p,2), ' planes'
        call status%fail ( MORPH_ERR_SHAPE, msg )
        return
      endif
    endif
    if ( present(hold_vertex) ) then
      if ( size(hold_vertex) /= nv ) then
        write(msg,'(A,I0,A,I0,A)') 'regression start: ', size(hold_vertex), ' hold_vertex flags for ', nv, ' wall vertices'
        call status%fail ( MORPH_ERR_SHAPE, msg )
        return
      endif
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
    if ( present(hold_vertex) ) then
      do c = 1, nch
        if ( cclosed(c) ) cycle
        if ( hold_vertex(wall%seg(1,cseg(cfirst(c)))) .or. hold_vertex(wall%seg(2,cseg(cfirst(c+1)-1))) ) then
          write(msg,'(A,I0)') 'regression start: hold_vertex set at an open end of chain ', c
          call status%fail ( MORPH_ERR_INPUT, msg )
          return
        endif
      enddo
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
    npl = 0                                    ! the planes an end may sit on, where their shapes are those of step 6
    if ( present(plane_p) .and. present(plane_n) ) then
      if ( size(plane_p,1) == 2 .and. size(plane_n,1) == 2 .and. size(plane_p,2) == size(plane_n,2) ) npl = size(plane_p,2)
    endif
    allocate( ppl(2,npl), un(2,npl) )
    if ( npl > 0 ) then
      ppl = plane_p
      call Morph_LS_Inert_Unit ( plane_n, un, bad )   ! from a normal of length zero on, un = 0: no direction
    endif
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
      if ( ext_end(k) == 0 ) then
        rpx = -ty
        rpy = tx
      else
        rpx = ty
        rpy = -tx
      endif
      call end_direction ( px, py, tx, ty, rpx, rpy, h, ppl, un, dex, dey, casing )
      dpx = px - cx
      dpy = py - cy
      le  = (sqrt(dpx*dpx + dpy*dpy) + rr) + (par%m_off + par%t0)
      xv(1,nv+k) = px + le*dex
      xv(2,nv+k) = py + le*dey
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
    call Morph_AABB_Build ( reg%tree0, reg%front0, st )
    call Morph_AABB_Build ( reg%treeW, reg%frontW, st )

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
    do k = 1, nn
      b  = reg%grid%blk(k)
      i0 = mod(b-1, nblk(1))*nbn
      j0 = ((b-1)/nblk(1))*nbn
      !$omp parallel do private(i,j,qx,qy,s,t,pxq,pyq,d2)
      do j = 1, nbn
        do i = 1, nbn
          qx = x0(1) + real(i0+i-1, R8)*h
          qy = x0(2) + real(j0+j-1, R8)*h
          call Morph_AABB_Nearest ( reg%treeE, reg%frontE, qx, qy, s, t, pxq, pyq, d2 )
          reg%phi0(i,j,k) = Morph_LS_Signed_Value ( reg%frontE, qx, qy, s, t, pxq, pyq, d2 )
          call Morph_AABB_Nearest ( reg%tree0, reg%front0, qx, qy, s, t, pxq, pyq, d2 )
          call Morph_LS_Velocity_Vertex ( reg%front0, qx, qy, s, t )
          reg%cps(i,j,k) = s
          reg%cpt(i,j,k) = t
          call Morph_AABB_Nearest ( reg%treeW, reg%frontW, qx, qy, s, t, pxq, pyq, d2 )
          reg%phiP0(i,j,k) = Morph_LS_Signed_Value ( reg%frontW, qx, qy, s, t, pxq, pyq, d2 )
          reg%nmat(i,j,k) = material_at ( qx, qy )
        enddo
      enddo
      !$omp end parallel do
    enddo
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
    call Morph_LS_Nodes_Init ( reg%nodes, xn, nfirst, nclosed, anc(vmap), h, st )
    if ( .not. st%ok() ) then
      status = st
      return
    endif
    reg%phi = reg%phi0

    reg%face_kind = wall%kind
    reg%face_mat  = wall%mat
    allocate( reg%D(ns) )
    reg%D   = 0.0_R8
    reg%par = par

    reg%nch     = nch                                                  ! kept for the steps that follow
    reg%cfirst  = cfirst(1:nch+1)
    reg%cseg    = cseg
    reg%cclosed = cclosed(1:nch)
    reg%vmap    = vmap
    reg%x_ref   = xn
    allocate( reg%end_face(2,nch), reg%hold(nn) )
    reg%end_face = 0
    do c = 1, nch
      if ( cclosed(c) ) cycle
      reg%end_face(1,c) = cseg(cfirst(c))
      reg%end_face(2,c) = cseg(cfirst(c+1)-1)
    enddo
    reg%hold = .false.
    if ( present(hold_vertex) ) reg%hold = hold_vertex(vmap)
    reg%has_casing = present(casing)
    if ( present(casing) ) reg%casing = casing
    allocate( reg%plane_p(2,npl), reg%plane_n(2,npl), reg%plane_mirror(npl) )
    if ( npl > 0 ) then
      reg%plane_p = plane_p
      reg%plane_n = plane_n
    endif
    reg%plane_mirror = .false.
    if ( present(plane_mirror) ) reg%plane_mirror = plane_mirror
    call Morph_LS_Checks_Fin_Pairs ( reg%x_ref, reg%nodes%first, reg%nodes%closed, reg%plane_p, reg%plane_n, &  ! 9
                                     reg%plane_mirror, h, reg%fin_a, reg%fin_b, reg%fin_gap, reg%fin_half, st )
    if ( .not. st%ok() ) then
      status = st
      return
    endif
    reg%par0     = par                                                 ! kept for a restart
    reg%wall_x   = wall%x
    reg%wall_seg = wall%seg
    reg%ready = .true.
  end subroutine Morph_Regression_Init


  !> The direction (ex, ey) of the extension at the open end (px, py) (module
  !> header, step 3): (dx, dy) the end segment's unit tangent, outward,
  !> (rx, ry) its unit normal toward the propellant, pp and un the planes'
  !> points and unit normals.
  subroutine end_direction ( px, py, dx, dy, rx, ry, h, pp, un, ex, ey, casing )
    real(R8),               intent(in)           :: px, py, dx, dy, rx, ry, h, pp(:,:), un(:,:)
    real(R8),               intent(out)          :: ex, ey
    type(morph_ls_front_t), intent(in), optional :: casing
    integer(I4) :: k
    real(R8)    :: r2, z, ax, ay, bx, by, t, qx, qy, d2, least, ox, oy
    logical     :: found

    ex = dx
    ey = dy
    found = .false.
    least = 0.0_R8
    ox = 0.0_R8
    oy = 0.0_R8
    r2 = (ONBODY*h)*(ONBODY*h)
    if ( present(casing) ) then
      do k = 1, casing%ns
        ax = casing%x(1,casing%seg(1,k))
        ay = casing%x(2,casing%seg(1,k))
        bx = casing%x(1,casing%seg(2,k))
        by = casing%x(2,casing%seg(2,k))
        call Morph_LS_Seg_Closest ( px, py, ax, ay, bx, by, t, qx, qy, d2 )
        if ( .not. ( d2 <= r2 ) ) cycle
        if ( (px - bx)*(px - bx) + (py - by)*(py - by) > r2 ) &
          call take (  casing%tu(1,k),  casing%tu(2,k), casing%tu(2,k), -casing%tu(1,k) )
        if ( (px - ax)*(px - ax) + (py - ay)*(py - ay) > r2 ) &
          call take ( -casing%tu(1,k), -casing%tu(2,k), casing%tu(2,k), -casing%tu(1,k) )
      enddo
    endif
    do k = 1, size(pp,2)
      z = (px - pp(1,k))*un(1,k) + (py - pp(2,k))*un(2,k)
      if ( .not. ( abs(z) <= ONBODY*h ) ) cycle
      call take ( -un(2,k),  un(1,k), -un(1,k), -un(2,k) )
      call take (  un(2,k), -un(1,k), -un(1,k), -un(2,k) )
    enddo
    if ( found .and. least > OBTUSE ) then
      ex = ox
      ey = oy
    endif

  contains

    !> The direction (wx, wy) along a body from the end, (nx, ny) the body's
    !> normal out: kept when on the propellant's side and nearer to the wall
    !> than those before it.
    subroutine take ( wx, wy, nx, ny )
      real(R8), intent(in) :: wx, wy, nx, ny
      real(R8) :: side, along
      side  = wx*rx + wy*ry
      along = wx*dx + wy*dy
      if ( .not. ( side > OBTUSE .or. ( abs(side) <= OBTUSE .and. along > 0.0_R8 ) ) ) return
      if ( found .and. .not. ( along < least ) ) return
      found = .true.
      least = along
      ox = nx
      oy = ny
    end subroutine take
  end subroutine end_direction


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
  !> -fiopenmp, docs/development/compilers.md).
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
    if ( allocated(reg%cfirst) )    deallocate( reg%cfirst )
    if ( allocated(reg%cseg) )      deallocate( reg%cseg )
    if ( allocated(reg%vmap) )      deallocate( reg%vmap )
    if ( allocated(reg%end_face) )  deallocate( reg%end_face )
    if ( allocated(reg%cclosed) )   deallocate( reg%cclosed )
    if ( allocated(reg%hold) )      deallocate( reg%hold )
    if ( allocated(reg%plane_mirror) ) deallocate( reg%plane_mirror )
    if ( allocated(reg%x_ref) )     deallocate( reg%x_ref )
    if ( allocated(reg%wall_x) )    deallocate( reg%wall_x )
    if ( allocated(reg%wall_seg) )  deallocate( reg%wall_seg )
    if ( allocated(reg%plane_p) )   deallocate( reg%plane_p )
    if ( allocated(reg%plane_n) )   deallocate( reg%plane_n )
    if ( allocated(reg%fin_a) )     deallocate( reg%fin_a )
    if ( allocated(reg%fin_b) )     deallocate( reg%fin_b )
    if ( allocated(reg%fin_gap) )   deallocate( reg%fin_gap )
    if ( allocated(reg%fin_half) )  deallocate( reg%fin_half )
    reg = empty
  end subroutine Morph_Regression_Free

end module Morph_Regression

!>@brief The start-up of the level set: phi = phi0 + D at the nearest point of
!> the initial burning front, with the displacement of the node's own
!> material, extrapolated along the front where that point belongs to another
!> material.
!>
!> THE DISPLACEMENT ON THE FRONT. The initial front (Morph_LS_Distance)
!> carries per segment the accumulated displacement dval(s), its slope dg(s)
!> (Morph_LS_Velocity_Slopes on dval: no slope across a break vertex, so
!> across an interface between materials) and its material smat(s). Each node
!> carries its nearest point on that front, segment cps and parameter cpt
!> (Morph_AABB_Nearest and Morph_LS_Velocity_Vertex), and its material nmat,
!> 0 for a node outside every material (the fluid side, beyond the casing).
!>
!> THE VALUE AT A NODE, Dn, with s = cps, t = cpt, m = nmat, L the lengths:
!>  * m = 0 or smat(s) = m: Dn = Morph_LS_Velocity_At(front, dval, dg, s, t);
!>  * otherwise, along the front: backward, ab = t L(s), then for k = prev(s),
!>    prev(prev(s)), ... while smat(k) /= m, ab = ab + L(k); forward,
!>    af = (1 - t) L(s), then likewise with next. At the first segment k of
!>    material m: backward Dn = dval(k) + dg(k) (0.5 L(k) + ab), forward
!>    Dn = dval(k) - dg(k) (0.5 L(k) + af), the linear reconstruction of k
!>    extended to the node's point. The shorter arc wins, backward on a tie;
!>    at most ns steps each way (a closed front). The links prev and next go
!>    on across break vertices, so the walk crosses interfaces;
!>  * no segment of material m on either side: Dn as for m = 0, and the node
!>    is counted in nfall (a fallback, of this rank: the caller sums it).
!> Then phi = phi0 + Dn. With a displacement uniform per material (dg = 0)
!> Dn is the dval of the segment chosen, to the bit.
!>
!> THE FIELD AT A POINT (Morph_LS_Startup_Point), which the wall nodes read
!> while the start's stroke burns. At (px, py), with frontE the initial front
!> extended beyond its open ends (phi0 is its signed distance), front0 the
!> initial burning front and m the material at the point:
!>  * phi0 = Morph_LS_Signed_Value at the nearest point (cx, cy) of frontE
!>    (Morph_AABB_Nearest), d = sqrt(d2) its distance; the gradient of phi0,
!>    ((px - cx)/d, (py - cy)/d), with the other sign where phi0 < 0; at
!>    d = 0 the left normal (-ty, tx) of the nearest segment or, at a vertex
!>    of it, the vertex's pseudo-normal over its length (the segment's
!>    normal where that length is 0);
!>  * s, t the nearest point of front0 with the vertex rule
!>    (Morph_LS_Velocity_Vertex), Dn as at a node, and its slope along the
!>    front, the dg of the segment whose reconstruction gave Dn;
!>  * v = phi0 + Dn; its gradient that of phi0, plus slope (tx, ty) of
!>    segment s of front0 where 0 < t < 1. Where the nearest point is a
!>    vertex of front0 no slope is added: in the fan of a vertex Dn does
!>    not change with the point, and on the line through a vertex of a
!>    straight stretch, where the gradient is one-sided, that of phi0 alone
!>    is given (a step along it still lands on the level: Dn does not
!>    change along the normal of the initial front).
!> At a node, with its material, v is the phi of Morph_LS_Startup_Field to
!> the bit: the same routines on the same values.
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ. Nothing here talks to another rank; every node is computed on
!> its own, so the bits do not depend on the split among ranks or threads.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE or
!> MORPH_ERR_INPUT in the status, and leave phi and nfall untouched.
module Morph_LS_Startup
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_LS_Grid,     only: morph_ls_grid_t
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Signed_Value
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Nearest
  use Morph_LS_Velocity, only: Morph_LS_Velocity_At, Morph_LS_Velocity_Vertex

  implicit none
  private

  public :: Morph_LS_Startup_Field, Morph_LS_Startup_Value, Morph_LS_Startup_Point

contains

  !> Dn at one node (the rules above); fell = .true. for a fallback. The
  !> arguments are not checked here (Morph_LS_Startup_Field checks them).
  !> slope, where asked: the slope of Dn along the front at that point, the
  !> dg of the segment whose reconstruction gave Dn.
  pure subroutine Morph_LS_Startup_Value ( front, dval, dg, smat, s, t, m, dn, fell, slope )
    type(morph_ls_front_t), intent(in)  :: front
    real(R8),               intent(in)  :: dval(:), dg(:)
    integer(I4),            intent(in)  :: smat(:), s, m
    real(R8),               intent(in)  :: t
    real(R8),               intent(out) :: dn
    logical,                intent(out) :: fell
    real(R8), optional,     intent(out) :: slope
    integer(I4) :: k, kb, kf, nst
    real(R8)    :: ab, af

    fell = .false.
    if ( m == 0 .or. smat(s) == m ) then
      dn = Morph_LS_Velocity_At ( front, dval, dg, s, t )
      if ( present(slope) ) slope = dg(s)
      return
    endif
    kb  = 0
    ab  = t*front%slen(s)
    k   = front%prev(s)
    nst = 0
    do while ( k /= 0 .and. nst < front%ns )
      if ( smat(k) == m ) then
        kb = k
        exit
      endif
      ab  = ab + front%slen(k)
      k   = front%prev(k)
      nst = nst + 1
    enddo
    kf  = 0
    af  = (1.0_R8 - t)*front%slen(s)
    k   = front%next(s)
    nst = 0
    do while ( k /= 0 .and. nst < front%ns )
      if ( smat(k) == m ) then
        kf = k
        exit
      endif
      af  = af + front%slen(k)
      k   = front%next(k)
      nst = nst + 1
    enddo
    if ( kb /= 0 ) then
      if ( kf == 0 ) then
        dn = dval(kb) + dg(kb)*(0.5_R8*front%slen(kb) + ab)
        if ( present(slope) ) slope = dg(kb)
        return
      endif
      if ( ab <= af ) then
        dn = dval(kb) + dg(kb)*(0.5_R8*front%slen(kb) + ab)
        if ( present(slope) ) slope = dg(kb)
        return
      endif
    endif
    if ( kf /= 0 ) then
      dn = dval(kf) - dg(kf)*(0.5_R8*front%slen(kf) + af)
      if ( present(slope) ) slope = dg(kf)
      return
    endif
    fell = .true.
    dn = Morph_LS_Velocity_At ( front, dval, dg, s, t )
    if ( present(slope) ) slope = dg(s)
  end subroutine Morph_LS_Startup_Value


  !> The start's field and its gradient at (px, py) (THE FIELD AT A POINT);
  !> m the material at the point, treeE and tree0 the trees of frontE and
  !> front0. The arguments are not checked: with frontE empty phi0 is huge
  !> and its gradient 0, with front0 empty v = phi0.
  pure subroutine Morph_LS_Startup_Point ( frontE, treeE, front0, tree0, dval, dg, smat, m, px, py, v, gx, gy )
    type(morph_ls_front_t), intent(in)  :: frontE, front0
    type(morph_aabb_t),     intent(in)  :: treeE, tree0
    real(R8),               intent(in)  :: dval(:), dg(:), px, py
    integer(I4),            intent(in)  :: smat(:), m
    real(R8),               intent(out) :: v, gx, gy
    integer(I4) :: s, k
    real(R8)    :: t, cx, cy, d2, d, dn, slope, pl
    logical     :: fell

    call Morph_AABB_Nearest ( treeE, frontE, px, py, s, t, cx, cy, d2 )
    v  = Morph_LS_Signed_Value ( frontE, px, py, s, t, cx, cy, d2 )
    gx = 0.0_R8
    gy = 0.0_R8
    if ( s /= 0 ) then
      d = sqrt(d2)
      if ( d > 0.0_R8 ) then
        gx = (px - cx)/d
        gy = (py - cy)/d
        if ( v < 0.0_R8 ) then
          gx = -gx
          gy = -gy
        endif
      else
        gx = -frontE%tu(2,s)
        gy = frontE%tu(1,s)
        if ( .not. ( t > 0.0_R8 .and. t < 1.0_R8 ) ) then
          k = frontE%seg(1,s)
          if ( t == 1.0_R8 ) k = frontE%seg(2,s)
          pl = sqrt(frontE%pn(1,k)*frontE%pn(1,k) + frontE%pn(2,k)*frontE%pn(2,k))
          if ( pl > 0.0_R8 ) then
            gx = frontE%pn(1,k)/pl
            gy = frontE%pn(2,k)/pl
          endif
        endif
      endif
    endif
    call Morph_AABB_Nearest ( tree0, front0, px, py, s, t, cx, cy, d2 )
    if ( s == 0 ) return
    call Morph_LS_Velocity_Vertex ( front0, px, py, s, t )
    call Morph_LS_Startup_Value ( front0, dval, dg, smat, s, t, m, dn, fell, slope )
    v = v + dn
    if ( t > 0.0_R8 .and. t < 1.0_R8 ) then
      gx = gx + slope*front0%tu(1,s)
      gy = gy + slope*front0%tu(2,s)
    endif
  end subroutine Morph_LS_Startup_Point


  !> phi = phi0 + Dn at the nodes of this rank's active blocks; cps, cpt,
  !> nmat, phi0 and phi (nbn, nbn, slot) as phi; nfall the fallbacks here.
  !> Refused, phi and nfall untouched: a grid not initialised, an array that
  !> is not the grid's on this rank, dval, dg or smat not as long as the front
  !> (MORPH_ERR_SHAPE); an empty front, a value or a slope that is not
  !> finite, a cps out of 1..ns, a cpt not in [0, 1], a negative nmat
  !> (MORPH_ERR_INPUT).
  subroutine Morph_LS_Startup_Field ( grid, front, dval, dg, smat, cps, cpt, nmat, phi0, phi, nfall, status )
    type(morph_ls_grid_t),  intent(in)    :: grid
    type(morph_ls_front_t), intent(in)    :: front
    real(R8),               intent(in)    :: dval(:), dg(:)
    integer(I4),            intent(in)    :: smat(:)
    integer(I4),            intent(in)    :: cps(:,:,:)
    real(R8),               intent(in)    :: cpt(:,:,:)
    integer(I4),            intent(in)    :: nmat(:,:,:)
    real(R8),               intent(in)    :: phi0(:,:,:)
    real(R8),               intent(inout) :: phi(:,:,:)
    integer(I4),            intent(inout) :: nfall
    type(morph_status_t),   intent(out)   :: status
    real(R8), allocatable :: w(:,:,:)
    integer(I4) :: n, ns, k, i, j, nf
    real(R8)    :: dn
    logical     :: fell
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    if ( .not. allocated(grid%blk) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'start-up: the grid is not initialised' )
      return
    endif
    n = grid%nbn
    if ( .not. ( same(shape(cps)) .and. same(shape(cpt)) .and. same(shape(nmat)) .and. same(shape(phi0)) &
                 .and. same(shape(phi)) ) ) then
      write(msg,'(A,I0,A,I0,A)') 'start-up: an array is not ', n, ' x ', n, ' x the blocks of this rank'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    ns = front%ns
    if ( size(dval) /= ns .or. size(dg) /= ns .or. size(smat) /= ns ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'start-up: ', size(dval), ' values, ', size(dg), ' slopes and ', &
            size(smat), ' materials for ', ns, ' segments'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( ns == 0 ) then
      call status%fail ( MORPH_ERR_INPUT, 'start-up: the front is empty' )
      return
    endif
    if ( .not. all(abs(dval) <= huge(1.0_R8)) .or. .not. all(abs(dg) <= huge(1.0_R8)) ) then
      call status%fail ( MORPH_ERR_INPUT, 'start-up: a value or a slope that is not finite' )
      return
    endif
    if ( any(cps < 1) .or. any(cps > ns) ) then
      write(msg,'(A,I0,A)') 'start-up: a nearest segment out of 1..', ns, ''
      call status%fail ( MORPH_ERR_INPUT, msg )
      return
    endif
    if ( .not. all(cpt >= 0.0_R8 .and. cpt <= 1.0_R8) ) then
      call status%fail ( MORPH_ERR_INPUT, 'start-up: a nearest-point parameter not in [0, 1]' )
      return
    endif
    if ( any(nmat < 0) ) then
      call status%fail ( MORPH_ERR_INPUT, 'start-up: a negative material' )
      return
    endif

    allocate( w(n, n, size(grid%blk)) )
    nf = 0
    do k = 1, size(grid%blk)
      !$omp parallel do private(i,j,dn,fell) reduction(+:nf)
      do j = 1, n
        do i = 1, n
          call Morph_LS_Startup_Value ( front, dval, dg, smat, cps(i,j,k), cpt(i,j,k), nmat(i,j,k), dn, fell )
          if ( fell ) nf = nf + 1
          w(i,j,k) = phi0(i,j,k) + dn
        enddo
      enddo
      !$omp end parallel do
    enddo
    phi   = w
    nfall = nf

  contains

    logical function same ( sh )
      integer, intent(in) :: sh(3)
      same = sh(1) == n .and. sh(2) == n .and. sh(3) == size(grid%blk)
    end function same

  end subroutine Morph_LS_Startup_Field

end module Morph_LS_Startup

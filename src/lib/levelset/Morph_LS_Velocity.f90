!>@brief The speed of the level set in the band, from a speed carried by the
!> segments of a front (Morph_LS_Distance): linear along each segment, its
!> slope from the neighbours, extended to the nodes of the band from their
!> nearest point on the front.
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
!> (Morph_LS_Velocity_At), whose mean along s is val(s).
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
!> there), the level set's speed of Morph_LS_HJ_Step. The tree must be built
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
  use Morph_LS_Distance, only: morph_ls_front_t
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Nearest

  implicit none
  private

  !> A quiet NaN from its IEEE 754 bits, 0x7FF8000000000000, as Morph_LS_Grid.
  real(R8), parameter :: QNAN = transfer( 9221120237041090560_I8, 0.0_R8 )

  public :: Morph_LS_Velocity_Slopes, Morph_LS_Velocity_Vertex, Morph_LS_Velocity_At
  public :: Morph_LS_Velocity_Extend

contains

  pure logical function finite ( a )
    real(R8), intent(in) :: a(:)
    finite = all( abs(a) <= huge(1.0_R8) )
  end function finite


  !> The slopes g(ns) of the values val(ns) of the front's segments (THE SPEED
  !> ON THE FRONT). Refused, g untouched: val or g not as long as the front
  !> (MORPH_ERR_SHAPE), a value that is not finite (MORPH_ERR_INPUT). An empty
  !> front has nothing to do.
  subroutine Morph_LS_Velocity_Slopes ( front, val, g, status )
    type(morph_ls_front_t), intent(in)    :: front
    real(R8),               intent(in)    :: val(:)
    real(R8),               intent(inout) :: g(:)
    type(morph_status_t),   intent(out)   :: status
    integer(I4) :: s, p, n
    logical     :: hp, hn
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
    enddo
  end subroutine Morph_LS_Velocity_Slopes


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
  !> ((t - 0.5) L(s)); a NaN for s outside 1..ns (an empty front gives s = 0),
  !> which shows wherever it is used. val and g as long as the front.
  pure real(R8) function Morph_LS_Velocity_At ( front, val, g, s, t ) result ( v )
    type(morph_ls_front_t), intent(in) :: front
    real(R8),               intent(in) :: val(:), g(:)
    integer(I4),            intent(in) :: s
    real(R8),               intent(in) :: t

    v = QNAN
    if ( s < 1 .or. s > front%ns ) return
    v = val(s) + g(s)*((t - 0.5_R8)*front%slen(s))
  end function Morph_LS_Velocity_At


  !> V at every node of this rank's active blocks (THE EXTENSION), vls(nbn,
  !> nbn, slot) as phi, from the values val and slopes g of the front's
  !> segments and the tree built from the front. Refused, vls untouched: a
  !> grid not initialised, a vls that is not the grid's on this rank, val or g
  !> not as long as the front (MORPH_ERR_SHAPE); an empty front, a tree not
  !> built or of another size, a value or a slope that is not finite
  !> (MORPH_ERR_INPUT).
  subroutine Morph_LS_Velocity_Extend ( grid, front, tree, val, g, vls, status )
    type(morph_ls_grid_t),  intent(in)    :: grid
    type(morph_ls_front_t), intent(in)    :: front
    type(morph_aabb_t),     intent(in)    :: tree
    real(R8),               intent(in)    :: val(:), g(:)
    real(R8),               intent(inout) :: vls(:,:,:)
    type(morph_status_t),   intent(out)   :: status
    integer(I4) :: n, k, b, i0, j0, i, j, s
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
          vls(i,j,k) = -Morph_LS_Velocity_At ( front, val, g, s, t )
        enddo
      enddo
      !$omp end parallel do
    enddo
  end subroutine Morph_LS_Velocity_Extend

end module Morph_LS_Velocity

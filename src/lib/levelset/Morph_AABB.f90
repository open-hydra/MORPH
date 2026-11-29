!>@brief A tree of axis-aligned boxes over the segments of a 2-D level-set
!> front (Morph_LS_Distance), for the nearest point: the same segment,
!> parameter, point and squared distance as Morph_LS_Nearest_Brute, bit for
!> bit and ties included, from fewer segments.
!>
!> THE TREE. Each box holds the segments perm(first .. first+count-1) of its
!> leaves; a box of more than LEAF segments splits them at the middle after
!> sorting them by the centre of the segment along the longer side of their
!> centres' bounding box (ties by segment index), so the tree depends on the
!> front only. A box is the bounding box of its segments' ends, widened by
!> 8 eps max|x| on every side (eps = epsilon(1.0_R8), max|x| over the
!> front's vertices): the nearest point that the kernel computes on a
!> segment is within 2.5 eps max|x| of the segment, so inside its box, and
!> the kernel's differences q - p are then, in absolute value, not below the
!> box's (rounding keeps the order of its arguments).
!>
!> THE SEARCH. Depth first, the nearer child first. A box is skipped when its
!> squared distance d2b, less 8 eps d2b, exceeds the best d2 found: each
!> squared distance is the sum of two squares within (1 +- u)^2 of its exact
!> value (u = eps/2) whether or not the compiler fuses a multiply-add there,
!> so a segment in the box has d2 >= d2b (1 - 4u) at first order, above the
!> best: it can neither win nor tie, in any build. A box at the best
!> distance is searched (it may hold a segment of lower index at that
!> distance). Within a leaf, a segment wins with a smaller d2, or the same
!> d2 and a lower index: the least d2, then the least index, as the brute
!> force.
!>
!> Never stops, no I/O, no exchange.
module Morph_AABB
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Seg_Closest, Morph_LS_Sort_Pairs

  implicit none
  private

  integer(I4), parameter :: LEAF  = 4     !> most segments in a leaf
  integer(I4), parameter :: DEPTH = 64    !> the search stack; a tree of n segments is at most log2(n) + 1 deep
  real(R8),    parameter :: SLACK = 8.0_R8*epsilon(1.0_R8)   !> of a box's squared distance (THE SEARCH)

  type, public :: morph_aabb_t
    integer(I4) :: nbox = 0
    real(R8),    allocatable :: lo(:,:), hi(:,:)     !> (2, nbox) the widened box
    integer(I4), allocatable :: child(:,:)          !> (2, nbox) the two children, 0 for a leaf
    integer(I4), allocatable :: first(:), cnt(:)    !> (nbox) the leaf's segments: perm(first .. first+cnt-1)
    integer(I4), allocatable :: perm(:)             !> (ns) the segments in tree order
  end type morph_aabb_t

  public :: Morph_AABB_Build, Morph_AABB_Nearest

contains

  !> The tree of the front's segments; an empty front gives an empty tree.
  subroutine Morph_AABB_Build ( tree, front, status )
    type(morph_aabb_t),     intent(out) :: tree
    type(morph_ls_front_t), intent(in)  :: front
    type(morph_status_t),   intent(out) :: status
    real(R8), allocatable :: cx(:), cy(:)
    real(R8)    :: pad
    integer(I4) :: k, root

    call status%clear()
    tree%nbox = 0
    allocate( tree%perm(front%ns), tree%lo(2, max(1, 2*front%ns)), tree%hi(2, max(1, 2*front%ns)) )
    allocate( tree%child(2, max(1, 2*front%ns)), tree%first(max(1, 2*front%ns)), tree%cnt(max(1, 2*front%ns)) )
    if ( front%ns == 0 ) return
    tree%perm = [ (k, k = 1, front%ns) ]
    allocate( cx(front%ns), cy(front%ns) )
    do k = 1, front%ns
      cx(k) = 0.5_R8*(front%x(1,front%seg(1,k)) + front%x(1,front%seg(2,k)))
      cy(k) = 0.5_R8*(front%x(2,front%seg(1,k)) + front%x(2,front%seg(2,k)))
    enddo
    pad = 8.0_R8*epsilon(1.0_R8)*maxval(abs(front%x))
    call build_node ( tree, front, cx, cy, pad, 1, front%ns, root )
  end subroutine Morph_AABB_Build


  recursive subroutine build_node ( tree, front, cx, cy, pad, first, n, id )
    type(morph_aabb_t),     intent(inout) :: tree
    type(morph_ls_front_t), intent(in)    :: front
    real(R8),               intent(in)    :: cx(:), cy(:), pad
    integer(I4),            intent(in)    :: first, n
    integer(I4),            intent(out)   :: id
    integer(I4), allocatable :: sub(:), p(:)
    integer(I4) :: k, s, half, c1, c2

    tree%nbox = tree%nbox + 1
    id = tree%nbox
    tree%lo(:,id) =  huge(1.0_R8)
    tree%hi(:,id) = -huge(1.0_R8)
    do k = first, first + n - 1
      s = tree%perm(k)
      tree%lo(:,id) = min( tree%lo(:,id), front%x(:,front%seg(1,s)), front%x(:,front%seg(2,s)) )
      tree%hi(:,id) = max( tree%hi(:,id), front%x(:,front%seg(1,s)), front%x(:,front%seg(2,s)) )
    enddo
    tree%lo(:,id) = tree%lo(:,id) - pad
    tree%hi(:,id) = tree%hi(:,id) + pad
    tree%first(id) = first
    tree%cnt(id)   = n
    tree%child(:,id) = 0
    if ( n <= LEAF ) return

    sub = tree%perm(first:first+n-1)
    allocate( p(n) )
    if ( maxval(cx(sub)) - minval(cx(sub)) >= maxval(cy(sub)) - minval(cy(sub)) ) then
      call Morph_LS_Sort_Pairs ( cx(sub), real(sub, R8), p )
    else
      call Morph_LS_Sort_Pairs ( cy(sub), real(sub, R8), p )
    endif
    tree%perm(first:first+n-1) = sub(p)
    half = n/2
    call build_node ( tree, front, cx, cy, pad, first, half, c1 )
    call build_node ( tree, front, cx, cy, pad, first + half, n - half, c2 )
    tree%child(:,id) = [ c1, c2 ]
  end subroutine build_node


  !> The squared distance from (qx, qy) to box k.
  pure real(R8) function box_d2 ( tree, k, qx, qy ) result ( d2 )
    type(morph_aabb_t), intent(in) :: tree
    integer(I4),        intent(in) :: k
    real(R8),           intent(in) :: qx, qy
    real(R8) :: dx, dy
    dx = max( tree%lo(1,k) - qx, 0.0_R8, qx - tree%hi(1,k) )
    dy = max( tree%lo(2,k) - qy, 0.0_R8, qy - tree%hi(2,k) )
    d2 = dx*dx + dy*dy
  end function box_d2


  !> The nearest point of the front to (qx, qy): as Morph_LS_Nearest_Brute
  !> (segment s, 0 for an empty front with d2 huge; t; the point; d2).
  pure subroutine Morph_AABB_Nearest ( tree, front, qx, qy, s, t, px, py, d2 )
    type(morph_aabb_t),     intent(in)  :: tree
    type(morph_ls_front_t), intent(in)  :: front
    real(R8),               intent(in)  :: qx, qy
    integer(I4),            intent(out) :: s
    real(R8),               intent(out) :: t, px, py, d2
    integer(I4) :: stack(DEPTH), top, b, k, seg, c1, c2
    real(R8)    :: tk, xk, yk, dk, db

    s  = 0
    t  = 0.0_R8
    px = qx
    py = qy
    d2 = huge(1.0_R8)
    if ( tree%nbox == 0 ) return
    top = 1
    stack(1) = 1
    do while ( top > 0 )
      b = stack(top)
      top = top - 1
      db = box_d2(tree, b, qx, qy)
      if ( db - SLACK*db > d2 ) cycle
      if ( tree%child(1,b) == 0 ) then
        do k = tree%first(b), tree%first(b) + tree%cnt(b) - 1
          seg = tree%perm(k)
          call Morph_LS_Seg_Closest ( qx, qy, front%x(1,front%seg(1,seg)), front%x(2,front%seg(1,seg)), &
                                      front%x(1,front%seg(2,seg)), front%x(2,front%seg(2,seg)), tk, xk, yk, dk )
          if ( dk < d2 .or. ( dk == d2 .and. seg < s ) ) then
            s  = seg
            t  = tk
            px = xk
            py = yk
            d2 = dk
          endif
        enddo
      else
        c1 = tree%child(1,b)
        c2 = tree%child(2,b)
        if ( box_d2(tree, c1, qx, qy) <= box_d2(tree, c2, qx, qy) ) then   ! the nearer on top
          stack(top+1) = c2
          stack(top+2) = c1
        else
          stack(top+1) = c1
          stack(top+2) = c2
        endif
        top = top + 2
      endif
    enddo
  end subroutine Morph_AABB_Nearest

end module Morph_AABB

!> The data of front-tree.svg (front-tree.py compiles and runs it): the start of the regression
!> (Morph_Regression_Init on the grain of the module below, M = 4, m_off = 6 h, one rank), then the zero level of
!> phi on the band (Morph_LS_Contour), the tree of its segments (Morph_AABB_Build) and the signed distance from it at
!> every node of the whole grid (Morph_AABB_Nearest, Morph_LS_Signed_Value). Writes out.txt: the grid, the active
!> blocks, phi on the whole grid (NaN on the inactive blocks), the zero level, the boxes of the tree and the
!> signed distance.
module grain_case
  !> The grain of the figures of the regression's start, in the meridian plane (x, r) of a motor, lengths in
  !> metres: a central bore r = 3/8 from the head-end plane x = 0 to the conical aft face, which runs from
  !> (7/4, 3/8) up to the casing at (2, 1); a slot at x = 7/8 .. 9/8 from the bore up to r = 5/8, its end a half
  !> circle up to r = 3/4. The wall runs with the fluid on its left: down the aft face from the casing, along the
  !> bore, round the slot, along the bore to the plane; every segment BURNING, material 1, nodes about 1/16 apart.
  !> The casing is the line r = 1 (the propellant below it), the head end the plane x = 0 (normal +x). The level-set
  !> grid: 11 x 5 blocks of 8 x 8 nodes, h = 1/32, its first node half a spacing off the lines of the wall.
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use Morph_Types_m
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init
  use Morph_Regression,  only: morph_wall2d_t, MORPH_FACE_BURNING
  implicit none
  real(R8),    parameter :: H = 1.0_R8/32.0_R8
  real(R8),    parameter :: X0(2) = [ -0.265625_R8, -0.015625_R8 ]
  integer(I4), parameter :: NBN = 8, NBLK(2) = [ 11, 5 ], NB = NBLK(1)*NBLK(2)
  real(R8),    parameter :: PI = 3.14159265358979323846_R8
  real(R8),    parameter :: PLANE_P(2,1) = reshape([ 0.0_R8, 0.0_R8 ], [2,1])
  real(R8),    parameter :: PLANE_N(2,1) = reshape([ 1.0_R8, 0.0_R8 ], [2,1])
contains

  !> One material everywhere.
  pure integer(I4) function mat_at ( x, y )
    real(R8), intent(in) :: x, y
    mat_at = 1
    if ( x /= x .or. y /= y ) mat_at = 0
  end function mat_at

  !> The wall: corners p(:, k), n(k) segments from corner k to corner k + 1 (the slot's end a half circle of
  !> radius 1/8 about (1, 5/8)).
  subroutine grain_wall ( w )
    type(morph_wall2d_t), intent(out) :: w
    real(R8)    :: p(2,7), a
    integer(I4) :: n(6), nv, k, m, q
    p = reshape([ 2.0_R8, 1.0_R8,  1.75_R8, 0.375_R8,  1.125_R8, 0.375_R8,  1.125_R8, 0.625_R8, &
                  0.875_R8, 0.625_R8,  0.875_R8, 0.375_R8,  0.0_R8, 0.375_R8 ], [2,7])
    n = [ 11, 10, 4, 6, 4, 14 ]
    nv = sum(n) + 1
    allocate( w%x(2,nv), w%seg(2,nv-1), w%kind(nv-1), w%mat(nv-1) )
    q = 1
    w%x(:,1) = p(:,1)
    do k = 1, 6
      do m = 1, n(k)
        q = q + 1
        if ( k == 4 .and. m < n(k) ) then
          a = PI*real(m, R8)/real(n(k), R8)
          w%x(:,q) = [ 1.0_R8 + 0.125_R8*cos(a), 0.625_R8 + 0.125_R8*sin(a) ]
        else
          w%x(:,q) = p(:,k) + (p(:,k+1) - p(:,k))*(real(m, R8)/real(n(k), R8))
        endif
      enddo
    enddo
    do k = 1, nv - 1
      w%seg(:,k) = [ k, k+1 ]
    enddo
    w%kind = MORPH_FACE_BURNING
    w%mat  = 1
  end subroutine grain_wall

  !> The casing r = 1 from x = 4 to x = -2, the propellant on its left (below): it covers the grid.
  subroutine grain_casing ( fc, st )
    type(morph_ls_front_t), intent(out) :: fc
    type(morph_status_t),   intent(out) :: st
    call Morph_LS_Front_Init ( reshape([ 4.0_R8, 1.0_R8, -2.0_R8, 1.0_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), fc, st )
  end subroutine grain_casing

  real(R8) function qnan ()
    qnan = ieee_value(1.0_R8, ieee_quiet_nan)
  end function qnan

  !> An array for the script: a line '@ name n1 n2', then its values in Fortran order, one per line.
  subroutine put ( u, name, a, n1, n2 )
    integer(I4),      intent(in) :: u, n1, n2
    character(len=*), intent(in) :: name
    real(R8),         intent(in) :: a(*)
    integer(I4) :: k
    write(u,'(A,1X,A,2(1X,I0))') '@', name, n1, n2
    do k = 1, n1*n2
      write(u,'(ES25.17E3)') a(k)
    enddo
  end subroutine put

  !> A front: its vertices x(2, nv) and its segments seg(2, ns).
  subroutine put_front ( u, name, f )
    integer(I4),            intent(in) :: u
    character(len=*),       intent(in) :: name
    type(morph_ls_front_t), intent(in) :: f
    call put ( u, name//'_x', f%x, 2, f%nv )
    call put ( u, name//'_seg', real(f%seg, R8), 2, f%ns )
  end subroutine put_front
end module grain_case

program front_tree
  use grain_case
  use Morph_Exchange,    only: morph_exchange_serial_t
  use Morph_LS_Grid,     only: Morph_LS_Grid_Gather
  use Morph_LS_Distance, only: Morph_LS_Contour, Morph_LS_Signed_Value
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Build, Morph_AABB_Nearest
  use Morph_Regression
  implicit none
  type(morph_regression_t)      :: reg
  type(morph_wall2d_t)          :: wall
  type(morph_ls_front_t)        :: fc, fz
  type(morph_aabb_t)            :: tree
  type(morph_exchange_serial_t) :: ex
  type(morph_status_t)          :: st
  type(morph_reg_params_t)      :: par
  real(R8), allocatable :: full(:,:), sd(:,:)
  real(R8)    :: qx, qy, t, px, py, d2
  integer(I4) :: i, j, s, u

  call grain_wall ( wall )
  call grain_casing ( fc, st )
  if ( .not. st%ok() ) error stop 'the casing refused'
  par%M     = 4.0_R8
  par%m_off = 6.0_R8*H
  call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                               casing=fc, plane_p=PLANE_P, plane_n=PLANE_N )
  if ( .not. reg%ready ) then
    write(*,'(A,I0,A,A)') 'the start refused: ', st%code, ' ', trim(st%message)
    error stop 1
  endif
  call Morph_LS_Contour ( reg%grid, ex, reg%phi, fz, st )
  if ( .not. st%ok() ) then
    write(*,'(A,I0,A,A)') 'the contour refused: ', st%code, ' ', trim(st%message)
    error stop 1
  endif
  call Morph_AABB_Build ( tree, fz, st )
  if ( .not. st%ok() ) error stop 'the tree refused'
  allocate( full(NBLK(1)*NBN, NBLK(2)*NBN), sd(NBLK(1)*NBN, NBLK(2)*NBN) )
  do j = 1, size(sd,2)
    do i = 1, size(sd,1)
      qx = X0(1) + real(i-1, R8)*H
      qy = X0(2) + real(j-1, R8)*H
      call Morph_AABB_Nearest ( tree, fz, qx, qy, s, t, px, py, d2 )
      sd(i,j) = Morph_LS_Signed_Value ( fz, qx, qy, s, t, px, py, d2 )
    enddo
  enddo
  full = qnan()
  call Morph_LS_Grid_Gather ( reg%grid, reg%phi, full, st )
  if ( .not. st%ok() ) error stop 'the gather refused'

  open(newunit=u, file='out.txt')
  call put ( u, 'grid', [ real(NBN, R8), real(NBLK(1), R8), real(NBLK(2), R8), H, X0 ], 1, 6 )
  call put ( u, 'active', merge(1.0_R8, 0.0_R8, reg%grid%active), 1, NB )
  call put ( u, 'phi', full, size(full,1), size(full,2) )
  call put_front ( u, 'zero', fz )
  call put ( u, 'tree_lo', tree%lo(:,1:tree%nbox), 2, tree%nbox )
  call put ( u, 'tree_hi', tree%hi(:,1:tree%nbox), 2, tree%nbox )
  call put ( u, 'tree_child', real(tree%child(:,1:tree%nbox), R8), 2, tree%nbox )
  call put ( u, 'tree_cnt', real(tree%cnt(1:tree%nbox), R8), 1, tree%nbox )
  call put ( u, 'sd', sd, size(sd,1), size(sd,2) )
  close(u)
end program front_tree

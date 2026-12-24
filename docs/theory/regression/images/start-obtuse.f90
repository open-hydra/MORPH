!> The data of start-obtuse.svg (start-obtuse.py compiles and runs it): the start of the regression
!> (Morph_Regression_Init, M = 16, one rank) on a notch in the propellant above the plane y = 0. Writes out.txt:
!> the grid and its active blocks, the wall, the burning front, the extended front and phi0 on the whole grid
!> (NaN on the inactive blocks).
module notch_case
  !> A notch on the plane y = 0, lengths in metres: the wall from (3/8, 0) up to (0, 1/2) and down to (-3/8, 0),
  !> the fluid on its left (inside the notch), the propellant above the plane round it; every segment BURNING,
  !> material 1, five segments per flank. At both ends the propellant's wedge between the flank and the plane is
  !> 126.87 degrees (cos = -3/5). The plane y = 0 has its normal +y, toward the propellant. The level-set grid:
  !> 8 x 6 blocks of 8 x 8 nodes, h = 1/32, its first node at (-1, -1/2).
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use Morph_Types_m
  use Morph_LS_Distance, only: morph_ls_front_t
  use Morph_Regression,  only: morph_wall2d_t, MORPH_FACE_BURNING
  implicit none
  real(R8),    parameter :: H = 1.0_R8/32.0_R8
  real(R8),    parameter :: X0(2) = [ -1.0_R8, -0.5_R8 ]
  integer(I4), parameter :: NBN = 8, NBLK(2) = [ 8, 6 ], NB = NBLK(1)*NBLK(2)
  real(R8),    parameter :: PLANE_P(2,1) = reshape([ 0.25_R8, 0.0_R8 ], [2,1])
  real(R8),    parameter :: PLANE_N(2,1) = reshape([ 0.0_R8, 1.0_R8 ], [2,1])
contains

  !> One material everywhere.
  pure integer(I4) function mat_at ( x, y )
    real(R8), intent(in) :: x, y
    mat_at = 1
    if ( x /= x .or. y /= y ) mat_at = 0
  end function mat_at

  !> The wall: n segments from a to b, then n from b to c.
  subroutine notch_wall ( w )
    type(morph_wall2d_t), intent(out) :: w
    integer(I4), parameter :: n = 5
    real(R8) :: a(2), b(2), c(2)
    integer(I4) :: k, nv
    a = [ 0.375_R8, 0.0_R8 ]
    b = [ 0.0_R8, 0.5_R8 ]
    c = [ -0.375_R8, 0.0_R8 ]
    nv = 2*n + 1
    allocate( w%x(2,nv), w%seg(2,nv-1), w%kind(nv-1), w%mat(nv-1) )
    do k = 0, n
      w%x(:,k+1) = a + (b - a)*(real(k, R8)/real(n, R8))
    enddo
    w%x(:,n+1) = b
    do k = 1, n
      w%x(:,n+1+k) = b + (c - b)*(real(k, R8)/real(n, R8))
    enddo
    w%x(:,nv) = c
    do k = 1, nv - 1
      w%seg(:,k) = [ k, k+1 ]
    enddo
    w%kind = MORPH_FACE_BURNING
    w%mat  = 1
  end subroutine notch_wall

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
end module notch_case

program start_obtuse
  use notch_case
  use Morph_Exchange,   only: morph_exchange_serial_t
  use Morph_LS_Grid,    only: Morph_LS_Grid_Gather
  use Morph_Regression
  implicit none
  type(morph_regression_t)      :: reg
  type(morph_wall2d_t)          :: wall
  type(morph_exchange_serial_t) :: ex
  type(morph_status_t)          :: st
  type(morph_reg_params_t)      :: par
  real(R8), allocatable :: full(:,:)
  integer(I4) :: i, u

  call notch_wall ( wall )
  par%M = 16.0_R8
  call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                               plane_p=PLANE_P, plane_n=PLANE_N )
  if ( .not. reg%ready ) then
    write(*,'(A,I0,A,A)') 'the start refused: ', st%code, ' ', trim(st%message)
    error stop 1
  endif

  open(newunit=u, file='out.txt')
  call put ( u, 'grid', [ real(NBN, R8), real(NBLK(1), R8), real(NBLK(2), R8), H, X0 ], 1, 6 )
  call put ( u, 'par', [ par%M, par%t0, par%m_off, par%anchor_angle ], 1, 4 )
  call put ( u, 'active', merge(1.0_R8, 0.0_R8, reg%grid%active), 1, NB )
  call put ( u, 'wall_x', wall%x, 2, size(wall%x,2) )
  call put ( u, 'wall_seg', real(wall%seg, R8), 2, size(wall%seg,2) )
  call put_front ( u, 'front0', reg%front0 )
  call put_front ( u, 'frontE', reg%frontE )
  allocate( full(NBLK(1)*NBN, NBLK(2)*NBN) )
  full = qnan()
  call Morph_LS_Grid_Gather ( reg%grid, reg%phi0, full, st )
  if ( .not. st%ok() ) error stop 'the gather refused'
  call put ( u, 'phi0', full, size(full,1), size(full,2) )
  close(u)
end program start_obtuse

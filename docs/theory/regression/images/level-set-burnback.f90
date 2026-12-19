!> The data of docs/theory/regression/images/level-set-burnback.svg: the burn-back of a tube of propellant with a
!> star-shaped bore, burning on its bore and on its outer surface at a uniform rate, by the level-set step of
!> MORPH on the whole grid (Morph_LS_HJ_Step_Full), the zero level at successive times by Morph_LS_Contour.
!>
!> The wall at t = 0 is a front given as segments (Morph_LS_Front_Init), the fluid on the left of each: a star of
!> 5 points (tips at radius 0.55, notches at 0.30) traversed counter-clockwise, the fluid inside, and a circle of
!> radius 1 (a polygon of 400 sides) traversed clockwise, the fluid outside. phi at t = 0 is the signed distance of
!> every node from that front (Morph_LS_Nearest_Brute, Morph_LS_Signed_Value). The grid: 160 x 160 nodes,
!> h = 1/64, the first node at (-1.25, -1.25). The speed: V = -1 at every node (a regression rate of 1), the step
!> dt = 0.05/12 (0.267 h), 72 steps. Every 12 steps (t = 0, 0.05, ..., 0.30) the program writes the zero level of
!> phi (Morph_LS_Contour on the grid in blocks of 8 x 8, every block active) to front_<k>.txt, and the distance of
!> each of its vertices from the exact front, the level -t of the signed distance at t = 0 (the wall moved by t
!> along its normal into the solid), to summary.txt. Writes into the current directory; stops with a message if
!> MORPH refuses a call.
program level_set_burnback
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_serial_t
  use Morph_LS_HJ,       only: Morph_LS_HJ_Step_Full
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Grid_Init, Morph_LS_Grid_Scatter
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init, Morph_LS_Nearest_Brute, &
                               Morph_LS_Signed_Value, Morph_LS_Contour
  implicit none

  real(R8),    parameter :: PI = 3.141592653589793_R8
  integer(I4), parameter :: NBN = 8, NBLK = 20, N = NBN*NBLK         ! 160 x 160 nodes
  real(R8),    parameter :: H = 1.0_R8/64.0_R8, X0 = -1.25_R8
  integer(I4), parameter :: NP = 5, NC = 400                         ! star points, sides of the circle
  real(R8),    parameter :: RTIP = 0.55_R8, RNOTCH = 0.30_R8, RCIRC = 1.0_R8
  integer(I4), parameter :: NSNAP = 7, NSUB = 12
  real(R8),    parameter :: DT = 0.05_R8/real(NSUB, R8)

  type(morph_exchange_serial_t) :: ex
  type(morph_ls_front_t) :: wall, front
  type(morph_ls_grid_t)  :: grid
  type(morph_status_t)   :: st
  real(R8),    allocatable :: x(:,:), phi(:,:), vls(:,:), pb(:,:,:)
  integer(I4), allocatable :: seg(:,:)
  integer(I4) :: nv, k, i, j, s, snap, step, b, u
  real(R8)    :: th, rr, qx, qy, t, px, py, d2, tnow, dev, devmax, devsum

  ! the wall at t = 0: the star (vertices 1 .. 2 NP), counter-clockwise, then the circle, clockwise
  nv = 2*NP + NC
  allocate( x(2, nv), seg(2, nv) )
  do k = 1, 2*NP
    th = 0.5_R8*PI + real(k-1, R8)*PI/real(NP, R8)
    rr = RTIP
    if ( mod(k, 2) == 0 ) rr = RNOTCH
    x(:,k) = [ rr*cos(th), rr*sin(th) ]
    seg(:,k) = [ k, mod(k, 2*NP) + 1 ]
  enddo
  do k = 1, NC
    th = 0.5_R8*PI - 2.0_R8*PI*real(k-1, R8)/real(NC, R8)
    x(:,2*NP+k) = [ RCIRC*cos(th), RCIRC*sin(th) ]
    seg(:,2*NP+k) = [ 2*NP + k, 2*NP + mod(k, NC) + 1 ]
  enddo
  call Morph_LS_Front_Init ( x, seg, wall, st )
  call need ( st, 'the wall at t = 0' )

  ! phi at t = 0: the signed distance from the wall
  allocate( phi(N, N), vls(N, N) )
  do j = 1, N
    do i = 1, N
      qx = X0 + real(i-1, R8)*H
      qy = X0 + real(j-1, R8)*H
      call Morph_LS_Nearest_Brute ( wall, qx, qy, s, t, px, py, d2 )
      phi(i,j) = Morph_LS_Signed_Value ( wall, qx, qy, s, t, px, py, d2 )
    enddo
  enddo
  vls = -1.0_R8

  call Morph_LS_Grid_Init ( grid, NBN, [ NBLK, NBLK ], H, [ (0, b = 1, NBLK*NBLK) ], ex, st, x0=[ X0, X0 ] )
  call need ( st, 'the grid of blocks' )
  allocate( pb(NBN, NBN, NBLK*NBLK) )

  open( newunit=u, file='summary.txt', status='replace', action='write' )
  write(u,'(A)') '# k t segments max|dev|/h mean|dev|/h   (dev: the signed distance of a vertex of the zero level &
                 &from the wall at t = 0, plus t)'
  tnow = 0.0_R8
  do snap = 0, NSNAP - 1
    if ( snap > 0 ) then
      do step = 1, NSUB
        call Morph_LS_HJ_Step_Full ( phi, vls, H, DT, st )
        call need ( st, 'the level-set step' )
      enddo
      tnow = real(snap, R8)*0.05_R8
    endif
    call Morph_LS_Grid_Scatter ( grid, phi, pb, st )
    call need ( st, 'the scatter' )
    call Morph_LS_Contour ( grid, ex, pb, front, st )
    call need ( st, 'the zero level' )
    devmax = 0.0_R8
    devsum = 0.0_R8
    do k = 1, front%nv
      call Morph_LS_Nearest_Brute ( wall, front%x(1,k), front%x(2,k), s, t, px, py, d2 )
      dev = Morph_LS_Signed_Value ( wall, front%x(1,k), front%x(2,k), s, t, px, py, d2 ) + tnow
      devmax = max( devmax, abs(dev) )
      devsum = devsum + abs(dev)
    enddo
    write(u,'(I0,1X,F6.3,1X,I0,2(1X,ES12.5))') snap, tnow, front%ns, devmax/H, devsum/real(front%nv, R8)/H
    call write_front ( snap, tnow, front )
  enddo
  close( u )

contains

  subroutine need ( st, what )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: what
    if ( .not. st%ok() ) then
      write(*,'(A,A,A,A)') 'level-set-burnback: ', what, ': ', trim(st%message)
      error stop 1
    endif
  end subroutine need

  !> The front: its time, vertices, then each segment's vertices and its prev and next.
  subroutine write_front ( snap, tnow, f )
    integer(I4),            intent(in) :: snap
    real(R8),               intent(in) :: tnow
    type(morph_ls_front_t), intent(in) :: f
    character(len=32) :: name
    integer(I4) :: v, k
    write(name,'(A,I0,A)') 'front_', snap, '.txt'
    open( newunit=v, file=trim(name), status='replace', action='write' )
    write(v,'(ES24.16,1X,I0,1X,I0)') tnow, f%nv, f%ns
    do k = 1, f%nv
      write(v,'(2(ES24.16,1X))') f%x(1,k), f%x(2,k)
    enddo
    do k = 1, f%ns
      write(v,'(4(I0,1X))') f%seg(1,k), f%seg(2,k), f%prev(k), f%next(k)
    enddo
    close( v )
  end subroutine write_front

end program level_set_burnback

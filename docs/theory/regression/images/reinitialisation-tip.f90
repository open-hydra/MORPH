!> The data of docs/theory/regression/images/reinitialisation-tip.svg: the burn-back of
!> docs/theory/regression/images/level-set-burnback.f90 (a tube of propellant with a star-shaped bore, V = -1 at
!> every node, the step on the whole grid) with the trigger of the safety reinitialisation after each step, as the
!> pieces connect (docs/theory/regression/index.md): Morph_LS_HJ_Step_Full, then Morph_LS_Reinit_If_Needed_Full
!> with the band width 2h, the threshold 0.03, 4 iterations and beta = 0.5, until the trigger first runs.
!>
!> The grid: 160 x 160 nodes, h = 1/64, the first node at (-1.25, -1.25); the wall at t = 0: a star of 5 points
!> (tips at radius 0.55, notches at 0.30) and a circle of radius 1 (a polygon of 400 sides), the fluid inside the
!> star and outside the circle; phi at t = 0 the signed distance from it; the step dt = 0.05/12. The program writes
!> phi just before and just after the reinitialisation (phi_before.txt, phi_after.txt: a header, then one value per
!> line, i fastest), and to summary.txt the step, t, E before and after (Morph_LS_Eikonal_Error), the least and the
!> largest |grad phi| (central differences, one-sided on the edge nodes, as E takes it) over the nodes with
!> |phi| <= 2h before and after, and the largest move of a zero crossing along a grid edge, in units of h. Writes
!> into the current directory; stops with a message if MORPH refuses a call or the trigger never runs.
program reinitialisation_tip
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_LS_HJ,       only: Morph_LS_HJ_Step_Full
  use Morph_LS_Reinit,   only: Morph_LS_Eikonal_Error, Morph_LS_Reinit_If_Needed_Full
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init, Morph_LS_Nearest_Brute, Morph_LS_Signed_Value
  implicit none

  real(R8),    parameter :: PI = 3.141592653589793_R8
  integer(I4), parameter :: N = 160, NP = 5, NC = 400, NMAX = 72
  real(R8),    parameter :: H = 1.0_R8/64.0_R8, X0 = -1.25_R8
  real(R8),    parameter :: RTIP = 0.55_R8, RNOTCH = 0.30_R8, RCIRC = 1.0_R8
  real(R8),    parameter :: DT = 0.05_R8/12.0_R8
  real(R8),    parameter :: BAND = 2.0_R8*H, THRESHOLD = 0.03_R8, BETA = 0.5_R8
  integer(I4), parameter :: ITERS = 4

  type(morph_ls_front_t) :: wall
  type(morph_status_t)   :: st
  real(R8),    allocatable :: x(:,:), phi(:,:), phib(:,:), vls(:,:)
  integer(I4), allocatable :: seg(:,:)
  integer(I4) :: nv, k, i, j, s, step, u
  real(R8)    :: th, rr, qx, qy, t, px, py, d2, e, e1, gb(2), ga(2)
  logical     :: done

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

  done = .false.
  do step = 1, NMAX
    call Morph_LS_HJ_Step_Full ( phi, vls, H, DT, st )
    call need ( st, 'the level-set step' )
    phib = phi
    call Morph_LS_Reinit_If_Needed_Full ( phi, H, BAND, THRESHOLD, ITERS, BETA, done, e, st )
    call need ( st, 'the reinitialisation' )
    if ( done ) exit
  enddo
  if ( .not. done ) then
    write(*,'(A)') 'reinitialisation-tip: the trigger never ran'
    error stop 1
  endif
  e1 = Morph_LS_Eikonal_Error ( phi, H, BAND )
  gb = grad_range( phib )
  ga = grad_range( phi )

  call write_field ( 'phi_before.txt', phib )
  call write_field ( 'phi_after.txt', phi )
  open( newunit=u, file='summary.txt', status='replace', action='write' )
  write(u,'(A,I0)')      'step ', step
  write(u,'(A,ES24.16)') 't ', real(step, R8)*DT
  write(u,'(A,ES24.16)') 'E_before ', e
  write(u,'(A,ES24.16)') 'E_after ', e1
  write(u,'(A,2(1X,ES24.16))') 'grad_band_before ', gb
  write(u,'(A,2(1X,ES24.16))') 'grad_band_after ', ga
  write(u,'(A,ES24.16)') 'crossing_move_h ', crossing_move( phib, phi ) / H
  close( u )

contains

  subroutine need ( st, what )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: what
    if ( .not. st%ok() ) then
      write(*,'(A,A,A,A)') 'reinitialisation-tip: ', what, ': ', trim(st%message)
      error stop 1
    endif
  end subroutine need

  !> The least and the largest |grad f| over the nodes with |f| <= BAND, by central differences (one-sided on the
  !> edge nodes), as the measure takes them.
  function grad_range ( f ) result ( r )
    real(R8), intent(in) :: f(:,:)
    real(R8) :: r(2), gx, gy, g
    integer(I4) :: i, j, n1, n2
    n1 = size(f,1)
    n2 = size(f,2)
    r = [ huge(1.0_R8), 0.0_R8 ]
    do j = 1, n2
      do i = 1, n1
        if ( abs(f(i,j)) > BAND ) cycle
        if ( i == 1 ) then
          gx = (f(2,j) - f(1,j)) / H
        else if ( i == n1 ) then
          gx = (f(n1,j) - f(n1-1,j)) / H
        else
          gx = (f(i+1,j) - f(i-1,j)) / (2.0_R8*H)
        endif
        if ( j == 1 ) then
          gy = (f(i,2) - f(i,1)) / H
        else if ( j == n2 ) then
          gy = (f(i,n2) - f(i,n2-1)) / H
        else
          gy = (f(i,j+1) - f(i,j-1)) / (2.0_R8*H)
        endif
        g = sqrt(gx*gx + gy*gy)
        r = [ min(r(1), g), max(r(2), g) ]
      enddo
    enddo
  end function grad_range

  subroutine write_field ( name, f )
    character(len=*), intent(in) :: name
    real(R8),         intent(in) :: f(:,:)
    integer(I4) :: v, i, j
    open( newunit=v, file=name, status='replace', action='write' )
    write(v,'(I0,1X,I0,2(1X,ES24.16))') size(f,1), size(f,2), X0, H
    do j = 1, size(f,2)
      do i = 1, size(f,1)
        write(v,'(ES24.16)') f(i,j)
      enddo
    enddo
    close( v )
  end subroutine write_field

  !> The largest move of a zero crossing along a grid edge whose sign changes in both fields (as the unit test
  !> test/unit/test_morph_ls.f90 measures it).
  real(R8) function crossing_move ( p, q ) result ( m )
    real(R8), intent(in) :: p(:,:), q(:,:)
    integer(I4) :: i, j
    real(R8)    :: tp, tq
    m = 0.0_R8
    do j = 1, size(p,2)
      do i = 1, size(p,1)-1
        if ( p(i,j)*p(i+1,j) < 0.0_R8 .and. q(i,j)*q(i+1,j) < 0.0_R8 ) then
          tp = p(i,j) / (p(i,j) - p(i+1,j))
          tq = q(i,j) / (q(i,j) - q(i+1,j))
          m = max( m, abs(tp - tq)*H )
        endif
      enddo
    enddo
    do j = 1, size(p,2)-1
      do i = 1, size(p,1)
        if ( p(i,j)*p(i,j+1) < 0.0_R8 .and. q(i,j)*q(i,j+1) < 0.0_R8 ) then
          tp = p(i,j) / (p(i,j) - p(i,j+1))
          tq = q(i,j) / (q(i,j) - q(i,j+1))
          m = max( m, abs(tp - tq)*H )
        endif
      enddo
    enddo
  end function crossing_move

end program reinitialisation_tip

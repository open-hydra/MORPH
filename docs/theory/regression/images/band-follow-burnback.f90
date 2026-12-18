!> The data of docs/theory/regression/images/band-follow-burnback.svg: the band of MORPH's level set following the
!> front through the burn-back of docs/theory/regression/images/level-set-burnback.f90 (a tube of propellant with a
!> star-shaped bore, burning on its bore and on its outer surface at a uniform rate), on the grid of blocks.
!>
!> The pieces chained in the order their contracts fix (docs/theory/regression/index.md): after each step on the
!> blocks (Morph_LS_HJ_Step, V = -1 at every node of the active blocks), the band follows the front
!> (Morph_LS_Band_Follow, a block switched on within m_on = 6.5h of the front, off beyond m_off = 14.5h; the blocks
!> just activated filled from the gather of phi before the update). The grid: 20 x 20 blocks of 8 x 8 nodes,
!> h = 1/64, the first node at (-1.25, -1.25), one rank (a serial exchange). The wall at t = 0 and phi at t = 0 (its
!> signed distance) as in level-set-burnback.f90; the band at the start: every block active, then one update with
!> m_off = m_on. The step dt = 0.05/12, 72 steps (t = 0.30). The program writes, after the start and after each
!> update, the active flag of every block and the blocks just switched on (blocks_<n>.txt, n the step), and every
!> 12 steps the zero level on the band (Morph_LS_Contour, front_<n>.txt) with its largest distance from the exact
!> front, the wall moved by t along its normal (the level -t of the signed distance at t = 0), and from the zero
!> level of the same steps on the whole grid (Morph_LS_HJ_Step_Full, every node; the distance of each vertex of
!> either front from the segments of the other, the largest); summary.txt holds, per step, the active blocks, the
!> blocks switched on and off, and the nodes whose fill fell back. Writes into the current directory; stops with a
!> message if MORPH refuses a call or a value of phi is not finite.
program band_follow_burnback
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_serial_t
  use Morph_LS_HJ,       only: Morph_LS_HJ_Step_Full
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Grid_Init, Morph_LS_Grid_Scatter, Morph_LS_HJ_Step
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init, Morph_LS_Nearest_Brute, &
                               Morph_LS_Signed_Value, Morph_LS_Contour
  use Morph_LS_Band,     only: Morph_LS_Band_Follow
  implicit none

  real(R8),    parameter :: PI = 3.141592653589793_R8
  integer(I4), parameter :: NBN = 8, NBLK = 20, NB = NBLK*NBLK, N = NBN*NBLK
  real(R8),    parameter :: H = 1.0_R8/64.0_R8, X0 = -1.25_R8
  integer(I4), parameter :: NP = 5, NC = 400, NSTEP = 72, NSNAP = 12
  real(R8),    parameter :: RTIP = 0.55_R8, RNOTCH = 0.30_R8, RCIRC = 1.0_R8
  real(R8),    parameter :: DT = 0.05_R8/12.0_R8, MON = 6.5_R8*H, MOFF = 14.5_R8*H

  type(morph_exchange_serial_t) :: ex
  type(morph_ls_front_t) :: wall
  type(morph_ls_grid_t)  :: grid, whole
  type(morph_status_t)   :: st
  real(R8),    allocatable :: x(:,:), full(:,:), phi(:,:,:), vls(:,:,:), vfull(:,:), pw(:,:,:)
  integer(I4), allocatable :: seg(:,:), from(:)
  integer(I4) :: nv, k, i, j, s, step, b, u, nfall, nbefore, non, noff
  real(R8)    :: th, rr, qx, qy, t, px, py, d2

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
  allocate( full(N, N) )
  do j = 1, N
    do i = 1, N
      qx = X0 + real(i-1, R8)*H
      qy = X0 + real(j-1, R8)*H
      call Morph_LS_Nearest_Brute ( wall, qx, qy, s, t, px, py, d2 )
      full(i,j) = Morph_LS_Signed_Value ( wall, qx, qy, s, t, px, py, d2 )
    enddo
  enddo

  ! the band at the start: every block active, then one update with m_off = m_on
  call Morph_LS_Grid_Init ( grid, NBN, [ NBLK, NBLK ], H, [ (0, b = 1, NB) ], ex, st, x0=[ X0, X0 ] )
  call need ( st, 'the grid of blocks' )
  allocate( phi(NBN, NBN, NB) )
  call Morph_LS_Grid_Scatter ( grid, full, phi, st )
  call need ( st, 'the scatter' )
  call Morph_LS_Band_Follow ( grid, ex, phi, MON, MON, from, nfall, st )
  call need ( st, 'the band at the start' )
  ! the whole grid, every block active, for the zero level of the step on the whole grid
  call Morph_LS_Grid_Init ( whole, NBN, [ NBLK, NBLK ], H, [ (0, b = 1, NB) ], ex, st, x0=[ X0, X0 ] )
  call need ( st, 'the whole grid' )
  allocate( vfull(N, N), pw(NBN, NBN, NB) )
  vfull = -1.0_R8

  open( newunit=u, file='summary.txt', status='replace', action='write' )
  write(u,'(A)') '# step t active switched_on switched_off fallbacks'
  write(u,'(I0,1X,F8.5,4(1X,I0))') 0, 0.0_R8, count(grid%active), 0, 0, nfall
  call write_blocks ( 0, from )
  call write_front ( 0 )
  do step = 1, NSTEP
    if ( allocated(vls) ) deallocate( vls )
    allocate( vls(NBN, NBN, size(grid%blk)) )
    vls = -1.0_R8
    call Morph_LS_HJ_Step ( grid, ex, phi, vls, DT, st )
    call need ( st, 'the step on the blocks' )
    call Morph_LS_HJ_Step_Full ( full, vfull, H, DT, st )
    call need ( st, 'the step on the whole grid' )
    nbefore = count(grid%active)
    call Morph_LS_Band_Follow ( grid, ex, phi, MON, MOFF, from, nfall, st )
    call need ( st, 'the band update' )
    if ( .not. all( abs(phi) <= huge(1.0_R8) ) ) then
      write(*,'(A,I0)') 'band-follow-burnback: a value of phi that is not finite after step ', step
      error stop 1
    endif
    non  = count( from == 0 )
    noff = nbefore + non - count(grid%active)
    write(u,'(I0,1X,F8.5,4(1X,I0))') step, real(step, R8)*DT, count(grid%active), non, noff, nfall
    call write_blocks ( step, from )
    if ( mod(step, NSNAP) == 0 ) call write_front ( step )
  enddo
  close( u )

contains

  subroutine need ( st, what )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: what
    if ( .not. st%ok() ) then
      write(*,'(A,A,A,A)') 'band-follow-burnback: ', what, ': ', trim(st%message)
      error stop 1
    endif
  end subroutine need

  !> The active flag of every block, then the blocks just switched on (from(s) = 0).
  subroutine write_blocks ( step, from )
    integer(I4), intent(in) :: step, from(:)
    character(len=32) :: name
    integer(I4) :: v, b, s
    write(name,'(A,I0,A)') 'blocks_', step, '.txt'
    open( newunit=v, file=trim(name), status='replace', action='write' )
    write(v,'(400L1)') ( grid%active(b), b = 1, NB )
    write(v,'(I0)') count( from == 0 )
    do s = 1, size(from)
      if ( from(s) == 0 ) write(v,'(I0)') grid%blk(s)
    enddo
    close( v )
  end subroutine write_blocks

  !> The zero level on the band, as level-set-burnback.f90 writes it, and its largest distance from the exact front.
  subroutine write_front ( step )
    integer(I4), intent(in) :: step
    type(morph_ls_front_t) :: f, fw
    character(len=32) :: name
    integer(I4) :: v, k, s
    real(R8)    :: tnow, dev, t, px, py, d2, dw
    call Morph_LS_Contour ( grid, ex, phi, f, st )
    call need ( st, 'the zero level' )
    call Morph_LS_Grid_Scatter ( whole, full, pw, st )
    call need ( st, 'the scatter of the whole grid' )
    call Morph_LS_Contour ( whole, ex, pw, fw, st )
    call need ( st, 'the zero level of the whole grid' )
    dw = 0.0_R8
    do k = 1, f%nv
      call Morph_LS_Nearest_Brute ( fw, f%x(1,k), f%x(2,k), s, t, px, py, d2 )
      dw = max( dw, sqrt(d2) )
    enddo
    do k = 1, fw%nv
      call Morph_LS_Nearest_Brute ( f, fw%x(1,k), fw%x(2,k), s, t, px, py, d2 )
      dw = max( dw, sqrt(d2) )
    enddo
    tnow = real(step, R8)*DT
    dev = 0.0_R8
    do k = 1, f%nv
      call Morph_LS_Nearest_Brute ( wall, f%x(1,k), f%x(2,k), s, t, px, py, d2 )
      dev = max( dev, abs( Morph_LS_Signed_Value ( wall, f%x(1,k), f%x(2,k), s, t, px, py, d2 ) + tnow ) )
    enddo
    write(name,'(A,I0,A)') 'front_', step, '.txt'
    open( newunit=v, file=trim(name), status='replace', action='write' )
    write(v,'(ES24.16,1X,I0,1X,I0,2(1X,ES24.16))') tnow, f%nv, f%ns, dev/H, dw/H
    do k = 1, f%nv
      write(v,'(2(ES24.16,1X))') f%x(1,k), f%x(2,k)
    enddo
    do k = 1, f%ns
      write(v,'(4(I0,1X))') f%seg(1,k), f%seg(2,k), f%prev(k), f%next(k)
    enddo
    close( v )
  end subroutine write_front

end program band_follow_burnback

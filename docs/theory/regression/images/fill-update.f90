!> The data of docs/theory/regression/images/fill-update.svg: one update of the band of MORPH's level set, the fill
!> of the blocks it activates from the bicubic of the gathered phi, in the burn-back of
!> docs/theory/regression/images/band-follow-burnback.f90.
!>
!> The run of band-follow-burnback.f90 (the same grid, wall, phi at t = 0, band at the start, step and thresholds:
!> after each step on the blocks, Morph_LS_Band_Follow with m_on = 6.5h and m_off = 14.5h), up to the update after
!> step NFILL = 2. Before that update the program writes phi on the band (phi_before.txt: per active block, its
!> number and its nodes), the zero level that the update takes (Morph_LS_Contour, front.txt) and the nodes of the
!> gather (Morph_LS_Fill_Gather, gather.txt: i, j of each node with a value); after it, phi on the blocks just
!> activated (filled.txt: i, j, phi and the cause of a fallback, 0 for none). The causes come from the kernels the
!> fill calls at each node (Morph_AABB_Nearest, Morph_LS_Signed_Value, Morph_LS_Fill_Value) on the same front and
!> gather; the program checks that they give the bits of Morph_LS_Band_Follow. summary.txt: the blocks before and
!> after, the blocks switched on, the nodes filled, the nodes gathered, the fallbacks of the update by cause, the
!> least and the largest distance of the fallen-back nodes from the front and the largest distance of their nearest
!> point on the front from a tip of the star at t = 0, in units of h. Writes into the current directory; stops
!> with a message if MORPH refuses a call or the kernels do not give the bits of the update.
program fill_update
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_serial_t
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Grid_Init, Morph_LS_Grid_Scatter, Morph_LS_HJ_Step
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init, Morph_LS_Nearest_Brute, &
                               Morph_LS_Signed_Value, Morph_LS_Contour
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Build, Morph_AABB_Nearest
  use Morph_LS_Fill,     only: morph_ls_fill_gather_t, Morph_LS_Fill_Gather, Morph_LS_Fill_Value
  use Morph_LS_Band,     only: Morph_LS_Band_Follow
  implicit none

  real(R8),    parameter :: PI = 3.141592653589793_R8
  integer(I4), parameter :: NBN = 8, NBLK = 20, NB = NBLK*NBLK, N = NBN*NBLK
  real(R8),    parameter :: H = 1.0_R8/64.0_R8, X0 = -1.25_R8
  integer(I4), parameter :: NP = 5, NC = 400, NFILL = 2
  real(R8),    parameter :: RTIP = 0.55_R8, RNOTCH = 0.30_R8, RCIRC = 1.0_R8
  real(R8),    parameter :: DT = 0.05_R8/12.0_R8, MON = 6.5_R8*H, MOFF = 14.5_R8*H

  type(morph_exchange_serial_t) :: ex
  type(morph_ls_front_t) :: wall, front
  type(morph_ls_grid_t)  :: grid
  type(morph_aabb_t)     :: tree
  type(morph_ls_fill_gather_t) :: gath
  type(morph_status_t)   :: st
  real(R8),    allocatable :: x(:,:), full(:,:), phi(:,:,:), vls(:,:,:)
  integer(I4), allocatable :: seg(:,:), from(:)
  integer(I4) :: nv, k, i, j, s, step, b, u, nfall, nbefore, i0, j0, why, cause(0:3), ngath, nsame
  real(R8)    :: th, rr, qx, qy, t, px, py, d2, sd, val, dmin, dmax, dtip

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
  call Morph_LS_Grid_Init ( grid, NBN, [ NBLK, NBLK ], H, [ (0, b = 1, NB) ], ex, st, x0=[ X0, X0 ] )
  call need ( st, 'the grid of blocks' )
  allocate( phi(NBN, NBN, NB) )
  call Morph_LS_Grid_Scatter ( grid, full, phi, st )
  call need ( st, 'the scatter' )
  call Morph_LS_Band_Follow ( grid, ex, phi, MON, MON, from, nfall, st )
  call need ( st, 'the band at the start' )

  do step = 1, NFILL
    if ( allocated(vls) ) deallocate( vls )
    allocate( vls(NBN, NBN, size(grid%blk)) )
    vls = -1.0_R8
    call Morph_LS_HJ_Step ( grid, ex, phi, vls, DT, st )
    call need ( st, 'the step on the blocks' )
    if ( step == NFILL ) exit
    call Morph_LS_Band_Follow ( grid, ex, phi, MON, MOFF, from, nfall, st )
    call need ( st, 'the band update' )
  enddo

  ! before the update: phi on the band, the zero level, the gather
  open( newunit=u, file='phi_before.txt', status='replace', action='write' )
  do s = 1, size(grid%blk)
    write(u,'(I0)') grid%blk(s)
    write(u,'(8(ES24.16,1X))') phi(:,:,s)
  enddo
  close( u )
  call Morph_LS_Contour ( grid, ex, phi, front, st )
  call need ( st, 'the zero level' )
  call Morph_AABB_Build ( tree, front, st )
  call need ( st, 'the tree' )
  call Morph_LS_Fill_Gather ( grid, ex, phi, gath, st )
  call need ( st, 'the gather' )
  open( newunit=u, file='front.txt', status='replace', action='write' )
  write(u,'(ES24.16,1X,I0,1X,I0)') real(NFILL, R8)*DT, front%nv, front%ns
  do k = 1, front%nv
    write(u,'(2(ES24.16,1X))') front%x(1,k), front%x(2,k)
  enddo
  do k = 1, front%ns
    write(u,'(4(I0,1X))') front%seg(1,k), front%seg(2,k), front%prev(k), front%next(k)
  enddo
  close( u )
  open( newunit=u, file='gather.txt', status='replace', action='write' )
  ngath = 0
  do b = 1, NB
    if ( gath%tab(b) == 0 ) cycle
    i0 = mod(b-1, NBLK)*NBN
    j0 = ((b-1)/NBLK)*NBN
    do j = 1, NBN
      do i = 1, NBN
        if ( gath%v(i,j,gath%tab(b)) == gath%v(i,j,gath%tab(b)) ) then
          write(u,'(I0,1X,I0)') i0+i, j0+j
          ngath = ngath + 1
        endif
      enddo
    enddo
  enddo
  close( u )

  ! the update, then the blocks just activated, with the cause of each node's fallback from the kernels
  nbefore = count(grid%active)
  call Morph_LS_Band_Follow ( grid, ex, phi, MON, MOFF, from, nfall, st )
  call need ( st, 'the band update' )
  cause = 0
  nsame = 0
  dmin = huge(1.0_R8)
  dmax = 0.0_R8
  dtip = 0.0_R8
  open( newunit=u, file='filled.txt', status='replace', action='write' )
  do s = 1, size(grid%blk)
    if ( from(s) /= 0 ) cycle
    b  = grid%blk(s)
    i0 = mod(b-1, NBLK)*NBN
    j0 = ((b-1)/NBLK)*NBN
    do j = 1, NBN
      do i = 1, NBN
        qx = X0 + real(i0+i-1, R8)*H
        qy = X0 + real(j0+j-1, R8)*H
        call Morph_AABB_Nearest ( tree, front, qx, qy, k, t, px, py, d2 )
        sd = Morph_LS_Signed_Value ( front, qx, qy, k, t, px, py, d2 )
        call Morph_LS_Fill_Value ( gath, qx, qy, px, py, sd, val, why )
        if ( transfer(val, 0_I8) == transfer(phi(i,j,s), 0_I8) ) nsame = nsame + 1
        cause(why) = cause(why) + 1
        if ( why /= 0 ) then
          dmin = min( dmin, abs(sd) )
          dmax = max( dmax, abs(sd) )
          dtip = max( dtip, minval( hypot( px - x(1,1:2*NP:2), py - x(2,1:2*NP:2) ) ) )
        endif
        write(u,'(I0,1X,I0,1X,ES24.16,1X,I0)') i0+i, j0+j, phi(i,j,s), why
      enddo
    enddo
  enddo
  close( u )
  if ( nsame /= count(from == 0)*NBN*NBN .or. sum(cause(1:3)) /= nfall ) then
    write(*,'(A)') 'fill-update: the kernels do not give the bits of the update'
    error stop 1
  endif

  open( newunit=u, file='summary.txt', status='replace', action='write' )
  write(u,'(A,ES24.16)') 't ', real(NFILL, R8)*DT
  write(u,'(A,I0)') 'blocks_before ', nbefore
  write(u,'(A,I0)') 'blocks_after ', count(grid%active)
  write(u,'(A,I0)') 'switched_on ', count(from == 0)
  write(u,'(A,I0)') 'nodes_filled ', count(from == 0)*NBN*NBN
  write(u,'(A,I0)') 'nodes_gathered ', ngath
  write(u,'(A,I0)') 'fallbacks ', nfall
  write(u,'(A,3(1X,I0))') 'fallbacks_missing_flat_far ', cause(1:3)
  write(u,'(A,2(1X,ES24.16))') 'fallback_distance_h ', dmin/H, dmax/H
  write(u,'(A,ES24.16)') 'fallback_nearest_point_from_a_tip_h ', dtip/H
  close( u )

contains

  subroutine need ( st, what )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: what
    if ( .not. st%ok() ) then
      write(*,'(A,A,A,A)') 'fill-update: ', what, ': ', trim(st%message)
      error stop 1
    endif
  end subroutine need

end program fill_update

!> The data of docs/theory/regression/images/velocity-extension.svg: the speed of MORPH's level set in the band
!> (Morph_LS_Velocity), from a speed carried by the segments of a front to every node of the active blocks.
!>
!> The front (Morph_LS_Front_Init): a D, the fluid inside, traversed counter-clockwise from vertex 1: a straight
!> base of 4 segments from (-0.40, -0.25) to (0.40, -0.25), then a dome of 12 segments, the half circle
!> (0.40 cos a, -0.25 + 0.40 sin a), a from 0 to pi in equal steps. Two materials meet at the corners, vertices 1
!> and 5, the break vertices. The value of a segment (the mean of the speed along it): 0.5 + 0.25 xm/0.40 on the
!> base and 1.1 + 0.35 cos am on the dome, xm and am the abscissa and the angle a at the middle of the segment. The
!> grid: 6 x 5 blocks of 8 x 8 nodes, h = 1/32, the first node at (-0.734375, -0.640625); the active blocks are
!> those within 7h of the front (Morph_LS_Band_Block on the grid with every block active, then Morph_LS_Grid_Init
!> with that set). The program takes the slopes (Morph_LS_Velocity_Slopes), the tree of the front
!> (Morph_AABB_Build) and V at every node of the active blocks (Morph_LS_Velocity_Extend), and counts the nodes
!> whose nearest point the vertex rule moves to the other segment (Morph_LS_Nearest_Brute,
!> Morph_LS_Velocity_Vertex, as the unit test does). It writes front.txt (the vertices with their break flag, and
!> per segment its vertices, length, value, slope and the speed at t = 0 and t = 1 by Morph_LS_Velocity_At),
!> vls.txt (i, j and V at each node of the active blocks), active.txt (the grid and the active flag of each block)
!> and summary.txt. Writes into the current directory; stops with a message if MORPH refuses a call.
program velocity_extension
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_serial_t
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Grid_Init
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Front_Init, Morph_LS_Nearest_Brute
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Build
  use Morph_LS_Band,     only: Morph_LS_Band_Block
  use Morph_LS_Velocity, only: Morph_LS_Velocity_Slopes, Morph_LS_Velocity_Vertex, Morph_LS_Velocity_At, &
                               Morph_LS_Velocity_Extend
  implicit none

  real(R8),    parameter :: PI = 3.141592653589793_R8
  real(R8),    parameter :: H = 1.0_R8/32.0_R8, X0(2) = [ -0.734375_R8, -0.640625_R8 ]
  integer(I4), parameter :: NBN = 8, NBLK(2) = [ 6, 5 ], NB = 30
  integer(I4), parameter :: NBASE = 4, NDOME = 12, M = NBASE + NDOME
  real(R8),    parameter :: A = 0.40_R8, YB = -0.25_R8, THR = 7.0_R8*H

  type(morph_exchange_serial_t) :: ex
  type(morph_ls_front_t) :: f
  type(morph_ls_grid_t)  :: grid
  type(morph_aabb_t)     :: tree
  type(morph_status_t)   :: st
  real(R8)    :: x(2,M), val(M), g(M), qx, qy, t, px, py, d2, am, xm
  real(R8), allocatable :: vls(:,:,:)
  integer(I4) :: seg(2,M), k, b, i, j, i0, j0, s, s0, moved, u
  logical     :: brk(M), act(NB), exact

  ! the vertices: the base from the left corner (vertex 1) to the right one (vertex 5), then the dome
  do k = 1, NBASE
    x(:,k) = [ -A + 2.0_R8*A*real(k-1, R8)/real(NBASE, R8), YB ]
  enddo
  do k = 0, NDOME - 1
    am = PI*real(k, R8)/real(NDOME, R8)
    x(:,NBASE+1+k) = [ A*cos(am), YB + A*sin(am) ]
  enddo
  do k = 1, M
    seg(:,k) = [ k, mod(k, M) + 1 ]
  enddo
  do k = 1, NBASE
    xm = 0.5_R8*(x(1,k) + x(1,k+1))
    val(k) = 0.5_R8 + 0.25_R8*xm/A
  enddo
  do k = 1, NDOME
    am = PI*(real(k-1, R8) + 0.5_R8)/real(NDOME, R8)
    val(NBASE+k) = 1.1_R8 + 0.35_R8*cos(am)
  enddo
  brk = .false.
  brk(1) = .true.
  brk(NBASE+1) = .true.
  call Morph_LS_Front_Init ( x, seg, f, st, brk )
  call need ( st, 'the front' )
  call Morph_LS_Velocity_Slopes ( f, val, g, st )
  call need ( st, 'the slopes' )
  call Morph_AABB_Build ( tree, f, st )
  call need ( st, 'the tree' )

  ! the band: the blocks within THR of the front
  call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, x0=X0 )
  call need ( st, 'the grid of blocks' )
  do b = 1, NB
    call Morph_LS_Band_Block ( grid, f, tree, b, THR, act(b), exact )
  enddo
  call Morph_LS_Grid_Init ( grid, NBN, NBLK, H, [ (0, b = 1, NB) ], ex, st, active=act, x0=X0 )
  call need ( st, 'the band' )
  allocate( vls(NBN, NBN, size(grid%blk)) )
  call Morph_LS_Velocity_Extend ( grid, f, tree, val, g, vls, st )
  call need ( st, 'the extension' )

  open( newunit=u, file='vls.txt', status='replace', action='write' )
  moved = 0
  do k = 1, size(grid%blk)
    b  = grid%blk(k)
    i0 = mod(b-1, NBLK(1))*NBN
    j0 = ((b-1)/NBLK(1))*NBN
    do j = 1, NBN
      do i = 1, NBN
        qx = X0(1) + real(i0+i-1, R8)*H
        qy = X0(2) + real(j0+j-1, R8)*H
        call Morph_LS_Nearest_Brute ( f, qx, qy, s, t, px, py, d2 )
        s0 = s
        call Morph_LS_Velocity_Vertex ( f, qx, qy, s, t )
        if ( s /= s0 ) moved = moved + 1
        write(u,'(I0,1X,I0,1X,ES24.16)') i0+i, j0+j, vls(i,j,k)
      enddo
    enddo
  enddo
  close( u )

  open( newunit=u, file='front.txt', status='replace', action='write' )
  write(u,'(I0,1X,I0)') f%nv, f%ns
  do k = 1, f%nv
    write(u,'(2(ES24.16,1X),L1)') f%x(1,k), f%x(2,k), f%brk(k)
  enddo
  do k = 1, f%ns
    write(u,'(I0,1X,I0,5(1X,ES24.16))') f%seg(1,k), f%seg(2,k), f%slen(k), val(k), g(k), &
      Morph_LS_Velocity_At ( f, val, g, k, 0.0_R8 ), Morph_LS_Velocity_At ( f, val, g, k, 1.0_R8 )
  enddo
  close( u )

  open( newunit=u, file='active.txt', status='replace', action='write' )
  write(u,'(I0,1X,I0,1X,I0,3(1X,ES24.16))') NBN, NBLK(1), NBLK(2), X0(1), X0(2), H
  do b = 1, NB
    write(u,'(L1)') grid%active(b)
  enddo
  close( u )

  open( newunit=u, file='summary.txt', status='replace', action='write' )
  write(u,'(A,I0)') 'active_blocks ', size(grid%blk)
  write(u,'(A,I0)') 'nodes ', size(vls)
  write(u,'(A,I0)') 'moved_by_vertex_rule ', moved
  write(u,'(A,ES24.16)') 'V_min ', minval(vls)
  write(u,'(A,ES24.16)') 'V_max ', maxval(vls)
  close( u )

contains

  subroutine need ( st, what )
    type(morph_status_t), intent(in) :: st
    character(len=*),     intent(in) :: what
    if ( .not. st%ok() ) then
      write(*,'(A,A,A,A)') 'velocity-extension: ', what, ': ', trim(st%message)
      error stop 1
    endif
  end subroutine need

end program velocity_extension

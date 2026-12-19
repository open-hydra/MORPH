!> The quality minima of meshes the driver wrote: for every PLOT3D ASCII file named on the command line (3-D,
!> multi-block, as test/driver/multiblock/generate.py and the driver write them), one line per block,
!>
!>     <file> <block> <min signed volume> <min corner Jacobian> <status code>
!>
!> as Morph_Quality_Check returns them for the whole block (src/lib/quality/Morph_Quality.f90): the smallest signed
!> cell volume and the smallest corner Jacobian over its cells, and MORPH_OK, MORPH_ERR_JACOBIAN or MORPH_ERR_NEGVOL.
!> Used by quality-minima.py, which compiles it against a build of MORPH.
program quality_minima
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use Morph_API, only: morph_vec3_t, morph_status_t, Morph_Quality_Check
  implicit none
  character(len=4096) :: path
  integer(I4) :: narg, a, nb, b, i, j, k, u
  integer(I4), allocatable :: nn(:,:)
  type(morph_vec3_t), allocatable :: node(:,:,:)
  real(R8), allocatable :: comp(:,:,:,:)
  real(R8) :: min_vol, min_jac
  type(morph_status_t) :: status

  narg = command_argument_count()
  do a = 1, narg
    call get_command_argument(a, path)
    open(newunit=u, file=trim(path), status='old', action='read')
    read(u,*) nb
    if ( allocated(nn) ) deallocate(nn)
    allocate(nn(3,nb))
    do b = 1, nb
      read(u,*) nn(:,b)
    enddo
    do b = 1, nb
      ! x, then y, then z of every node, i fastest, then j, then k
      allocate(comp(0:nn(1,b)-1, 0:nn(2,b)-1, 0:nn(3,b)-1, 3))
      allocate(node(0:nn(1,b)-1, 0:nn(2,b)-1, 0:nn(3,b)-1))
      read(u,*) comp
      do k = 0, nn(3,b)-1
      do j = 0, nn(2,b)-1
      do i = 0, nn(1,b)-1
        node(i,j,k)%c = comp(i,j,k,:)
      enddo; enddo; enddo
      call Morph_Quality_Check ( node, nn(:,b)-1, min_vol, min_jac, status )
      write(*,'(A,1X,I0,2(1X,ES24.16E3),1X,I0)') trim(path), b, min_vol, min_jac, status%code
      deallocate(comp, node)
    enddo
    close(u)
  enddo
end program quality_minima

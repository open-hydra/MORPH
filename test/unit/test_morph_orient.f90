!>@brief A block's orientation and the volume of its cells.
!>
!> It pins:
!>   * leg A, the cell a failure reports: two cells of a 4x3x2 block turned over (one corner node of each moved
!>     through the cell), (4,1,1) and (1,1,2), which an order with i varying slowest would rank the other way;
!>     Morph_Init returns MORPH_ERR_NEGVOL at the first of them in k, j, i order, (4,1,1), at any number of threads;
program test_morph_orient
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use Morph_API

  implicit none

  real(R8), parameter :: PI = 3.14159265358979323846_R8
  integer(I4) :: nfail

  nfail = 0
  write(*,'(A)') '== Morph block orientation and cell volume test =='
  call leg_a ()

  write(*,*)
  if ( nfail == 0 ) then
    write(*,'(A)') 'ALL ORIENTATION CHECKS PASSED'
  else
    write(*,'(I0,A)') nfail, ' ORIENTATION CHECK(S) FAILED'
    error stop 1
  endif

contains

  subroutine check ( ok, what )
    logical,          intent(in) :: ok
    character(len=*), intent(in) :: what
    if ( ok ) then
      write(*,'(A,A)') '   PASS ', what
    else
      write(*,'(A,A)') '   FAIL ', what
      nfail = nfail + 1
    endif
  end subroutine check


  !> Leg A: two cells turned over; the status reports the first one in k, j, i order, whatever the thread count
  subroutine leg_a ()
    integer(I4), parameter :: NI = 4, NJ = 3, NK = 2
    real(R8),    parameter :: H = 0.1_R8
    type(morph_vec3_t), allocatable :: node(:,:,:)
    type(morph_geom_t)   :: geom
    type(morph_status_t) :: st
    integer(I4) :: i, j, k

    allocate ( node(0:NI,0:NJ,0:NK) )
    do k = 0, NK ; do j = 0, NJ ; do i = 0, NI
      node(i,j,k)%c = [ 0.3_R8 + H*real(i,R8), H*real(j,R8), H*real(k,R8) ]
    enddo ; enddo ; enddo
    ! Node (0,0,2) is a corner of cell (1,1,2) alone, node (4,0,0) of cell (4,1,1) alone: each moved by 5h in z, through
    ! the opposite face, turns its cell over (V = h^3 (1 - 5/4) < 0 and det A = -h^3/4 < 0). In k, j, i order (4,1,1)
    ! comes first; in an order with i varying slowest (1,1,2) would
    node(0,0,NK)%c(3) = node(0,0,NK)%c(3) - 5.0_R8*H
    node(NI,0,0)%c(3) = node(NI,0,0)%c(3) + 5.0_R8*H
    call Morph_Init ( node, [NI,NJ,NK], geom, st )
    write(*,'(A,I0,A,3(I0,1X))') '   leg A: status ', st%code, ' at cell ', st%i, st%j, st%k
    call check ( st%code == MORPH_ERR_NEGVOL .and. st%i == NI .and. st%j == 1 .and. st%k == 1, &
                 'leg A: two cells turned over, the first in k, j, i order reported, (4,1,1)' )
  end subroutine leg_a

end program test_morph_orient

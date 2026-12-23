!>@brief A block's orientation and the volume of its cells.
!>
!> It pins:
!>   * leg A, the cell a failure reports: two cells of a 4x3x2 block turned over (one corner node of each moved
!>     through the cell), (4,1,1) and (1,1,2), which an order with i varying slowest would rank the other way;
!>     Morph_Init returns MORPH_ERR_NEGVOL at the first of them in k, j, i order, (4,1,1), at any number of threads;
!>   * leg B, a left-handed block: a warped 4x3x2 block mirrored in x is accepted and, moved for five steps by the
!>     mirror image of a prescribed law, holds the same volumes, swept volumes and outflow ratio as the original
!>     block, bit for bit; moved with the boundary taper, which keeps the four nodes of faces of moving cells, it holds
!>     the mirror's swept volume on those faces too, by value (a residue of round-off, or a zero whose sign is the
!>     block's); Morph_GCL_Volume_Gap, given each block's sign, finds no gap between either block's cells and the
!>     right-handed block's volumes;
!>   * leg C, the sign of a block is kept: a one-cell block that the law turns over in one step is refused, from
!>     right- to left-handed and from left- to right-handed; and the cell rule refuses a cell whose volume alone has
!>     the block's other sign, names the second cell of a block whose first cell is the inverted one (the block's sign
!>     is its first cell's), and refuses as not finite, before the rule, a NaN node position at Morph_Init and at
!>     Morph_Update and a cell whose volume overflows;
!>   * leg D, the normals take the block's sign: a valid first cell so distorted that a test of its own face
!>     centroids would turn two directions' normals inward, and a first cell with a face of zero area, each with its
!>     mirror image, are accepted, their normals close the cell and give its volume, and each mirror image holds the
!>     mirrored geometry;
!> Every volume, swept volume, area, normal, residual, ratio and error a leg compares is first tested finite by its
!> bits (function finite), in a check of its own: any comparison with a NaN is false, so a NaN would pass a test that
!> fails when a value exceeds its tolerance, and a max taken over the values may drop it (gfortran's does with MORPH's
!> release flags).
program test_morph_orient
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use Morph_API

  implicit none

  real(R8), parameter :: PI = 3.14159265358979323846_R8
  integer(I4) :: nfail

  nfail = 0
  write(*,'(A)') '== Morph block orientation and cell volume test =='
  call leg_a ()
  call leg_b ()
  call leg_b_taper ()
  call leg_c ()
  call leg_c_rule ()
  call leg_d ()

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


  !> Leg B: a warped block and its mirror image in x, moved by mirrored laws, hold the same geometry, bit for bit
  subroutine leg_b ()
    integer(I4), parameter :: NI = 4, NJ = 3, NK = 2, NSTEP = 5
    real(R8),    parameter :: DT = 0.1_R8
    type(morph_vec3_t), allocatable :: na(:,:,:), na_old(:,:,:), nb(:,:,:), nb_old(:,:,:)
    type(morph_geom_t)   :: ga, gb
    type(morph_status_t) :: sa, sb
    type(morph_motion_prescribed_t) :: la, lb
    integer(I4) :: i, j, k, s, si, sj, sk, dim(3)
    real(R8)    :: x, y, z, t, ra, rb, r_abs, r_rel, worst, gap_a, gap_b, gmax
    logical     :: same, fin_geo, fin_num, fin_gap

    dim = [NI, NJ, NK]
    allocate ( na(0:NI,0:NJ,0:NK), na_old(0:NI,0:NJ,0:NK), nb(0:NI,0:NJ,0:NK), nb_old(0:NI,0:NJ,0:NK) )
    do k = 0, NK ; do j = 0, NJ ; do i = 0, NI
      x = 0.3_R8 + 0.05_R8*real(i,R8) ; y = 0.1_R8*real(j,R8) ; z = 0.1_R8*real(k,R8)
      na(i,j,k)%c = [ x + 0.01_R8*sin(7.0_R8*y + 3.0_R8*z), y + 0.01_R8*sin(5.0_R8*x + 2.0_R8*z), &
                      z + 0.01_R8*sin(4.0_R8*x + 6.0_R8*y) ]
      nb(i,j,k)%c = [ -na(i,j,k)%c(1), na(i,j,k)%c(2), na(i,j,k)%c(3) ]
    enddo ; enddo ; enddo
    ! The mirror image of the law: no displacement in x (amp(1) = 0, so x stays x exactly in both blocks) and the x
    ! wave numbers negated, so that every argument of a sine is the same number in the two blocks
    la%amp   = [ 0.0_R8, 2.0e-3_R8, 1.0e-3_R8 ]
    la%kx    = [ 5.0_R8, 3.0_R8, 2.0_R8 ]
    la%ky    = [ 1.0_R8, 2.0_R8, 1.0_R8 ]
    la%kz    = [ 1.0_R8, 1.0_R8, 3.0_R8 ]
    la%omega = 1.3_R8
    lb       = la
    lb%kx    = -la%kx

    call Morph_Init ( na, dim, ga, sa )
    call Morph_Init ( nb, dim, gb, sb )
    call check ( sa%ok(), 'leg B: the right-handed block accepted' )
    call check ( sb%ok(), 'leg B: its mirror image, a left-handed block, accepted' )
    if ( .not. ( sa%ok() .and. sb%ok() ) ) return
    ! Morph_GCL_Volume_Gap with each block's sign, against the right-handed block's stored volumes
    gmax    = 0.0_R8
    fin_gap = .true.
    do k = 1, NK ; do j = 1, NJ ; do i = 1, NI
      gap_a = Morph_GCL_Volume_Gap ( cell_x( na, i, j, k ), ga%vol(i,j,k), ga%orient )
      gap_b = Morph_GCL_Volume_Gap ( cell_x( nb, i, j, k ), ga%vol(i,j,k), gb%orient )
      fin_gap = fin_gap .and. finite( gap_a ) .and. finite( gap_b )
      gmax = max( gmax, gap_a, gap_b )
    enddo ; enddo ; enddo
    write(*,'(A,ES10.3)') '   leg B: largest volume gap of either block against the right-handed volumes ', gmax
    call check ( fin_gap, 'leg B: the volume gaps finite' )
    call check ( gmax <= 1.0e-13_R8, 'leg B: Morph_GCL_Volume_Gap, given the block''s sign, at round-off on both blocks' )
    same    = .true.
    fin_geo = .true.
    fin_num = .true.
    worst   = 0.0_R8
    t       = 0.0_R8
    do s = 1, NSTEP
      call Morph_Update ( na, na_old, dim, t, DT, la, ga, sa )
      call Morph_Update ( nb, nb_old, dim, t, DT, lb, gb, sb )
      if ( .not. ( sa%ok() .and. sb%ok() ) ) exit
      fin_geo = fin_geo .and. all( finite( ga%vol(1:NI,1:NJ,1:NK) ) ) .and. all( finite( gb%vol(1:NI,1:NJ,1:NK) ) )
      fin_geo = fin_geo .and. all( finite( ga%dV_swept ) ) .and. all( finite( gb%dV_swept ) )
      same = same .and. all( transfer( ga%vol(1:NI,1:NJ,1:NK), 0_I8, NI*NJ*NK ) == &
                             transfer( gb%vol(1:NI,1:NJ,1:NK), 0_I8, NI*NJ*NK ) )
      same = same .and. all( transfer( ga%dV_swept, 0_I8, size(ga%dV_swept) ) == &
                             transfer( gb%dV_swept, 0_I8, size(gb%dV_swept) ) )
      call Morph_Swept_Outflow_Ratio ( ga, dim, ra, si, sj, sk )
      call Morph_Swept_Outflow_Ratio ( gb, dim, rb, si, sj, sk )
      fin_num = fin_num .and. finite( ra ) .and. finite( rb )
      same = same .and. transfer( ra, 0_I8 ) == transfer( rb, 0_I8 )
      call Morph_GCL_Residual ( gb, dim, r_abs, r_rel )
      fin_num = fin_num .and. finite( r_rel )
      worst = max( worst, r_rel )
      t = t + DT
    enddo
    call check ( sa%ok() .and. sb%ok(), 'leg B: five steps of both blocks accepted' )
    call check ( same, 'leg B: the mirror image holds the same volumes, swept volumes and outflow ratio, bit for bit' )
    call check ( worst <= 1.0e-13_R8, 'leg B: the GCL residual of the left-handed block at round-off' )
    call check ( fin_geo, 'leg B: every volume and swept volume of both blocks finite' )
    call check ( fin_num, 'leg B: the outflow ratios and the GCL residuals finite' )
  end subroutine leg_b


  !> Leg B with faces of moving cells that keep their nodes: the same two blocks, moved for two steps by the same
  !> mirrored laws with the boundary taper, which keeps the nodes of the blocks' boundary faces (exactly on the low
  !> faces, to the last bit on the high ones) while every cell moves. Such a face sweeps no volume in exact arithmetic;
  !> its computed swept volume is a residue of round-off (the swept quadrilaterals of its four edges are degenerate) or
  !> an exact zero, depending on the compiler's code. The mirror image holds the same value: the same bits for a
  !> residue, and for a zero the block's sign times it, a zero of the other sign, so such a face is compared by value.
  !> Every other face holds the mirror's bits. The size check on such a face, |dV_swept| <= 1e-13 of the cell volume,
  !> borrows the round-off budget of test_morph_gcl's discrete-GCL check (its TOL_REL): it is not a bound derived for
  !> this quantity, and the largest value it bounds is printed beside the number of such faces, counted once per step.
  !> A cell none of whose eight nodes moves stores +0 on its six faces in both blocks (the library's early-out, before
  !> the block's sign); this block has none, as the check that every face belongs to a cell that moves asserts, so
  !> the faces counted are those of moving cells only.
  subroutine leg_b_taper ()
    integer(I4), parameter :: NI = 4, NJ = 3, NK = 2, NSTEP = 2
    real(R8),    parameter :: DT = 0.1_R8
    type(morph_vec3_t), allocatable :: na(:,:,:), na_old(:,:,:), nb(:,:,:), nb_old(:,:,:)
    type(morph_geom_t)   :: ga, gb
    type(morph_status_t) :: sa, sb
    type(morph_motion_prescribed_t) :: la, lb
    integer(I4) :: i, j, k, f, s, nstill, nzero, nbits, dim(3)
    real(R8)    :: x, y, z, t, r_abs, r_rel, worst, q, qmax
    logical     :: fin, both, same, value, small, still_a, still_b

    dim = [NI, NJ, NK]
    allocate ( na(0:NI,0:NJ,0:NK), na_old(0:NI,0:NJ,0:NK), nb(0:NI,0:NJ,0:NK), nb_old(0:NI,0:NJ,0:NK) )
    do k = 0, NK ; do j = 0, NJ ; do i = 0, NI
      x = 0.3_R8 + 0.05_R8*real(i,R8) ; y = 0.1_R8*real(j,R8) ; z = 0.1_R8*real(k,R8)
      na(i,j,k)%c = [ x + 0.01_R8*sin(7.0_R8*y + 3.0_R8*z), y + 0.01_R8*sin(5.0_R8*x + 2.0_R8*z), &
                      z + 0.01_R8*sin(4.0_R8*x + 6.0_R8*y) ]
      nb(i,j,k)%c = [ -na(i,j,k)%c(1), na(i,j,k)%c(2), na(i,j,k)%c(3) ]
    enddo ; enddo ; enddo
    la%amp   = [ 0.0_R8, 2.0e-3_R8, 1.0e-3_R8 ]
    la%kx    = [ 5.0_R8, 3.0_R8, 2.0_R8 ]
    la%ky    = [ 1.0_R8, 2.0_R8, 1.0_R8 ]
    la%kz    = [ 1.0_R8, 1.0_R8, 3.0_R8 ]
    la%omega = 1.3_R8
    la%taper_to_boundary = .true.
    lb       = la
    lb%kx    = -la%kx

    call Morph_Init ( na, dim, ga, sa )
    call Morph_Init ( nb, dim, gb, sb )
    call check ( sa%ok() .and. sb%ok(), 'leg B, taper: both blocks accepted' )
    if ( .not. ( sa%ok() .and. sb%ok() ) ) return
    fin   = .true.
    both  = .true.
    same  = .true.
    value = .true.
    small = .true.
    nstill = 0
    nzero  = 0
    nbits  = 0
    qmax  = 0.0_R8
    worst = 0.0_R8
    t     = 0.0_R8
    do s = 1, NSTEP
      call Morph_Update ( na, na_old, dim, t, DT, la, ga, sa )
      call Morph_Update ( nb, nb_old, dim, t, DT, lb, gb, sb )
      if ( .not. ( sa%ok() .and. sb%ok() ) ) exit
      fin = fin .and. all( finite( ga%vol(1:NI,1:NJ,1:NK) ) ) .and. all( finite( gb%vol(1:NI,1:NJ,1:NK) ) )
      fin = fin .and. all( finite( ga%dV_swept ) ) .and. all( finite( gb%dV_swept ) )
      do k = 1, NK ; do j = 1, NJ ; do i = 1, NI
        do f = 1, 6
          still_a = face_still( na, na_old, i, j, k, f )
          still_b = face_still( nb, nb_old, i, j, k, f )
          both = both .and. ( still_a .eqv. still_b ) .and. cell_moved( na, na_old, i, j, k )
          if ( still_a ) then
            nstill = nstill + 1
            q = abs( ga%dV_swept(f,i,j,k) ) / ga%vol(i,j,k)
            fin = fin .and. finite( q )
            qmax = max( qmax, q )
            small = small .and. q <= 1.0e-13_R8
            value = value .and. ga%dV_swept(f,i,j,k) == gb%dV_swept(f,i,j,k)
            if ( ga%dV_swept(f,i,j,k) == 0.0_R8 ) nzero = nzero + 1
            if ( transfer( ga%dV_swept(f,i,j,k), 0_I8 ) /= transfer( gb%dV_swept(f,i,j,k), 0_I8 ) ) nbits = nbits + 1
          else
            same = same .and. transfer( ga%dV_swept(f,i,j,k), 0_I8 ) == transfer( gb%dV_swept(f,i,j,k), 0_I8 )
          endif
        enddo
      enddo ; enddo ; enddo
      call Morph_GCL_Residual ( gb, dim, r_abs, r_rel )
      fin = fin .and. finite( r_rel )
      worst = max( worst, r_rel )
      t = t + DT
    enddo
    write(*,'(A,I0,A,I0,A,I0,A,ES10.3)') '   leg B, taper: face-steps of moving cells that kept their four nodes ', &
      nstill, ', of them ', nzero, ' an exact zero, ', nbits, ' not the mirror''s bits; largest |dV_swept| / vol ', qmax
    call check ( sa%ok() .and. sb%ok(), 'leg B, taper: two steps of both blocks accepted' )
    call check ( fin, 'leg B, taper: every volume, swept volume and residual finite' )
    call check ( nstill > 0 .and. both, &
                 'leg B, taper: faces keep their four nodes, the same in both blocks, each in a cell that moves' )
    call check ( small, 'leg B, taper: the swept volume of such a face at round-off (within 1e-13 of the cell volume)' )
    call check ( value, 'leg B, taper: such a face holds the mirror''s swept volume, by value' )
    call check ( same, 'leg B, taper: every other face holds the mirror''s swept volume, bit for bit' )
    call check ( worst <= 1.0e-13_R8, 'leg B, taper: the GCL residual of the left-handed block at round-off' )
  end subroutine leg_b_taper


  !> Whether the four nodes of face f (MORPH's order: 1 i-low, 2 i-high, 3 j-low, 4 j-high, 5 k-low, 6 k-high) of cell
  !> (i, j, k) keep their bits from node_old to node
  logical function face_still ( node, node_old, i, j, k, f )
    type(morph_vec3_t), intent(in) :: node(0:,0:,0:), node_old(0:,0:,0:)
    integer(I4),        intent(in) :: i, j, k, f
    integer(I4) :: i0, i1, j0, j1, k0, k1, a, b, c
    i0 = i-1 ; i1 = i ; j0 = j-1 ; j1 = j ; k0 = k-1 ; k1 = k
    select case ( f )
    case ( 1 ) ; i1 = i0
    case ( 2 ) ; i0 = i1
    case ( 3 ) ; j1 = j0
    case ( 4 ) ; j0 = j1
    case ( 5 ) ; k1 = k0
    case default ; k0 = k1
    end select
    face_still = .true.
    do c = k0, k1 ; do b = j0, j1 ; do a = i0, i1
      face_still = face_still .and. all( transfer( node(a,b,c)%c, 0_I8, 3 ) == transfer( node_old(a,b,c)%c, 0_I8, 3 ) )
    enddo ; enddo ; enddo
  end function face_still


  !> Whether any of the eight nodes of cell (i, j, k) changed its bits from node_old to node
  logical function cell_moved ( node, node_old, i, j, k )
    type(morph_vec3_t), intent(in) :: node(0:,0:,0:), node_old(0:,0:,0:)
    integer(I4),        intent(in) :: i, j, k
    integer(I4) :: a, b, c
    cell_moved = .false.
    do c = k-1, k ; do b = j-1, j ; do a = i-1, i
      cell_moved = cell_moved .or. any( transfer( node(a,b,c)%c, 0_I8, 3 ) /= transfer( node_old(a,b,c)%c, 0_I8, 3 ) )
    enddo ; enddo ; enddo
  end function cell_moved


  !> The eight nodes of cell (i, j, k) in MORPH's local order: 1 (i-1,j-1,k-1), 2 (i-1,j-1,k), 3 (i-1,j,k-1),
  !> 4 (i-1,j,k), 5 (i,j-1,k-1), 6 (i,j-1,k), 7 (i,j,k-1), 8 (i,j,k)
  function cell_x ( node, i, j, k ) result ( x )
    type(morph_vec3_t), intent(in) :: node(0:,0:,0:)
    integer(I4),        intent(in) :: i, j, k
    real(R8)                       :: x(3,8)
    x(:,1) = node(i-1,j-1,k-1)%c ; x(:,2) = node(i-1,j-1,k)%c ; x(:,3) = node(i-1,j,k-1)%c ; x(:,4) = node(i-1,j,k)%c
    x(:,5) = node(i,j-1,k-1)%c   ; x(:,6) = node(i,j-1,k)%c   ; x(:,7) = node(i,j,k-1)%c   ; x(:,8) = node(i,j,k)%c
  end function cell_x


  !> .true. for a finite number, read from its bits: an exponent field of all ones is an infinity or a NaN. No
  !> rewriting of a floating-point comparison by the compiler can change this answer.
  elemental logical function finite ( x )
    real(R8), intent(in) :: x
    finite = iand( shiftr( transfer( x, 0_I8 ), 52 ), 2047_I8 ) /= 2047_I8
  end function finite


  !> Leg C: a block keeps the sign Morph_Init gave it. A one-cell block (right-handed, then its mirror image) that the
  !> law turns over in one step, x + h sin(s (pi/h) x + s pi/2) swapping its nodes at x = 0 and x = s h, is refused.
  subroutine leg_c ()
    real(R8), parameter :: H = 0.1_R8
    type(morph_vec3_t)   :: node(0:1,0:1,0:1), node_old(0:1,0:1,0:1)
    type(morph_geom_t)   :: geom(2)
    type(morph_status_t) :: st
    type(morph_motion_prescribed_t) :: law(2)
    integer(I4) :: i, j, k, c
    real(R8)    :: s
    character(len=12) :: what

    do c = 1, 2
      s    = merge( 1.0_R8, -1.0_R8, c == 1 )
      what = merge( 'right-handed', 'left-handed ', c == 1 )
      do k = 0, 1 ; do j = 0, 1 ; do i = 0, 1
        node(i,j,k)%c = [ s*H*real(i,R8), H*real(j,R8), H*real(k,R8) ]
      enddo ; enddo ; enddo
      call Morph_Init ( node, [1,1,1], geom(c), st )
      call check ( st%ok(), 'leg C: a one-cell '//trim(what)//' block accepted' )
      if ( .not. st%ok() ) cycle
      law(c)%amp   = [ H, 0.0_R8, 0.0_R8 ]
      law(c)%kx    = [ s*PI/H, 0.0_R8, 0.0_R8 ]
      law(c)%ky    = 0.0_R8
      law(c)%kz    = 0.0_R8
      law(c)%omega = 0.0_R8
      law(c)%phase = [ s*PI/2.0_R8, 0.0_R8, 0.0_R8 ]
      call Morph_Update ( node, node_old, [1,1,1], 0.0_R8, 1.0_R8, law(c), geom(c), st )
      write(*,'(A,A,A,I0)') '   leg C: the ', trim(what), ' cell turned over in one step: status ', st%code
      call check ( st%code == MORPH_ERR_NEGVOL, 'leg C: the '//trim(what)//' cell turned over in one step refused' )
    enddo
  end subroutine leg_c


  !> Leg C, the cell rule, on blocks the law does not move. A cell whose volume alone has the block's other sign is
  !> refused: a 2x1x1 block whose second cell has V = -0.2781 and det A = +0.0608 (the inverted cell of FUSS's
  !> cell-volume check) and whose first cell is made of the second's i-low face and that face moved by (-1, 0, 0)
  !> (V = det A = +0.6039), so the block's sign is +1 and only the volume half of the rule can refuse the second cell.
  !> The block's sign is its first cell's, so a 2x1x1 block whose first cell is the inverted one (node planes at
  !> x = 0.2, 0.1, 0.2) takes the sign -1 and the report names its second, valid cell. A cell whose volume or
  !> determinant is not finite is refused before the rule, with a message of its own: a NaN coordinate in a node of the
  !> second cell of a 2x1x1 block at Morph_Init (its first cell finite, so the block's sign is +1), reported at
  !> (2,1,1); a cube of edge 1e103, whose volume, 1e309, overflows; a law of NaN amplitude at Morph_Update. The
  !> geometry of a refused block is not read.
  subroutine leg_c_rule ()
    character(len=*), parameter :: NONFINITE = 'cell volume or determinant not finite'
    real(R8), parameter :: H = 0.1_R8
    real(R8), parameter :: XV(3,8) = reshape( [ &
      0.754373_R8,  0.29754_R8,   0.37438_R8,    -0.767401_R8, -0.746476_R8,  1.405035_R8, &
      0.295925_R8,  1.736358_R8, -0.344624_R8,    0.797913_R8,  0.675172_R8,  0.594738_R8, &
      0.344012_R8,  0.293516_R8, -0.571998_R8,    0.262633_R8,  0.047749_R8,  1.744357_R8, &
      0.206212_R8,  1.46736_R8,   0.169779_R8,    0.79221_R8,   1.491336_R8,  1.641459_R8 ], [3,8] )
    type(morph_vec3_t)   :: n2(0:2,0:1,0:1), node(0:1,0:1,0:1), node_old(0:1,0:1,0:1)
    type(morph_geom_t)   :: g2, g1
    type(morph_status_t) :: st
    type(morph_motion_prescribed_t) :: law
    integer(I4) :: i, j, k
    real(R8)    :: nan

    nan = transfer( 9221120237041090560_I8, 1.0_R8 )
    ! The cell whose volume alone has the other sign (local nodes 1-4 on its i-low face, 5-8 on its i-high one), and
    ! the cell made of its i-low face and that face moved by (-1, 0, 0)
    do k = 0, 1 ; do j = 0, 1
      n2(1,j,k)%c = XV(:,1+2*j+k)
      n2(2,j,k)%c = XV(:,5+2*j+k)
      n2(0,j,k)%c = n2(1,j,k)%c - [ 1.0_R8, 0.0_R8, 0.0_R8 ]
    enddo ; enddo
    call Morph_Init ( n2, [2,1,1], g2, st )
    write(*,'(A,I0,A,3(I0,1X))') '   leg C, rule: a cell with V < 0 < det A in a right-handed block: status ', &
                                 st%code, ' at cell ', st%i, st%j, st%k
    if ( st%ok() ) write(*,'(A,ES11.4)') '   leg C, rule: accepted, the volume stored for cell (2,1,1) ', g2%vol(2,1,1)
    call check ( st%code == MORPH_ERR_NEGVOL .and. st%i == 2 .and. st%j == 1 .and. st%k == 1, &
                 'leg C, rule: a cell whose volume alone has the other sign refused, (2,1,1)' )
    ! A first cell that is the inverted one: x runs 0.2 -> 0.1 in cell 1 and 0.1 -> 0.2 in cell 2
    do k = 0, 1 ; do j = 0, 1 ; do i = 0, 2
      n2(i,j,k)%c = [ merge( H, 2.0_R8*H, i == 1 ), H*real(j,R8), H*real(k,R8) ]
    enddo ; enddo ; enddo
    call Morph_Init ( n2, [2,1,1], g2, st )
    write(*,'(A,I0,A,3(I0,1X))') '   leg C, rule: a block whose first cell is the inverted one: status ', st%code, &
                                 ' at cell ', st%i, st%j, st%k
    call check ( st%code == MORPH_ERR_NEGVOL .and. st%i == 2 .and. st%j == 1 .and. st%k == 1, &
                 'leg C, rule: a block whose first cell is inverted refused, its second cell named, (2,1,1)' )
    ! A NaN coordinate in node (2,1,1), a node of the second cell only: the first cell is finite, the block's sign +1
    do k = 0, 1 ; do j = 0, 1 ; do i = 0, 2
      n2(i,j,k)%c = [ H*real(i,R8), H*real(j,R8), H*real(k,R8) ]
    enddo ; enddo ; enddo
    n2(2,1,1)%c(3) = nan
    call Morph_Init ( n2, [2,1,1], g2, st )
    write(*,'(A,I0,A,3(I0,1X),A,A)') '   leg C, rule: a NaN coordinate in a node of cell (2,1,1) only: status ', &
                                     st%code, ' at cell ', st%i, st%j, st%k, ', ', trim(st%message)
    call check ( st%code == MORPH_ERR_NEGVOL .and. st%i == 2 .and. st%j == 1 .and. st%k == 1 .and. &
                 trim(st%message) == NONFINITE, &
                 'leg C, rule: a NaN node position refused at Morph_Init, at (2,1,1), as not finite' )
    ! A cube of edge 1e103: its volume, 1e309, overflows
    do k = 0, 1 ; do j = 0, 1 ; do i = 0, 1
      node(i,j,k)%c = [ 1.0e103_R8*real(i,R8), 1.0e103_R8*real(j,R8), 1.0e103_R8*real(k,R8) ]
    enddo ; enddo ; enddo
    call Morph_Init ( node, [1,1,1], g1, st )
    write(*,'(A,I0,A,A)') '   leg C, rule: a cube of edge 1e103: status ', st%code, ', ', trim(st%message)
    if ( st%ok() ) write(*,'(A,ES11.4)') '   leg C, rule: accepted, the volume stored ', g1%vol(1,1,1)
    call check ( st%code == MORPH_ERR_NEGVOL .and. trim(st%message) == NONFINITE, &
                 'leg C, rule: a cell whose volume overflows refused at Morph_Init, as not finite' )
    ! A law of NaN amplitude at Morph_Update, on a finite one-cell block
    do k = 0, 1 ; do j = 0, 1 ; do i = 0, 1
      node(i,j,k)%c = [ H*real(i,R8), H*real(j,R8), H*real(k,R8) ]
    enddo ; enddo ; enddo
    call Morph_Init ( node, [1,1,1], g1, st )
    call check ( st%ok(), 'leg C, rule: the one-cell block accepted' )
    law%amp   = [ nan, nan, nan ]
    law%kx    = [ 1.0_R8, 1.0_R8, 1.0_R8 ]
    law%ky    = [ 1.0_R8, 1.0_R8, 1.0_R8 ]
    law%kz    = [ 1.0_R8, 1.0_R8, 1.0_R8 ]
    law%omega = 1.0_R8
    call Morph_Update ( node, node_old, [1,1,1], 0.0_R8, 0.1_R8, law, g1, st )
    write(*,'(A,I0,A,A)') '   leg C, rule: a law of NaN amplitude at Morph_Update: status ', st%code, ', ', &
                          trim(st%message)
    call check ( .not. st%ok() .and. trim(st%message) == NONFINITE, &
                 'leg C, rule: a law of NaN amplitude refused at Morph_Update, as not finite' )
  end subroutine leg_c_rule


  !> Leg D: the face normals take the block's sign, whatever the shape of the first cell. Two first cells, each a
  !> one-cell block, and their mirror images in z: a skewed cell, valid but so distorted that a test of its face
  !> centroids (the high face's centroid against the low face's, along the face's area vector) would give its i and j
  !> normals the sign opposite to its volume's; and a triangle, its i = 1 face collapsed to an edge (zero area: that
  !> test returns the sign of a zero, which a mirror image does not reverse). Every block is accepted. With s = +1 on a
  !> cell's three high faces and -1 on its three low ones, the exact geometry has sum_f s n A = 0 and
  !> (1/3) sum_f s c_f . n A = V, c_f the mean of the face's four nodes: the stored normals satisfy both to round-off
  !> (a-priori bounds of the rounding on these cells: 2.7e-15 of sum A and 2.0e-13 of V), where each other sign rule
  !> tried misses one of them by 0.57 or more. A mirror image holds the same volume and areas bit for bit and the
  !> mirrored normals, compared by value (a zero component can come out as -0 in one block and +0 in the other).
  subroutine leg_d ()
    character(len=25), parameter :: what(4) = [ character(len=25) :: 'skewed cell', 'skewed cell mirrored in z', &
                                                'triangle', 'triangle mirrored in z' ]
    type(morph_vec3_t)   :: node(0:1,0:1,0:1,4)
    type(morph_geom_t)   :: geom(4)
    type(morph_status_t) :: st
    logical     :: ok(4), same, fin
    integer(I4) :: b, i, j, k, d, h
    real(R8)    :: clo, vn

    node(0,0,0,1)%c = [  0.0132_R8, -0.658_R8,   0.0627_R8 ]
    node(0,0,1,1)%c = [ -0.4074_R8,  0.6781_R8,  0.9249_R8 ]
    node(0,1,0,1)%c = [ -0.7901_R8,  0.7076_R8, -0.798_R8  ]
    node(0,1,1,1)%c = [ -0.4131_R8,  1.6724_R8,  0.4134_R8 ]
    node(1,0,0,1)%c = [ -0.7657_R8, -0.294_R8,   0.0623_R8 ]
    node(1,0,1,1)%c = [ -1.2159_R8,  0.2746_R8,  1.7242_R8 ]
    node(1,1,0,1)%c = [ -0.4029_R8,  0.7925_R8,  0.7098_R8 ]
    node(1,1,1,1)%c = [ -0.6223_R8,  0.2499_R8,  0.2295_R8 ]
    node(0,0,0,3)%c = [ 2.0_R8, 1.0_R8, 0.5_R8 ] ; node(0,0,1,3)%c = [ 2.0_R8, 1.0_R8, 0.6_R8 ]
    node(0,1,0,3)%c = [ 2.0_R8, 2.0_R8, 0.5_R8 ] ; node(0,1,1,3)%c = [ 2.0_R8, 2.0_R8, 0.6_R8 ]
    node(1,0,0,3)%c = [ 3.0_R8, 1.5_R8, 0.5_R8 ] ; node(1,0,1,3)%c = [ 3.0_R8, 1.5_R8, 0.6_R8 ]
    node(1,1,0,3)%c = [ 3.0_R8, 1.5_R8, 0.5_R8 ] ; node(1,1,1,3)%c = [ 3.0_R8, 1.5_R8, 0.6_R8 ]
    do k = 0, 1 ; do j = 0, 1 ; do i = 0, 1
      node(i,j,k,2)%c = [ node(i,j,k,1)%c(1), node(i,j,k,1)%c(2), -node(i,j,k,1)%c(3) ]
      node(i,j,k,4)%c = [ node(i,j,k,3)%c(1), node(i,j,k,3)%c(2), -node(i,j,k,3)%c(3) ]
    enddo ; enddo ; enddo

    do b = 1, 4
      call Morph_Init ( node(:,:,:,b), [1,1,1], geom(b), st )
      ok(b) = st%ok()
      write(*,'(A,A,A,I0)') '   leg D: ', trim(what(b)), ': status ', st%code
      call check ( ok(b), 'leg D: '//trim(what(b))//', accepted' )
    enddo
    do b = 1, 4
      if ( .not. ok(b) ) cycle
      fin = one_cell_finite( geom(b) )
      call face_identities ( node(:,:,:,b), geom(b), clo, vn )
      fin = fin .and. finite( clo ) .and. finite( vn )
      write(*,'(A,A,A,ES10.3,A,ES10.3)') '   leg D: ', trim(what(b)), ': closure / sum A ', clo, &
                                         ', |V_n - vol| / vol ', abs( vn - geom(b)%vol(1,1,1) ) / geom(b)%vol(1,1,1)
      call check ( clo <= 1.0e-12_R8, 'leg D: '//trim(what(b))//', its normals close the cell' )
      call check ( abs( vn - geom(b)%vol(1,1,1) ) <= 1.0e-12_R8 * geom(b)%vol(1,1,1), &
                   'leg D: '//trim(what(b))//', its normals give its volume by the divergence theorem' )
      call check ( fin, 'leg D: '//trim(what(b))//', its volume, areas, normals and both identities finite' )
    enddo
    do b = 1, 3, 2
      if ( .not. ( ok(b) .and. ok(b+1) ) ) cycle
      same = transfer( geom(b)%vol(1,1,1), 0_I8 ) == transfer( geom(b+1)%vol(1,1,1), 0_I8 )
      do d = 1, 3
        do h = 0, 1
          call mirrored_face ( geom(b), geom(b+1), d, h, same )
        enddo
      enddo
      call check ( same, 'leg D: '//trim(what(b+1))//', the same volume and areas bit for bit, and the mirrored normals' )
    enddo
  end subroutine leg_d


  !> Leg D's identities of the stored normals of a one-cell block: the largest component of |sum_f s n A| over sum_f A,
  !> and (1/3) sum_f s c_f . n A; s = +1 on the high faces, -1 on the low ones, c_f the mean of the face's nodes
  subroutine face_identities ( node, geom, clo, vn )
    type(morph_vec3_t), intent(in)  :: node(0:,0:,0:)
    type(morph_geom_t), intent(in)  :: geom
    real(R8),           intent(out) :: clo, vn
    real(R8)    :: snA(3), sA, c(3), nA(3), s, A
    integer(I4) :: h

    snA = 0.0_R8 ; sA = 0.0_R8 ; vn = 0.0_R8
    do h = 0, 1
      s = merge( 1.0_R8, -1.0_R8, h == 1 )
      A = geom%dir(1)%f(h,1,1)%A ; nA = geom%dir(1)%f(h,1,1)%n * A
      c = 0.25_R8 * ( node(h,0,0)%c + node(h,1,0)%c + node(h,1,1)%c + node(h,0,1)%c )
      snA = snA + s*nA ; sA = sA + A ; vn = vn + s*dot_product( c, nA )
      A = geom%dir(2)%f(1,h,1)%A ; nA = geom%dir(2)%f(1,h,1)%n * A
      c = 0.25_R8 * ( node(0,h,0)%c + node(1,h,0)%c + node(1,h,1)%c + node(0,h,1)%c )
      snA = snA + s*nA ; sA = sA + A ; vn = vn + s*dot_product( c, nA )
      A = geom%dir(3)%f(1,1,h)%A ; nA = geom%dir(3)%f(1,1,h)%n * A
      c = 0.25_R8 * ( node(0,0,h)%c + node(1,0,h)%c + node(1,1,h)%c + node(0,1,h)%c )
      snA = snA + s*nA ; sA = sA + A ; vn = vn + s*dot_product( c, nA )
    enddo
    clo = maxval( abs( snA ) ) / sA
    vn  = vn / 3.0_R8
  end subroutine face_identities


  !> One face (direction d, low h = 0 or high h = 1) of a one-cell block and of its mirror image in z: the same area
  !> bit for bit, the normal's x and y equal and its z opposite, by value
  subroutine mirrored_face ( ga, gb, d, h, same )
    type(morph_geom_t), intent(in)    :: ga, gb
    integer(I4),        intent(in)    :: d, h
    logical,            intent(inout) :: same
    real(R8) :: aa, ab, na(3), nb(3)

    select case ( d )
    case ( 1 )
      aa = ga%dir(1)%f(h,1,1)%A ; ab = gb%dir(1)%f(h,1,1)%A ; na = ga%dir(1)%f(h,1,1)%n ; nb = gb%dir(1)%f(h,1,1)%n
    case ( 2 )
      aa = ga%dir(2)%f(1,h,1)%A ; ab = gb%dir(2)%f(1,h,1)%A ; na = ga%dir(2)%f(1,h,1)%n ; nb = gb%dir(2)%f(1,h,1)%n
    case default
      aa = ga%dir(3)%f(1,1,h)%A ; ab = gb%dir(3)%f(1,1,h)%A ; na = ga%dir(3)%f(1,1,h)%n ; nb = gb%dir(3)%f(1,1,h)%n
    end select
    same = same .and. transfer( aa, 0_I8 ) == transfer( ab, 0_I8 )
    same = same .and. nb(1) == na(1) .and. nb(2) == na(2) .and. nb(3) == -na(3)
  end subroutine mirrored_face


  !> Whether the volume and the six faces' areas and normals of a one-cell block are finite
  logical function one_cell_finite ( geom ) result ( fin )
    type(morph_geom_t), intent(in) :: geom
    integer(I4) :: h
    fin = finite( geom%vol(1,1,1) )
    do h = 0, 1
      fin = fin .and. finite( geom%dir(1)%f(h,1,1)%A ) .and. all( finite( geom%dir(1)%f(h,1,1)%n ) )
      fin = fin .and. finite( geom%dir(2)%f(1,h,1)%A ) .and. all( finite( geom%dir(2)%f(1,h,1)%n ) )
      fin = fin .and. finite( geom%dir(3)%f(1,1,h)%A ) .and. all( finite( geom%dir(3)%f(1,1,h)%n ) )
    enddo
  end function one_cell_finite

end program test_morph_orient

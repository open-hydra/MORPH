!>@brief Two blocks of opposite handedness that share a face.
!>
!> Block 1 (3x2x2 cells) and block 2 (2x2x2) share an i-face. One mesh, three numberings of block 2: A, as block 1
!> (both right-handed); B, block 2 numbered backwards along i, so that its i-high face is the shared one; C, block 2
!> numbered backwards along j, so that the connection's orientation map reverses the shared face's first axis. Block 2
!> of B and of C is left-handed. Each numbering carries the connection records of the shared face, both ways, and a
!> receding wall on the k-low face of both blocks; the surface is built across the two blocks; the wall recedes (the
!> line law on both blocks, by a displacement that varies over the wall), then the mesh is translated. Every input
!> (the position of each node, the displacement of each wall node) is computed once per global node and copied into
!> both blocks: two evaluations of the same expression are not guaranteed the same bits, and a mesh file gives both
!> blocks the same text. On two meshes:
!>   * dyadic: a Cartesian mesh whose coordinates, displacements and translation are multiples of 3 2^-12, so that
!>     every operation of the volume and swept-volume expressions is exact, whatever the node the cell is taken
!>     about and the order of the terms;
!>   * general: the mesh of test_morph_run, warped so that no grid line is straight, and a displacement that is not.
!> It pins:
!>   * the sign: block 2 of B and C has the sign -1, every other block +1;
!>   * the connection: the surface is built across the shared face in each numbering (with C's map, a pairing that
!>     ignored the map would join nodes 0.1 apart, and the build refuses that), with the wall nodes, faces and edges
!>     counted here by hand: 18, 10 and 14;
!>   * the wall faces: each one turned with its normal into its block, the left-handed block's too;
!>   * the nodes: after each step every node of B and C holds the bits of the node of A it renumbers; the two copies of
!>     every node of the shared face hold the same bits, and Morph_Surface_Scatter changes no node (these lines are a
!>     regression of the indexing, not specific to a renumbering: the line law moves along k, which no numbering
!>     reverses, and a law that read the next line's displacement would split the copies in numbering A too; the
!>     handedness is in the sign, the map, the wall counts and faces, and the volume lines);
!>   * on the dyadic mesh: the volumes of B and C those of A bit for bit, at the start (where every cell has the same
!>     volume, so that this line cannot see a wrong cell map) and after each step (where the volumes differ from cell
!>     to cell), and the
!>     swept volumes equal by value (face 1 of a cell of B's block 2 is face 2 of the cell of A it renumbers, face 3
!>     of C's is face 4 of A's): bit for bit but for the sign of an exact zero, which the block's sign sets (on the
!>     faces that do not move, the top faces of the receding step, -0 in a right-handed block, +0 in a left-handed
!>     one); and the GCL residual of every cell exactly zero (the premise: every operation exact);
!>   * on the general mesh, two tolerances borrowed from test_morph_orient, neither derived for these cells: the
!>     volumes of B and C within 64 u of A's (u = 2^-53), twice the 32 u that the orientation test's leg E takes from
!>     FUSS's cell-volume check as its tolerance on the exact volume; and each numbering's conservation defect
!>     |(vol - vol_old) - sum dV_swept| within 8 ulp of |vol|, the tolerance of the orientation test's leg F (which
!>     measures 2.10 ulp there). The largest values are printed beside them, with the largest difference of a swept
!>     volume between two numberings, in u of
!>     the cell's volume (printed only: no bound is given for it).
!> And, on the dyadic mesh in numbering A, copies one unit apart: block 2's copy of a shared wall node set one unit
!> in the last place above block 1's in z stays exactly one unit above it after each step, x and y the same bits (every
!> operation exact): the set-up, the surface build and the two laws neither reconcile the copies of a node nor change
!> their gap (Morph_Surface_Scatter, which does reconcile them, is not called here). This records what the library
!> does today, not a requirement: a library that reconciled the copies at set-up would change this check on purpose.
!> Every node, volume, swept volume and error a check compares is first tested finite by its bits, in a check of its
!> own: a comparison of the bits of two NaNs passes, and a comparison with a NaN is false.
program test_morph_handed_pair
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use Morph_API

  implicit none

  integer(I4),      parameter :: NB = 2, NX = 3                       !> blocks; numberings A, B, C
  integer(I4),      parameter :: DIMS(3,NB) = reshape( [ 3,2,2, 2,2,2 ], [3,NB] )
  character(len=1), parameter :: NAME(NX) = [ 'A', 'B', 'C' ]
  real(R8),         parameter :: U = epsilon(1.0_R8) / 2
  ! the dyadic mesh: origin and spacing, multiples of 3 2^-6
  real(R8),         parameter :: X0 = 0.375_R8, Y0 = 0.75_R8, Z0 = 1.5_R8
  real(R8),         parameter :: HX = 0.09375_R8, HY = 0.140625_R8, HZ = 0.046875_R8
  integer(I4) :: nfail
  ! the inputs, once per global node (global i from 0 at block 1's i-low face to the far face of block 2)
  real(R8) :: GP(3, 0:DIMS(1,1)+DIMS(1,2), 0:DIMS(2,1), 0:DIMS(3,1))  !> the position of every node
  real(R8) :: GW(3, 0:DIMS(1,1)+DIMS(1,2), 0:DIMS(2,1))                !> the displacement of every wall node

  nfail = 0
  write(*,'(A)') '== Two blocks of opposite handedness sharing a face =='
  call leg ( .true. )
  call leg ( .false. )
  call apart_leg ()

  write(*,*)
  if ( nfail == 0 ) then
    write(*,'(A)') 'ALL SHARED-FACE CHECKS PASSED'
  else
    write(*,'(I0,A)') nfail, ' SHARED-FACE CHECK(S) FAILED'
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


  !> One mesh in the three numberings: the start, the receding wall, the translation
  subroutine leg ( dyadic )
    logical, intent(in) :: dyadic
    ! Local
    type(morph_domain_t) :: d(NX)
    type(morph_status_t) :: st
    character(len=:), allocatable :: tag
    integer(I4) :: x, ib, stage
    logical     :: good(NX), built(NX), ok

    tag = merge( 'dyadic ', 'general', dyadic )
    tag = trim(tag)
    write(*,'(A)') '-- '//tag//' mesh'
    call fill_inputs ( dyadic )

    ! ---- the start
    do x = 1, NX
      call make_domain ( d(x), x )
      call d(x)%init ( 0.0_R8, st, ib )
      good(x) = st%ok()
      if ( .not. good(x) ) write(*,'(A,I0,A,I0,A,A)') '   numbering '//NAME(x)//': init refused, block ', ib, &
                                                      ', status ', st%code, ': ', trim(st%message)
    enddo
    call check ( all(good), tag//': every numbering accepted at the start' )
    ok = d(1)%blk(1)%geom%orient == 1.0_R8 .and. d(1)%blk(2)%geom%orient == 1.0_R8
    do x = 2, NX
      ok = ok .and. d(x)%blk(1)%geom%orient == 1.0_R8 .and. d(x)%blk(2)%geom%orient == -1.0_R8
    enddo
    call check ( ok, tag//': block 2 of B and of C has the sign -1, every other block +1' )

    ! ---- the surface across the shared face
    do x = 1, NX
      call Morph_Surface_Build ( d(x), 1.0e-9_R8, st )
      built(x) = st%ok()
      if ( .not. built(x) ) write(*,'(A,I0,A,A)') '   numbering '//NAME(x)//': status ', st%code, ': ', trim(st%message)
      call check ( built(x), tag//': numbering '//NAME(x)//', the surface built across the shared face' )
    enddo
    ok = .true.
    do x = 1, NX
      if ( .not. built(x) ) then
        ok = .false.
        cycle
      endif
      ok = ok .and. d(x)%surf%nnode == 18 .and. d(x)%surf%nface == 10 .and. d(x)%surf%nedge == 14
    enddo
    call check ( ok, tag//': 18 wall nodes, 10 wall faces and 14 wall boundary edges in every numbering' )
    do x = 1, NX
      call check ( built(x) .and. faces_into_block( d(x), built(x) ), &
                   tag//': numbering '//NAME(x)//', every wall face turned with its normal into its block' )
    enddo
    call compare ( d, good, dyadic, tag//', start', .false. )

    ! ---- the receding wall, then the translation
    do stage = 1, 2
      do x = 1, NX
        if ( .not. good(x) ) cycle
        if ( stage == 1 ) then
          call install_recession ( d(x), x )
        else
          call install_translation ( d(x), dyadic )
        endif
        call d(x)%advance ( 0.0625_R8, st, ib )
        good(x) = st%ok()
        if ( .not. good(x) ) write(*,'(A,I0,A,I0,A,A)') '   numbering '//NAME(x)//': step refused, block ', ib, &
                                                          ', status ', st%code, ': ', trim(st%message)
      enddo
      call check ( all(good), tag//', '//step_name(stage)//': every numbering accepted the step' )
      call nodes_checks ( d, good, built, tag//', '//step_name(stage) )
      call compare ( d, good, dyadic, tag//', '//step_name(stage), .true. )
    enddo

    do x = 1, NX
      call d(x)%free ()
    enddo
  end subroutine leg


  !> Copies one unit apart (the header): the dyadic mesh in numbering A, block 2's copy of the shared wall node (j = 1)
  !> set one unit in the last place above block 1's in z, then the surface, the receding wall and the translation
  !> as in leg
  subroutine apart_leg ()
    type(morph_domain_t) :: d
    type(morph_status_t) :: st
    integer(I4) :: ib, stage
    logical     :: accepted, fin, apart
    real(R8)    :: p(3), q(3)

    write(*,'(A)') '-- copies one unit apart (dyadic mesh, numbering A)'
    call fill_inputs ( .true. )
    call make_domain ( d, 1 )
    d%blk(2)%node(0,1,0)%c(3) = nearest( d%blk(1)%node(DIMS(1,1),1,0)%c(3), 1.0_R8 )
    call d%init ( 0.0_R8, st, ib )
    accepted = st%ok()
    if ( accepted ) then
      call Morph_Surface_Build ( d, 1.0e-9_R8, st )
      accepted = st%ok()
    endif
    fin = .true.
    apart = .true.
    do stage = 1, 2
      if ( accepted ) then
        if ( stage == 1 ) then
          call install_recession ( d, 1 )
        else
          call install_translation ( d, .true. )
        endif
        call d%advance ( 0.0625_R8, st, ib )
        accepted = st%ok()
      endif
      p = d%blk(1)%node(DIMS(1,1),1,0)%c
      q = d%blk(2)%node(0,1,0)%c
      if ( .not. all( finite( [ p, q ] ) ) ) then
        fin = .false.
        apart = .false.
      else
        apart = apart .and. same_bits( p(1:2), q(1:2) ) .and. same_bits( q(3:3), [ nearest( p(3), 1.0_R8 ) ] )
        write(*,'(A,A,A,F5.2,A)') '   ', step_name(stage), ': block 2''s copy minus block 1''s in z ', &
                                  ( q(3) - p(3) ) / spacing( p(3) ), ' unit(s) in the last place'
      endif
    enddo
    call check ( accepted, 'copies one unit apart: the start, the surface and both steps accepted' )
    call check ( fin, 'copies one unit apart: both copies finite after each step' )
    call check ( apart .and. accepted, 'copies one unit apart: after each step still exactly one unit apart in z, '// &
                                       'the same bits in x and y' )
    call d%free ()
  end subroutine apart_leg


  function step_name ( stage ) result ( s )
    integer(I4), intent(in) :: stage
    character(len=:), allocatable :: s
    if ( stage == 1 ) then
      s = 'receding wall'
    else
      s = 'translation'
    endif
  end function step_name


  !> The nodes after a step: B and C against A under the renumbering; the shared face's two copies; the scatter
  subroutine nodes_checks ( d, good, built, tag )
    type(morph_domain_t), intent(inout) :: d(NX)
    logical,              intent(in)    :: good(NX), built(NX)
    character(len=*),     intent(in)    :: tag
    ! Local
    type(morph_status_t) :: st
    type(morph_vec3_t), allocatable :: keep1(:,:,:), keep2(:,:,:)
    integer(I4) :: x, b, i, j, k, a(3), c2(3)
    logical     :: fin, same, joined, kept

    fin = .true.
    do x = 1, NX
      if ( .not. good(x) ) cycle
      do b = 1, NB
        fin = fin .and. all( finite( [ ( ( ( d(x)%blk(b)%node(i,j,k)%c, i = 0, DIMS(1,b) ), j = 0, DIMS(2,b) ), &
                                         k = 0, DIMS(3,b) ) ] ) )
      enddo
    enddo
    call check ( fin .and. all(good), tag//': every node finite' )

    same = all(good)
    if ( same ) then
      do x = 2, NX
        do b = 1, NB
          do k = 0, DIMS(3,b) ; do j = 0, DIMS(2,b) ; do i = 0, DIMS(1,b)
            a = node_map( x, b, [i,j,k] )
            if ( .not. same_bits( d(x)%blk(b)%node(i,j,k)%c, d(1)%blk(b)%node(a(1),a(2),a(3))%c ) ) same = .false.
          enddo ; enddo ; enddo
        enddo
      enddo
    endif
    call check ( same, tag//': every node of B and C the node of A it renumbers, bit for bit' )

    joined = all(good)
    if ( joined ) then
      do x = 1, NX
        do k = 0, DIMS(3,1) ; do j = 0, DIMS(2,1)
          c2 = node_map( x, 2, [0,j,k] )                  ! A's node (0, j, k) of block 2, as numbering x holds it
          if ( .not. same_bits( d(x)%blk(1)%node(DIMS(1,1),j,k)%c, d(x)%blk(2)%node(c2(1),c2(2),c2(3))%c ) ) &
            joined = .false.
        enddo ; enddo
      enddo
    endif
    call check ( joined, tag//': the two copies of every node of the shared face, the same bits, in every numbering' )

    kept = all(good) .and. all(built)
    if ( kept ) then
      do x = 1, NX
        if ( allocated(keep1) ) deallocate ( keep1 )
        if ( allocated(keep2) ) deallocate ( keep2 )
        allocate ( keep1, source = d(x)%blk(1)%node )
        allocate ( keep2, source = d(x)%blk(2)%node )
        call Morph_Surface_Scatter ( d(x), st )
        kept = kept .and. st%ok()
        do k = 0, DIMS(3,1) ; do j = 0, DIMS(2,1) ; do i = 0, DIMS(1,1)
          if ( .not. same_bits( keep1(i,j,k)%c, d(x)%blk(1)%node(i,j,k)%c ) ) kept = .false.
        enddo ; enddo ; enddo
        do k = 0, DIMS(3,2) ; do j = 0, DIMS(2,2) ; do i = 0, DIMS(1,2)
          if ( .not. same_bits( keep2(i,j,k)%c, d(x)%blk(2)%node(i,j,k)%c ) ) kept = .false.
        enddo ; enddo ; enddo
      enddo
    endif
    call check ( kept, tag//': Morph_Surface_Scatter changes no node, in every numbering' )
  end subroutine nodes_checks


  !> Volumes and swept volumes of B and C against A: bit for bit on the dyadic mesh, within the tolerances borrowed
  !> from test_morph_orient on the general one (the header); each numbering's conservation defect
  subroutine compare ( d, good, dyadic, tag, moved )
    type(morph_domain_t), intent(in) :: d(NX)
    logical,              intent(in) :: good(NX), dyadic, moved
    character(len=*),     intent(in) :: tag
    ! Local
    integer(I4) :: x, b, i, j, k, f, c(3)
    real(R8)    :: va, vx, q, worst_v, worst_s, worst_r
    logical     :: finv, fins, finq, same_v, same_s, zero_r, all_good

    all_good = all(good)
    finv = all_good ; fins = all_good
    if ( all_good ) then
      do x = 1, NX
        do b = 1, NB
          finv = finv .and. all( finite( d(x)%blk(b)%geom%vol ) )
          if ( moved ) finv = finv .and. all( finite( d(x)%blk(b)%geom%vol_old ) )
          fins = fins .and. all( finite( d(x)%blk(b)%geom%dV_swept ) )
        enddo
      enddo
    endif
    call check ( finv, tag//': every volume finite' )
    if ( moved ) call check ( fins, tag//': every swept volume finite' )

    if ( dyadic ) then
      same_v = all_good ; same_s = all_good ; zero_r = all_good
      if ( all_good ) then
        do x = 2, NX
          do b = 1, NB
            do k = 1, DIMS(3,b) ; do j = 1, DIMS(2,b) ; do i = 1, DIMS(1,b)
              c = cell_map( x, b, [i,j,k] )
              if ( .not. same_bits( [ d(x)%blk(b)%geom%vol(i,j,k) ], [ d(1)%blk(b)%geom%vol(c(1),c(2),c(3)) ] ) ) &
                same_v = .false.
              do f = 1, 6
                ! by value: the sign of an exact zero is set by the block's sign (the header)
                if ( d(x)%blk(b)%geom%dV_swept(f,i,j,k) /= d(1)%blk(b)%geom%dV_swept(face_map(x,b,f),c(1),c(2),c(3)) ) &
                  same_s = .false.
              enddo
            enddo ; enddo ; enddo
          enddo
        enddo
        do x = 1, NX
          do b = 1, NB
            do k = 1, DIMS(3,b) ; do j = 1, DIMS(2,b) ; do i = 1, DIMS(1,b)
              if ( ( d(x)%blk(b)%geom%vol(i,j,k) - d(x)%blk(b)%geom%vol_old(i,j,k) ) &
                   - sum( d(x)%blk(b)%geom%dV_swept(1:6,i,j,k) ) /= 0.0_R8 ) zero_r = .false.
            enddo ; enddo ; enddo
          enddo
        enddo
      endif
      call check ( same_v, tag//': every volume of B and C the volume of A, bit for bit' )
      if ( moved ) then
        call check ( same_s, tag//': every swept volume of B and C that of the same face in A, by value' )
        call check ( zero_r, tag//': the GCL residual of every cell exactly zero, in every numbering' )
      endif
      return
    endif

    ! general mesh
    worst_v = 0.0_R8 ; worst_s = 0.0_R8 ; worst_r = 0.0_R8
    finq = all_good
    if ( all_good ) then
      do x = 2, NX
        do b = 1, NB
          do k = 1, DIMS(3,b) ; do j = 1, DIMS(2,b) ; do i = 1, DIMS(1,b)
            c  = cell_map( x, b, [i,j,k] )
            va = d(1)%blk(b)%geom%vol(c(1),c(2),c(3))
            vx = d(x)%blk(b)%geom%vol(i,j,k)
            q  = abs( vx - va ) / ( U * abs(va) )
            finq = finq .and. finite( q )
            worst_v = max( worst_v, q )
            if ( moved ) then
              do f = 1, 6
                q = abs( d(x)%blk(b)%geom%dV_swept(f,i,j,k) &
                         - d(1)%blk(b)%geom%dV_swept(face_map(x,b,f),c(1),c(2),c(3)) ) / ( U * abs(va) )
                finq = finq .and. finite( q )
                worst_s = max( worst_s, q )
              enddo
            endif
          enddo ; enddo ; enddo
        enddo
      enddo
      if ( moved ) then
        do x = 1, NX
          do b = 1, NB
            do k = 1, DIMS(3,b) ; do j = 1, DIMS(2,b) ; do i = 1, DIMS(1,b)
              q = abs( ( d(x)%blk(b)%geom%vol(i,j,k) - d(x)%blk(b)%geom%vol_old(i,j,k) ) &
                       - sum( d(x)%blk(b)%geom%dV_swept(1:6,i,j,k) ) ) / spacing( abs( d(x)%blk(b)%geom%vol(i,j,k) ) )
              finq = finq .and. finite( q )
              worst_r = max( worst_r, q )
            enddo ; enddo ; enddo
          enddo
        enddo
      endif
    endif
    write(*,'(A,F8.3,A)') '   '//tag//': largest |vol(B or C) - vol(A)| ', worst_v, ' u of |vol|'
    if ( moved ) then
      write(*,'(A,F8.3,A)') '   '//tag//': largest |dV_swept(B or C) - dV_swept(A)| of a face ', worst_s, &
                            ' u of its cell''s |vol| (printed only)'
      write(*,'(A,F8.3,A)') '   '//tag//': largest |(vol - vol_old) - sum dV_swept| ', worst_r, ' ulp of |vol|'
    endif
    if ( moved ) then
      call check ( finq, tag//': every volume difference, swept-volume difference and conservation defect finite' )
    else
      call check ( finq, tag//': every volume difference finite' )
    endif
    call check ( all_good .and. worst_v <= 64.0_R8, tag//': every volume of B and C within 64 u of A''s' )
    if ( moved ) call check ( all_good .and. worst_r <= 8.0_R8, &
                              tag//': the conservation defect of every cell within 8 ulp of |vol|, in every numbering' )
  end subroutine compare


  !> The mesh in numbering x: nodes, the boundary kinds (the wall on face 5 of both blocks, the shared face, the null
  !> face elsewhere), the connection records of the shared face both ways
  subroutine make_domain ( d, x )
    type(morph_domain_t), intent(inout) :: d
    integer(I4),          intent(in)    :: x
    ! Local
    type(morph_status_t) :: s
    integer(I4) :: b, i, j, k, f, n1, n2, a(3), ic, f2, c2(3), cmap(2,2)

    call d%allocate_blocks ( DIMS, s )
    if ( .not. s%ok() ) error stop 'make_domain: allocate_blocks failed'
    do b = 1, NB
      do k = 0, DIMS(3,b) ; do j = 0, DIMS(2,b) ; do i = 0, DIMS(1,b)
        a = node_map( x, b, [i,j,k] )
        if ( b == 2 ) a(1) = a(1) + DIMS(1,1)            ! the global i of block 2 starts at the shared face
        d%blk(b)%node(i,j,k)%c = GP(:,a(1),a(2),a(3))
      enddo ; enddo ; enddo
    enddo

    allocate ( d%bfaces(NB,6) )
    do b = 1, NB
      do f = 1, 6
        select case ( f )
        case ( 1, 2 ) ; n1 = DIMS(2,b) ; n2 = DIMS(3,b)
        case ( 3, 4 ) ; n1 = DIMS(1,b) ; n2 = DIMS(3,b)
        case default  ; n1 = DIMS(1,b) ; n2 = DIMS(2,b)
        end select
        allocate ( d%bfaces(b,f)%kind(n1,n2), d%bfaces(b,f)%mat(n1,n2), d%bfaces(b,f)%rate(n1,n2) )
        d%bfaces(b,f)%kind = MORPH_BND_OTHER
        d%bfaces(b,f)%mat  = 0
        d%bfaces(b,f)%rate = 0.0_R8
      enddo
      d%bfaces(b,5)%kind = MORPH_BND_RECEDE
      d%bfaces(b,5)%mat  = 1
    enddo
    f2 = face_map( x, 2, 1 )                             ! block 2's face on the shared one: 2 in B, 1 in A and C
    d%bfaces(1,2)%kind  = MORPH_BND_CONN
    d%bfaces(2,f2)%kind = MORPH_BND_CONN

    ! the map: one step along j on block 1's face is one step along -j on C's block 2
    cmap = reshape( [ 1, 0, 0, 1 ], [2,2] )
    if ( x == 3 ) cmap(1,1) = -1
    allocate ( d%conns( 2 * DIMS(2,1) * DIMS(3,1) ) )
    ic = 0
    do k = 1, DIMS(3,1) ; do j = 1, DIMS(2,1)
      c2 = cell_map( x, 2, [1,j,k] )                     ! A's cell (1, j, k) of block 2, as numbering x holds it
      ic = ic + 1
      d%conns(ic) = conn( 1, 2, [DIMS(1,1),j,k], 2, f2, c2, cmap )
      ic = ic + 1
      d%conns(ic) = conn( 2, f2, c2, 1, 2, [DIMS(1,1),j,k], cmap )
    enddo ; enddo
  end subroutine make_domain


  pure function conn ( b, f, ijk, b2, f2, ijk2, cmap ) result ( c )
    integer(I4), intent(in) :: b, f, ijk(3), b2, f2, ijk2(3), cmap(2,2)
    type(morph_conn_t) :: c
    c%b = b ; c%face = f ; c%ijk = ijk
    c%b2 = b2 ; c%face2 = f2 ; c%ijk2 = ijk2
    c%C = cmap
  end function conn


  !> The tables of the inputs, one evaluation per global node: the positions; the wall displacements, from the wall
  !> nodes' positions
  subroutine fill_inputs ( dyadic )
    logical, intent(in) :: dyadic
    integer(I4) :: i, j, k
    do k = 0, DIMS(3,1) ; do j = 0, DIMS(2,1) ; do i = 0, DIMS(1,1) + DIMS(1,2)
      GP(:,i,j,k) = position( [i,j,k], dyadic )
    enddo ; enddo ; enddo
    do j = 0, DIMS(2,1) ; do i = 0, DIMS(1,1) + DIMS(1,2)
      GW(:,i,j) = wall_disp( GP(:,i,j,0), dyadic )
    enddo ; enddo
  end subroutine fill_inputs


  !> The node of global indices g: on the dyadic mesh a multiple of 3 2^-6 in each coordinate; on the general one
  !> test_morph_run's warp
  function position ( g, dyadic ) result ( p )
    integer(I4), intent(in) :: g(3)
    logical,     intent(in) :: dyadic
    real(R8) :: p(3), x, y, z
    if ( dyadic ) then
      p = [ X0 + HX * real(g(1),R8), Y0 + HY * real(g(2),R8), Z0 + HZ * real(g(3),R8) ]
    else
      x = 0.1_R8 * real(g(1),R8) ; y = 0.1_R8 * real(g(2),R8) ; z = 0.1_R8 * real(g(3),R8)
      p = [ x + 0.01_R8*sin(7.0_R8*y + 3.0_R8*z), y + 0.01_R8*sin(5.0_R8*x + 2.0_R8*z), &
            z + 0.01_R8*sin(4.0_R8*x + 6.0_R8*y) ]
    endif
  end function position


  !> The displacement of a wall node at p, into the block: on the dyadic mesh a multiple of 3 2^-11 (half of it, at
  !> the middle node of a line, a multiple of 3 2^-12), varying along i and j; on the general mesh smooth
  function wall_disp ( p, dyadic ) result ( w )
    real(R8), intent(in) :: p(3)
    logical,  intent(in) :: dyadic
    real(R8) :: w(3)
    if ( dyadic ) then
      w = [ ( p(2) - Y0 ) / 16.0_R8, -( p(1) - X0 ) / 32.0_R8, &
            0.005859375_R8 + ( p(1) - X0 ) / 16.0_R8 + ( p(2) - Y0 ) / 32.0_R8 ]
    else
      w = [ 0.0005_R8*cos(5.0_R8*p(2)), -0.0004_R8*sin(6.0_R8*p(1)), &
            0.004_R8*( 1.0_R8 + 0.5_R8*sin(9.0_R8*p(1) + 4.0_R8*p(2)) ) ]
    endif
  end function wall_disp


  !> The receding wall in numbering x: the line law on both blocks, face 5 (dir 3, side 1), the displacement of each
  !> wall node from the table
  subroutine install_recession ( d, x )
    type(morph_domain_t), intent(inout) :: d
    integer(I4),          intent(in)    :: x
    integer(I4) :: b, i, j, a(3)
    do b = 1, NB
      deallocate ( d%blk(b)%law )
      allocate ( d%blk(b)%law, source = morph_motion_nodeshift_t( name='nodeshift', dir=3, side=1 ) )
      select type ( law => d%blk(b)%law )
      type is ( morph_motion_nodeshift_t )
        allocate ( law%disp( 0:DIMS(1,b), 0:DIMS(2,b) ) )
        do j = 0, DIMS(2,b) ; do i = 0, DIMS(1,b)
          a = node_map( x, b, [i,j,0] )
          if ( b == 2 ) a(1) = a(1) + DIMS(1,1)          ! the global i of block 2 starts at the shared face
          law%disp(i,j)%c = GW(:,a(1),a(2))
        enddo ; enddo
      end select
    enddo
  end subroutine install_recession


  !> The translation: dyadic, 3 2^-6, -3 2^-7, 3 2^-8 per step
  subroutine install_translation ( d, dyadic )
    type(morph_domain_t), intent(inout) :: d
    logical,              intent(in)    :: dyadic
    integer(I4) :: b
    real(R8)    :: v(3)
    v = merge( [ 0.75_R8, -0.375_R8, 0.1875_R8 ], [ 0.13_R8, -0.07_R8, 0.05_R8 ], dyadic )
    do b = 1, NB
      deallocate ( d%blk(b)%law )
      allocate ( d%blk(b)%law, source = morph_motion_translation_t( name='translation', vel=v ) )
    enddo
  end subroutine install_translation


  !> Every wall face's normal, from its four nodes in the order of domain%surf, points into its block (+z here)
  logical function faces_into_block ( d, built ) result ( ok )
    type(morph_domain_t), intent(in) :: d
    logical,              intent(in) :: built
    integer(I4) :: e, n, g, o
    real(R8)    :: xx(3,4), nrm(3)
    ok = built
    if ( .not. ok ) return
    associate ( s => d%surf )
      do e = 1, s%nface
        do n = 1, 4
          g = s%face_node(n,e)
          o = s%owner(g)
          xx(:,n) = d%blk(s%copy_b(o))%node(s%copy_ijk(1,o), s%copy_ijk(2,o), s%copy_ijk(3,o))%c
        enddo
        nrm(3) = ( xx(1,3) - xx(1,1) ) * ( xx(2,4) - xx(2,2) ) - ( xx(2,3) - xx(2,1) ) * ( xx(1,4) - xx(1,2) )
        if ( .not. ( nrm(3) > 0.0_R8 ) ) ok = .false.
      enddo
    end associate
  end function faces_into_block


  !> The node (i, j, k) of block b in numbering x is the node node_map of A (each renumbering is its own inverse)
  pure function node_map ( x, b, ijk ) result ( a )
    integer(I4), intent(in) :: x, b, ijk(3)
    integer(I4) :: a(3)
    a = ijk
    if ( b == 2 .and. x == 2 ) a(1) = DIMS(1,2) - ijk(1)
    if ( b == 2 .and. x == 3 ) a(2) = DIMS(2,2) - ijk(2)
  end function node_map

  !> The cell (i, j, k) of block b in numbering x is the cell cell_map of A
  pure function cell_map ( x, b, ijk ) result ( a )
    integer(I4), intent(in) :: x, b, ijk(3)
    integer(I4) :: a(3)
    a = ijk
    if ( b == 2 .and. x == 2 ) a(1) = DIMS(1,2) + 1 - ijk(1)
    if ( b == 2 .and. x == 3 ) a(2) = DIMS(2,2) + 1 - ijk(2)
  end function cell_map

  !> Face f of a cell of block b in numbering x is face face_map of the cell of A
  pure integer(I4) function face_map ( x, b, f ) result ( fa )
    integer(I4), intent(in) :: x, b, f
    fa = f
    if ( b == 2 .and. x == 2 .and. ( f == 1 .or. f == 2 ) ) fa = 3 - f
    if ( b == 2 .and. x == 3 .and. ( f == 3 .or. f == 4 ) ) fa = 7 - f
  end function face_map


  pure logical function same_bits ( p, q )
    real(R8), intent(in) :: p(:), q(:)
    same_bits = all( transfer( p, 0_I8, size(p) ) == transfer( q, 0_I8, size(q) ) )
  end function same_bits

  elemental logical function finite ( x )
    real(R8), intent(in) :: x
    finite = iand( shiftr( transfer( x, 0_I8 ), 52 ), 2047_I8 ) /= 2047_I8
  end function finite

end program test_morph_handed_pair

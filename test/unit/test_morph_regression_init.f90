!> Unit test of the regression's start on a given 2-D wall
!> (Morph_Regression_Init). Expected values are written from the geometry,
!> not from the kernels.
!>   * A BATES-like grain in (x, r), dyadic: the wall from (1/2, 3/4) down to
!>     (1/2, 1/4), along r = 1/4 to (-1/2, 1/4), up to (-1/2, 3/4), nodes 1/16
!>     apart, fluid on the left; the casing r = 3/4 (propellant below).
!>     Anchors at the two convex edges of the solid, (1/2, 1/4) and
!>     (-1/2, 1/4), not at the ends; phi0, phiP0, phi_I and cp0 at nodes where
!>     they are exact; the extension: at (9/16, 13/16), beyond the casing,
!>     phi0 = 1/16 from the line x = 1/2 extended (without the extension it
!>     would be the distance from the end, sqrt(2)/16); nmat from material_at;
!>     the band holds the blocks of the corners and not the far corner; the
!>     nodes are the wall's vertices in chain order, bit for bit, the anchors
!>     at theirs; the same wall with its vertices numbered from another one
!>     and its segments backwards: the same nodes (places, u, r0, anchors),
!>     bit for bit.
!>   * Anchor angle: a closed octagon turning by 45 degrees, fluid outside:
!>     every vertex an anchor at 44 degrees, none at 46, the nodes its
!>     vertices in chain order (its corners not rounded); fluid inside (the
!>     concave edges of the solid): none at 44.
!>   * The extensions' far ends from the header's Lext; the band block by
!>     block against the brute-force distance of its nodes; cp0 at a node
!>     below a corner by the vertex rule; phiP0 beyond an open end; a change
!>     of material: the one break of the front.
!>   * The refusals, each with its code, reg not ready.
!>   * 2 to 4 simulated ranks: each rank's blocks have the bits of one rank.
!> Built without OpenMP, the simulated ranks are skipped.
!> The bits of phi0 and of the nodes are printed folded, so the 1- and
!> 8-thread outputs, which the suite compares byte for byte, compare them.
module test_morph_regression_init_mat
  use iso_fortran_env, only: I4 => int32, R8 => real64
contains
  pure integer(I4) function mat_at ( x, y )
    real(R8), intent(in) :: x, y
    mat_at = 2
    if ( x < 0.0_R8 ) mat_at = 1
    if ( y /= y ) mat_at = 0
  end function mat_at
end module test_morph_regression_init_mat

program test_morph_regression_init
  use iso_fortran_env, only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_Exchange
  use Morph_Exchange_Sim
  use Morph_LS_Distance
  use Morph_Regression
  use test_morph_regression_init_mat
  !$ use omp_lib

  implicit none

  real(R8),    parameter :: H       = 1.0_R8 / 32.0_R8
  real(R8),    parameter :: X0(2)   = [ -1.0_R8, -0.5_R8 ]
  real(R8),    parameter :: SP      = 1.0_R8 / 16.0_R8
  real(R8),    parameter :: RC      = 0.75_R8, RI = 0.25_R8, XE = 0.5_R8
  real(R8),    parameter :: PI      = 3.14159265358979323846_R8
  integer(I4), parameter :: NBN     = 8
  integer(I4), parameter :: NBLK(2) = [ 8, 6 ]
  integer(I4), parameter :: NB      = NBLK(1)*NBLK(2)

  integer(I4) :: nfail, n

  nfail = 0
  write(*,'(A)') '== Morph regression start =='
  call grain ()
  call angles ()
  call breaks ()
  call refusals ()
  n = 1
  !$ n = 0
  if ( n == 1 ) then
    write(*,'(A)') '   SKIP the simulated ranks: built without OpenMP'
  else
    do n = 2, 4
      call ranks ( n )
    enddo
  endif
  if ( nfail == 0 ) then
    write(*,'(A)') 'ALL PASS'
  else
    write(*,'(A,I0,A)') 'FAIL: ', nfail, ' checks'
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


  !> The grain's wall: nodes SP apart along the three sides.
  subroutine grain_wall ( wall )
    type(morph_wall2d_t), intent(out) :: wall
    integer(I4) :: nv, k, m1, m2
    m1 = nint((RC - RI)/SP)
    m2 = nint(2.0_R8*XE/SP)
    nv = m1 + m2 + m1 + 1
    allocate( wall%x(2,nv), wall%seg(2,nv-1), wall%kind(nv-1), wall%mat(nv-1) )
    do k = 0, m1
      wall%x(:,k+1) = [ XE, RC - real(k, R8)*SP ]
    enddo
    do k = 1, m2
      wall%x(:,m1+1+k) = [ XE - real(k, R8)*SP, RI ]
    enddo
    do k = 1, m1
      wall%x(:,m1+m2+1+k) = [ -XE, RI + real(k, R8)*SP ]
    enddo
    do k = 1, nv - 1
      wall%seg(:,k) = [ k, k+1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine grain_wall


  subroutine line_casing ( fc )
    type(morph_ls_front_t), intent(out) :: fc
    type(morph_status_t) :: st
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, RC, -2.0_R8, RC ], [2,2]), reshape([ 1, 2 ], [2,1]), fc, st )
  end subroutine line_casing


  !> The slot of the node at (x, y) and its indices; 0 when not on this rank.
  subroutine at ( reg, x, y, i, j, k )
    type(morph_regression_t), intent(in)  :: reg
    real(R8),                 intent(in)  :: x, y
    integer(I4),              intent(out) :: i, j, k
    integer(I4) :: gi, gj, b
    gi = nint((x - X0(1))/H)
    gj = nint((y - X0(2))/H)
    b  = gi/NBN + 1 + (gj/NBN)*NBLK(1)
    i  = mod(gi, NBN) + 1
    j  = mod(gj, NBN) + 1
    k  = reg%grid%slot(b)
  end subroutine at


  integer(I4) function block_of ( x, y )
    real(R8), intent(in) :: x, y
    block_of = nint((x - X0(1))/H)/NBN + 1 + (nint((y - X0(2))/H)/NBN)*NBLK(1)
  end function block_of


  subroutine grain ()
    type(morph_regression_t)   :: reg
    type(morph_wall2d_t)       :: wall
    type(morph_ls_front_t)     :: fc
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)       :: st
    type(morph_reg_params_t)   :: par
    integer(I4) :: i, j, k, na, ia(2), q
    integer(I8) :: fold

    call grain_wall ( wall )
    call line_casing ( fc )
    par%M = 4.0_R8
    par%m_off = 6.0_R8*H
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc )
    call check ( st%ok() .and. reg%ready, 'the grain: started' )
    if ( .not. reg%ready ) return
    na = 0
    do k = 1, reg%nodes%nn
      if ( reg%nodes%anchor(k) ) then
        na = na + 1
        if ( na <= 2 ) ia(na) = k
      endif
    enddo
    call check ( na == 2 .and. reg%nodes%nch == 1 .and. .not. reg%nodes%closed(1), &
                 'two anchors on one open chain' )
    if ( na == 2 ) call check ( all( abs(reg%nodes%x(:,ia(1)) - [ XE, RI ]) <= 1.0e-12_R8 ) .and. &
                                all( abs(reg%nodes%x(:,ia(2)) - [ -XE, RI ]) <= 1.0e-12_R8 ), &
                                'the anchors at the convex edges of the solid (1/2, 1/4) and (-1/2, 1/4)' )
    call at ( reg, 0.03125_R8, 0.0_R8, i, j, k )
    call check ( k > 0, 'the node (1/32, 0) in the band' )
    if ( k > 0 ) then
      call check ( reg%phi0(i,j,k) == RI .and. reg%phi(i,j,k) == RI, 'phi0 at (1/32, 0) = 1/4 (fluid, the bore)' )
      call check ( reg%phiP0(i,j,k) == RI, 'phiP0 at (1/32, 0) = 1/4' )
      call check ( reg%phiI(i,j,k) == RC, 'phi_I at (1/32, 0) = 3/4 (the casing)' )
      call check ( reg%cpt(i,j,k) == 0.5_R8 .and. reg%cps(i,j,k) == nint((RC - RI)/SP) + nint(XE/SP), &
                   'cp0 at (1/32, 0): the middle of segment 16, t = 1/2' )
      call check ( reg%nmat(i,j,k) == 2, 'nmat at (1/32, 0) = 2 (material_at)' )
    endif
    call at ( reg, 0.0_R8, 0.375_R8, i, j, k )
    if ( k > 0 ) call check ( reg%phi0(i,j,k) == -0.125_R8, 'phi0 at (0, 3/8) = -1/8 (the solid)' )
    call at ( reg, -0.25_R8, 0.375_R8, i, j, k )
    if ( k > 0 ) call check ( reg%nmat(i,j,k) == 1, 'nmat at (-1/4, 3/8) = 1 (material_at)' )
    call at ( reg, 0.5625_R8, 0.8125_R8, i, j, k )
    call check ( k > 0, 'the node (9/16, 13/16), beyond the casing, in the band' )
    if ( k > 0 ) then
      call check ( reg%phi0(i,j,k) == SP, 'phi0 at (9/16, 13/16) = 1/16: the extension, not the end' )
      call check ( reg%phiI(i,j,k) == -SP, 'phi_I at (9/16, 13/16) = -1/16 (beyond the casing)' )
    endif
    call check ( reg%grid%active(block_of(XE, RI)) .and. reg%grid%active(block_of(-XE, RI)) .and. &
                 .not. reg%grid%active(block_of(-0.9375_R8, -0.4375_R8)), &
                 'the band: the corners'' blocks active, the far corner''s not' )
    call check ( on_vertices(reg, wall, .false., &
                             [ nint((RC - RI)/SP) + 1, nint((RC - RI)/SP) + nint(2.0_R8*XE/SP) + 1 ]), &
                 'the nodes are the wall''s vertices in chain order, bit for bit, anchors at vertices 9 and 25' )
    call renumbered ( reg, wall, fc, par )
    call at ( reg, XE, 0.21875_R8, i, j, k )
    call check ( k > 0, 'the node (1/2, 7/32), below the corner, in the band' )
    if ( k > 0 ) call check ( reg%cps(i,j,k) == 9 .and. reg%cpt(i,j,k) == 0.0_R8, &
                              'cp0 at (1/2, 7/32): the corner, the segment after it (the vertex rule)' )
    call at ( reg, 0.5625_R8, 0.8125_R8, i, j, k )
    if ( k > 0 ) call check ( abs(reg%phiP0(i,j,k) - sqrt(2.0_R8)/16.0_R8) <= 1.0e-15_R8, &
                              'phiP0 at (9/16, 13/16) = sqrt(2)/16: from the end, no extension' )
    call extension_ends ( reg, par )
    call band_exact ( reg, wall, par )
    call check ( size(reg%D) == size(wall%mat) .and. all( reg%D == 0.0_R8 ), 'D = 0 per wall segment' )
    fold = 0
    do k = 1, size(reg%grid%blk)
      do j = 1, NBN
        do i = 1, NBN
          fold = ieor( ishftc(fold, 7), transfer(reg%phi0(i,j,k), 0_I8) )
        enddo
      enddo
    enddo
    do q = 1, reg%nodes%nn
      fold = ieor( ishftc(fold, 7), transfer(reg%nodes%x(1,q), 0_I8) )
      fold = ieor( ishftc(fold, 7), transfer(reg%nodes%x(2,q), 0_I8) )
      fold = ieor( ishftc(fold, 7), transfer(reg%nodes%u(q), 0_I8) )
    enddo
    write(*,'(A,Z16.16)') '   # the grain''s phi0 and nodes, their bits folded: ', fold
    call Morph_Regression_Free ( reg )
    call check ( .not. reg%ready .and. .not. allocated(reg%phi0), 'freed' )
    par%M = 12.0_R8
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc )
    call check ( st%ok() .and. reg%ready, 'the grain with M = 12: started' )
    if ( reg%ready ) call band_exact ( reg, wall, par )
    call Morph_Regression_Free ( reg )
  end subroutine grain


  !> The grain's wall with its vertices numbered from the 6th (vertex v
  !> becomes mod(v + 4, nv) + 1) and its segments backwards (the same chain,
  !> each segment the same way): the same nodes, bit for bit.
  subroutine renumbered ( reg, wall, fc, par )
    type(morph_regression_t), intent(in) :: reg
    type(morph_wall2d_t),     intent(in) :: wall
    type(morph_ls_front_t),   intent(in) :: fc
    type(morph_reg_params_t), intent(in) :: par
    type(morph_regression_t)   :: r2
    type(morph_wall2d_t)       :: w2
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)       :: st
    integer(I4) :: nv, ns, i, nn
    logical :: ok
    nv = size(wall%x,2)
    ns = size(wall%seg,2)
    allocate( w2%x(2,nv), w2%seg(2,ns), w2%kind(ns), w2%mat(ns) )
    do i = 1, nv
      w2%x(:,mod(i + 4, nv) + 1) = wall%x(:,i)
    enddo
    w2%seg(:,ns:1:-1) = mod(wall%seg + 4, nv) + 1
    w2%kind(ns:1:-1)  = wall%kind
    w2%mat(ns:1:-1)   = wall%mat
    call Morph_Regression_Init ( r2, w2, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc )
    nn = reg%nodes%nn
    ok = st%ok() .and. r2%ready
    if ( ok ) ok = r2%nodes%nch == 1 .and. r2%nodes%nn == nn
    if ( ok ) ok = same(r2%nodes%x, reg%nodes%x) .and. same(reshape(r2%nodes%u, [1,nn]), reshape(reg%nodes%u, [1,nn])) &
                   .and. same(reshape(r2%nodes%r0, [1,nn]), reshape(reg%nodes%r0, [1,nn])) &
                   .and. all( r2%nodes%anchor .eqv. reg%nodes%anchor )
    call check ( ok, 'the wall numbered otherwise: the same nodes (places, u, r0, anchors), bit for bit' )
    call Morph_Regression_Free ( r2 )
  end subroutine renumbered


  !> The two extensions' far ends: p + Lext d, Lext = (|p - c| + R) +
  !> (m_off + t0) (the module header), beyond the grid's box by more than
  !> m_off + t0.
  subroutine extension_ends ( reg, par )
    type(morph_regression_t), intent(in) :: reg
    type(morph_reg_params_t), intent(in) :: par
    real(R8) :: bx, by, cx, cy, rr, le, q(2), dx, dy
    integer(I4) :: s, nfar
    logical :: ok
    bx = X0(1) + real(NBLK(1)*NBN-1, R8)*H
    by = X0(2) + real(NBLK(2)*NBN-1, R8)*H
    cx = X0(1) + 0.5_R8*(bx - X0(1))
    cy = X0(2) + 0.5_R8*(by - X0(2))
    rr = 0.5_R8*sqrt((bx - X0(1))*(bx - X0(1)) + (by - X0(2))*(by - X0(2)))
    dy = RC - cy
    ok = reg%frontE%ns == reg%front0%ns + 2
    nfar = 0
    do s = reg%front0%ns + 1, reg%frontE%ns
      if ( reg%frontE%prev(s) == 0 ) q = reg%frontE%x(:,reg%frontE%seg(1,s))
      if ( reg%frontE%next(s) == 0 ) q = reg%frontE%x(:,reg%frontE%seg(2,s))
      dx = q(1) - cx
      le = (sqrt(dx*dx + dy*dy) + rr) + (par%m_off + par%t0)
      if ( abs(q(1)) == XE .and. q(2) == RC + le ) nfar = nfar + 1
      ok = ok .and. q(2) - by > par%m_off + par%t0
    enddo
    call check ( ok .and. nfar == 2, 'the extensions: up from (+-1/2, 3/4) by Lext, beyond the box by m_off + t0' )
  end subroutine extension_ends


  !> The band block by block against the least distance of its nodes from
  !> the extended front by brute force (Morph_LS_Nearest_Brute).
  subroutine band_exact ( reg, wall, par )
    type(morph_regression_t), intent(in) :: reg
    type(morph_wall2d_t),     intent(in) :: wall
    type(morph_reg_params_t), intent(in) :: par
    integer(I4) :: b, i, j, s, nbad
    real(R8)    :: t, px, py, d2, dmin
    nbad = 0
    do b = 1, NB
      dmin = huge(1.0_R8)
      do j = 1, NBN
        do i = 1, NBN
          call Morph_LS_Nearest_Brute ( reg%frontE, X0(1) + real(mod(b-1, NBLK(1))*NBN + i - 1, R8)*H, &
                                        X0(2) + real(((b-1)/NBLK(1))*NBN + j - 1, R8)*H, s, t, px, py, d2 )
          dmin = min( dmin, sqrt(d2) )
        enddo
      enddo
      if ( reg%grid%active(b) .neqv. dmin <= par%M*H + par%t0 ) nbad = nbad + 1
    enddo
    call check ( nbad == 0 .and. size(wall%mat) > 0, 'the band: each block active iff a node within M h + t0' )
  end subroutine band_exact


  !> A closed regular octagon of radius 1/4, turning by 45 degrees at each
  !> vertex: clockwise (fluid outside) its vertices are convex edges of the
  !> solid, counter-clockwise (fluid inside) concave ones.
  subroutine bent ( wall, convex )
    type(morph_wall2d_t), intent(out) :: wall
    logical,              intent(in)  :: convex
    real(R8) :: a
    integer(I4) :: k
    allocate( wall%x(2,8), wall%seg(2,8), wall%kind(8), wall%mat(8) )
    do k = 1, 8
      a = real(k-1, R8)*(PI/4.0_R8)
      if ( convex ) a = -a
      wall%x(:,k) = [ 0.25_R8*cos(a), 0.25_R8*sin(a) ]
      wall%seg(:,k) = [ k, mod(k, 8) + 1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine bent


  subroutine angles ()
    type(morph_regression_t)   :: reg
    type(morph_wall2d_t)       :: wall
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)       :: st
    type(morph_reg_params_t)   :: par
    integer(I4) :: i
    logical :: a44, a46, c44

    call bent ( wall, .true. )
    par%anchor_angle = 44.0_R8*PI/180.0_R8
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st )
    a44 = st%ok() .and. reg%ready
    if ( a44 ) a44 = all( reg%nodes%anchor )
    call Morph_Regression_Free ( reg )
    par%anchor_angle = 46.0_R8*PI/180.0_R8
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st )
    a46 = st%ok() .and. reg%ready
    if ( a46 ) a46 = .not. any( reg%nodes%anchor )
    if ( a46 ) call check ( on_vertices(reg, wall, .true., [ integer(I4) :: ]), &
                            'the octagon''s nodes are its vertices in chain order, one closed chain' )
    call Morph_Regression_Free ( reg )
    call bent ( wall, .false. )
    par%anchor_angle = 44.0_R8*PI/180.0_R8
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st )
    c44 = st%ok() .and. reg%ready
    if ( c44 ) c44 = .not. any( reg%nodes%anchor )
    call Morph_Regression_Free ( reg )
    call check ( .not. allocated(reg%nodes%x) .and. .not. allocated(reg%phi), 'freed: the nodes and the fields' )
    call check ( a44, 'an octagon, fluid outside: its 8 vertices anchors at 44 degrees' )
    call check ( a46, 'an octagon, fluid outside: no anchor at 46 degrees' )
    call check ( c44, 'an octagon, fluid inside (concave edges of the solid): no anchor at 44 degrees' )
  end subroutine angles


  subroutine refused ( wall, code, what, word )
    type(morph_wall2d_t), intent(in) :: wall
    integer(I4),          intent(in) :: code
    character(len=*),     intent(in) :: what, word
    type(morph_regression_t)   :: reg
    type(morph_ls_front_t)     :: fc
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)       :: st
    type(morph_reg_params_t)   :: par
    integer(I4) :: i
    call line_casing ( fc )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc )
    call check ( st%code == code .and. .not. reg%ready .and. index(st%message, word) > 0, 'refused: ' // what )
    call Morph_Regression_Free ( reg )
  end subroutine refused


  subroutine breaks ()
    type(morph_regression_t)   :: reg
    type(morph_wall2d_t)       :: wall
    type(morph_ls_front_t)     :: fc
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)       :: st
    type(morph_reg_params_t)   :: par
    integer(I4) :: i, v
    logical :: ok
    call grain_wall ( wall )
    call line_casing ( fc )
    wall%mat(17:) = 2
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc )
    ok = st%ok() .and. reg%ready
    if ( ok ) then
      v = reg%frontE%seg(2,16)
      ok = count( reg%frontE%brk ) == 1 .and. reg%frontE%brk(v) .and. all( reg%frontE%x(:,v) == [ 0.0_R8, RI ] )
    endif
    call check ( ok, 'a change of material at (0, 1/4): the one break of the front' )
    call Morph_Regression_Free ( reg )
  end subroutine breaks


  subroutine refusals ()
    type(morph_wall2d_t) :: w
    integer(I4) :: nv

    call grain_wall ( w )
    w%kind(3) = 3
    call refused ( w, MORPH_ERR_INPUT, 'a segment of kind 3 (INERT)', 'of kind' )
    call grain_wall ( w )
    w%mat(5) = 0
    call refused ( w, MORPH_ERR_INPUT, 'a material 0', 'of material' )
    call grain_wall ( w )
    w%seg(2,4) = 3
    call refused ( w, MORPH_ERR_INPUT, 'a vertex with two segments in', 'more than one segment' )
    call grain_wall ( w )
    w%x(1,10) = X0(1) + real(NBLK(1)*NBN-3, R8)*H
    call refused ( w, MORPH_ERR_INPUT, 'a wall vertex 2 nodes from the grid''s far edge', 'grid''s edge' )
    call grain_wall ( w )
    w%x(1,10) = X0(1) + 2.0_R8*H
    w%x(2,10) = 0.0_R8
    call refused ( w, MORPH_ERR_INPUT, 'a wall vertex within 3 nodes of the grid''s edge', 'grid''s edge' )
    call grain_wall ( w )
    nv = size(w%x,2)
    w%kind(nv-1) = MORPH_FACE_INHIBITED
    call refused ( w, MORPH_ERR_INPUT, 'a chain of nodes with an INHIBITED segment', 'INHIBITED' )
    call grain_wall ( w )
    w%seg(1,2) = nv + 5
    call refused ( w, MORPH_ERR_INPUT, 'a segment to a vertex that does not exist', 'does not exist' )
    call grain_wall ( w )
    deallocate( w%mat )
    allocate( w%mat(2) )
    w%mat = 1
    call refused ( w, MORPH_ERR_SHAPE, 'kind and mat of different lengths', 'the wall is not' )
  end subroutine refusals


  !> n ranks, block b on rank mod(3 b, n): phi0, phiP0, phi_I, cp0 and nmat of
  !> each rank's blocks and the nodes against one rank's.
  subroutine ranks ( n )
    integer(I4), intent(in) :: n
    type(morph_sim_world_t), target :: world
    type(morph_regression_t) :: r1
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc
    type(morph_exchange_serial_t) :: e1
    type(morph_reg_params_t) :: par
    type(morph_status_t)     :: st, st1
    integer(I4) :: own(NB), b, nbr(0:n-1), i
    logical     :: oks(0:n-1)

    do b = 1, NB
      own(b) = mod(3*b, n)
    enddo
    call grain_wall ( wall )
    call line_casing ( fc )
    call Morph_Regression_Init ( r1, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, e1, st1, casing=fc )
    call world%init ( n, st )
    oks = .false.
    nbr = -1
    !$omp parallel num_threads(n)
    block
      type(morph_exchange_sim_t) :: ex
      type(morph_regression_t)   :: rg
      type(morph_status_t)       :: s
      integer(I4) :: tt, k, k1
      logical     :: ok
      tt = 0
      !$ tt = omp_get_thread_num()
      ex%me = tt
      ex%world => world
      call Morph_Regression_Init ( rg, wall, NBN, NBLK, H, X0, own, par, mat_at, ex, s, casing=fc )
      ok = s%ok() .and. rg%ready
      if ( ok ) then
        do k = 1, size(rg%grid%blk)
          k1 = r1%grid%slot(rg%grid%blk(k))
          ok = ok .and. same(rg%phi0(:,:,k), r1%phi0(:,:,k1)) .and. same(rg%phiP0(:,:,k), r1%phiP0(:,:,k1)) &
                  .and. same(rg%phiI(:,:,k), r1%phiI(:,:,k1)) .and. same(rg%cpt(:,:,k), r1%cpt(:,:,k1)) &
                  .and. all( rg%cps(:,:,k) == r1%cps(:,:,k1) ) .and. all( rg%nmat(:,:,k) == r1%nmat(:,:,k1) )
        enddo
        ok = ok .and. rg%nodes%nn == r1%nodes%nn
        if ( ok ) ok = same(rg%nodes%x, r1%nodes%x) .and. all( rg%nodes%u == r1%nodes%u ) .and. &
                       all( rg%nodes%anchor .eqv. r1%nodes%anchor )
        nbr(tt) = size(rg%grid%blk)
      endif
      oks(tt) = ok
      call Morph_Regression_Free ( rg )
    end block
    !$omp end parallel
    call check ( st%ok() .and. st1%ok() .and. all( oks ) .and. sum(nbr) == count(r1%grid%active), &
                 achar(48+n) // ' simulated ranks: each rank''s blocks and the nodes have the bits of one rank' )
    call Morph_Regression_Free ( r1 )
  end subroutine ranks


  !> The nodes are the wall's vertices 1, 2, ... in order, bit for bit (one
  !> chain from vertex 1, closed or not), anchors exactly at the vertices listed.
  logical function on_vertices ( reg, wall, closed, anchors )
    type(morph_regression_t), intent(in) :: reg
    type(morph_wall2d_t),     intent(in) :: wall
    logical,                  intent(in) :: closed
    integer(I4),              intent(in) :: anchors(:)
    integer(I4) :: q
    on_vertices = reg%nodes%nch == 1 .and. reg%nodes%nn == size(wall%x,2)
    if ( on_vertices ) on_vertices = reg%nodes%closed(1) .eqv. closed
    if ( .not. on_vertices ) return
    do q = 1, reg%nodes%nn
      on_vertices = on_vertices .and. same(reg%nodes%x(:,q:q), wall%x(:,q:q)) .and. &
                    ( reg%nodes%anchor(q) .eqv. any( anchors == q ) )
    enddo
  end function on_vertices


  logical function same ( a, b )
    real(R8), intent(in) :: a(:,:), b(:,:)
    same = all( transfer(a, 0_I8, size(a)) == transfer(b, 0_I8, size(b)) )
  end function same

end program test_morph_regression_init

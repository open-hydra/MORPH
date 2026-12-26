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
!>   * The extension where an end sits on an inert body, far ends and phi0
!>     from the geometry (walls of slope 3:4, so that the unit tangents are
!>     (+-3/5, +-4/5) and the nodes 13/32 from an end are exact). The
!>     propellant's wedge at 126.87 degrees: a notch on the plane y = 0,
!>     both ends (the far ends straight below the ends, phi0 beside the plane
!>     the distance from the end), an end face leaning out on the casing; a
!>     burning face flush with the plane (180 degrees); at 53.13 degrees, at
!>     the corner of two planes and on no body: the line of the end segment,
!>     the bits of the start without bodies; an end at a corner of the
!>     casing, the chain's start and its end: the segment on the
!>     propellant's side; the thresholds: w.d = 2**(-26) and 2**(-25) less
!>     a rounding, w.rp = -+2**(-26), a body ONBODY h from the end and
!>     beyond that, a corner of the casing ONBODY h from the end.
!>   * The refusals, each with its code, reg not ready; planes that the
!>     inert field refuses, through the start.
!>   * What the start keeps for the steps that follow: the chains, the
!>     node -> wall vertex map, the end faces, the nodes' places, the trees,
!>     the bodies with their flags and the held nodes, on the notch numbered
!>     from either end and on a closed square; a start on a started
!>     regression and after a refused one, with no free between; the
!>     refusals of the two flags.
!>   * The wall from a mesh one cell thick (Morph_Regression_Wall_Build), its
!>     block vertices and the start holding them: the
!>     grain in units 5/128 as three blocks joined by 101 records, in a wedge
!>     whose sides are at (cos, sin) = (4/5, -+3/5), so that r is exact, and
!>     in a slab: the wall in the mesh's order (vertices by global node,
!>     segments by wall face) bit for bit, each vertex's nodes on the two
!>     sides at its place, the ends on the fixed surfaces, wedge and slab the
!>     same bits, a rate 0 INHIBITED; the start on it: its nodes the grain's
!>     path in chain order, phi0 exact at two nodes; the half grain: the
!>     plane x = 0 at its end. Its refusals, each with an input only it
!>     rejects.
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
  use Morph_AABB,          only: Morph_AABB_Nearest
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
  use Morph_Regression
  use Morph_Domain_m,      only: morph_domain_t
  use Morph_Surface_Types
  use Morph_Surface,       only: Morph_Surface_Build
  use Morph_Regression_Wall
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
  !> a tilted plane's normal from Morph_Surface_Build's eigenvectors (Jacobi
  !> rotations), then made unit in 2-D: a few rounding errors of 1e-16
  real(R8),    parameter :: TOL_N   = 1.0e-14_R8
  !> an extension's far end p + Lext e with e not along an axis: two
  !> roundings at a magnitude under 4, 2 * 4.5e-16
  real(R8),    parameter :: TOL_Q   = 1.0e-15_R8
  !> the module's ONBODY: an end on a body within this, in h
  real(R8),    parameter :: ONB     = 1.0e-3_R8

  integer(I4) :: nfail, n

  nfail = 0
  write(*,'(A)') '== Morph regression start =='
  call grain ()
  call angles ()
  call breaks ()
  call obtuse_planes ()
  call obtuse_casing ()
  call obtuse_thresholds ()
  call refusals ()
  call plane_refusals ()
  call kept ()
  call from_mesh ()
  call wall_refusals ()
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


  !> The chain a -> b of n segments (and on to c with n more), BURNING,
  !> material 1, its ends and its corner at a, b and c bit for bit.
  subroutine face ( wall, n, a, b, c )
    type(morph_wall2d_t), intent(out) :: wall
    integer(I4),          intent(in)  :: n
    real(R8),             intent(in)  :: a(2), b(2)
    real(R8), optional,   intent(in)  :: c(2)
    integer(I4) :: k, nv
    nv = n + 1
    if ( present(c) ) nv = 2*n + 1
    allocate( wall%x(2,nv), wall%seg(2,nv-1), wall%kind(nv-1), wall%mat(nv-1) )
    do k = 0, n
      wall%x(:,k+1) = a + (b - a)*(real(k, R8)/real(n, R8))
    enddo
    wall%x(:,1)   = a
    wall%x(:,n+1) = b
    if ( present(c) ) then
      do k = 1, n
        wall%x(:,n+1+k) = b + (c - b)*(real(k, R8)/real(n, R8))
      enddo
      wall%x(:,nv) = c
    endif
    do k = 1, nv - 1
      wall%seg(:,k) = [ k, k + 1 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine face


  !> The start on wall with M = 16 (the nodes 13/32 from an end in the band)
  !> and the bodies given.
  subroutine started ( reg, wall, ok, fc, pp, pn )
    type(morph_regression_t), intent(inout) :: reg
    type(morph_wall2d_t),     intent(in)    :: wall
    logical,                  intent(out)   :: ok
    type(morph_ls_front_t), optional, intent(in) :: fc
    real(R8),               optional, intent(in) :: pp(:,:), pn(:,:)
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)          :: st
    type(morph_reg_params_t)      :: par
    integer(I4) :: i
    par%M = 16.0_R8
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 casing=fc, plane_p=pp, plane_n=pn )
    ok = st%ok() .and. reg%ready
  end subroutine started


  !> The far end of the extension at the start (last false) or at the end of
  !> the one open chain of reg: the extensions follow front0 in the extended
  !> front, the start's before the end's.
  function far ( reg, last ) result ( q )
    type(morph_regression_t), intent(in) :: reg
    logical,                  intent(in) :: last
    real(R8) :: q(2)
    integer(I4) :: s
    q = ieee_value(1.0_R8, ieee_positive_inf)
    if ( reg%frontE%ns /= reg%front0%ns + 2 ) return
    if ( last ) then
      s = reg%frontE%ns
      if ( reg%frontE%next(s) == 0 ) q = reg%frontE%x(:,reg%frontE%seg(2,s))
    else
      s = reg%front0%ns + 1
      if ( reg%frontE%prev(s) == 0 ) q = reg%frontE%x(:,reg%frontE%seg(1,s))
    endif
  end function far


  !> Lext at the end p with m_off = t0 = 0 (the module header).
  real(R8) function lext ( p ) result ( le )
    real(R8), intent(in) :: p(2)
    real(R8) :: bx, by, cx, cy, rr, dx, dy
    bx = X0(1) + real(NBLK(1)*NBN-1, R8)*H
    by = X0(2) + real(NBLK(2)*NBN-1, R8)*H
    cx = X0(1) + 0.5_R8*(bx - X0(1))
    cy = X0(2) + 0.5_R8*(by - X0(2))
    rr = 0.5_R8*sqrt((bx - X0(1))*(bx - X0(1)) + (by - X0(2))*(by - X0(2)))
    dx = p(1) - cx
    dy = p(2) - cy
    le = (sqrt(dx*dx + dy*dy) + rr) + (0.0_R8 + 0.0_R8)
  end function lext


  !> The extended fronts of two starts: the same vertices, bit for bit.
  logical function same_front ( a, b )
    type(morph_regression_t), intent(in) :: a, b
    same_front = a%ready .and. b%ready
    if ( .not. same_front ) return
    same_front = a%frontE%nv == b%frontE%nv .and. a%frontE%ns == b%frontE%ns
    if ( .not. same_front ) return
    same_front = all( a%frontE%x == b%frontE%x ) .and. all( a%frontE%seg == b%frontE%seg )
  end function same_front


  !> phi0 at the node (x, y); huge where the node is not in the band.
  real(R8) function phi0_at ( reg, x, y ) result ( v )
    type(morph_regression_t), intent(in) :: reg
    real(R8),                 intent(in) :: x, y
    integer(I4) :: i, j, k
    v = huge(1.0_R8)
    call at ( reg, x, y, i, j, k )
    if ( k > 0 ) v = reg%phi0(i,j,k)
  end function phi0_at


  !> Ends on planes. A notch on the plane y = 0 (the propellant above it):
  !> from (3/8, 0) up to (0, 1/2) and down to (-3/8, 0), the gas inside; at
  !> both ends the propellant's wedge between the flank and the plane is
  !> 126.87 degrees (cos = -3/5).
  subroutine obtuse_planes ()
    type(morph_regression_t) :: reg, ref
    type(morph_wall2d_t)     :: wall
    real(R8) :: pa(2), pb(2), pp(2,1), pn(2,1), p2(2,2), n2(2,2)
    logical  :: ok, okr

    pa = [ 0.375_R8, 0.0_R8 ]
    pb = [ -0.375_R8, 0.0_R8 ]
    call face ( wall, 5, pa, [ 0.0_R8, 0.5_R8 ], pb )
    pp(:,1) = [ 0.25_R8, 0.0_R8 ]
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    call started ( reg, wall, ok, pp=pp, pn=pn )
    call check ( ok, 'a notch on the plane y = 0 (wedges of 126.87 degrees): started' )
    if ( ok ) then
      call check ( all( far(reg, .false.) == [ pa(1), pa(2) - lext(pa) ] ) .and. &
                   all( far(reg, .true.)  == [ pb(1), pb(2) - lext(pb) ] ), &
                   'the notch: both extensions along the plane''s normal out, to (+-3/8, -Lext), bit for bit' )
      call check ( phi0_at(reg, 0.75_R8, 0.15625_R8) == -0.40625_R8 .and. &
                   phi0_at(reg, -0.75_R8, 0.15625_R8) == -0.40625_R8, &
                   'the notch: phi0 at (+-3/4, 5/32) = -13/32, the distance from the end (63/160 from its flank''s line)' )
      call check ( abs(phi0_at(reg, 0.3125_R8, 0.34375_R8) + 0.15625_R8) <= 1.0e-15_R8, &
                   'the notch: phi0 at (5/16, 11/32) = -5/32, from the flank' )
      call check ( abs(phi0_at(reg, 0.0_R8, 0.125_R8) - 0.225_R8) <= 1.0e-15_R8, &
                   'the notch: phi0 at (0, 1/8) = 9/40, the gas' )
    endif
    pn(:,1) = [ 0.0_R8, 3.0_R8 ]
    call started ( ref, wall, okr, pp=pp, pn=pn )
    call check ( ok .and. okr .and. same_front(reg, ref), 'the notch: a normal of length 3, the same extended front' )

    ! a burning face flush with the plane: from (1/4, 0) to (-1/4, 0), the propellant above
    pa = [ 0.25_R8, 0.0_R8 ]
    pb = [ -0.25_R8, 0.0_R8 ]
    call face ( wall, 4, pa, pb )
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    call started ( reg, wall, ok, pp=pp, pn=pn )
    call check ( ok, 'a burning face flush with the plane y = 0: started' )
    if ( ok ) then
      call check ( all( far(reg, .false.) == [ pa(1), pa(2) - lext(pa) ] ) .and. &
                   all( far(reg, .true.)  == [ pb(1), pb(2) - lext(pb) ] ), &
                   'the flush face: both extensions along the plane''s normal out, to (+-1/4, -Lext), bit for bit' )
      call check ( phi0_at(reg, -0.625_R8, 0.15625_R8) == -0.40625_R8 .and. &
                   phi0_at(reg, 0.625_R8, 0.15625_R8) == -0.40625_R8, &
                   'the flush face: phi0 at (+-5/8, 5/32) = -13/32, the distance from the end (5/32 from the face''s line)' )
    endif

    ! the corner of two planes, y = 0 then x = 0 (the propellant in x > 0, y > 0): the chain from (3/8, 1/2) ends at the
    ! corner with the propellant on its side of the plane x = 0, a wedge of 36.87 degrees; the plane y = 0 beyond the
    ! corner would give 126.87
    pa = [ 0.375_R8, 0.5_R8 ]
    pb = [ 0.0_R8, 0.0_R8 ]
    call face ( wall, 5, pa, pb )
    p2(:,1) = [ 0.25_R8, 0.0_R8 ]
    n2(:,1) = [ 0.0_R8, 1.0_R8 ]
    p2(:,2) = [ 0.0_R8, 0.25_R8 ]
    n2(:,2) = [ 1.0_R8, 0.0_R8 ]
    call started ( reg, wall, ok, pp=p2, pn=n2 )
    call started ( ref, wall, okr )
    call check ( ok .and. okr .and. same_front(reg, ref), &
                 'an end at the corner of two planes: the plane nearer to the wall bounds the wedge (36.87 degrees), straight' )
    p2(:,:) = p2(:,[ 2, 1 ])
    n2(:,:) = n2(:,[ 2, 1 ])
    call started ( reg, wall, ok, pp=p2, pn=n2 )
    call check ( ok .and. okr .and. same_front(reg, ref), 'the two planes in the other order: straight' )
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( ref )
  end subroutine obtuse_planes


  !> The casing from a through the corner b to c, the propellant on its left.
  subroutine corner_casing ( fc, a, b, c )
    type(morph_ls_front_t), intent(out) :: fc
    real(R8),               intent(in)  :: a(2), b(2), c(2)
    type(morph_status_t) :: st
    call Morph_LS_Front_Init ( reshape([ a, b, c ], [2,3]), reshape([ 1, 2, 2, 3 ], [2,2]), fc, st )
  end subroutine corner_casing


  !> Ends on the casing r = 3/4 (the propellant below) and at a corner of a
  !> casing of two segments.
  subroutine obtuse_casing ()
    type(morph_regression_t) :: reg, ref
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc
    real(R8) :: pa(2), pb(2), le
    logical  :: ok, okr

    ! an end face leaning out: from (1/2, 3/4) on the casing down to (7/8, 1/4), the propellant on its left side in x;
    ! the wedge between the face and the casing 126.87 degrees; the other end on no body
    pa = [ XE, RC ]
    pb = [ 0.875_R8, RI ]
    call face ( wall, 5, pa, pb )
    call line_casing ( fc )
    call started ( reg, wall, ok, fc=fc )
    call check ( ok, 'an end face leaning out on the casing (126.87 degrees): started' )
    if ( ok ) then
      call check ( all( far(reg, .false.) == [ pa(1), pa(2) + lext(pa) ] ), &
                   'the face leaning out: the extension along the casing''s normal out, to (1/2, 3/4 + Lext), bit for bit' )
      call check ( phi0_at(reg, 0.125_R8, 0.59375_R8) == -0.40625_R8, &
                   'the face leaning out: phi0 at (1/8, 19/32) = -13/32, the distance from the end' )
      le = lext(pb)
      call check ( all( abs(far(reg, .true.) - [ pb(1) + le*0.6_R8, pb(2) - le*0.8_R8 ]) <= TOL_Q ), &
                   'the face leaning out: its end on no body, the extension on the line of the end segment' )
    endif
    ! leaning in: down to (1/8, 1/4), the wedge 53.13 degrees
    call face ( wall, 5, pa, [ 0.125_R8, RI ] )
    call started ( reg, wall, ok, fc=fc )
    call started ( ref, wall, okr )
    call check ( ok .and. okr .and. same_front(reg, ref), &
                 'an end face leaning in (53.13 degrees): the extended front of the start without the casing, bit for bit' )

    ! the chain's start at a corner of the casing: the casing along r = 3/4 to (1/2, 3/4), then up along (-4/5, 3/5);
    ! the face straight down from the corner, the propellant in x < 1/2: its wedge to the second segment 126.87 degrees
    ! (the first segment ends at the corner, on the gas side)
    pb = [ XE, RI ]
    call face ( wall, 4, pa, pb )
    call corner_casing ( fc, [ 2.0_R8, RC ], pa, [ XE - 2.4_R8, RC + 1.8_R8 ] )
    call started ( reg, wall, ok, fc=fc )
    le = lext(pa)
    if ( ok ) ok = all( abs(far(reg, .false.) - [ pa(1) + le*0.6_R8, pa(2) + le*0.8_R8 ]) <= TOL_Q )
    call check ( ok, 'the chain''s start at a corner of the casing: the normal out of the segment on the propellant''s side' )
    ! the chain's end at a corner: the casing down along (-4/5, -3/5) to (1/2, 3/4), then along r = 3/4; the face
    ! straight up to the corner, the propellant in x > 1/2: its wedge to the first segment 126.87 degrees
    call face ( wall, 4, pb, pa )
    call corner_casing ( fc, [ XE + 2.4_R8, RC + 1.8_R8 ], pa, [ -2.0_R8, RC ] )
    call started ( reg, wall, ok, fc=fc )
    if ( ok ) ok = all( abs(far(reg, .true.) - [ pa(1) - le*0.6_R8, pa(2) + le*0.8_R8 ]) <= TOL_Q ) .and. &
                   all( far(reg, .false.) == [ pb(1), pb(2) - lext(pb) ] )
    call check ( ok, 'the chain''s end at a corner of the casing: the normal out of the segment on the propellant''s side' )
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( ref )
  end subroutine obtuse_casing


  !> The thresholds. OBTUSE: a face that ends on the plane y = 0 at
  !> (1/4, 0), its end segment from (1/4 + dx, 1/4): w.d = 4 dx bit for bit
  !> (the segment's length rounds to 1/4), 2**(-26) with dx = 2**(-28), which
  !> is not above the threshold, and 2**(-25) (1 - 2**(-51)) with
  !> dx = 2**(-27); then w.rp at the threshold on a flush face. ONBODY: the notch's left flank with the plane, then a
  !> casing, ONBODY h under its end and farther.
  subroutine obtuse_thresholds ()
    type(morph_regression_t) :: reg, ref
    type(morph_wall2d_t)     :: wall
    type(morph_ls_front_t)   :: fc
    type(morph_status_t)     :: st
    real(R8) :: pa(2), pb(2), pp(2,1), pn(2,1), dx, le
    logical  :: ok, okr

    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    pp(:,1) = [ 0.0_R8, 0.0_R8 ]
    pb = [ 0.25_R8, 0.0_R8 ]
    dx = 2.0_R8**(-28)
    call face ( wall, 1, [ pb(1) + 2.0_R8*dx, 0.5_R8 ], [ pb(1) + dx, 0.25_R8 ], pb )
    call started ( reg, wall, ok, pp=pp, pn=pn )
    call started ( ref, wall, okr )
    call check ( ok .and. okr .and. same_front(reg, ref), 'a wedge with w.d = 2**(-26), the threshold: straight' )
    dx = 2.0_R8**(-27)
    call face ( wall, 1, [ pb(1) + 2.0_R8*dx, 0.5_R8 ], [ pb(1) + dx, 0.25_R8 ], pb )
    call started ( reg, wall, ok, pp=pp, pn=pn )
    if ( ok ) ok = all( far(reg, .true.) == [ pb(1), pb(2) - lext(pb) ] )
    call check ( ok, 'a wedge with w.d = 2**(-25) (1 - 2**(-51)): along the plane''s normal out' )
    ! a face flush with the plane within the threshold: its end segment from (1/2, -dx) to (1/4, 0), dx = 2**(-28). Along
    ! the plane onward from the end w.rp = -2**(-26), within the threshold: the plane goes on along the wall's line;
    ! back from the end w.rp = 2**(-26), not above the threshold: not on the propellant's side
    dx = 2.0_R8**(-28)
    call face ( wall, 1, [ 0.75_R8, -2.0_R8*dx ], [ 0.5_R8, -dx ], pb )
    call started ( reg, wall, ok, pp=pp, pn=pn )
    if ( ok ) ok = all( far(reg, .true.) == [ pb(1), pb(2) - lext(pb) ] )
    call check ( ok, 'a face flush with the plane within the threshold (w.rp = -+2**(-26)): along the plane''s normal out' )

    pa = [ 0.0_R8, 0.5_R8 ]
    pb = [ -0.375_R8, 0.0_R8 ]
    call face ( wall, 5, pa, pb )
    call started ( ref, wall, okr )
    pp(:,1) = [ 0.0_R8, -(ONB*H) ]
    call started ( reg, wall, ok, pp=pp, pn=pn )
    if ( ok ) ok = all( far(reg, .true.) == [ pb(1), pb(2) - lext(pb) ] )
    call check ( ok, 'the plane ONBODY h under the end: the end is on it' )
    pp(:,1) = [ 0.0_R8, ONB*H ]
    call started ( reg, wall, ok, pp=pp, pn=pn )
    if ( ok ) ok = all( far(reg, .true.) == [ pb(1), pb(2) - lext(pb) ] )
    call check ( ok, 'the plane ONBODY h above the end: the end is on it' )
    pp(:,1) = [ 0.0_R8, -nearest(ONB*H, 1.0_R8) ]
    call started ( reg, wall, ok, pp=pp, pn=pn )
    call check ( ok .and. okr .and. same_front(reg, ref), 'the plane one rounding farther under the end: not on it, straight' )
    pp(:,1) = [ 0.0_R8, 0.125_R8 ]
    call started ( reg, wall, ok, pp=pp, pn=pn )
    call check ( ok .and. okr .and. same_front(reg, ref), 'the end 1/8 beyond the plane: not on it, straight' )
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, -(ONB*H), -2.0_R8, -(ONB*H) ], [2,2]), reshape([ 2, 1 ], [2,1]), fc, st )
    call started ( reg, wall, ok, fc=fc )
    if ( ok ) ok = all( far(reg, .true.) == [ pb(1), pb(2) - lext(pb) ] )
    call check ( ok, 'the casing ONBODY h under the end: the end is on it' )
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, -2.0_R8*(ONB*H), -2.0_R8, -2.0_R8*(ONB*H) ], [2,2]), &
                               reshape([ 2, 1 ], [2,1]), fc, st )
    call started ( reg, wall, ok, fc=fc )
    call check ( ok .and. okr .and. same_front(reg, ref), 'the casing 2 ONBODY h under the end: not on it, straight' )
    ! a corner of the casing ONBODY h from the end, bit for bit: the end is on both segments and on the corner, so the
    ! segment that ends (or starts) at the corner gives no direction toward it. The corner at (1/2, 0), the face below it
    ! from (1/2, -ONBODY h): at the chain's start with the casing of the corner scenes moved down to r = 0, then at its end
    pa = [ XE, -(ONB*H) ]
    pb = [ XE, -0.25_R8 ]
    le = lext(pa)
    call face ( wall, 2, pa, pb )
    call corner_casing ( fc, [ 2.0_R8, 0.0_R8 ], [ XE, 0.0_R8 ], [ XE - 2.4_R8, 1.8_R8 ] )
    call started ( reg, wall, ok, fc=fc )
    if ( ok ) ok = all( abs(far(reg, .false.) - [ pa(1) + le*0.6_R8, pa(2) + le*0.8_R8 ]) <= TOL_Q )
    call check ( ok, 'the chain''s start ONBODY h from a corner of the casing: no direction toward the corner' )
    call face ( wall, 2, pb, pa )
    call corner_casing ( fc, [ XE + 2.4_R8, 1.8_R8 ], [ XE, 0.0_R8 ], [ -2.0_R8, 0.0_R8 ] )
    call started ( reg, wall, ok, fc=fc )
    if ( ok ) ok = all( abs(far(reg, .true.) - [ pa(1) - le*0.6_R8, pa(2) + le*0.8_R8 ]) <= TOL_Q )
    call check ( ok, 'the chain''s end ONBODY h from a corner of the casing: no direction toward the corner' )
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Free ( ref )
  end subroutine obtuse_thresholds


  !> Planes that the inert field refuses, through the start: the extension
  !> does not read them.
  subroutine plane_refusals ()
    type(morph_regression_t)      :: reg
    type(morph_wall2d_t)          :: wall
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)          :: st
    type(morph_reg_params_t)      :: par
    real(R8) :: pp(2,1), pn(2,1), p3(2,2), q3(3,1), q1(1,1)
    integer(I4) :: i

    call face ( wall, 5, [ 0.0_R8, 0.5_R8 ], [ -0.375_R8, 0.0_R8 ] )
    pp(:,1) = [ 0.0_R8, 0.0_R8 ]
    pn(:,1) = [ 0.0_R8, 0.0_R8 ]
    p3 = 0.0_R8
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, plane_p=pp, plane_n=pn )
    call check ( st%code == MORPH_ERR_INPUT .and. .not. reg%ready .and. index(st%message, 'length zero') > 0, &
                 'refused: a plane on the end with a normal of length zero' )
    call Morph_Regression_Free ( reg )
    pn(:,1) = [ 0.0_R8, 1.0_R8 ]
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, plane_p=p3, plane_n=pn )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, 'not (2, n)') > 0, &
                 'refused: two plane points and one normal' )
    call Morph_Regression_Free ( reg )
    p3(:,1) = [ 0.0_R8, 1.0_R8 ]
    p3(:,2) = [ 0.0_R8, 1.0_R8 ]
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, plane_p=pp, plane_n=p3 )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, 'not (2, n)') > 0, &
                 'refused: one plane point and two normals' )
    call Morph_Regression_Free ( reg )
    q1 = 1.0_R8
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, plane_p=q1, plane_n=q1 )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, 'not (2, n)') > 0, &
                 'refused: plane points and normals of one coordinate' )
    call Morph_Regression_Free ( reg )
    q3 = 0.0_R8
    q3(2,1) = 1.0_R8
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, plane_p=q3, plane_n=q3 )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, 'not (2, n)') > 0, &
                 'refused: plane points and normals of three coordinates' )
    call Morph_Regression_Free ( reg )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, plane_p=pp )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, 'go together') > 0, &
                 'refused: plane points without normals' )
    call Morph_Regression_Free ( reg )
  end subroutine plane_refusals


  !> A square of gas in the propellant, corners (-1/4, 0) and (1/4, 1/2):
  !> one closed chain of 32 segments, counter-clockwise (the fluid on the
  !> left).
  subroutine square ( wall )
    type(morph_wall2d_t), intent(out) :: wall
    real(R8)    :: c(2,5)
    integer(I4) :: k, m, q
    c = reshape([ -0.25_R8, 0.0_R8,  0.25_R8, 0.0_R8,  0.25_R8, 0.5_R8,  -0.25_R8, 0.5_R8,  -0.25_R8, 0.0_R8 ], [2,5])
    allocate( wall%x(2,32), wall%seg(2,32), wall%kind(32), wall%mat(32) )
    q = 0
    do k = 1, 4
      do m = 0, 7
        q = q + 1
        wall%x(:,q)   = c(:,k) + (c(:,k+1) - c(:,k))*(real(m, R8)/8.0_R8)
        wall%seg(:,q) = [ q, mod(q, 32) + 1 ]
      enddo
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
  end subroutine square


  !> What the start keeps for the steps that follow (the module header): the
  !> chains, the node -> wall vertex map, the end faces, the nodes' places,
  !> the trees, the bodies with their flags, the held nodes; a start frees
  !> the regression first; the refusals of the two flags.
  subroutine kept ()
    type(morph_regression_t)      :: reg
    type(morph_wall2d_t)          :: wall, wrev
    type(morph_ls_front_t)        :: fc
    type(morph_exchange_serial_t) :: ex
    type(morph_status_t)          :: st
    type(morph_reg_params_t)      :: par
    real(R8)    :: pp(2,1), pn(2,1), t, qx, qy, d2
    logical     :: hv(11), ok
    integer(I4) :: i, k, s

    ! the notch of obtuse_planes: one open chain of 10 segments, 11 nodes; its plane a mirror, its apex held
    call face ( wall, 5, [ 0.375_R8, 0.0_R8 ], [ 0.0_R8, 0.5_R8 ], [ -0.375_R8, 0.0_R8 ] )
    pp(:,1) = [ 0.25_R8, 0.0_R8 ]
    pn(:,1) = [ 0.0_R8, 3.0_R8 ]
    par%M = 16.0_R8
    hv = .false.
    hv(6) = .true.
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true. ], hold_vertex=hv )
    ok = st%ok() .and. reg%ready
    call check ( ok, 'the notch with a mirror plane and its apex held: started' )
    if ( ok ) then
      ok = reg%nch == 1 .and. size(reg%cfirst) == 2 .and. size(reg%cseg) == 10 .and. size(reg%cclosed) == 1
      if ( ok ) ok = all( reg%cfirst == [ 1, 11 ] ) .and. all( reg%cseg == [ (k, k = 1, 10) ] ) .and. .not. reg%cclosed(1)
      call check ( ok, 'kept: one open chain, the 10 segments in order' )
      ok = size(reg%vmap) == 11 .and. all( shape(reg%x_ref) == [ 2, 11 ] )
      if ( ok ) ok = all( reg%vmap == [ (k, k = 1, 11) ] ) .and. all( reg%x_ref == wall%x ) .and. all( reg%nodes%x == reg%x_ref )
      call check ( ok, 'kept: node n on wall vertex n; x_ref the nodes'' places, bit for bit' )
      ok = all( shape(reg%end_face) == [ 2, 1 ] )
      if ( ok ) ok = all( reg%end_face(:,1) == [ 1, 10 ] )
      call check ( ok, 'kept: the end faces, segments 1 and 10' )
      ok = size(reg%hold) == 11
      if ( ok ) ok = count( reg%hold ) == 1 .and. reg%hold(6)
      call check ( ok, 'kept: the node of the held vertex, and no other' )
      ok = all( shape(reg%plane_p) == [ 2, 1 ] ) .and. all( shape(reg%plane_n) == [ 2, 1 ] ) .and. size(reg%plane_mirror) == 1
      if ( ok ) ok = all( reg%plane_p == pp ) .and. all( reg%plane_n == pn ) .and. reg%plane_mirror(1) .and. .not. reg%has_casing
      call check ( ok, 'kept: the plane as given (its normal of length 3), a mirror; no casing' )
      ok = reg%front0%ns == 10
      if ( ok ) then
        do k = 1, 10
          ok = ok .and. all( reg%front0%x(:,reg%front0%seg(1,k)) == wall%x(:,wall%seg(1,k)) ) &
                  .and. all( reg%front0%x(:,reg%front0%seg(2,k)) == wall%x(:,wall%seg(2,k)) )
        enddo
      endif
      call check ( ok, 'kept: segment s of front0 is the wall''s segment s' )
      ! beyond the right end the nearest point of front0 and of the wall front is the end itself, (3/8, 0)
      call Morph_AABB_Nearest ( reg%tree0, reg%front0, 0.75_R8, 0.15625_R8, s, t, qx, qy, d2 )
      ok = s == 1 .and. qx == 0.375_R8 .and. qy == 0.0_R8 .and. d2 == 0.1650390625_R8
      call Morph_AABB_Nearest ( reg%treeW, reg%frontW, -0.75_R8, 0.15625_R8, s, t, qx, qy, d2 )
      call check ( ok .and. s == 10 .and. qx == -0.375_R8 .and. qy == 0.0_R8 .and. d2 == 0.1650390625_R8, &
                   'kept: the trees of front0 and of the wall front (the nearest point of (+-3/4, 5/32): the end)' )
    endif

    ! a second start on the started regression, no free between: the same wall, its vertices numbered and its
    ! segments stored from the other end (vertex v the old 12 - v, segment j the old 11 - j); the old vertex 9 held
    wrev = wall
    wrev%x = wall%x(:, [ (12 - k, k = 1, 11) ])
    do k = 1, 10
      wrev%seg(:,k) = [ k + 1, k ]
    enddo
    hv = .false.
    hv(3) = .true.
    call Morph_Regression_Init ( reg, wrev, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, hold_vertex=hv )
    ok = st%ok() .and. reg%ready
    call check ( ok, 'a second start with no free between: started' )
    if ( ok ) then
      ok = reg%nch == 1 .and. size(reg%cseg) == 10 .and. size(reg%vmap) == 11 .and. all( shape(reg%x_ref) == [ 2, 11 ] )
      if ( ok ) ok = all( reg%cseg == [ (11 - k, k = 1, 10) ] ) .and. all( reg%end_face(:,1) == [ 10, 1 ] )
      call check ( ok, 'kept: segments stored from the other end, the chain from its open start; its end faces 10 and 1' )
      if ( ok ) ok = all( reg%vmap == [ (12 - k, k = 1, 11) ] ) .and. all( reg%x_ref == wall%x )
      call check ( ok, 'kept: vertices numbered from the other end, node n on vertex 12 - n, x_ref in chain order' )
      ok = size(reg%hold) == 11 .and. size(reg%plane_mirror) == 1
      if ( ok ) ok = count( reg%hold ) == 1 .and. reg%hold(9) .and. .not. reg%plane_mirror(1)
      call check ( ok, 'kept: the held vertex 3 is node 9; without the mirror flags the plane inert' )
    endif

    ! a start refused on a started regression, then a start after the refused one, no free between
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, plane_p=pp )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready, 'a start refused on a started regression: not ready' )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st )
    ok = st%ok() .and. reg%ready
    if ( ok ) ok = size(reg%plane_p,2) == 0 .and. size(reg%plane_n,2) == 0 .and. size(reg%plane_mirror) == 0 &
                   .and. size(reg%hold) == 11 .and. .not. any( reg%hold )
    call check ( ok, 'a start after a refused one with no free between: started, no plane kept, no node held' )

    ! a closed chain inside a casing, a vertex held
    call square ( wrev )
    call line_casing ( fc )
    call Morph_Regression_Init ( reg, wrev, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc, &
                                 hold_vertex=[ (k == 1, k = 1, 32) ] )
    ok = st%ok() .and. reg%ready
    call check ( ok, 'a square of gas inside a casing, its first vertex held: started' )
    if ( ok ) then
      ok = reg%nch == 1 .and. size(reg%vmap) == 32 .and. size(reg%hold) == 32
      if ( ok ) ok = reg%cclosed(1) .and. all( reg%end_face == 0 ) .and. all( reg%vmap == [ (k, k = 1, 32) ] ) &
                     .and. count( reg%hold ) == 1 .and. reg%hold(1)
      call check ( ok, 'kept: a closed chain, no end face, its first vertex held' )
      ok = reg%has_casing .and. reg%casing%ns == 1 .and. size(reg%plane_mirror) == 0
      if ( ok ) ok = all( reg%casing%x == fc%x ) .and. all( reg%casing%seg == fc%seg )
      call check ( ok, 'kept: the casing as given, no plane' )
    endif
    call Morph_Regression_Free ( reg )
    call check ( .not. reg%ready .and. reg%nch == 0 .and. .not. reg%has_casing .and. .not. allocated(reg%cseg) &
                 .and. .not. allocated(reg%hold) .and. .not. allocated(reg%plane_p), 'freed: nothing kept' )

    ! the refusals of the two flags
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 plane_mirror=[ .true. ] )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, 'without planes') > 0, &
                 'refused: mirror flags without planes' )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 plane_p=pp, plane_n=pn, plane_mirror=[ .true., .false. ] )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, '2 mirror flags for 1') > 0, &
                 'refused: two mirror flags for one plane' )
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, &
                                 hold_vertex=[ (.false., k = 1, 12) ] )
    call check ( st%code == MORPH_ERR_SHAPE .and. .not. reg%ready .and. index(st%message, '12 hold_vertex flags for 11') > 0, &
                 'refused: 12 hold flags for 11 wall vertices' )
    hv = .false.
    hv(1) = .true.
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, hold_vertex=hv )
    call check ( st%code == MORPH_ERR_INPUT .and. .not. reg%ready .and. index(st%message, 'open end of chain 1') > 0, &
                 'refused: the vertex at the open start of a chain held' )
    hv = .false.
    hv(11) = .true.
    call Morph_Regression_Init ( reg, wall, NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, hold_vertex=hv )
    call check ( st%code == MORPH_ERR_INPUT .and. .not. reg%ready .and. index(st%message, 'open end of chain 1') > 0, &
                 'refused: the vertex at the open end of a chain held' )
    call Morph_Regression_Free ( reg )
  end subroutine kept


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


  !> n ranks, block b on rank mod(5 b, n): phi0, phiP0, phi_I, cp0 and nmat of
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
      own(b) = mod(5*b, n)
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


  !> 3-D node (l, m) of layer k, in units U = 5/128 (x = l U, r = m U): the
  !> wedge's sides at (cos, sin) = (4/5, -+3/5), so y = 4 m/128 and z = -+3 m/128
  !> are exact and sqrt(y*y + z*z) = r exactly; the slab's k = 1 layer at z = U.
  function at3 ( l, m, k, axisym ) result ( p )
    integer(I4), intent(in) :: l, m, k
    logical,     intent(in) :: axisym
    real(R8) :: p(3)
    p = at3x(real(l, R8), m, k, axisym)
  end function at3


  function at3x ( xl, m, k, axisym ) result ( p )
    real(R8),    intent(in) :: xl
    integer(I4), intent(in) :: m, k
    logical,     intent(in) :: axisym
    real(R8) :: p(3)
    if ( axisym ) then
      p = [ 5.0_R8*xl, 4.0_R8*real(m, R8), real(6*k - 3, R8)*real(m, R8) ] / 128.0_R8
    else
      p = [ 5.0_R8*xl, 5.0_R8*real(m, R8), 5.0_R8*real(k, R8) ] / 128.0_R8
    endif
  end function at3x


  !> Block b's nodes (i, j, k) at (l0 + i, m0 + j) of layer k; every face of it
  !> nothing (MORPH_BND_OTHER) until set.
  subroutine rect ( dom, b, l0, m0, axisym )
    type(morph_domain_t), intent(inout) :: dom
    integer(I4),          intent(in)    :: b, l0, m0
    logical,              intent(in)    :: axisym
    integer(I4) :: i, j, k, f, n1, n2
    do k = 0, dom%blk(b)%dim(3)
      do j = 0, dom%blk(b)%dim(2)
        do i = 0, dom%blk(b)%dim(1)
          dom%blk(b)%node(i,j,k)%c = at3(l0 + i, m0 + j, k, axisym)
        enddo
      enddo
    enddo
    do f = 1, 6
      select case ( f )
      case ( 1, 2 ) ; n1 = dom%blk(b)%dim(2) ; n2 = dom%blk(b)%dim(3)
      case ( 3, 4 ) ; n1 = dom%blk(b)%dim(1) ; n2 = dom%blk(b)%dim(3)
      case default  ; n1 = dom%blk(b)%dim(1) ; n2 = dom%blk(b)%dim(2)
      end select
      allocate( dom%bfaces(b,f)%kind(n1,n2), dom%bfaces(b,f)%mat(n1,n2), dom%bfaces(b,f)%rate(n1,n2) )
      dom%bfaces(b,f)%kind = MORPH_BND_OTHER
      dom%bfaces(b,f)%mat  = 0
      dom%bfaces(b,f)%rate = 0.0_R8
    enddo
  end subroutine rect


  !> A 101 record: cell ijk of face f of block b on cell ijk2 of face f2 of
  !> block b2, k reversed or not.
  type(morph_conn_t) function conn ( b, f, ijk, b2, f2, ijk2, flip ) result ( c )
    integer(I4), intent(in) :: b, f, ijk(3), b2, f2, ijk2(3)
    logical,     intent(in) :: flip
    c%b = b ; c%face = f ; c%ijk = ijk
    c%b2 = b2 ; c%face2 = f2 ; c%ijk2 = ijk2
    c%C = reshape([ 1, 0, 0, 1 ], [2,2])
    if ( flip ) c%C(2,2) = -1
  end function conn


  !> The grain in units U as a mesh one cell thick: blocks left slot (l -10..-8,
  !> m 2..12), port (l -8..8, m 2..4), right slot (l 8..10, m 2..12), joined by
  !> 101 records below m = 4; the wall (701) on the slots' inner faces above
  !> m = 4, material 1, and on the port's top, material 2; the slots' tops
  !> fixed surfaces (703); the sides planes (200) in the wedge, nothing in the
  !> slab. half: the port's right half (l 0..8, its face x = 0 a plane, 300)
  !> and the right slot; tilt: that face on the plane x + 5/4 y = 5/32 in the
  !> wedge, x + y = 5/32 in the slab (its nodes at l = 6 - m). flip: the right
  !> slot turned over in k.
  subroutine grain_mesh ( dom, axisym, half, flip, tilt )
    type(morph_domain_t), intent(out) :: dom
    logical,              intent(in)  :: axisym, half, flip
    logical, optional,    intent(in)  :: tilt
    type(morph_status_t) :: st
    integer(I4) :: j, nb, bp, bs, i, k
    integer(I4), allocatable :: dims(:,:)
    if ( half ) then
      nb = 2 ; bp = 1 ; bs = 2
      dims = reshape([ 8, 2, 1,  2, 10, 1 ], [3,2])
    else
      nb = 3 ; bp = 2 ; bs = 3
      dims = reshape([ 2, 10, 1,  16, 2, 1,  2, 10, 1 ], [3,3])
    endif
    call dom%allocate_blocks ( dims, st )
    allocate( dom%bfaces(nb,6) )
    if ( .not. half ) call rect ( dom, 1, -10, 2, axisym )
    if ( half ) then
      call rect ( dom, bp, 0, 2, axisym )
      if ( present(tilt) ) then
        if ( tilt ) then
          do k = 0, 1
            do j = 0, 2
              do i = 0, 8
                dom%blk(bp)%node(i,j,k)%c = at3x(real(2 - j, R8) + real(i, R8)*real(6 + j, R8)/8.0_R8, 2 + j, k, axisym)
              enddo
            enddo
          enddo
        endif
      endif
    else
      call rect ( dom, bp, -8, 2, axisym )
    endif
    call rect ( dom, bs, 8, 2, axisym )
    if ( flip ) then
      do k = 0, 1
        do j = 0, 10
          do i = 0, 2
            dom%blk(bs)%node(i,j,k)%c = at3(8 + i, 2 + j, 1 - k, axisym)
          enddo
        enddo
      enddo
    endif
    allocate( dom%conns(0) )
    do j = 1, 2
      if ( .not. half ) dom%conns = [ dom%conns, conn(1, 2, [2, j, 1], 2, 1, [1, j, 1], .false.), &
                                                 conn(2, 1, [1, j, 1], 1, 2, [2, j, 1], .false.) ]
      dom%conns = [ dom%conns, conn(bp, 2, [dims(1,bp), j, 1], bs, 1, [1, j, 1], flip), &
                               conn(bs, 1, [1, j, 1], bp, 2, [dims(1,bp), j, 1], flip) ]
    enddo
    if ( .not. half ) then
      dom%bfaces(1,2)%kind(1:2,1)  = MORPH_BND_CONN
      dom%bfaces(1,2)%kind(3:10,1) = MORPH_BND_RECEDE
      dom%bfaces(1,2)%mat(3:10,1)  = 1
      dom%bfaces(1,4)%kind = MORPH_BND_FIXEDSURF
      dom%bfaces(bp,1)%kind = MORPH_BND_CONN
    else
      dom%bfaces(bp,1)%kind = MORPH_BND_PLANE
    endif
    dom%bfaces(bp,2)%kind = MORPH_BND_CONN
    dom%bfaces(bp,4)%kind = MORPH_BND_RECEDE
    dom%bfaces(bp,4)%mat  = 2
    dom%bfaces(bs,1)%kind(1:2,1)  = MORPH_BND_CONN
    dom%bfaces(bs,1)%kind(3:10,1) = MORPH_BND_RECEDE
    dom%bfaces(bs,1)%mat(3:10,1)  = 1
    dom%bfaces(bs,4)%kind = MORPH_BND_FIXEDSURF
    if ( axisym ) then
      do j = 1, nb
        dom%bfaces(j,5)%kind = MORPH_BND_PLANE
        dom%bfaces(j,6)%kind = MORPH_BND_PLANE
      enddo
    endif
  end subroutine grain_mesh


  !> The grain's wall in units U in the mesh's order (vertices by global node:
  !> blocks, then k, j, i; segments by wall face: blocks, faces, cells), as
  !> Morph_Regression_Wall_Build must give it.
  subroutine grain_mesh_wall ( wall )
    type(morph_wall2d_t), intent(out) :: wall
    integer(I4) :: m, l, j, i
    allocate( wall%x(2,33), wall%seg(2,32), wall%kind(32), wall%mat(32) )
    do m = 4, 12                                    ! left slot: vertices 1..9
      wall%x(:,m-3) = [ -40.0_R8, 5.0_R8*real(m, R8) ] / 128.0_R8
    enddo
    do l = -7, 8                                    ! port: 10..25
      wall%x(:,l+17) = [ 5.0_R8*real(l, R8), 20.0_R8 ] / 128.0_R8
    enddo
    do m = 5, 12                                    ! right slot: 26..33
      wall%x(:,m+21) = [ 40.0_R8, 5.0_R8*real(m, R8) ] / 128.0_R8
    enddo
    do j = 3, 10                                    ! left slot, up
      wall%seg(:,j-2) = [ j - 2, j - 1 ]
    enddo
    do i = 1, 16                                    ! port, towards -x
      wall%seg(:,8+i) = [ i + 9, merge(1, i + 8, i == 1) ]
    enddo
    do j = 3, 10                                    ! right slot, down
      wall%seg(:,22+j) = [ j + 23, j + 22 ]
    enddo
    wall%kind = MORPH_FACE_BURNING
    wall%mat  = 1
    wall%mat(9:24) = 2
  end subroutine grain_mesh_wall


  !> The grain scaled by 5/8 (x = l U, r = m U), the path order of grain_wall.
  subroutine grain_path_58 ( wall )
    type(morph_wall2d_t), intent(out) :: wall
    call grain_wall ( wall )
    wall%x = wall%x * 0.625_R8
  end subroutine grain_path_58


  !> The wall from the mesh (Morph_Regression_Wall_Build), wedge and slab: the wall
  !> in the mesh's order bit for bit; each vertex's node on side 0 and its
  !> companion on side 1 at its 2-D place; the two ends on the fixed surfaces;
  !> wedge and slab the same bits; a rate 0: INHIBITED; the start on it: the
  !> nodes the grain's path in chain order, phi0 exact at two nodes; the half
  !> grain: the plane x = 0 at its end, point (0, 5/32), normal (1, 0).
  subroutine from_mesh ()
    type(morph_domain_t)     :: dom
    type(morph_status_t)     :: st
    type(morph_wall2d_t)     :: w(2), ref, path, wz
    type(morph_wall_map_t)   :: mp(2), mh
    type(morph_regression_t) :: reg
    type(morph_ls_front_t)   :: fc
    type(morph_exchange_serial_t) :: ex
    type(morph_reg_params_t) :: par
    real(R8), allocatable :: rate(:)
    character(len=6) :: nm
    integer(I4) :: q, v, e, nend, i, j, k
    logical :: ok, ax

    call grain_mesh_wall ( ref )
    do q = 1, 2
      ax = q == 1
      nm = 'slab: '
      if ( ax ) nm = 'wedge:'
      call grain_mesh ( dom, ax, .false., .false. )
      call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
      call check ( st%ok() .and. dom%surf%nface == 32, nm // ' the mesh''s surface built, 32 wall faces' )
      if ( .not. st%ok() ) return
      allocate( rate(dom%surf%nface) )
      rate = 0.01_R8
      call Morph_Regression_Wall_Build ( dom, ax, rate, 1.0e-9_R8, w(q), mp(q), st )
      call check ( st%ok(), nm // ' the wall from the mesh' )
      if ( .not. st%ok() ) return
      call check ( same_wall(w(q), ref), &
                   nm // ' the wall in the mesh''s order, bit for bit (places, segments, kinds, materials)' )
      ok = size(mp(q)%node0) == 33 .and. size(mp(q)%node1) == 33
      if ( ok ) ok = all( mp(q)%node0(2:) > mp(q)%node0(:32) )
      do v = 1, 33
        if ( .not. ok ) exit
        ok = place(dom, mp(q)%node0(v), 0, w(q)%x(:,v), ax) .and. place(dom, mp(q)%node1(v), 1, w(q)%x(:,v), ax)
      enddo
      call check ( ok, nm // ' node0 on side 0 in rising order, node1 on side 1, both at the vertex''s 2-D place' )
      nend = count( mp(q)%end_edge > 0 )
      ok = nend == 2 .and. mp(q)%end_edge(9) > 0 .and. mp(q)%end_edge(33) > 0
      if ( ok ) ok = dom%surf%edge_kind(mp(q)%end_edge(9)) == MORPH_BND_FIXEDSURF .and. &
                     dom%surf%edge_kind(mp(q)%end_edge(33)) == MORPH_BND_FIXEDSURF .and. &
                     dom%surf%edge_ref(mp(q)%end_edge(9)) == 1 .and. dom%surf%edge_ref(mp(q)%end_edge(33)) == 2 .and. &
                     size(mp(q)%plane) == 0
      if ( ok ) then
        do v = 9, 33, 24
          e = mp(q)%end_edge(v)
          ok = ok .and. ( all( dom%surf%edge_node(:,e) == [ mp(q)%node0(v), mp(q)%node1(v) ] ) .or. &
                          all( dom%surf%edge_node(:,e) == [ mp(q)%node1(v), mp(q)%node0(v) ] ) )
        enddo
      endif
      call check ( ok, nm // ' two ends, (-5/16, 15/32) and (5/16, 15/32), on fixed surfaces 1 and 2, no plane' )
      ok = size(mp(q)%block_vertex) == 33
      if ( ok ) ok = count( mp(q)%block_vertex ) == 4
      do v = 1, 33
        if ( .not. ok ) exit
        ok = mp(q)%block_vertex(v) .eqv. ( abs(w(q)%x(1,v)) == 0.3125_R8 .and. &
                                           ( w(q)%x(2,v) == 0.15625_R8 .or. w(q)%x(2,v) == 0.46875_R8 ) )
      enddo
      call check ( ok, nm // ' the block vertices: the two ends and the two corners (+-5/16, 5/32), no other' )
      rate(20) = 0.0_R8
      call Morph_Regression_Wall_Build ( dom, ax, rate, 1.0e-9_R8, wz, mh, st )
      ok = st%ok()
      if ( ok ) ok = wz%kind(20) == MORPH_FACE_INHIBITED .and. count( wz%kind == MORPH_FACE_BURNING ) == 31
      call check ( ok, nm // ' a wall face of rate 0 INHIBITED, the others BURNING' )
      deallocate( rate )
      call dom%free ()
    enddo
    call check ( same_wall(w(1), w(2)) .and. all( mp(1)%node0 == mp(2)%node0 ) .and. all( mp(1)%node1 == mp(2)%node1 ) &
                 .and. all( mp(1)%end_edge == mp(2)%end_edge ), 'wedge and slab: the same wall and map, bit for bit' )
    call check ( all( mp(1)%block_vertex .eqv. mp(2)%block_vertex ), 'wedge and slab: the same block vertices' )

    call grain_path_58 ( path )
    call Morph_LS_Front_Init ( reshape([ 2.0_R8, 0.46875_R8, -2.0_R8, 0.46875_R8 ], [2,2]), reshape([ 1, 2 ], [2,1]), &
                               fc, st )
    par%M = 4.0_R8
    par%m_off = 6.0_R8*H
    call Morph_Regression_Init ( reg, w(1), NBN, NBLK, H, X0, [ (0, i = 1, NB) ], par, mat_at, ex, st, casing=fc, &
                                 hold_vertex=mp(1)%block_vertex .and. mp(1)%end_edge == 0 )
    call check ( st%ok() .and. reg%ready, 'the start on the wedge''s wall' )
    if ( reg%ready ) then
      call check ( count( reg%hold ) == 2 .and. all( reg%hold .eqv. reg%nodes%anchor ), &
                   'its block vertices less the ends held: the nodes at the two corners, its anchors' )
      call check ( on_vertices(reg, path, .false., [ 9, 25 ]), &
                   'its nodes the grain''s path in chain order, bit for bit, anchors at its two corners' )
      call at ( reg, 0.0_R8, 0.0_R8, i, j, k )
      ok = k > 0
      if ( ok ) ok = reg%phi0(i,j,k) == 0.15625_R8
      call at ( reg, 0.0_R8, 0.25_R8, i, j, k )
      if ( ok ) ok = k > 0
      if ( ok ) ok = reg%phi0(i,j,k) == -0.09375_R8
      call check ( ok, 'its phi0 at (0, 0) = 5/32 (the bore) and at (0, 1/4) = -3/32 (the propellant)' )
    endif
    call Morph_Regression_Free ( reg )

    do q = 1, 2
      ax = q == 1
      nm = 'slab: '
      if ( ax ) nm = 'wedge:'
      call grain_mesh ( dom, ax, .true., .false. )
      call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
      allocate( rate(max(dom%surf%nface, 1)) )
      rate = 0.01_R8
      call Morph_Regression_Wall_Build ( dom, ax, rate, 1.0e-9_R8, wz, mh, st )
      ok = st%ok()
      if ( ok ) ok = size(mh%plane) == 1 .and. mh%end_edge(1) > 0 .and. size(wz%x, 2) == 17
      if ( ok ) ok = dom%surf%edge_kind(mh%end_edge(1)) == MORPH_BND_PLANE .and. &
                     dom%surf%edge_ref(mh%end_edge(1)) == mh%plane(1) .and. &
                     abs(dom%planes(mh%plane(1))%n(1)) == 1.0_R8 .and. &
                     all( mh%plane_p(:,1) == [ 0.0_R8, 0.15625_R8 ] ) .and. all( mh%plane_n(:,1) == [ 1.0_R8, 0.0_R8 ] )
      call check ( ok, nm // ' the half grain: the plane x = 0 at its end (0, 5/32), normal (1, 0) toward the wall' )
      deallocate( rate )
      call dom%free ()
      call grain_mesh ( dom, ax, .true., .false., tilt=.true. )
      call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
      allocate( rate(max(dom%surf%nface, 1)) )
      rate = 0.01_R8
      call Morph_Regression_Wall_Build ( dom, ax, rate, 1.0e-9_R8, wz, mh, st )
      ok = st%ok()
      if ( ok ) ok = size(mh%plane) == 1
      if ( ok ) ok = all( mh%plane_p(:,1) == [ 0.0_R8, 0.15625_R8 ] ) .and. &
                     all( abs(mh%plane_n(:,1) - sqrt(0.5_R8)) <= TOL_N )
      if ( ok ) write(*,'(A,A,2ES10.2)') '   # ', nm // ' the tilted plane''s normal less (1, 1)/sqrt(2): ', &
                                         mh%plane_n(:,1) - sqrt(0.5_R8)
      call check ( ok, nm // ' the half grain on a tilted plane: its normal in 2-D (1, 1)/sqrt(2) within 1e-14' )
      deallocate( rate )
      call dom%free ()
    enddo
    call one_block ( dom, [ 4, 2, 1 ], 2, .false., 4, [ 3 ] )
    dom%bfaces(1,1)%kind = MORPH_BND_RECEDE
    dom%bfaces(1,1)%mat  = 1
    dom%bfaces(1,2)%kind = MORPH_BND_RECEDE
    dom%bfaces(1,2)%mat  = 1
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    allocate( rate(max(dom%surf%nface, 1)) )
    rate = 0.01_R8
    call Morph_Regression_Wall_Build ( dom, .false., rate, 1.0e-9_R8, wz, mh, st )
    ok = st%ok()
    if ( ok ) ok = size(wz%seg, 2) == 8 .and. count( mh%end_edge > 0 ) == 2 .and. size(mh%plane) == 1
    if ( ok ) ok = all( mh%plane_p(:,1) == [ 0.0_R8, 0.078125_R8 ] ) .and. &
                   all( mh%plane_n(:,1) == [ 0.0_R8, 1.0_R8 ] )
    call check ( ok, 'a wall on three faces of a block, its two ends on one plane: the plane once, at (0, 5/64), (0, 1)' )
    ok = st%ok()
    if ( ok ) ok = size(mh%block_vertex) == 9
    if ( ok ) ok = count( mh%block_vertex ) == 4 .and. count( mh%block_vertex .and. mh%end_edge == 0 ) == 2
    do v = 1, 9
      if ( .not. ok ) exit
      ok = mh%block_vertex(v) .eqv. ( ( wz%x(1,v) == 0.0_R8 .or. wz%x(1,v) == 0.15625_R8 ) .and. &
                                      ( wz%x(2,v) == 0.078125_R8 .or. wz%x(2,v) == 0.15625_R8 ) )
    enddo
    call check ( ok, 'that block''s four corners its block vertices on the wall, the two on the plane the wall''s ends' )
    deallocate( rate )
    call dom%free ()
  end subroutine from_mesh


  !> Node g of the surface on side k, its owner copy at the 2-D place x.
  logical function place ( dom, g, k, x, axisym )
    type(morph_domain_t), intent(in) :: dom
    integer(I4),          intent(in) :: g, k
    real(R8),             intent(in) :: x(2)
    logical,              intent(in) :: axisym
    real(R8) :: p(3)
    integer(I4) :: c
    place = g >= 1 .and. g <= dom%surf%nnode
    if ( .not. place ) return
    c = dom%surf%owner(g)
    p = dom%blk(dom%surf%copy_b(c))%node(dom%surf%copy_ijk(1,c), dom%surf%copy_ijk(2,c), dom%surf%copy_ijk(3,c))%c
    if ( axisym ) p(2) = sqrt(p(2)*p(2) + p(3)*p(3))
    place = dom%surf%copy_ijk(3,c) == k .and. p(1) == x(1) .and. p(2) == x(2)
  end function place


  logical function same_wall ( a, b )
    type(morph_wall2d_t), intent(in) :: a, b
    same_wall = all( shape(a%x) == shape(b%x) ) .and. all( shape(a%seg) == shape(b%seg) )
    if ( same_wall ) same_wall = same(a%x, b%x) .and. all( a%seg == b%seg ) .and. all( a%kind == b%kind ) .and. &
                                 all( a%mat == b%mat )
  end function same_wall


  !> Morph_Regression_Wall_Build refuses: the code, a word of the message, wall and map
  !> not allocated.
  subroutine wall_refused ( dom, axisym, rate, tol, code, what, word )
    type(morph_domain_t), intent(in) :: dom
    logical,              intent(in) :: axisym
    real(R8),             intent(in) :: rate(:), tol
    integer(I4),          intent(in) :: code
    character(len=*),     intent(in) :: what, word
    type(morph_wall2d_t)   :: w
    type(morph_wall_map_t) :: mp
    type(morph_status_t)   :: st
    call Morph_Regression_Wall_Build ( dom, axisym, rate, tol, w, mp, st )
    call check ( st%code == code .and. index(st%message, word) > 0 .and. .not. allocated(w%x) .and. &
                 .not. allocated(w%seg) .and. .not. allocated(mp%node0) .and. .not. allocated(mp%plane), &
                 'wall refused: ' // what )
  end subroutine wall_refused


  !> One block of dims at (l, m) = (i, m0 + j), every face nothing but face fw
  !> (the wall, material 1) and the faces fp (planes).
  subroutine one_block ( dom, dims, m0, axisym, fw, fp )
    type(morph_domain_t), intent(out) :: dom
    integer(I4),          intent(in)  :: dims(3), m0, fw, fp(:)
    logical,              intent(in)  :: axisym
    type(morph_status_t) :: st
    integer(I4) :: f
    call dom%allocate_blocks ( reshape(dims, [3,1]), st )
    allocate( dom%bfaces(1,6) )
    call rect ( dom, 1, 0, m0, axisym )
    dom%bfaces(1,fw)%kind = MORPH_BND_RECEDE
    dom%bfaces(1,fw)%mat  = 1
    do f = 1, size(fp)
      dom%bfaces(1,fp(f))%kind = MORPH_BND_PLANE
    enddo
  end subroutine one_block


  subroutine wall_refusals ()
    type(morph_domain_t) :: dom
    type(morph_status_t) :: st
    real(R8), allocatable :: rate(:)
    integer(I4) :: k
    logical :: ok

    call grain_mesh ( dom, .true., .false., .false. )
    call wall_refused ( dom, .true., [ 0.01_R8 ], 1.0e-9_R8, MORPH_ERR_INPUT, 'the surface not built', 'no wall face' )
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    allocate( rate(dom%surf%nface) )
    rate = 0.01_R8
    call wall_refused ( dom, .true., rate(2:), 1.0e-9_R8, MORPH_ERR_SHAPE, 'one rate too few', 'rates for' )
    rate(3) = -1.0_R8
    call wall_refused ( dom, .true., rate, 1.0e-9_R8, MORPH_ERR_INPUT, 'a negative rate', 'negative' )
    rate(3) = 0.01_R8
    call wall_refused ( dom, .true., rate, -1.0_R8, MORPH_ERR_INPUT, 'a negative tolerance', 'tolerance' )
    rate(3) = ieee_value(1.0_R8, ieee_positive_inf)
    call wall_refused ( dom, .true., rate, 1.0e-9_R8, MORPH_ERR_INPUT, 'an infinite rate', 'not finite' )
    rate(3) = 0.01_R8
    call wall_refused ( dom, .true., rate, ieee_value(1.0_R8, ieee_positive_inf), MORPH_ERR_INPUT, &
                        'an infinite tolerance', 'tolerance' )
    dom%blk(2)%node(8,2,1)%c = [ 0.0_R8, 0.8_R8, 0.6_R8 ] * (0.15625_R8 + 1.5e-9_R8)
    call wall_refused ( dom, .true., rate, 1.0e-9_R8, MORPH_ERR_INPUT, &
                        'r of a node''s companion 1.5e-9 off, tol = 1e-9', 'companion' )
    deallocate( rate )
    call dom%free ()

    call grain_mesh ( dom, .false., .false., .true. )
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    ok = st%ok()
    allocate( rate(max(dom%surf%nface, 1)) )
    rate = 0.01_R8
    call check ( ok, 'the grain''s mesh with its right slot turned over in k: surface built' )
    call wall_refused ( dom, .false., rate, 1.0e-9_R8, MORPH_ERR_INPUT, 'a block turned over in k', 'both sides' )
    deallocate( rate )
    call dom%free ()

    call grain_mesh ( dom, .false., .false., .false. )
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    allocate( rate(dom%surf%nface) )
    rate = 0.01_R8
    dom%blk(2)%node(8,2,1)%c(1) = 1.5e-9_R8
    call wall_refused ( dom, .false., rate, 1.0e-9_R8, MORPH_ERR_INPUT, &
                        'x of a node''s companion 1.5e-9 off, tol = 1e-9', 'companion' )
    deallocate( rate )
    call dom%free ()

    call grain_mesh ( dom, .false., .false., .false. )
    do k = 0, 1
      dom%blk(2)%node(7,1,k)%c = at3(-1, 4, k, .false.)
    enddo
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    allocate( rate(dom%surf%nface) )
    rate = 0.01_R8
    call wall_refused ( dom, .false., rate, 1.0e-9_R8, MORPH_ERR_INPUT, &
                        'the node one layer inside a wall face on its segment''s line', 'one layer inside' )
    deallocate( rate )
    call dom%free ()

    call one_block ( dom, [ 4, 2, 2 ], 2, .false., 3, [ integer(I4) :: ] )
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    call wall_refused ( dom, .false., [ (0.01_R8, k = 1, dom%surf%nface) ], 1.0e-9_R8, MORPH_ERR_INPUT, &
                        'a block two cells in k', 'cells in k' )
    call dom%free ()
    call one_block ( dom, [ 4, 2, 1 ], 2, .false., 5, [ integer(I4) :: ] )
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    call wall_refused ( dom, .false., [ (0.01_R8, k = 1, dom%surf%nface) ], 1.0e-9_R8, MORPH_ERR_INPUT, &
                        'the wall on block face 5', 'not across the k layer' )
    call dom%free ()
    call one_block ( dom, [ 4, 2, 1 ], 0, .true., 3, [ 1, 2, 5, 6 ] )
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    call wall_refused ( dom, .true., [ (0.01_R8, k = 1, dom%surf%nface) ], 1.0e-9_R8, MORPH_ERR_INPUT, &
                        'in the wedge, a plane at an end on the axis', 'on the axis' )
    call dom%free ()
    call one_block ( dom, [ 8, 2, 1 ], 2, .false., 4, [ integer(I4) :: ] )
    dom%bfaces(1,4)%kind(5:8,1) = MORPH_BND_PLANE
    dom%bfaces(1,4)%mat(5:8,1)  = 0
    call Morph_Surface_Build ( dom, 1.0e-9_R8, st )
    call wall_refused ( dom, .false., [ (0.01_R8, k = 1, dom%surf%nface) ], 1.0e-9_R8, MORPH_ERR_INPUT, &
                        'a plane that holds the segment at an end', 'holds the segment' )
    call dom%free ()
  end subroutine wall_refusals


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

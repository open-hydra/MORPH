!>@brief The 2-D wall of the regression from a mesh one cell thick: the wall
!> faces of domain%surf (Morph_Surface_Build) as a morph_wall2d_t for
!> Morph_Regression_Init, and the map back to the surface
!> (Morph_Regression_Wall_Build).
!>
!> THE MESH. Every block one cell in k. Axisymmetric (axisym): a wedge about
!> the x axis, the k = 1 layer the k = 0 layer turned about x, 2-D
!> coordinates (x, r) = (x, sqrt(y*y + z*z)); otherwise a slab, the k = 1
!> layer the k = 0 layer moved along z, 2-D coordinates (x, y). Side 0 and
!> side 1 are the layers k = 0 and k = 1.
!>
!> THE WALL, in this order:
!>  1. the refusals below, in their order;
!>  2. the side of each wall node: the k of its copies (copy_ijk(3)), the same
!>     in all of them;
!>  3. each wall face on a block face 1 to 4: its corners (0,0) and (1,0)
!>     (face-local, Morph_Corner_IJK) are on side 0, (0,1) and (1,1) on
!>     side 1; face_node(1) is the corner (0,0), the corner (1,0) is the one
!>     of face_node(2) and face_node(4) on side 0;
!>  4. the 2-D coordinates of a node: those of its owner copy;
!>  5. the companion of a side-0 node: the side-1 corner above it in a wall
!>     face ((0,1) above (0,0), (1,1) above (1,0)); a 101 record joins the
!>     four corners of a cell face, so every wall face of the node gives the
!>     same one. Its 2-D coordinates within tol of the node's, each of them;
!>  6. the vertices: the wall nodes on side 0, in the order of the global
!>     nodes;
!>  7. segment s is wall face s: its corners (0,0) and (1,0), the fluid on
!>     the left: the block's node one layer inside from the corner (0,0), on
!>     side 0 (the node Morph_Surface_Build orients the face with), on the
!>     left of the segment, 2-D cross product > 0 (< 0: the two ends swap);
!>     kind BURNING where rate > 0, INHIBITED where rate = 0; mat = face_mat;
!>  8. the ends: a vertex whose edge across the k layer (to its companion) is
!>     a boundary edge of the wall (one wall face has it) is an end of the
!>     wall: map%end_edge = that edge, whose edge_kind and edge_ref say what
!>     the end touches (a plane, a fixed surface (703), other); each plane
!>     met at an end, in vertex order, once: its point, the end's 2-D
!>     coordinates; its normal, the plane's (domain%planes) taken in the
!>     meridian plane of the end, (n_x, (n_y y + n_z z)/r) in the wedge,
!>     (n_x, n_y) in the slab, made unit, toward the other vertex of the end's
!>     segment (the side of the propellant, as Morph_LS_Inert_Field takes a
!>     plane). The plane holds the end's edge across the k layer, so off the
!>     axis its normal has a part in the meridian plane;
!>  9. the block vertices: map%block_vertex(v) true where a copy of the
!>     vertex's node is at a corner of its block's (i, j) range, i = 0 or
!>     dim(1) and j = 0 or dim(2). They are the vertices a caller holds
!>     (hold_vertex of Morph_Regression_Init), less the wall's ends
!>     (end_edge > 0), where the start refuses a held vertex.
!>
!> Never stops, no I/O: refused (MORPH_ERR_SHAPE: rate not one value per
!> wall face; MORPH_ERR_INPUT otherwise): no wall face (the surface not
!> built, or no 701/702 face); a block not one cell in k; a rate negative or
!> not finite; tol negative or not finite; a wall node with copies on both
!> sides (a block turned over in k); a wall face on block face 5 or 6; a
!> companion farther than tol; the inside node on the line of the segment; in
!> the wedge, a plane met at an end on the axis (r = 0); a plane that holds
!> the end's segment. Refused, wall and map are left unallocated.
module Morph_Regression_Wall
  use iso_fortran_env,     only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Surface_Types, only: MORPH_BND_PLANE
  use Morph_Domain_m,      only: morph_domain_t
  use Morph_Surface,       only: Morph_Corner_IJK
  use Morph_Regression,    only: morph_wall2d_t, MORPH_FACE_BURNING, MORPH_FACE_INHIBITED

  implicit none
  private

  !> From the wall back to the surface: segment s is wall face s of
  !> domain%surf (its cell: face_cell(:, s)).
  type, public :: morph_wall_map_t
    integer(I4), allocatable :: node0(:)      !> (nv) the global wall node of each vertex, on side 0
    integer(I4), allocatable :: node1(:)      !> (nv) its companion on side 1
    integer(I4), allocatable :: end_edge(:)   !> (nv) at an end, the wall's boundary edge across the k layer; else 0
    integer(I4), allocatable :: plane(:)      !> (np) the planes (domain%planes) met at the ends
    real(R8),    allocatable :: plane_p(:,:)  !> (2, np) a point of each in 2-D
    real(R8),    allocatable :: plane_n(:,:)  !> (2, np) its unit normal in 2-D, toward the wall
    logical,     allocatable :: block_vertex(:)   !> (nv) the vertex is a vertex of a block
  end type morph_wall_map_t

  public :: Morph_Regression_Wall_Build

contains

  !> The wall of domain's surface (module header); rate [m/s] per wall face in
  !> domain%surf's order, tol [m] the companions' tolerance.
  subroutine Morph_Regression_Wall_Build ( domain, axisym, rate, tol, wall, map, status )
    type(morph_domain_t),   intent(in)  :: domain
    logical,                intent(in)  :: axisym
    real(R8),               intent(in)  :: rate(:)
    real(R8),               intent(in)  :: tol
    type(morph_wall2d_t),   intent(out) :: wall
    type(morph_wall_map_t), intent(out) :: map
    type(morph_status_t),   intent(out) :: status
    ! Local
    integer(I4), allocatable :: side(:), vid(:), pl(:)
    real(R8),    allocatable :: x2(:,:), pp(:,:), pn(:,:)
    integer(I4) :: nf, nn, nv, np, b, f, g, c, e, v, w, s, a, bn, a1, b1, ijk(3)
    real(R8)    :: q(2), xyz(3), cr, nx, ny, r, d
    character(len=200) :: msg

    call status%clear()
    nf = domain%surf%nface
    nn = domain%surf%nnode
    if ( nf < 1 ) then                                                 ! 1
      call status%fail ( MORPH_ERR_INPUT, 'regression wall: no wall face (the surface not built, or no 701/702 face)' )
      return
    endif
    do b = 1, domain%nblocks
      if ( domain%blk(b)%dim(3) /= 1 ) then
        write(msg,'(A,I0,A,I0,A)') 'regression wall: block ', b, ' has ', domain%blk(b)%dim(3), ' cells in k, not 1'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    if ( size(rate) /= nf ) then
      write(msg,'(A,I0,A,I0,A)') 'regression wall: ', size(rate), ' rates for ', nf, ' wall faces'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    if ( .not. all( rate >= 0.0_R8 .and. rate <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'regression wall: a rate that is negative or not finite' )
      return
    endif
    if ( .not. ( tol >= 0.0_R8 .and. tol <= huge(1.0_R8) ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'regression wall: a tolerance that is negative or not finite' )
      return
    endif

    associate ( sf => domain%surf )
    allocate( side(nn) )                                               ! 2
    do g = 1, nn
      side(g) = sf%copy_ijk(3,sf%first(g))
      do c = sf%first(g) + 1, sf%first(g+1) - 1
        if ( sf%copy_ijk(3,c) /= side(g) ) then
          write(msg,'(A,I0,A)') 'regression wall: wall node ', g, &
                                ' has copies on both sides of the k layer (a block turned over in k)'
          call status%fail ( MORPH_ERR_INPUT, msg )
          return
        endif
      enddo
    enddo
    do e = 1, nf                                                       ! 3
      if ( sf%face_cell(2,e) > 4 ) then
        write(msg,'(A,I0,A,I0,A,I0,A)') 'regression wall: wall face ', e, ' on face ', sf%face_cell(2,e), &
                                        ' of block ', sf%face_cell(1,e), ', not across the k layer'
        call status%fail ( MORPH_ERR_INPUT, msg )
        return
      endif
    enddo
    allocate( x2(2,nn) )                                               ! 4
    do g = 1, nn
      c = sf%owner(g)
      x2(:,g) = to2d( domain%blk(sf%copy_b(c))%node(sf%copy_ijk(1,c), sf%copy_ijk(2,c), sf%copy_ijk(3,c))%c )
    enddo
    allocate( vid(nn) )                                                ! 6
    vid = 0
    nv = 0
    do g = 1, nn
      if ( side(g) == 0 ) then
        nv = nv + 1
        vid(g) = nv
      endif
    enddo
    allocate( wall%x(2,nv), wall%seg(2,nf), wall%kind(nf), wall%mat(nf) )
    allocate( map%node0(nv), map%node1(nv), map%end_edge(nv) )
    do g = 1, nn
      if ( vid(g) > 0 ) then
        map%node0(vid(g)) = g
        wall%x(:,vid(g)) = x2(:,g)
      endif
    enddo
    do e = 1, nf                                                       ! 5, 7
      a = sf%face_node(1,e)
      if ( side(sf%face_node(2,e)) == 0 ) then
        bn = sf%face_node(2,e)
        a1 = sf%face_node(4,e)
      else
        bn = sf%face_node(4,e)
        a1 = sf%face_node(2,e)
      endif
      b1 = sf%face_node(3,e)
      map%node1(vid(a))  = a1
      map%node1(vid(bn)) = b1
      if ( far(a, a1) .or. far(bn, b1) ) then
        write(msg,'(A,I0,A,ES9.2,A)') 'regression wall: a node of wall face ', e, &
              ' and its companion across the k layer farther apart than ', tol, ' in 2-D'
        call status%fail ( MORPH_ERR_INPUT, msg )
        call free_out ()
        return
      endif
      b = sf%face_cell(1,e)
      f = sf%face_cell(2,e)
      call Morph_Corner_IJK ( f, domain%blk(b)%dim, sf%face_cell(3,e), sf%face_cell(4,e), 0, 0, ijk )
      select case ( f )
      case ( 1 ) ; ijk(1) = 1
      case ( 2 ) ; ijk(1) = domain%blk(b)%dim(1) - 1
      case ( 3 ) ; ijk(2) = 1
      case default ; ijk(2) = domain%blk(b)%dim(2) - 1
      end select
      q  = to2d( domain%blk(b)%node(ijk(1), ijk(2), ijk(3))%c )
      cr = (x2(1,bn) - x2(1,a))*(q(2) - x2(2,a)) - (x2(2,bn) - x2(2,a))*(q(1) - x2(1,a))
      if ( cr > 0.0_R8 ) then
        wall%seg(:,e) = [ vid(a), vid(bn) ]
      else if ( cr < 0.0_R8 ) then
        wall%seg(:,e) = [ vid(bn), vid(a) ]
      else
        write(msg,'(A,I0,A)') 'regression wall: wall face ', e, ': the node one layer inside on the line of its segment'
        call status%fail ( MORPH_ERR_INPUT, msg )
        call free_out ()
        return
      endif
      if ( rate(e) > 0.0_R8 ) then
        wall%kind(e) = MORPH_FACE_BURNING
      else
        wall%kind(e) = MORPH_FACE_INHIBITED
      endif
      wall%mat(e) = sf%face_mat(e)
    enddo

    map%end_edge = 0                                                   ! 8
    do e = 1, sf%nedge
      a  = sf%edge_node(1,e)
      bn = sf%edge_node(2,e)
      if ( side(a) == side(bn) ) cycle
      if ( side(a) /= 0 ) a = bn
      map%end_edge(vid(a)) = e
    enddo
    allocate( pl(nv), pp(2,nv), pn(2,nv) )
    np = 0
    do v = 1, nv
      e = map%end_edge(v)
      if ( e == 0 ) cycle
      if ( sf%edge_kind(e) /= MORPH_BND_PLANE ) cycle
      if ( any( pl(1:np) == sf%edge_ref(e) ) ) cycle
      c = sf%owner(map%node0(v))
      xyz = domain%blk(sf%copy_b(c))%node(sf%copy_ijk(1,c), sf%copy_ijk(2,c), sf%copy_ijk(3,c))%c
      associate ( n3 => domain%planes(sf%edge_ref(e))%n )
        nx = n3(1)
        if ( axisym ) then
          r = sqrt(xyz(2)*xyz(2) + xyz(3)*xyz(3))
          if ( r == 0.0_R8 ) then
            write(msg,'(A,I0,A)') 'regression wall: plane ', sf%edge_ref(e), ' met at an end of the wall on the axis'
            call status%fail ( MORPH_ERR_INPUT, msg )
            call free_out ()
            return
          endif
          ny = (n3(2)*xyz(2) + n3(3)*xyz(3)) / r
        else
          ny = n3(2)
        endif
      end associate
      d  = sqrt(nx*nx + ny*ny)
      nx = nx / d
      ny = ny / d
      do s = 1, nf
        if ( any( wall%seg(:,s) == v ) ) exit
      enddo
      w = wall%seg(1,s) + wall%seg(2,s) - v
      d = (wall%x(1,w) - wall%x(1,v))*nx + (wall%x(2,w) - wall%x(2,v))*ny
      if ( d == 0.0_R8 ) then
        write(msg,'(A,I0,A)') 'regression wall: plane ', sf%edge_ref(e), ' holds the segment at an end of the wall'
        call status%fail ( MORPH_ERR_INPUT, msg )
        call free_out ()
        return
      endif
      if ( d < 0.0_R8 ) then
        nx = -nx
        ny = -ny
      endif
      np = np + 1
      pl(np)   = sf%edge_ref(e)
      pp(:,np) = wall%x(:,v)
      pn(:,np) = [ nx, ny ]
    enddo
    map%plane   = pl(1:np)
    map%plane_p = pp(:,1:np)
    map%plane_n = pn(:,1:np)
    allocate( map%block_vertex(nv) )                                   ! 9
    map%block_vertex = .false.
    do v = 1, nv
      g = map%node0(v)
      do c = sf%first(g), sf%first(g+1) - 1
        b = sf%copy_b(c)
        if ( ( sf%copy_ijk(1,c) == 0 .or. sf%copy_ijk(1,c) == domain%blk(b)%dim(1) ) .and. &
             ( sf%copy_ijk(2,c) == 0 .or. sf%copy_ijk(2,c) == domain%blk(b)%dim(2) ) ) map%block_vertex(v) = .true.
      enddo
    enddo
    end associate

  contains

    pure function to2d ( p ) result ( u )
      real(R8), intent(in) :: p(3)
      real(R8) :: u(2)
      if ( axisym ) then
        u = [ p(1), sqrt(p(2)*p(2) + p(3)*p(3)) ]
      else
        u = p(1:2)
      endif
    end function to2d

    logical function far ( g0, g1 )
      integer(I4), intent(in) :: g0, g1
      far = abs(x2(1,g1) - x2(1,g0)) > tol .or. abs(x2(2,g1) - x2(2,g0)) > tol
    end function far

    subroutine free_out ()
      wall = morph_wall2d_t()
      map  = morph_wall_map_t()
    end subroutine free_out

  end subroutine Morph_Regression_Wall_Build

end module Morph_Regression_Wall

!>@brief The band that follows the front: after a step, the blocks near the
!> zero level of phi become active, those far from it inactive, and the
!> blocks just activated are filled.
!>
!> THE DECISION (Morph_LS_Band_Block). Block b is wanted when the least
!> distance of its nbn x nbn nodes (node (i, j) of the whole grid at
!> x0 + (i-1, j-1) h) from the front (the piecewise-linear zero level of
!> Morph_LS_Contour) is <= thr. The distance of a node is the square root of
!> the d2 of its nearest point (Morph_AABB_Nearest); the least is taken over
!> d2, then one square root (the same bits as the least of the roots: the
!> root is monotone and correctly rounded). Bounds settle a block without
!> its nodes when they can: c the centre of the box of the nodes (along each
!> axis a + 0.5 (b - a), a and b the first and the last node), dc the square
!> root of the d2 of c, r = ((0.5 sqrt(2)) (nbn - 1)) h the half diagonal of
!> the box, slack = 1e-9 h: dc - r > thr + slack, not wanted; dc + r <
!> thr - slack, wanted; else every node (exact). The distance to a set moves
!> no more than the point that measures it, and every node is within r of
!> c: the bounds hold for the exact distances. The slack covers the
!> roundings of the computed ones, some eps times the coordinates (eps times
!> a coordinate reaches the slack 4.5e6 h from the origin): on the test's
!> grids, checked block by block against every node, the bounds change no
!> decision.
!>
!> THE UPDATE (Morph_LS_Band_Follow), after a step: the front of phi
!> (Morph_LS_Contour), the tree of its segments (Morph_AABB_Build), the
!> decision of each block of this rank, active or not, with thr = m_off for
!> an active block and m_on for an inactive one (m_on <= m_off: a block
!> switches on within m_on of the front and off beyond m_off); the gather of
!> phi (Morph_LS_Fill_Gather); the new set (Morph_LS_Grid_Update, each rank
!> asking for its own blocks); phi moved to its slots (Morph_LS_Grid_Remap)
!> and the slots of the blocks just activated filled (Morph_LS_Fill_Blocks,
!> from the front and the gather of phi before the update). Every rank has
!> the same front, so a block's decision does not depend on the rank that
!> makes it, nor the new set on the split. The other fields that the caller
!> keeps by slot (the speed) move with from (Morph_LS_Grid_Remap), or are
!> made again on the new set.
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ: a build without fused multiply-adds gives the bits of any
!> implementation of the same formulas in the same order.
!>
!> THE OTHER RANKS. Morph_LS_Band_Follow is a collective: every rank calls
!> it, in the same order, outside any OpenMP region; the ranks share their
!> verdicts, so either every rank refuses or none does. Morph_LS_Band_Block
!> talks to no other rank.
!>
!> Never stops, no I/O: refused arguments return MORPH_ERR_SHAPE,
!> MORPH_ERR_INPUT or MORPH_ERR_EXCHANGE in the status (the fill's
!> fallbacks: Morph_LS_Fill).
module Morph_LS_Band
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_t
  use Morph_LS_Grid,     only: morph_ls_grid_t, Morph_LS_Grid_Update, Morph_LS_Grid_Remap
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Contour, Morph_LS_Share_Verdict
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Build, Morph_AABB_Nearest
  use Morph_LS_Fill,     only: morph_ls_fill_gather_t, Morph_LS_Fill_Gather, Morph_LS_Fill_Blocks

  implicit none
  private

  public :: Morph_LS_Band_Block, Morph_LS_Band_Follow

contains

  !> The decision for block b of the grid (THE DECISION) from the front and
  !> the tree built from it: wanted when the least distance of its nodes
  !> from the front is <= thr; exact when the bounds did not settle it and
  !> every node was measured. An empty front: not wanted, not exact.
  pure subroutine Morph_LS_Band_Block ( grid, front, tree, b, thr, wanted, exact )
    type(morph_ls_grid_t),  intent(in)  :: grid
    type(morph_ls_front_t), intent(in)  :: front
    type(morph_aabb_t),     intent(in)  :: tree
    integer(I4),            intent(in)  :: b
    real(R8),               intent(in)  :: thr
    logical,                intent(out) :: wanted, exact
    integer(I4) :: n, i0, j0, i, j, s
    real(R8)    :: xa, xb, ya, yb, cx, cy, t, px, py, d2, dc, r, slack, dmin2, qx, qy

    n  = grid%nbn
    i0 = mod(b-1, grid%nblk(1))*n
    j0 = ((b-1)/grid%nblk(1))*n
    xa = grid%x0(1) + real(i0, R8)*grid%h
    xb = grid%x0(1) + real(i0+n-1, R8)*grid%h
    ya = grid%x0(2) + real(j0, R8)*grid%h
    yb = grid%x0(2) + real(j0+n-1, R8)*grid%h
    cx = xa + 0.5_R8*(xb - xa)
    cy = ya + 0.5_R8*(yb - ya)
    call Morph_AABB_Nearest ( tree, front, cx, cy, s, t, px, py, d2 )
    dc    = sqrt(d2)
    r     = ((0.5_R8*sqrt(2.0_R8))*real(n-1, R8))*grid%h
    slack = 1.0e-9_R8*grid%h
    exact = .false.
    if ( dc - r > thr + slack ) then
      wanted = .false.
    else if ( dc + r < thr - slack ) then
      wanted = .true.
    else
      exact = .true.
      dmin2 = huge(1.0_R8)
      do j = 1, n
        qy = grid%x0(2) + real(j0+j-1, R8)*grid%h
        do i = 1, n
          qx = grid%x0(1) + real(i0+i-1, R8)*grid%h
          call Morph_AABB_Nearest ( tree, front, qx, qy, s, t, px, py, d2 )
          dmin2 = min( dmin2, d2 )
        enddo
      enddo
      wanted = sqrt(dmin2) <= thr
    endif
  end subroutine Morph_LS_Band_Block


  !> The band after a step (THE UPDATE): grid and phi(nbn, nbn, slot) on the
  !> new set, the blocks just activated filled; from(s) the slot that the
  !> block of the new slot s had before, 0 for a block just activated (as
  !> Morph_LS_Grid_Update); nfall the nodes of all the ranks whose fill fell
  !> back. A collective. Refused on every rank, grid and phi untouched, nfall
  !> 0 and from(s) = s (no slot for a grid not initialised), when one rank
  !> refuses: a grid not initialised, phi not allocated or not the grid's
  !> (MORPH_ERR_SHAPE), an exchange that is not the grid's, grids of
  !> different sizes on different ranks (MORPH_ERR_EXCHANGE), m_on not finite
  !> or <= 0, m_off not finite or < m_on (MORPH_ERR_INPUT); then by
  !> Morph_LS_Contour (a value of phi that is not finite, the zero level at
  !> the edge of the band: MORPH_ERR_INPUT), an empty front (MORPH_ERR_INPUT)
  !> and Morph_LS_Fill_Gather (fewer than 4 nodes along an axis of the grid:
  !> MORPH_ERR_SHAPE). An exchange that fails returns its status: before the
  !> new set, everything untouched; in the fill, after it, with the new set,
  !> from, and the new blocks not filled (a NaN) or filled with nfall 0: the
  !> caller stops.
  subroutine Morph_LS_Band_Follow ( grid, exch, phi, m_on, m_off, from, nfall, status )
    type(morph_ls_grid_t),    intent(inout) :: grid
    class(morph_exchange_t),  intent(inout) :: exch
    real(R8), allocatable,    intent(inout) :: phi(:,:,:)
    real(R8),                 intent(in)    :: m_on, m_off
    integer(I4), allocatable, intent(out)   :: from(:)
    integer(I4),              intent(out)   :: nfall
    type(morph_status_t),     intent(out)   :: status
    type(morph_ls_front_t)       :: front
    type(morph_aabb_t)           :: tree
    type(morph_ls_fill_gather_t) :: gath
    real(R8), allocatable :: got(:)
    logical,  allocatable :: want(:)
    integer(I4) :: nb, s, b, code
    real(R8)    :: thr
    logical     :: ok, exact
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    nfall = 0
    nb    = -1
    if ( allocated(grid%blk) ) then
      from = [ (s, s = 1, size(grid%blk)) ]
      nb   = size(grid%owner)
    else
      allocate( from(0) )
    endif
    code = MORPH_OK
    msg  = ''
    if ( nb < 0 ) then
      code = MORPH_ERR_SHAPE
      msg  = 'level-set band: the grid is not initialised'
    else if ( .not. allocated(phi) ) then
      code = MORPH_ERR_SHAPE
      msg  = 'level-set band: phi is not allocated'
    else if ( size(phi,1) /= grid%nbn .or. size(phi,2) /= grid%nbn .or. size(phi,3) /= size(grid%blk) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'level-set band: phi is ', size(phi,1), ' x ', size(phi,2), &
            ' x ', size(phi,3), ' (the grid: ', grid%nbn, ' nodes per block side, ', size(grid%blk), ' blocks here)'
    else if ( exch%rank() /= grid%me .or. exch%nranks() /= grid%nranks ) then
      code = MORPH_ERR_EXCHANGE
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'level-set band: the exchange is rank ', exch%rank(), ' of ', &
            exch%nranks(), ', the grid rank ', grid%me, ' of ', grid%nranks
    else if ( .not. ( m_on > 0.0_R8 .and. m_on <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A)') 'level-set band: the threshold to switch on is ', m_on, ' (finite and > 0)'
    else if ( .not. ( m_off >= m_on .and. m_off <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A,ES10.3,A)') 'level-set band: the threshold to switch off is ', m_off, &
            ' (finite and >= the one to switch on, ', m_on, ')'
    endif
    call Morph_LS_Share_Verdict ( exch, 'level-set band', code, msg, [ real(nb, R8) ], got, status, ok )
    if ( .not. ok ) return
    if ( any( got(2::2) /= real(nb, R8) ) ) then
      write(msg,'(A,I0,A)') 'level-set band: the ranks hold grids of different sizes (', nb, ' blocks here)'
      call status%fail ( MORPH_ERR_EXCHANGE, msg )
      return
    endif

    ! the front after the step, its tree, the decisions of this rank's blocks
    call Morph_LS_Contour ( grid, exch, phi, front, status )
    if ( .not. status%ok() ) return
    if ( front%ns == 0 ) then
      call status%fail ( MORPH_ERR_INPUT, 'level-set band: the front is empty (no zero level on the active blocks)' )
      return
    endif
    call Morph_AABB_Build ( tree, front, status )
    allocate( want(nb) )
    want = .false.
    !$omp parallel do private(thr,exact) schedule(dynamic)
    do b = 1, nb
      if ( grid%owner(b) /= grid%me ) cycle
      thr = m_on
      if ( grid%active(b) ) thr = m_off
      call Morph_LS_Band_Block ( grid, front, tree, b, thr, want(b), exact )
    enddo
    !$omp end parallel do

    ! the gather of phi before the update, the new set, phi on its slots, the new blocks filled
    call Morph_LS_Fill_Gather ( grid, exch, phi, gath, status )
    if ( .not. status%ok() ) return
    call Morph_LS_Grid_Update ( grid, exch, want, from, status )
    if ( .not. status%ok() ) return
    call Morph_LS_Grid_Remap ( from, phi, status )          ! cannot refuse: phi allocated, of the slots before
    call Morph_LS_Fill_Blocks ( grid, exch, front, tree, gath, from == 0, phi, nfall, status )
  end subroutine Morph_LS_Band_Follow

end module Morph_LS_Band

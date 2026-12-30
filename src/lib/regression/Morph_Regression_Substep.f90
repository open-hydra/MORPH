!>@brief The sub-steps of the regression of a 2-D wall: a started regression
!> (Morph_Regression_Init) moved by the displacement the caller asks of each
!> wall segment, until all of it is applied or an event stops the call.
!>
!> A CALL (Morph_Regression_Advance). disp(ns) >= 0 [m] is the normal
!> displacement asked of each wall segment, dmax the largest. With dmax = 0
!> nothing moves and fraction = 1. Else the call is cut into
!> n = ceiling(dmax / (ds_sub h)) equal sub-steps, so that the largest
!> stroke of one, dmax/n, is at most ds_sub h. Sub-step k ends with the
!> displacements D = D0 + disp (k/n), D0 those at the start of the call and
!> the quotient taken first: at k = n, D0 + disp to the bit. An event that
!> stops (Morph_Events: a code below MORPH_EV_STOP_LIMIT) ends the call at
!> the end of the sub-step that gave it, with fraction = k/n, the part of
!> disp applied; without one fraction = 1. The stroke of an event is the
!> largest D at the end of its sub-step.
!>
!> A SUB-STEP, in this order; psi = Morph_LS_Psi(phi, phiP0, phi_I) is the
!> level set of the fluid:
!>  1. psi at the start;
!>  2. the front, the zero level of phi (Morph_LS_Contour), and its tree:
!>     those of step 8 of the sub-step before, made at the first of a call;
!>  3. the speed: per segment of the front its value, its slope and its
!>     bounds from the displacements asked of the wall's sides (THE SPEED ON
!>     THE FRONT), and V at the nodes (Morph_LS_Velocity_Extend, within
!>     those bounds). No displacement asked is below 0, so V <= 0: phi
!>     never decreases;
!>  4. the step, Morph_LS_HJ_Step with dt = 1/n: the speed is the
!>     displacement of the whole call, whose time is 1;
!>  5. the fluid of the step: Morph_LS_Checks_Fluid on the psi of step 1 and
!>     psi now, on the blocks of the start of the sub-step. It comes before
!>     the band: an island that burns out leaves its blocks far from every
!>     front, the band switches them off in this same sub-step, and after
!>     it the nodes that changed side would not be seen;
!>  6. the band, Morph_LS_Band_Follow with m_on = M h and m_off; phiP0 and
!>     phi_I moved to the new slots (Morph_LS_Grid_Remap); on the blocks
!>     just activated phiP0 and phi_I as the start computes them (the signed
!>     distance from the wall front; Morph_LS_Inert_Value);
!>  7. the reinitialisation where E > reinit_thr
!>     (Morph_LS_Reinit_If_Needed_Grid: E over |phi| <= reinit_band h,
!>     reinit_iters iterations, reinit_beta); where it ran, the fluid of
!>     the reinitialisation: Morph_LS_Checks_Fluid on psi before and after
!>     it, added to that of step 5 (touches, ends, volume, nodes back);
!>  8. the front again, the zero level of phi as it is now, its tree and the
!>     gather of phi (Morph_LS_Fill_Gather): the band's own are of phi
!>     before the new set and before the reinitialisation;
!>  9. the wall nodes, Morph_LS_Nodes_Step on that gather and front with
!>     ds = dmax/n, the passing across the anchors on, the casing, the
!>     planes with their mirror flags and the held nodes of the start; then
!>     every node within [x0 + 3 h, x0 + (N - 4) h] on each axis, as the
!>     start asks of the wall;
!> 10. Morph_LS_Checks_Swept on the nodes before and after step 9, each
!>     side with the displacement of its wall segment in the sub-step,
!>     disp/n as disp (1/n); D; Morph_LS_Checks_Spans and
!>     Morph_LS_Checks_Inert (the sides whose two nodes became inert in
!>     step 9: FACE_INERT) and Morph_LS_Checks_Fins (the fin pairs of the
!>     start of half-angle at most fin_angle, each side with the D of its
!>     wall segment: FIN_CONSUMED), the face of their events made the wall segment
!>     of that side; Morph_LS_Checks_Contacts on the groups of steps 5 and
!>     7 with the nodes now, their places at the start, and the D of each
!>     side's wall segment with its limited slope along the wall
!>     (Morph_LS_Velocity_Slopes on the front of the start), and
!>     Morph_LS_Checks_Events (the contacts' touches and islands, and the
!>     ends), all with the stroke;
!> 11. the sums of the regression: vol_fluid and vol_swept (the volumes of
!>     steps 5, 7 and 10: their balance is read on the whole, never on one
!>     sub-step), nsub, nreinit, nfall (the band's fallbacks), nback, nfalse
!>     (the groups of steps 5 and 7 that were no contact), e_last
!>     (the E of step 7), cnt (what fired in the nodes' steps).
!>
!> A SUB-STEP OF THE START. While the start's fields are there and the
!> largest D at the end of the sub-step is within the start's stroke t0
!> (never with t0 = 0: a sub-step moves some segment), steps 2 to 7 give
!> way to the start's field: phi = phi0 + Dn
!> (Morph_LS_Startup_Field) with the D of the end of the sub-step on the
!> segments of the initial front (segment s of front0 is wall segment s),
!> their slopes, limited (Morph_LS_Velocity_Slopes: a D that jumps from one
!> segment to the next needs no flag), and the materials of the wall;
!> then the fluid, Morph_LS_Checks_Fluid on the psi of step 1 and psi now.
!> No step, no band (the start's band covers M h + t0), no
!> reinitialisation: nreinit, nfall and e_last stay, and nfell adds the
!> fallbacks of the field, summed over the ranks. Steps 8 to 11 follow as
!> above, but that the wall nodes read the field itself at their places,
!> Morph_LS_Startup_Point with the material that material_at gives there,
!> and not the bicubic of its nodes (the gather carries it: Morph_LS_Fill's
!> exact): they are on the zero level of the start's field to the
!> rounding, wherever the grid's nodes fall. The first sub-step that ends
!> beyond t0 is a sub-step as above, from the phi of the start; it frees
!> the fields of the start alone (phi0, cps, cpt, nmat), and no sub-step of
!> the start follows it (D only grows, and the fields are gone). t0 is read
!> at every call, as the other parameters; the start's band was made for
!> the t0 given at the start: a larger one may take the front to the
!> band's edge, where Morph_LS_Contour refuses.
!>
!> THE SPEED ON THE FRONT. Side sd of the chains of wall nodes, in chain
!> order (an open chain node k to k+1, a closed one also its last to its
!> first), is the wall segment cseg(sd) wherever its nodes are now, and
!> carries the displacement asked of it, the speed at its middle. A segment
!> of the front reads the line of the side nearest to its own middle
!> (Morph_LS_Velocity_Wall): the side's value, with a slope along the wall
!> from the two sides beside it, limited, flat at an extremum and beside a
!> jump, so that a displacement that jumps from one side to the next is
!> not smeared and needs no flag; and the speed read at a node stays
!> between the least and the largest of the values of that side and of the
!> two beside it. A side whose two nodes coincide carries nothing.
!>
!> THE ORDER OF OPERATIONS is part of the contract (the parentheses), as in
!> Morph_LS_HJ: an emulation in that order gives the same bits.
!>
!> THE OTHER RANKS. Morph_Regression_Advance is a collective: every rank
!> calls it with the same disp, outside any OpenMP region. The front, the
!> nodes, the events and the sums are the same on every rank, with the same
!> bits for any split of the blocks and any number of threads.
!>
!> Never stops, no I/O. Refused before the first sub-step, the regression
!> untouched and fraction = 0, on every rank when one refuses: a regression
!> not started, disp not one value per wall segment (MORPH_ERR_SHAPE); a
!> displacement negative or not finite, ranks that ask different largest
!> displacements, ds_sub not finite and positive, more sub-steps than half
!> the largest integer, M h not finite and positive, m_off not finite or
!> below M h, reinit_iters < 0, reinit_beta < 0 or not finite, reinit_band
!> not finite and positive, a reinit_thr that is a NaN, 4 reinit_iters >
!> M - 2 (the reinitialisation would reach the nodes within 2 h of the front
!> from the edge of the band), an open chain without casing and planes, a
!> start's stroke t0 negative or not finite, fin_angle not finite, below 0
!> or above pi/4, material_at not given where the call's first sub-step is
!> of the start (MORPH_ERR_INPUT). A status
!> that is not MORPH_OK from a sub-step (an
!> exchange that fails, the zero level at the edge of the band or none left,
!> a block just activated beyond an open end of the casing, a wall node
!> within 3 nodes of the grid's edge) leaves the regression not ready once
!> the step has changed phi, its fields those of a sub-step half done, and
!> fraction the part applied by the sub-steps before it: the caller frees
!> it.
module Morph_Regression_Substep
  use iso_fortran_env,   only: I4 => int32, R8 => real64
  use Morph_Types_m
  use Morph_Events,      only: morph_event_list_t
  use Morph_Exchange,    only: morph_exchange_t
  use Morph_LS_Grid,     only: Morph_LS_Grid_Remap, Morph_LS_HJ_Step
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Contour, Morph_LS_Signed_Value, Morph_LS_Share_Verdict
  use Morph_AABB,        only: morph_aabb_t, Morph_AABB_Build, Morph_AABB_Nearest
  use Morph_LS_Velocity, only: Morph_LS_Velocity_Slopes, Morph_LS_Velocity_Extend, Morph_LS_Velocity_Wall
  use Morph_LS_Band,     only: Morph_LS_Band_Follow
  use Morph_LS_Fill,     only: morph_ls_fill_gather_t, morph_ls_field_t, Morph_LS_Fill_Gather
  use Morph_LS_Reinit,   only: Morph_LS_Reinit_If_Needed_Grid
  use Morph_LS_Inert,    only: Morph_LS_Inert_Value, Morph_LS_Inert_Unit, Morph_LS_Psi
  use Morph_LS_Startup,  only: Morph_LS_Startup_Field, Morph_LS_Startup_Point
  use Morph_LS_Nodes,    only: Morph_LS_Nodes_Step
  use Morph_LS_Checks,   only: Morph_LS_Checks_Fluid, Morph_LS_Checks_Swept, Morph_LS_Checks_Spans, &
                               Morph_LS_Checks_Events, Morph_LS_Checks_Inert, Morph_LS_Checks_Fins, MORPH_LS_FIN_FACE, &
                               Morph_LS_Checks_Contacts, morph_ls_groups_t
  use Morph_Regression,  only: morph_regression_t, morph_material_at_i, MORPH_FACE_BURNING

  implicit none
  private

  public :: Morph_Regression_Advance

  !> The start's field at a point (Morph_LS_Startup_Point) for the wall
  !> nodes of a sub-step of the start: the fronts and trees of the
  !> regression, the D of the end of the sub-step with its slopes, the
  !> materials of the wall and the caller's material function.
  type, extends(morph_ls_field_t) :: start_field_t
    type(morph_ls_front_t), pointer :: front0 => null(), frontE => null()
    type(morph_aabb_t),     pointer :: tree0 => null(), treeE => null()
    integer(I4),            pointer :: smat(:) => null()
    real(R8), allocatable :: dval(:), dg(:)
    procedure(morph_material_at_i), pointer, nopass :: mat => null()
  contains
    procedure :: at => start_field_at
  end type start_field_t

contains

  !> The start's field and its gradient at (px, py).
  pure subroutine start_field_at ( this, px, py, v, gx, gy )
    class(start_field_t), intent(in)  :: this
    real(R8),             intent(in)  :: px, py
    real(R8),             intent(out) :: v, gx, gy
    call Morph_LS_Startup_Point ( this%frontE, this%treeE, this%front0, this%tree0, this%dval, this%dg, this%smat, &
                                  this%mat ( px, py ), px, py, v, gx, gy )
  end subroutine start_field_at


  !> One call (module header): the regression moved by disp(ns), the events
  !> appended to events, fraction the part of disp applied. A collective.
  !> material_at, as given to the start: the material at a point, for the
  !> sub-steps of the start.
  subroutine Morph_Regression_Advance ( reg, disp, exch, events, fraction, status, material_at )
    type(morph_regression_t), intent(inout), target :: reg
    real(R8),                 intent(in)    :: disp(:)
    class(morph_exchange_t),  intent(inout) :: exch
    type(morph_event_list_t), intent(inout) :: events
    real(R8),                 intent(out)   :: fraction
    type(morph_status_t),     intent(out)   :: status
    procedure(morph_material_at_i), optional :: material_at
    type(morph_ls_front_t)       :: front
    type(morph_aabb_t)           :: tree
    type(morph_ls_fill_gather_t) :: gath
    type(morph_status_t)         :: st
    type(start_field_t), target  :: sfield
    type(morph_ls_groups_t)      :: grp(2)                             ! the groups of steps 5 and 7
    real(R8),    allocatable :: got(:), d0(:), val(:), g(:), vlo(:), vhi(:), vls(:,:,:), psi0(:,:,:), psi1(:,:,:)
    real(R8),    allocatable :: xp(:,:), dside(:), vside(:), dslope(:)
    integer(I4), allocatable :: from(:)
    logical,     allocatable :: alp(:,:), burning(:), inp(:)
    integer(I4) :: code, n, k, e, a, nfall, ntouch, ngone, nback, nbad, ne0, nfell, ngr, nfalse, kt, kg, kf
    real(R8)    :: dmax, q, dt, fk, ds, m_on, eik, dvol, swept, stroke, lo, hi
    logical     :: ok, have, done, halt, touched, start, instart
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    fraction = 0.0_R8
    code = MORPH_OK
    msg  = ''
    dmax = 0.0_R8
    q    = 0.0_R8
    touched = .false.
    if ( .not. reg%ready ) then
      code = MORPH_ERR_SHAPE
      msg  = 'regression advance: the regression is not started'
    else if ( size(disp) /= size(reg%D) ) then
      code = MORPH_ERR_SHAPE
      write(msg,'(A,I0,A,I0,A)') 'regression advance: ', size(disp), ' displacements for ', size(reg%D), ' wall segments'
    else if ( .not. all( disp >= 0.0_R8 .and. disp <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      msg  = 'regression advance: a displacement negative or not finite'
    else if ( .not. ( reg%par%ds_sub > 0.0_R8 .and. reg%par%ds_sub <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A)') 'regression advance: the stroke of a sub-step ds_sub is ', reg%par%ds_sub, &
            ' (finite and > 0)'
    else if ( .not. ( reg%par%M*reg%grid%h > 0.0_R8 .and. reg%par%M*reg%grid%h <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A)') 'regression advance: the band''s margin M h is ', reg%par%M*reg%grid%h, &
            ' (finite and > 0)'
    else if ( .not. ( reg%par%m_off >= reg%par%M*reg%grid%h .and. reg%par%m_off <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A,ES10.3,A)') 'regression advance: the band''s off margin m_off is ', reg%par%m_off, &
            ' (finite and >= M h, ', reg%par%M*reg%grid%h, ')'
    else if ( reg%par%reinit_iters < 0 ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,I0,A)') 'regression advance: ', reg%par%reinit_iters, ' iterations of the reinitialisation (>= 0)'
    else if ( .not. ( reg%par%reinit_beta >= 0.0_R8 .and. reg%par%reinit_beta <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A)') 'regression advance: the reinitialisation''s beta is ', reg%par%reinit_beta, &
            ' (finite and >= 0)'
    else if ( .not. ( reg%par%reinit_band > 0.0_R8 .and. reg%par%reinit_band <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A)') 'regression advance: the reinitialisation''s band is ', reg%par%reinit_band, &
            ' h (finite and > 0)'
    else if ( reg%par%reinit_thr /= reg%par%reinit_thr ) then
      code = MORPH_ERR_INPUT
      msg  = 'regression advance: the reinitialisation''s threshold is a NaN'
    else if ( .not. ( 4.0_R8*real(reg%par%reinit_iters, R8) <= reg%par%M - 2.0_R8 ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,I0,A,ES10.3,A)') 'regression advance: ', reg%par%reinit_iters, &
            ' iterations of the reinitialisation in a band of M = ', reg%par%M, ' (4 iterations <= M - 2)'
    else if ( .not. reg%has_casing .and. size(reg%plane_p,2) == 0 .and. .not. all( reg%nodes%closed ) ) then
      code = MORPH_ERR_INPUT
      msg  = 'regression advance: an open chain needs the casing or a plane for its ends'
    else if ( .not. ( reg%par%t0 >= 0.0_R8 .and. reg%par%t0 <= huge(1.0_R8) ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A)') 'regression advance: the start''s stroke t0 is ', reg%par%t0, &
            ' (finite and >= 0)'
    else if ( .not. ( reg%par%fin_angle >= 0.0_R8 .and. reg%par%fin_angle <= MORPH_LS_FIN_FACE ) ) then
      code = MORPH_ERR_INPUT
      write(msg,'(A,ES10.3,A)') 'regression advance: the fin angle fin_angle is ', reg%par%fin_angle, &
            ' rad (finite, >= 0 and <= pi/4)'
    else
      dmax = maxval(disp)
      q    = dmax/(reg%par%ds_sub*reg%grid%h)
      if ( .not. ( q <= 0.5_R8*real(huge(1_I4), R8) ) ) then
        code = MORPH_ERR_INPUT
        write(msg,'(A,ES10.3,A)') 'regression advance: ', q, ' sub-steps asked (the displacement over ds_sub h)'
      else if ( dmax > 0.0_R8 .and. allocated(reg%phi0) .and. .not. present(material_at) ) then
        if ( maxval( reg%D + disp*(real(1, R8)/real(max( 1, ceiling(q) ), R8)) ) <= reg%par%t0 ) then
          code = MORPH_ERR_INPUT
          msg  = 'regression advance: the first sub-step is of the start, and material_at is not given'
        endif
      endif
    endif
    call Morph_LS_Share_Verdict ( exch, 'regression advance', code, msg, [ dmax ], got, status, ok )
    if ( .not. ok ) return
    if ( any( got(2::2) /= dmax ) ) then
      call status%fail ( MORPH_ERR_INPUT, 'regression advance: the ranks ask different displacements' )
      return
    endif
    if ( dmax == 0.0_R8 ) then
      fraction = 1.0_R8
      return
    endif

    n    = max( 1, ceiling(q) )
    dt   = 1.0_R8/real(n, R8)
    ds   = dmax/real(n, R8)
    m_on = reg%par%M*reg%grid%h
    d0   = reg%D
    burning = reg%face_kind(reg%cseg) == MORPH_FACE_BURNING
    vside   = disp(reg%cseg)
    dside   = vside*dt
    have    = .false.
    start   = allocated(reg%phi0)
    if ( start ) then
      sfield%front0 => reg%front0
      sfield%frontE => reg%frontE
      sfield%tree0  => reg%tree0
      sfield%treeE  => reg%treeE
      sfield%smat   => reg%face_mat
      if ( present(material_at) ) sfield%mat => material_at
    endif
    do k = 1, n
      touched = .false.
      ngr  = 0
      psi0 = Morph_LS_Psi ( reg%phi, reg%phiP0, reg%phiI )              ! 1
      instart = .false.
      if ( start ) instart = maxval( d0 + disp*(real(k, R8)/real(n, R8)) ) <= reg%par%t0
      nfell = 0
      if ( instart ) then
        call start_field ()                                             ! the start's field in place of 2 to 7
      else
        call evolve ()                                                  ! 2 to 7
      endif
      if ( .not. status%ok() ) return
      call Morph_LS_Contour ( reg%grid, exch, reg%phi, front, st )      ! 8
      if ( failed () ) return
      call Morph_AABB_Build ( tree, front, st )
      call Morph_LS_Fill_Gather ( reg%grid, exch, reg%phi, gath, st )
      if ( failed () ) return
      have = .true.
      if ( instart ) gath%exact => sfield
      xp   = reg%nodes%x                                                ! 9
      alp  = reg%nodes%alive
      inp  = reg%nodes%inert
      if ( reg%has_casing ) then
        call Morph_LS_Nodes_Step ( reg%nodes, gath, front, tree, ds, .true., reg%cnt, st, casing=reg%casing, &
                                   plane_p=reg%plane_p, plane_n=reg%plane_n, plane_mirror=reg%plane_mirror, &
                                   hold=reg%hold )
      else
        call Morph_LS_Nodes_Step ( reg%nodes, gath, front, tree, ds, .true., reg%cnt, st, &
                                   plane_p=reg%plane_p, plane_n=reg%plane_n, plane_mirror=reg%plane_mirror, &
                                   hold=reg%hold )
      endif
      if ( failed () ) return
      do a = 1, 2
        lo = reg%grid%x0(a) + 3.0_R8*reg%grid%h
        hi = reg%grid%x0(a) + real(reg%grid%nblk(a)*reg%grid%nbn - 4, R8)*reg%grid%h
        if ( .not. all( lo <= reg%nodes%x(a,:) .and. reg%nodes%x(a,:) <= hi ) ) &
          call st%fail ( MORPH_ERR_INPUT, 'regression advance: a wall node within 3 nodes of the grid''s edge or beyond' )
      enddo
      if ( failed () ) return
      call Morph_LS_Checks_Swept ( xp, reg%nodes%x, reg%nodes%first, reg%nodes%closed, burning, dside, &            ! 10
                                   reg%par%axisym, swept, st )
      if ( failed () ) return
      fk     = real(k, R8)/real(n, R8)
      reg%D  = d0 + disp*fk
      stroke = maxval(reg%D)
      ne0    = events%n
      call Morph_LS_Checks_Spans ( reg%nodes%x, reg%x_ref, reg%nodes%first, reg%nodes%closed, reg%nodes%anchor, &
                                   reg%hold, stroke, events, st )
      if ( failed () ) return
      call Morph_LS_Checks_Inert ( inp, reg%nodes%inert, reg%nodes%first, reg%nodes%closed, stroke, events, st )
      if ( failed () ) return
      call Morph_LS_Checks_Fins ( reg%fin_a, reg%fin_b, reg%fin_gap, reg%fin_half, reg%nodes%first, reg%nodes%closed, &
                                  reg%D(reg%cseg), reg%par%fin_angle, reg%grid%h, stroke, events, st )
      if ( failed () ) return
      do e = ne0 + 1, events%n
        events%ev(e)%face = reg%cseg(events%ev(e)%face)
      enddo
      ntouch = 0
      ngone  = 0
      nfalse = 0
      dslope = reg%D
      call Morph_LS_Velocity_Slopes ( reg%front0, reg%D, dslope, st, limited=.true. )
      if ( failed () ) return
      do e = 1, ngr
        call Morph_LS_Checks_Contacts ( grp(e), reg%grid%x0, reg%grid%h, reg%nodes%x, reg%x_ref, reg%nodes%first, &
                                        reg%nodes%closed, reg%D(reg%cseg), dslope(reg%cseg), kt, kg, kf, st )
        if ( failed () ) return
        ntouch = ntouch + kt
        ngone  = ngone + kg
        nfalse = nfalse + kf
      enddo
      call Morph_LS_Checks_Events ( ntouch, ngone, alp, reg%nodes%alive, reg%end_face, stroke, events, st )
      if ( failed () ) return
      reg%vol_fluid = reg%vol_fluid + dvol                              ! 11
      reg%vol_swept = reg%vol_swept + swept
      reg%nsub      = reg%nsub + 1
      reg%nfall     = reg%nfall + nfall
      reg%nback     = reg%nback + nback
      reg%nfalse    = reg%nfalse + nfalse
      reg%nfell     = reg%nfell + nfell
      if ( done ) reg%nreinit = reg%nreinit + 1
      reg%e_last    = eik
      fraction      = fk
      halt = .false.
      do e = ne0 + 1, events%n
        if ( events%ev(e)%stops ) halt = .true.
      enddo
      if ( halt ) exit
    enddo

  contains

    !> Steps 2 to 7 of a sub-step (module header).
    subroutine evolve ()
      if ( .not. have ) then                                            ! 2
        call Morph_LS_Contour ( reg%grid, exch, reg%phi, front, st )
        if ( failed () ) return
        call Morph_AABB_Build ( tree, front, st )
      endif
      if ( allocated(val) ) deallocate( val, g, vlo, vhi )              ! 3
      allocate( val(front%ns), g(front%ns), vlo(front%ns), vhi(front%ns) )
      call Morph_LS_Velocity_Wall ( front, reg%nodes%first, reg%nodes%closed, reg%nodes%x, vside, val, g, vlo, vhi, st )
      if ( failed () ) return
      if ( allocated(vls) ) deallocate( vls )
      allocate( vls(reg%grid%nbn, reg%grid%nbn, size(reg%grid%blk)) )
      call Morph_LS_Velocity_Extend ( reg%grid, front, tree, val, g, vls, st, vlo, vhi )
      if ( failed () ) return
      if ( allocated(reg%phi0) ) deallocate( reg%phi0, reg%cps, reg%cpt, reg%nmat )
      touched = .true.
      call Morph_LS_HJ_Step ( reg%grid, exch, reg%phi, vls, dt, st )   ! 4
      if ( failed () ) return
      nback  = 0                                                        ! 5
      dvol   = 0.0_R8
      psi1   = Morph_LS_Psi ( reg%phi, reg%phiP0, reg%phiI )
      call fluid ()
      if ( failed () ) return
      call Morph_LS_Band_Follow ( reg%grid, exch, reg%phi, m_on, reg%par%m_off, from, nfall, st )   ! 6
      if ( failed () ) return
      call Morph_LS_Grid_Remap ( from, reg%phiP0, st )
      call Morph_LS_Grid_Remap ( from, reg%phiI, st )
      call new_block_fields ( reg, from == 0, nbad )
      code = MORPH_OK
      msg  = ''
      if ( nbad > 0 ) then
        code = MORPH_ERR_INPUT
        write(msg,'(A,I0,A)') 'regression advance: ', nbad, &
              ' nodes of the blocks just activated beyond an open end of the casing (it must cover the grid)'
      endif
      call Morph_LS_Share_Verdict ( exch, 'regression advance, inert field', code, msg, [ 0.0_R8 ], got, st, ok )
      if ( failed () ) return
      psi0 = Morph_LS_Psi ( reg%phi, reg%phiP0, reg%phiI )              ! 7
      call Morph_LS_Reinit_If_Needed_Grid ( reg%grid, exch, reg%phi, reg%par%reinit_band*reg%grid%h, &
                                            reg%par%reinit_thr, reg%par%reinit_iters, reg%par%reinit_beta, done, eik, st )
      if ( failed () ) return
      if ( done ) then
        psi1 = Morph_LS_Psi ( reg%phi, reg%phiP0, reg%phiI )
        call fluid ()
        if ( failed () ) return
      endif
    end subroutine evolve

    !> A sub-step of the start in place of steps 2 to 7 (module header): the
    !> start's field with the D of the end of the sub-step, and its fluid.
    subroutine start_field ()
      sfield%dval = d0 + disp*(real(k, R8)/real(n, R8))
      sfield%dg   = sfield%dval
      call Morph_LS_Velocity_Slopes ( reg%front0, sfield%dval, sfield%dg, st, limited=.true. )
      if ( failed () ) return
      touched = .true.
      call Morph_LS_Startup_Field ( reg%grid, reg%front0, sfield%dval, sfield%dg, reg%face_mat, reg%cps, reg%cpt, &
                                    reg%nmat, reg%phi0, reg%phi, nfell, st )
      code = st%code
      msg  = st%message
      call Morph_LS_Share_Verdict ( exch, 'regression advance, start field', code, msg, [ real(nfell, R8) ], got, st, ok )
      if ( failed () ) return
      nfell  = nint( sum( got(2::2) ), I4 )
      nfall  = 0
      done   = .false.
      eik    = reg%e_last
      nback  = 0
      dvol   = 0.0_R8
      psi1   = Morph_LS_Psi ( reg%phi, reg%phiP0, reg%phiI )
      call fluid ()
      if ( failed () ) return
    end subroutine start_field

    !> True when the last call failed: its status returned, and the
    !> regression not ready once the sub-step has changed it.
    logical function failed ()
      failed = .not. st%ok()
      if ( .not. failed ) return
      status = st
      if ( touched ) reg%ready = .false.
    end function failed

    !> The fluid from psi0 to psi1 (Morph_LS_Checks_Fluid): its groups kept
    !> for the contacts of step 10; the volume and the nodes back added.
    subroutine fluid ()
      integer(I4) :: nt, ng, nb
      real(R8)    :: dv
      ngr = ngr + 1
      call Morph_LS_Checks_Fluid ( reg%grid, exch, psi0, psi1, reg%par%axisym, nt, ng, dv, nb, st, groups=grp(ngr) )
      nback  = nback + nb
      dvol   = dvol + dv
    end subroutine fluid

  end subroutine Morph_Regression_Advance


  !> phiP0 and phi_I at the nodes of the slots marked new, as the start
  !> computes them (Morph_Regression_Init, step 6); nbad the nodes whose
  !> nearest casing point is an open end of the casing.
  subroutine new_block_fields ( reg, new, nbad )
    type(morph_regression_t), intent(inout) :: reg
    logical,                  intent(in)    :: new(:)
    integer(I4),              intent(out)   :: nbad
    real(R8), allocatable :: u(:,:)
    integer(I4) :: n, k, b, i0, j0, i, j, s, kb, bad
    real(R8)    :: qx, qy, t, px, py, d2, v
    logical     :: beyond

    n = reg%grid%nbn
    allocate( u(2, size(reg%plane_p,2)) )
    if ( size(u,2) > 0 ) call Morph_LS_Inert_Unit ( reg%plane_n, u, bad )
    nbad = 0
    do k = 1, size(reg%grid%blk)
      if ( .not. new(k) ) cycle
      b  = reg%grid%blk(k)
      i0 = mod(b-1, reg%grid%nblk(1))*n
      j0 = ((b-1)/reg%grid%nblk(1))*n
      !$omp parallel do private(i,j,qx,qy,s,t,px,py,d2,v,kb,beyond) reduction(+:nbad)
      do j = 1, n
        do i = 1, n
          qx = reg%grid%x0(1) + real(i0+i-1, R8)*reg%grid%h
          qy = reg%grid%x0(2) + real(j0+j-1, R8)*reg%grid%h
          call Morph_AABB_Nearest ( reg%treeW, reg%frontW, qx, qy, s, t, px, py, d2 )
          reg%phiP0(i,j,k) = Morph_LS_Signed_Value ( reg%frontW, qx, qy, s, t, px, py, d2 )
          if ( reg%has_casing ) then
            call Morph_LS_Inert_Value ( qx, qy, reg%plane_p, u, v, kb, px, py, beyond, reg%casing )
          else
            call Morph_LS_Inert_Value ( qx, qy, reg%plane_p, u, v, kb, px, py, beyond )
          endif
          if ( beyond ) nbad = nbad + 1
          reg%phiI(i,j,k) = v
        enddo
      enddo
      !$omp end parallel do
    enddo
  end subroutine new_block_fields

end module Morph_Regression_Substep

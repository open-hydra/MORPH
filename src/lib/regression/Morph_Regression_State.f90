!>@brief The state of a regression, for a restart: Morph_Regression_Pack
!> writes it into an array of integers and one of reals, and
!> Morph_Regression_Unpack makes the regression again from them. The library
!> opens no file: the caller keeps the two arrays, and writes them where
!> and how it chooses, every real with all its bits.
!>
!> WHAT THE STATE HOLDS.
!>  - What the start was given (Morph_Regression_Init): the wall, the grid
!>    (nbn, nblk, h, x0), the parameters, the casing (every component of
!>    its front), the planes with their mirror flags, the vertices held
!>    (those that are nodes: the start reads no other).
!>  - What the sub-steps changed since (Morph_Regression_Advance): the
!>    blocks that are active; phi, phi_P0 and phi_I on them, block by
!>    block; of the wall nodes their places, the anchors, the inert ones,
!>    u, r0, the ends alive, d0, kp and the bends; D; the sums vol_fluid,
!>    vol_swept, nsub, nreinit, nfall, nback, nfell, nfalse, e_last and cnt; the
!>    parameters as they are now (the caller may change them between
!>    calls); and whether the start's stroke is over (its fields freed).
!> It holds no owner of a block: the state is the same on every rank, and
!> does not depend on the split of the blocks among them.
!>
!> PACK is a collective: the ranks share their verdict, then one allgather
!> brings the three fields of every active block to every rank. It changes
!> nothing in the regression.
!>
!> UNPACK is a collective too. The ranks share their verdict, the lengths
!> and the check value of the state each was given (all the same); then
!> the regression is started from what the start was given, on the owners
!> given now (which need not be those of the run that packed), with the
!> caller's material_at: the same code on the same values gives the same
!> bits. The planes, their mirror flags and the held vertices are given to
!> that start also where the first one had none, as arrays of no plane and
!> of flags all false, which it reads as none. Then what the sub-steps
!> changed is put back: where the start's stroke is over its fields are
!> freed and the grid is made again with the active blocks of the state;
!> the three fields, the nodes, D, the sums, the counts and the parameters
!> are those of the state. The calls of Morph_Regression_Advance that
!> follow give the bits of the run that was not interrupted.
!>
!> THE ARRAYS (version MORPH_REG_STATE_VERSION). A logical is an integer,
!> 1 or 0. The integers begin with a header: the mark; the version; the
!> lengths of the two arrays; the check value; nbn, nblk(2); the wall's
!> vertices and segments; the nodes and the chains; the planes; the
!> casing's vertices and segments (0 without a casing); the active blocks;
!> the start's stroke still on; axisym and reinit_iters as given to the
!> start, then as they are now. Then: the wall's segments, kinds and
!> materials; the casing's seg, prev, next and brk; the mirror flags; the
!> held vertices; the active blocks; nsub, nreinit, nfall, nback, nfell,
!> the 11 counts of cnt and nfalse; of the nodes alive, anchor, inert, bend_on and
!> bend_cvx. The reals: h, x0; M, t0, m_off, anchor_angle, ds_sub,
!> reinit_band, reinit_thr, reinit_beta and fin_angle as given to the
!> start, then as they are now; the wall's vertices; the casing's x, slen, tu and pn; the
!> planes' points, then their normals; D; vol_fluid, vol_swept, e_last; of
!> the nodes x, u, r0, d0, kp, bend_x and bend_n; then, for each active
!> block in block order, phi, phi_P0 and phi_I.
!> THE CHECK VALUE. f = 0; then for every integer but the check value
!> itself, in order, its low 16 bits and its high 16 bits, and for every
!> real, in order, its 64 bits 16 at a time from the lowest:
!> f = mod( 65599 f + those 16 bits, 2**31 - 1 ).
!>
!> Never stops, no I/O. Pack refuses a regression that is not started, an
!> exchange that is not that of its grid (MORPH_ERR_EXCHANGE), a regression
!> a component of which has not the size the others give it, and a state
!> longer than an array can be, 2**31 - 1 values (MORPH_ERR_SHAPE: the
!> fields, the map and the held nodes with the verdict; the length, and
!> the count of what is written, after it, the same on every rank since
!> they read what every rank holds). Unpack refuses, with MORPH_ERR_STATE and the
!> regression left not started: integers fewer than a header, another mark,
!> another version, lengths that are not those written in the header, a
!> size below 0, sizes that do not account for those lengths, active blocks
!> that are not as many as the header counts, a check value that is not
!> that of the arrays (a state changed after it was packed), ranks that
!> were not given the same state, and a state that is not that of the
!> regression started from it (its nodes, its chains, or inside the start's
!> stroke its active blocks). What Morph_Regression_Init refuses (the
!> owners, an exchange that fails) comes back with its own status. As for
!> that start, owner and material_at must be the same on every rank:
!> nothing compares them.
module Morph_Regression_State
  use iso_fortran_env,   only: I4 => int32, I8 => int64, R8 => real64
  use Morph_Types_m
  use Morph_Exchange,    only: morph_exchange_t
  use Morph_LS_Grid,     only: Morph_LS_Grid_Init
  use Morph_LS_Distance, only: morph_ls_front_t, Morph_LS_Share_Verdict
  use Morph_Regression,  only: morph_regression_t, morph_wall2d_t, morph_reg_params_t, morph_material_at_i, &
                               Morph_Regression_Init, Morph_Regression_Free

  implicit none
  private

  integer(I4), parameter, public :: MORPH_REG_STATE_VERSION = 3
  integer(I4), parameter :: MARK  = 77*2**24 + 82*2**16 + 83*2**8 + 84   ! the first integer of a state: the bytes of MRST
  integer(I4), parameter :: NHEAD = 21             ! the integers of the header
  integer(I4), parameter :: KCHK  = 5              ! where the check value is
  integer(I4), parameter :: NSUM  = 17             ! nsub, nreinit, nfall, nback, nfell, the 11 counts and nfalse
  integer(I4), parameter :: NPAR  = 9              ! the real parameters
  integer(I8), parameter :: FMUL  = 65599_I8, FMOD = 2147483647_I8      ! the check value's multiplier and modulus

  public :: Morph_Regression_Pack, Morph_Regression_Unpack

contains

  !> The state of reg into ints and reals (module header). A collective.
  subroutine Morph_Regression_Pack ( reg, exch, ints, reals, status )
    type(morph_regression_t), intent(in)    :: reg
    class(morph_exchange_t),  intent(inout) :: exch
    integer(I4), allocatable, intent(out)   :: ints(:)
    real(R8),    allocatable, intent(out)   :: reals(:)
    type(morph_status_t),     intent(out)   :: status
    integer(I4), allocatable :: counts(:), off(:), seen(:)
    real(R8),    allocatable :: mine(:), gath(:), got(:)
    logical,     allocatable :: hv(:)
    integer(I8) :: li, lr
    integer(I4) :: nbn, nb, nv, ns, nn, nch, npl, cnv, cns, nact, n2, ni, nr, ki, kr, b, s, r, me, nrk, code, src
    logical     :: ok, fit
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    code = MORPH_OK
    msg  = ''
    if ( .not. reg%ready ) then
      code = MORPH_ERR_SHAPE
      msg  = 'regression pack: the regression is not started'
    else if ( exch%rank() /= reg%grid%me .or. exch%nranks() /= reg%grid%nranks ) then
      code = MORPH_ERR_EXCHANGE
      write(msg,'(A,I0,A,I0,A,I0,A,I0)') 'regression pack: the exchange is rank ', exch%rank(), ' of ', exch%nranks(), &
            ', the grid rank ', reg%grid%me, ' of ', reg%grid%nranks
    else                                           ! what is read by index before the count of what is written
      fit = allocated(reg%phi) .and. allocated(reg%phiP0) .and. allocated(reg%phiI) .and. allocated(reg%vmap) .and. &
            allocated(reg%hold)
      if ( fit ) fit = all( shape(reg%phi)   == [ reg%grid%nbn, reg%grid%nbn, size(reg%grid%blk) ] ) .and. &
                       all( shape(reg%phiP0) == [ reg%grid%nbn, reg%grid%nbn, size(reg%grid%blk) ] ) .and. &
                       all( shape(reg%phiI)  == [ reg%grid%nbn, reg%grid%nbn, size(reg%grid%blk) ] ) .and. &
                       size(reg%vmap) == reg%nodes%nn .and. size(reg%hold) == reg%nodes%nn
      if ( .not. fit ) then
        code = MORPH_ERR_SHAPE
        msg  = 'regression pack: a field, the map or the held nodes of the regression has not its size'
      endif
    endif
    call Morph_LS_Share_Verdict ( exch, 'regression pack', code, msg, [ real(R8) :: ], got, status, ok )
    if ( .not. ok ) return

    nbn  = reg%grid%nbn
    nb   = size(reg%grid%active)
    nv   = size(reg%wall_x,2)
    ns   = size(reg%wall_seg,2)
    nn   = reg%nodes%nn
    nch  = reg%nodes%nch
    npl  = size(reg%plane_p,2)
    cnv  = reg%casing%nv                           ! 0 and 0 without a casing: a front that was not made
    cns  = reg%casing%ns
    nact = count(reg%grid%active)
    li   = int(NHEAD + NSUM, I8) + 4_I8*ns + 4_I8*cns + cnv + npl + nv + nb + 2_I8*nch + 6_I8*nn
    lr   = int(3 + 2*NPAR + 3, I8) + 2_I8*nv + 4_I8*cnv + 3_I8*cns + 4_I8*npl + ns + 18_I8*nn &
           + 3_I8*int(nbn, I8)*int(nbn, I8)*int(nact, I8)
    if ( li > int(huge(1_I4), I8) .or. lr > int(huge(1_I4), I8) ) then
      call status%fail ( MORPH_ERR_SHAPE, 'regression pack: the state is too long for its arrays (2**31 - 1 values at most)' )
      return
    endif
    n2   = nbn*nbn
    ni   = int(li, I4)
    nr   = int(lr, I4)

    ! the three fields of every active block, on every rank: each rank's active blocks come in block order
    me  = exch%rank()
    nrk = exch%nranks()
    allocate( counts(0:nrk-1), off(0:nrk-1), seen(0:nrk-1) )
    counts = 0
    do b = 1, nb
      if ( reg%grid%active(b) ) counts(reg%grid%owner(b)) = counts(reg%grid%owner(b)) + 3*n2
    enddo
    allocate( mine(counts(me)), gath(sum(counts)) )
    do s = 1, size(reg%grid%blk)
      mine(3*n2*(s-1)+1      : 3*n2*(s-1)+n2)   = reshape( reg%phi(:,:,s),   [ n2 ] )
      mine(3*n2*(s-1)+n2+1   : 3*n2*(s-1)+2*n2) = reshape( reg%phiP0(:,:,s), [ n2 ] )
      mine(3*n2*(s-1)+2*n2+1 : 3*n2*s)          = reshape( reg%phiI(:,:,s),  [ n2 ] )
    enddo
    call exch%allgather ( mine, gath, counts, status )
    if ( .not. status%ok() ) return
    off(0) = 0
    do r = 1, nrk - 1
      off(r) = off(r-1) + counts(r-1)
    enddo

    ! the vertices held: the start reads its flags only at the vertices that are nodes, where hold has them
    allocate( hv(nv) )
    hv = .false.
    do s = 1, nn
      hv(reg%vmap(s)) = reg%hold(s)
    enddo

    allocate( ints(ni), reals(nr) )
    ki = 0
    kr = 0
    call puti ( [ MARK, MORPH_REG_STATE_VERSION, ni, nr, 0, nbn, reg%grid%nblk(1), reg%grid%nblk(2), nv, ns, nn, nch, npl, &
                  cnv, cns, nact, l2i(allocated(reg%phi0)), l2i(reg%par0%axisym), reg%par0%reinit_iters, &
                  l2i(reg%par%axisym), reg%par%reinit_iters ] )
    call puti ( reshape( reg%wall_seg, [ size(reg%wall_seg) ] ) )
    call puti ( reg%face_kind )
    call puti ( reg%face_mat )
    if ( cns > 0 ) then                            ! a casing has segments: the start refuses one with none
      call puti ( reshape( reg%casing%seg, [ size(reg%casing%seg) ] ) )
      call puti ( reg%casing%prev )
      call puti ( reg%casing%next )
      call puti ( l2i(reg%casing%brk) )
    endif
    call puti ( l2i(reg%plane_mirror) )
    call puti ( l2i(hv) )
    call puti ( l2i(reg%grid%active) )
    call puti ( [ reg%nsub, reg%nreinit, reg%nfall, reg%nback, reg%nfell, reg%cnt%missing, reg%cnt%capped, &
                  reg%cnt%consumed, reg%cnt%merged, reg%cnt%passed, reg%cnt%crossed, reg%cnt%uncrossed, reg%cnt%lost, &
                  reg%cnt%tips, reg%cnt%walked, reg%cnt%stopped, reg%nfalse ] )
    call puti ( l2i(reshape( reg%nodes%alive, [ size(reg%nodes%alive) ] )) )
    call puti ( l2i(reg%nodes%anchor) )
    call puti ( l2i(reg%nodes%inert) )
    call puti ( l2i(reshape( reg%nodes%bend_on,  [ size(reg%nodes%bend_on) ] )) )
    call puti ( l2i(reshape( reg%nodes%bend_cvx, [ size(reg%nodes%bend_cvx) ] )) )

    call putr ( [ reg%grid%h, reg%grid%x0(1), reg%grid%x0(2) ] )
    call putr ( reals_of ( reg%par0 ) )
    call putr ( reals_of ( reg%par ) )
    call putr ( reshape( reg%wall_x, [ size(reg%wall_x) ] ) )
    if ( cns > 0 ) then
      call putr ( reshape( reg%casing%x, [ size(reg%casing%x) ] ) )
      call putr ( reg%casing%slen )
      call putr ( reshape( reg%casing%tu, [ size(reg%casing%tu) ] ) )
      call putr ( reshape( reg%casing%pn, [ size(reg%casing%pn) ] ) )
    endif
    call putr ( reshape( reg%plane_p, [ size(reg%plane_p) ] ) )
    call putr ( reshape( reg%plane_n, [ size(reg%plane_n) ] ) )
    call putr ( reg%D )
    call putr ( [ reg%vol_fluid, reg%vol_swept, reg%e_last ] )
    call putr ( reshape( reg%nodes%x, [ size(reg%nodes%x) ] ) )
    call putr ( reg%nodes%u )
    call putr ( reg%nodes%r0 )
    call putr ( reshape( reg%nodes%d0, [ size(reg%nodes%d0) ] ) )
    call putr ( reshape( reg%nodes%kp, [ size(reg%nodes%kp) ] ) )
    call putr ( reshape( reg%nodes%bend_x, [ size(reg%nodes%bend_x) ] ) )
    call putr ( reshape( reg%nodes%bend_n, [ size(reg%nodes%bend_n) ] ) )
    seen = 0
    do b = 1, nb                                   ! the fields in block order, whoever owns the block
      if ( .not. reg%grid%active(b) ) cycle
      r   = reg%grid%owner(b)
      src = off(r) + 3*n2*seen(r)
      call putr ( gath(src+1 : src+3*n2) )
      seen(r) = seen(r) + 1
    enddo
    if ( ki /= ni .or. kr /= nr ) then             ! every component written whole: one that has not its size shows here
      deallocate( ints, reals )
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'regression pack: a component of the regression has not its size (', ki, &
            ' integers and ', kr, ' reals to write, ', ni, ' and ', nr, ' counted)'
      call status%fail ( MORPH_ERR_SHAPE, msg )
      return
    endif
    ints(KCHK) = check_value ( ints, reals )

  contains

    subroutine puti ( v )
      integer(I4), intent(in) :: v(:)
      if ( ki + size(v) <= ni ) ints(ki+1 : ki+size(v)) = v
      ki = ki + size(v)
    end subroutine puti

    subroutine putr ( v )
      real(R8), intent(in) :: v(:)
      if ( kr + size(v) <= nr ) reals(kr+1 : kr+size(v)) = v
      kr = kr + size(v)
    end subroutine putr

  end subroutine Morph_Regression_Pack


  !> The regression made again from a state (module header), on the owners
  !> given now. A collective.
  subroutine Morph_Regression_Unpack ( reg, ints, reals, owner, material_at, exch, status )
    type(morph_regression_t), intent(inout) :: reg
    integer(I4),              intent(in)    :: ints(:)
    real(R8),                 intent(in)    :: reals(:)
    integer(I4),              intent(in)    :: owner(:)
    procedure(morph_material_at_i)          :: material_at
    class(morph_exchange_t),  intent(inout) :: exch
    type(morph_status_t),     intent(out)   :: status
    type(morph_wall2d_t)     :: wall
    type(morph_reg_params_t) :: par0, par
    type(morph_ls_front_t), allocatable :: cas
    type(morph_status_t)     :: st
    real(R8),    allocatable :: pp(:,:), pn(:,:), got(:)
    logical,     allocatable :: pm(:), hv(:), act(:)
    integer(I4), allocatable :: pos(:)
    integer(I4) :: nbn, nblk(2), nb, nv, ns, nn, nch, npl, cnv, cns, nact, n2, ki, kr, kc, ks, b, s, k, code, p, chk
    integer(I4) :: fsum(NSUM)
    real(R8)    :: h, x0(2), rp(NPAR), wi, wr, mine(3)
    logical     :: instart, ok
    character(len=MORPH_MSGLEN) :: msg

    call status%clear()
    call Morph_Regression_Free ( reg )
    code = MORPH_OK
    msg  = ''
    nbn  = 0
    nblk = 0
    nb   = 0
    nv   = 0
    ns   = 0
    nn   = 0
    nch  = 0
    npl  = 0
    cnv  = 0
    cns  = 0
    nact = 0
    kc   = 0
    ks   = 0
    instart = .false.
    chk  = check_value ( ints, reals )
    if ( size(ints) < NHEAD ) then
      call refuse ( 'the integers are fewer than a header' )
    else if ( ints(1) /= MARK ) then
      call refuse ( 'the integers do not begin with the mark of a state' )
    else if ( ints(2) /= MORPH_REG_STATE_VERSION ) then
      write(msg,'(A,I0,A,I0)') 'regression unpack: a state of version ', ints(2), ', this library reads version ', &
            MORPH_REG_STATE_VERSION
      code = MORPH_ERR_STATE
    else if ( ints(3) /= size(ints) .or. ints(4) /= size(reals) ) then
      write(msg,'(A,I0,A,I0,A,I0,A,I0,A)') 'regression unpack: ', size(ints), ' integers and ', size(reals), &
            ' reals given, the state was written with ', ints(3), ' and ', ints(4), ' (cut, or not this state)'
      code = MORPH_ERR_STATE
    else if ( any( ints(6:16) < 0 ) ) then
      call refuse ( 'a size below 0 in the header' )
    else
      nbn  = ints(6)
      nblk = ints(7:8)
      nv   = ints(9)
      ns   = ints(10)
      nn   = ints(11)
      nch  = ints(12)
      npl  = ints(13)
      cnv  = ints(14)
      cns  = ints(15)
      nact = ints(16)
      instart = ints(17) == 1
      ! the lengths in reals: exact below 2**53, and no size of the header can overflow them
      wi = real(NHEAD + NSUM, R8) + 4.0_R8*real(ns, R8) + 4.0_R8*real(cns, R8) + real(cnv, R8) + real(npl, R8) &
           + real(nv, R8) + real(nblk(1), R8)*real(nblk(2), R8) + 2.0_R8*real(nch, R8) + 6.0_R8*real(nn, R8)
      wr = real(3 + 2*NPAR + 3, R8) + 2.0_R8*real(nv, R8) + 4.0_R8*real(cnv, R8) + 3.0_R8*real(cns, R8) &
           + 4.0_R8*real(npl, R8) + real(ns, R8) + 18.0_R8*real(nn, R8) &
           + 3.0_R8*real(nbn, R8)*real(nbn, R8)*real(nact, R8)
      if ( wi /= real(size(ints), R8) .or. wr /= real(size(reals), R8) ) then
        call refuse ( 'the sizes of the header do not account for the integers and the reals given' )
      else
        nb = nblk(1)*nblk(2)
        kc = NHEAD + 4*ns                          ! the integers before the casing's, then before the sums
        ks = kc + 4*cns + cnv + npl + nv + nb
        if ( count( ints(ks-nb+1 : ks) == 1 ) /= nact ) then
          call refuse ( 'the active blocks are not as many as the header counts' )
        else if ( ints(KCHK) /= chk ) then
          call refuse ( 'the check value is not that of the arrays (a state changed after it was packed)' )
        endif
      endif
    endif
    ! every rank must hold the same state: its lengths and its check value
    mine = [ real(size(ints), R8), real(size(reals), R8), real(chk, R8) ]
    call Morph_LS_Share_Verdict ( exch, 'regression unpack', code, msg, mine, got, status, ok )
    if ( .not. ok ) return
    do p = 0, exch%nranks() - 1                    ! got: rank by rank, its code and then its three values
      if ( any( got(4*p+2 : 4*p+4) /= mine ) ) then
        call status%fail ( MORPH_ERR_STATE, 'regression unpack: the ranks were not given the same state' )
        return
      endif
    enddo

    ! what the start was given
    allocate( wall%seg(2,ns), wall%kind(ns), wall%mat(ns), wall%x(2,nv), act(nb), pm(npl), hv(nv), pp(2,npl), pn(2,npl) )
    ki = NHEAD
    kr = 0
    wall%seg  = reshape( geti(2*ns), [ 2, ns ] )
    wall%kind = geti(ns)
    wall%mat  = geti(ns)
    if ( cns > 0 ) then
      allocate( cas )
      cas%nv   = cnv
      cas%ns   = cns
      cas%seg  = reshape( geti(2*cns), [ 2, cns ] )
      cas%prev = geti(cns)
      cas%next = geti(cns)
      cas%brk  = getl(cnv)
    endif
    pm   = getl(npl)
    hv   = getl(nv)
    act  = getl(nb)
    fsum = geti(NSUM)
    rp(1:3) = getr(3)
    h    = rp(1)
    x0   = rp(2:3)
    par0 = params_of ( getr(NPAR), ints(18) == 1, ints(19) )
    par  = params_of ( getr(NPAR), ints(20) == 1, ints(21) )
    wall%x = reshape( getr(2*nv), [ 2, nv ] )
    if ( cns > 0 ) then
      cas%x    = reshape( getr(2*cnv), [ 2, cnv ] )
      cas%slen = getr(cns)
      cas%tu   = reshape( getr(2*cns), [ 2, cns ] )
      cas%pn   = reshape( getr(2*cnv), [ 2, cnv ] )
    endif
    pp = reshape( getr(2*npl), [ 2, npl ] )
    pn = reshape( getr(2*npl), [ 2, npl ] )

    call Morph_Regression_Init ( reg, wall, nbn, nblk, h, x0, owner, par0, material_at, exch, status, casing=cas, &
                                 plane_p=pp, plane_n=pn, plane_mirror=pm, hold_vertex=hv )
    if ( .not. status%ok() ) return
    ! from here on every rank takes the same way: the checks read what is the same on every rank
    if ( reg%nodes%nn /= nn .or. reg%nodes%nch /= nch ) then
      call undo ( 'the nodes and the chains of the state are not those of the regression started from it' )
      return
    endif
    if ( instart ) then
      if ( any( reg%grid%active .neqv. act ) ) then
        call undo ( 'a state inside the start''s stroke whose active blocks are not the start''s' )
        return
      endif
    else
      deallocate( reg%phi0, reg%cps, reg%cpt, reg%nmat, reg%phi, reg%phiP0, reg%phiI )
      call Morph_LS_Grid_Init ( reg%grid, nbn, nblk, h, owner, exch, st, active=act, x0=x0 )
      if ( .not. st%ok() ) then                    ! the start has just accepted these arguments
        call undo ( 'the grid of the state: ' // trim(st%message) )
        return
      endif
      allocate( reg%phi(nbn,nbn,size(reg%grid%blk)), reg%phiP0(nbn,nbn,size(reg%grid%blk)), &
                reg%phiI(nbn,nbn,size(reg%grid%blk)) )
    endif

    ! what the sub-steps changed
    reg%par           = par
    reg%nsub          = fsum(1)
    reg%nreinit       = fsum(2)
    reg%nfall         = fsum(3)
    reg%nback         = fsum(4)
    reg%nfell         = fsum(5)
    reg%cnt%missing   = fsum(6)
    reg%cnt%capped    = fsum(7)
    reg%cnt%consumed  = fsum(8)
    reg%cnt%merged    = fsum(9)
    reg%cnt%passed    = fsum(10)
    reg%cnt%crossed   = fsum(11)
    reg%cnt%uncrossed = fsum(12)
    reg%cnt%lost      = fsum(13)
    reg%cnt%tips      = fsum(14)
    reg%cnt%walked    = fsum(15)
    reg%cnt%stopped   = fsum(16)
    reg%nfalse        = fsum(17)
    reg%nodes%alive    = reshape( getl(2*nch), [ 2, nch ] )
    reg%nodes%anchor   = getl(nn)
    reg%nodes%inert    = getl(nn)
    reg%nodes%bend_on  = reshape( getl(2*nn), [ 2, nn ] )
    reg%nodes%bend_cvx = reshape( getl(2*nn), [ 2, nn ] )
    reg%D         = getr(ns)
    rp(1:3)       = getr(3)
    reg%vol_fluid = rp(1)
    reg%vol_swept = rp(2)
    reg%e_last    = rp(3)
    reg%nodes%x      = reshape( getr(2*nn), [ 2, nn ] )
    reg%nodes%u      = getr(nn)
    reg%nodes%r0     = getr(nn)
    reg%nodes%d0     = reshape( getr(4*nn), [ 4, nn ] )
    reg%nodes%kp     = reshape( getr(2*nn), [ 2, nn ] )
    reg%nodes%bend_x = reshape( getr(4*nn), [ 2, 2, nn ] )
    reg%nodes%bend_n = reshape( getr(4*nn), [ 2, 2, nn ] )
    n2 = nbn*nbn
    allocate( pos(nb) )                            ! block -> its place among the active blocks of the state
    pos = 0
    k   = 0
    do b = 1, nb
      if ( .not. act(b) ) cycle
      k = k + 1
      pos(b) = k
    enddo
    do s = 1, size(reg%grid%blk)
      k = kr + 3*n2*(pos(reg%grid%blk(s)) - 1)
      reg%phi(:,:,s)   = reshape( reals(k+1      : k+n2),   [ nbn, nbn ] )
      reg%phiP0(:,:,s) = reshape( reals(k+n2+1   : k+2*n2), [ nbn, nbn ] )
      reg%phiI(:,:,s)  = reshape( reals(k+2*n2+1 : k+3*n2), [ nbn, nbn ] )
    enddo

  contains

    subroutine refuse ( what )
      character(len=*), intent(in) :: what
      code = MORPH_ERR_STATE
      msg  = 'regression unpack: ' // what
    end subroutine refuse

    !> After the start: the regression freed, the state refused. The same on every rank.
    subroutine undo ( what )
      character(len=*), intent(in) :: what
      call Morph_Regression_Free ( reg )
      call status%fail ( MORPH_ERR_STATE, 'regression unpack: ' // what )
    end subroutine undo

    function geti ( n ) result ( v )
      integer(I4), intent(in) :: n
      integer(I4) :: v(n)
      v  = ints(ki+1 : ki+n)
      ki = ki + n
    end function geti

    function getl ( n ) result ( v )
      integer(I4), intent(in) :: n
      logical :: v(n)
      v  = ints(ki+1 : ki+n) == 1
      ki = ki + n
    end function getl

    function getr ( n ) result ( v )
      integer(I4), intent(in) :: n
      real(R8) :: v(n)
      v  = reals(kr+1 : kr+n)
      kr = kr + n
    end function getr

  end subroutine Morph_Regression_Unpack


  !> The check value of a state (module header).
  pure integer(I4) function check_value ( ints, reals ) result ( c )
    integer(I4), intent(in) :: ints(:)
    real(R8),    intent(in) :: reals(:)
    integer(I8) :: f, w
    integer(I4) :: k, j
    f = 0_I8
    do k = 1, size(ints)
      if ( k == KCHK ) cycle
      w = int(ints(k), I8)                         ! bits 0-31 are read: the copies of the sign above them are not
      do j = 0, 1
        f = mod( f*FMUL + iand( ishft(w, -16*j), 65535_I8 ), FMOD )
      enddo
    enddo
    do k = 1, size(reals)
      w = transfer( reals(k), 1_I8 )
      do j = 0, 3
        f = mod( f*FMUL + iand( ishft(w, -16*j), 65535_I8 ), FMOD )
      enddo
    enddo
    c = int( f, I4 )
  end function check_value


  !> The real parameters, in the order of the state.
  pure function reals_of ( par ) result ( v )
    type(morph_reg_params_t), intent(in) :: par
    real(R8) :: v(NPAR)
    v = [ par%M, par%t0, par%m_off, par%anchor_angle, par%ds_sub, par%reinit_band, par%reinit_thr, par%reinit_beta, &
          par%fin_angle ]
  end function reals_of


  !> The parameters from the reals of the state and its two integers.
  pure function params_of ( v, axisym, iters ) result ( par )
    real(R8),    intent(in) :: v(NPAR)
    logical,     intent(in) :: axisym
    integer(I4), intent(in) :: iters
    type(morph_reg_params_t) :: par
    par%M            = v(1)
    par%t0           = v(2)
    par%m_off        = v(3)
    par%anchor_angle = v(4)
    par%ds_sub       = v(5)
    par%reinit_band  = v(6)
    par%reinit_thr   = v(7)
    par%reinit_beta  = v(8)
    par%fin_angle    = v(9)
    par%axisym       = axisym
    par%reinit_iters = iters
  end function params_of


  elemental integer(I4) function l2i ( l )
    logical, intent(in) :: l
    l2i = merge( 1_I4, 0_I4, l )
  end function l2i

end module Morph_Regression_State

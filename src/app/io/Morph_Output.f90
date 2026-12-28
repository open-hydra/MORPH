!>@brief What the driver writes while MORPH runs: the per-step log of the
!>       discrete-GCL residual, the step lines on the screen and the snapshots.
!>
!> Morph_Run calls on_step with step 0 once the mesh is started, then after
!> every step, the refused one included; the library does no I/O, so all of it
!> is here. The settings are the driver's [MORPH-IO] and [MORPH-Time].
module Morph_Output_m
  use iso_fortran_env,      only: I4 => int32, output_unit
  use Morph_API,            only: morph_domain_t, morph_run_observer_t, morph_run_step_t, &
                                  morph_motion_nodeshift_t
  use Morph_Config_Types_m, only: obj_io, obj_time, llen
  use Morph_IO_m,           only: Write_Mesh

  implicit none
  private

  public :: morph_output_t, Fail, Warn_Not_Written, Clean_Output_Parts

  !> The driver's observer: the gcl-log is open from step 0 to close_log.
  type, extends(morph_run_observer_t) :: morph_output_t
    integer(I4) :: ulog   = 0
    logical     :: opened = .false.
    logical     :: smooth      = .false.   !> nodeshift with interior = smooth: the smoothing's report under each step line
    integer(I4) :: shift_block = 0         !> the receding block, whose law holds that report
  contains
    procedure :: on_step   => output_on_step
    procedure :: close_log => output_close_log
  end type morph_output_t

contains

  !> Step 0: open gcl-log and write its header. Step k: its log row, a step
  !> line every shell-diter steps and at the last (followed by the smoothing's
  !> report under interior = smooth), and a snapshot every out-diter steps
  !> before the last, unless MORPH refused the step.
  subroutine output_on_step ( self, domain, info )
    class(morph_output_t),  intent(inout) :: self
    type(morph_domain_t),   intent(in)    :: domain
    type(morph_run_step_t), intent(in)    :: info
    ! Local
    character(len=4096) :: message
    character(len=llen) :: snapshot
    integer(I4)         :: ios, status

    if ( info%step == 0 ) then
      open( newunit=self%ulog, file=trim(obj_io%gcl_log), status='replace', action='write', iostat=ios )
      if ( ios /= 0 ) then
        call Make_Parent ( obj_io%gcl_log )
        open( newunit=self%ulog, file=trim(obj_io%gcl_log), status='replace', action='write', iostat=ios )
        if ( ios /= 0 ) call Fail ( 1, '[ERROR] cannot open gcl-log '//trim(obj_io%gcl_log) )
      endif
      self%opened = .true.
      write(self%ulog,'(A)') '# MORPH per-step discrete-GCL residual: max over all cells of all blocks of'
      write(self%ulog,'(A)') '#   |(V_new - V_old) - sum_f dV_swept(f)|, absolute [m^3] and relative to the cell volume,'
      write(self%ulog,'(A)') '#   the block of the relative maximum, and the largest volume fraction a cell swept out'
      write(self%ulog,'(A)') '# step  t_end  gcl_abs  gcl_rel  block  outflow_ratio'
      return
    endif

    write(self%ulog,'(I8,1X,ES24.16E3,2(1X,ES12.5E3),1X,I5,1X,ES12.5E3)') info%step, domain%t, &
          info%gcl_abs, info%gcl_rel, info%gcl_block, info%outflow
    if ( obj_io%shell_diter > 0 ) then
      if ( mod(info%step, obj_io%shell_diter) == 0 .or. info%step == obj_time%steps ) then
        write(*,'(A,I8,A,ES14.7,A,ES10.3,A,ES10.3)') ' step ', info%step, '  t = ', domain%t, &
              '  GCL rel = ', info%gcl_rel, '  outflow = ', info%outflow
        if ( self%smooth ) call Report_Smooth ( domain, self%shift_block )
      endif
    endif

    ! The run stops after a refused step: no snapshot of it
    if ( .not. info%accepted ) return

    if ( obj_io%out_diter > 0 ) then
      if ( mod(info%step, obj_io%out_diter) == 0 .and. info%step < obj_time%steps ) then
        snapshot = Snapshot_Name ( obj_io%mesh_out, info%step )
        call Write_Mesh ( snapshot, obj_io%mesh_format, domain, message, trim(obj_io%atomic_output), status )
        ! A snapshot that cannot be written leaves the previous file, and the run goes on; an input that refuses the
        ! write (format, name) stops it
        if ( status > 0 ) then
          call Warn_Not_Written ( snapshot, status )
        elseif ( len_trim(message) > 0 ) then
          call Fail ( 1, message )
        endif
      endif
    endif

  end subroutine output_on_step


  !> What the step's smoothing did, from the law of the receding block b.
  subroutine Report_Smooth ( domain, b )
    type(morph_domain_t), intent(in) :: domain
    integer(I4),          intent(in) :: b
    select type ( law => domain%blk(b)%law )
    type is ( morph_motion_nodeshift_t )
      write(*,'(A,I0,A,I0,A,ES9.2,A,F6.3,A,F6.3)') '          smoothing: sweeps ', law%smooth_info%sweeps_face, &
            ' (faces) + ', law%smooth_info%sweeps_interior, ' (interior), last update ', &
            max( law%smooth_info%update_face, law%smooth_info%update_interior ), ' of the displacement, omega ', &
            law%smooth_info%omega_face, ' / ', law%smooth_info%omega_interior
    end select
  end subroutine Report_Smooth


  subroutine output_close_log ( self )
    class(morph_output_t), intent(inout) :: self
    if ( self%opened ) close( self%ulog )
    self%opened = .false.
  end subroutine output_close_log


  !> The warning of a mesh file that was not written.
  subroutine Warn_Not_Written ( file, status )
    character(len=*), intent(in) :: file
    integer(I4),      intent(in) :: status
    write(*,'(A,I0,A)') ' [WARNING] '//trim(file)//' was not written (status ', status, ')'
    flush(output_unit)
  end subroutine Warn_Not_Written


  !> Remove the temporary files that a killed run left for mesh-out and its
  !> snapshots, the files whose names begin with mesh-out without its extension
  !> (Snapshot_Name), in the directory of mesh-out. Called at the start and at
  !> the normal end of a run, when no mesh is being written.
  subroutine Clean_Output_Parts ()
    use Lib_AtomicFile, only: atomic_clean
    integer(I4) :: dot, slash
    dot   = index( trim(obj_io%mesh_out), '.', back=.true. )
    slash = index( trim(obj_io%mesh_out), '/', back=.true. )
    if ( dot > slash + 1 ) then
      call atomic_clean ( obj_io%mesh_out(1:dot-1) )
    else
      call atomic_clean ( trim(obj_io%mesh_out) )
    endif
  end subroutine Clean_Output_Parts


  !> mesh-out with _<step> before the extension.
  function Snapshot_Name ( base, n ) result ( name )
    character(len=*), intent(in) :: base
    integer(I4),      intent(in) :: n
    character(len=llen)          :: name
    ! Local
    integer(I4)       :: dot, slash
    character(len=16) :: sn

    write(sn,'(I0)') n
    dot   = index( trim(base), '.', back=.true. )
    slash = index( trim(base), '/', back=.true. )
    if ( dot > slash + 1 ) then
      name = base(1:dot-1)//'_'//trim(sn)//base(dot:len_trim(base))
    else
      name = trim(base)//'_'//trim(sn)
    endif

  end function Snapshot_Name


  subroutine Make_Parent ( filename )
    character(len=*), intent(in) :: filename
    integer(I4) :: slash, stat
    slash = index( trim(filename), '/', back=.true. )
    if ( slash > 1 ) call execute_command_line( 'mkdir -p "'//filename(1:slash-1)//'"', exitstat=stat )
  end subroutine Make_Parent


  !> Print msg and stop with the driver's exit status code (1, 2 or 3).
  subroutine Fail ( code, msg )
    integer(I4),      intent(in) :: code
    character(len=*), intent(in) :: msg
    write(*,'(A)') trim(msg)
    ! before the runtime's ERROR STOP line on stderr, in a log that has both
    flush(output_unit)
    select case ( code )
      case (1) ; error stop 1
      case (2) ; error stop 2
      case default ; error stop 3
    end select
  end subroutine Fail

end module Morph_Output_m

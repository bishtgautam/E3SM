module lnd_comp_mct

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Coupling layer for kELM, for driver-mct and (HAVE_MOAB) driver-moab.
  !
  ! Under driver-moab the coupler exchanges fields through tags on a MOAB point
  ! cloud of the owned land cells (init_moab_land), as ELM's lnd_comp_mct does;
  ! the MCT gsMap, domain and attribute vectors are still built, but the vectors
  ! carry no data: they give the field indices and the BGC streams' grid.
  !
  ! Structured after components/rdycore/src/cpl/rof_comp_mct.F90. kELM presents
  ! itself to the coupler as a present, prognostic land model: it registers a
  ! real decomposition and a real domain, steps the Kokkos physics, and
  ! exports ELM's l2x fields (kelm_lnd_export) at init and after each
  ! coupling interval.
  !-----------------------------------------------------------------------

  use esmf
  use mct_mod
  use seq_flds_mod
  use seq_cdata_mod   , only : seq_cdata, seq_cdata_setptrs
  use seq_infodata_mod, only : seq_infodata_type, seq_infodata_PutData, seq_infodata_GetData
  use seq_comm_mct    , only : seq_comm_inst, seq_comm_name, seq_comm_suffix
  use seq_timemgr_mod , only : seq_timemgr_EClockDateInSync, seq_timemgr_RestartAlarmIsOn
  use seq_timemgr_mod , only : seq_timemgr_EClockGetData
  use shr_kind_mod    , only : IN=>SHR_KIND_IN, R8=>SHR_KIND_R8, CS=>SHR_KIND_CS, CL=>SHR_KIND_CL
  use shr_sys_mod     , only : shr_sys_abort, shr_sys_flush
  use shr_file_mod    , only : shr_file_getunit, shr_file_getlogunit, shr_file_getloglevel
  use shr_file_mod    , only : shr_file_setlogunit, shr_file_setloglevel, shr_file_setio
  use shr_file_mod    , only : shr_file_freeunit
  use kelmSpmdMod    , only : masterproc, mpicom_lnd, iam, npes, LNDID, kelmSpmdInit
  use kelmMod        , only : kelm_read_namelist, kelm_init, kelm_run, kelm_final
  use kelmMod        , only : kelm_restart_set_start, kelm_restart_write, kelm_set_init_declin
  use shr_orb_mod     , only : shr_orb_decl, SHR_ORB_UNDEF_REAL
  use kelmMod        , only : num_cells_owned, num_cells_global, natural_id_cells_owned
  use kelmMod        , only : kelm_caseid, kelm_timer_level, kelm_perf_ncells
  use kelm_kokkos_interface, only : kELMTimersInitialize
  use kelmHistMod    , only : kelm_hist_set_base_date
  use kelmMod        , only : nlon_g, nlat_g, lonc_g, latc_g, areac_g, maskc_g, fracc_g
  use kelmMod        , only : inst_name, inst_index, inst_suffix, do_kelm, kelm_use_bgc
  use kelmBgcStreamsMod, only : kelm_bgc_streams_init
  use kelm_cpl_indices, only : kelm_cpl_indices_set
  use kelmForcingMod  , only : kelm_import
  use kelmTimerMod    , only : kelm_timers_on, kelm_t_start, kelm_t_stop
  use kelmMod         , only : kelm_state, kelm_restart_load_export
  use kelmLndExportMod, only : kelm_lnd_export_init, kelm_kokkos_pull_lnd2atm, kelm_lnd_export
  use kelm_mod        , only : kELMSeedEflxLwradOutColdStart
  use shr_const_mod   , only : SHR_CONST_STEBOL
#ifdef HAVE_MOAB
  use kelmMod         , only : fatmlndfrc
  use shr_kind_mod    , only : CXX=>SHR_KIND_CXX
  use shr_const_mod   , only : SHR_CONST_PI
  use seq_comm_mct    , only : mlnid              ! MOAB app id of the land component
  use iso_c_binding   , only : C_NULL_CHAR
#endif

  !
  ! !PUBLIC TYPES:
  implicit none
  save
  private ! except

  !--------------------------------------------------------------------------
  ! Public interfaces
  !--------------------------------------------------------------------------

  public :: lnd_init_mct
  public :: lnd_run_mct

  ! kELM's own model clock. ELM keeps one (elm_time_manager) and its
  ! lnd_run_mct loops until that clock catches up with the coupler's, which is
  ! why the first coupling call runs the driver twice. kELM had no clock and
  ! ran exactly once per call, leaving it a physics pass behind.
  type(ESMF_Time), private :: kelm_clock_time
  logical, private :: kelm_clock_started = .false.
  logical, private :: kelm_init_declin_set = .false.   ! kelm_set_init_declin called
  integer, private :: kelm_nstep = 0
  ! True for a continue/branch run (ELM's nsrest /= startup): the clock starts
  ! at the coupler's current time and there is no duplicate nstep-0 pass --
  ! ELM takes neither on a restart either.
  logical, private :: kelm_from_restart = .false.
  public :: lnd_final_mct

  !--------------------------------------------------------------------------
  ! Private interfaces
  !--------------------------------------------------------------------------

  private :: lnd_SetgsMap_mct
  private :: lnd_domain_mct
  private :: get_step_size, get_clock_date
  private :: log_define_run, log_time_manager
  private :: chkrc
#ifdef HAVE_MOAB
  private :: init_moab_land, moab_import, moab_export, chkmoab
#endif

  !--------------------------------------------------------------------------
  ! Private module data
  !--------------------------------------------------------------------------

  integer :: lsize                          ! number of cells owned by this rank
  integer :: logunit_lnd = 6                ! "stdout" log file unit number

#ifdef HAVE_MOAB
  integer, parameter :: MB_VERTEX = 0       ! iMOAB entity type: the cells are points
  integer, parameter :: MB_DENSE_INT = 0, MB_DENSE_DOUBLE = 1   ! iMOAB tag types
  ! The coupler's fields in kELM's (field, cell) order. MOAB's tags are
  ! (cell, field): moab_import and moab_export transpose.
  real(r8), allocatable, private :: x2l_lm(:,:), l2x_lm(:,:)
#endif

  character(*), parameter :: F00 = "('(lnd_comp_mct) ',8a)"

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
CONTAINS
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  !===============================================================================
  ! !IROUTINE: lnd_init_mct
  !
  ! !DESCRIPTION:
  !     Initialize kELM and register its decomposition and domain with the coupler
  !===============================================================================

  subroutine lnd_init_mct( EClock, cdata, x2l_l, l2x_l, NLFilename )

    ! !INPUT/OUTPUT PARAMETERS:

    type(ESMF_Clock)            , intent(inout) :: EClock
    type(seq_cdata)             , intent(inout) :: cdata
    type(mct_aVect)             , intent(inout) :: x2l_l, l2x_l
    character(len=*), optional  , intent(in)    :: NLFilename

    !--- local ---
    type(seq_infodata_type), pointer :: infodata
    type(mct_gsMap)        , pointer :: gsMap_lnd
    type(mct_gGrid)        , pointer :: dom_l
    integer :: shrlogunit                     ! original log unit
    integer :: ierr_seed                      ! kELMSeedEflxLwradOutColdStart status
    integer :: shrloglev                      ! original log level
    integer :: mpicom_loc                     ! local mpi communicator
    integer :: month, day, year, tod
    logical :: exists                         ! true if file exists

    character(*), parameter :: subName = "(lnd_init_mct) "
    !-------------------------------------------------------------------------------

    ! Set cdata pointers
    call seq_cdata_setptrs(cdata, &
         id=LNDID, &
         mpicom=mpicom_loc, &
         gsMap=gsMap_lnd, &
         dom=dom_l, &
         infodata=infodata)

    ! Initialize kELM MPI communicator
    call kelmSpmdInit(mpicom_loc)

    ! Determine instance information
    inst_name   = seq_comm_name(LNDID)
    inst_index  = seq_comm_inst(LNDID)
    inst_suffix = seq_comm_suffix(LNDID)

    !--- open log file ---
    call shr_file_getLogUnit (shrlogunit)
    if (masterproc) then
       inquire(file='lnd_modelio.nml'//trim(inst_suffix),exist=exists)
       if (exists) then
          logunit_lnd = shr_file_getUnit()
          call shr_file_setIO('lnd_modelio.nml'//trim(inst_suffix),logunit_lnd)
       end if
       ! ELM's banner (elm lnd_comp_mct.F90), naming kELM.
       write(logunit_lnd,'(a)') "(lnd_init_mct) :kELM land model initialization"
    else
       logunit_lnd = shrlogunit
    end if

    call shr_file_getLogLevel(shrloglev)
    call shr_file_setLogUnit (logunit_lnd)

    if (masterproc) then
       write(logunit_lnd,*) ' kELM npes = ', npes
       write(logunit_lnd,*) ' kELM iam  = ', iam
       write(logunit_lnd,*) ' inst_name  = ', trim(inst_name)
    endif

    !----------------------------------------------------------------------------
    ! Read the namelist and initialize kELM
    !----------------------------------------------------------------------------

    call kelm_read_namelist(logunit_lnd)

    if (.not. do_kelm) then
       call seq_infodata_PutData( infodata, lnd_present=.false., lnd_prognostic=.false.)
       call shr_file_setLogUnit (shrlogunit)
       call shr_file_setLogLevel(shrloglev)
       return
    end if

    if (masterproc) call log_define_run(infodata)

    call get_clock_date(EClock, month, day, year, tod)

    ! History output filenames are casename-derived (casename.kelm.h0.*.nc),
    ! same as ELM's own h0 convention -- caseid was not read anywhere in
    ! kELM before history needed it.
    call seq_infodata_GetData(infodata, case_name=kelm_caseid)

    kelm_timers_on = .true.

    call kelm_t_start('kelm_init')
    call kelm_init(logunit_lnd, year, month, day, tod)
    call kelm_t_stop('kelm_init')

    ! The C++ timers, inside the steps these Fortran timers cover. After
    ! kelm_init: it reads the namelist and starts Kokkos, which they fence.
    if (kelm_timer_level > 0) then
       if (kELMTimersInitialize(mpicom_lnd, kelm_timer_level) /= 1) then
          if (masterproc) write(logunit_lnd,*) 'kelm: kelm_timer_level = ', &
               kelm_timer_level, ' but the C++ timers are unavailable; running untimed'
       else if (masterproc) then
          write(logunit_lnd,*) 'kelm: C++ timers on at level ', kelm_timer_level
       end if
    end if

    ! History's base day for mdcur/mscur: the run's start date, which the
    ! driver clock keeps as its startTime on a continue run too.
    block
      type(ESMF_Time) :: t0
      integer :: rc0, y0, m0, d0, s0
      call ESMF_ClockGet(EClock, startTime=t0, rc=rc0)
      call chkrc(rc0, 'lnd::lnd_init_mct: ESMF_ClockGet startTime')
      call ESMF_TimeGet(t0, yy=y0, mm=m0, dd=d0, s=s0, rc=rc0)
      call chkrc(rc0, 'lnd::lnd_init_mct: ESMF_TimeGet startTime')
      call kelm_hist_set_base_date(y0, m0, d0, s0)
    end block

    ! Restart (Stage 6): a continue or branch run carries kELM's step count
    ! on, so doalb's nstep-0/1 special cases do not fire again; the state
    ! itself is read at the top of the first kelm_run.
    block
      character(len=CS) :: starttype
      integer :: nstep_restart
      call seq_infodata_GetData(infodata, start_type=starttype)
      call kelm_restart_set_start(starttype, inst_suffix, logunit_lnd, nstep_restart)
      if (nstep_restart >= 0) then
         kelm_nstep = nstep_restart + 1
         kelm_from_restart = .true.
      end if
    end block

    if (masterproc) call log_time_manager(EClock)

    !----------------------------------------------------------------------------
    ! Register the kELM decomposition and domain with the coupler
    !----------------------------------------------------------------------------

    call lnd_SetgsMap_mct( gsMap_lnd )

    call lnd_domain_mct( lsize, gsMap_lnd, dom_l )
#ifdef HAVE_MOAB
    call init_moab_land()
#endif

    ! BGC mode (B7d): ELM's four BGC forcing streams, on the coupler's land
    ! gsMap and domain. ELM's BGC assumes 365-day years (get_days_per_year
    ! enters the deposition rates and the annual accumulators), and kELM
    ! passes dayspyr = 365, so the calendar must be NO_LEAP.
    if (kelm_use_bgc) then
       block
         character(len=CS) :: calendar
         call seq_timemgr_EClockGetData(EClock, calendar=calendar)
         if (trim(calendar) /= 'NO_LEAP') then
            call shr_sys_abort('lnd_init_mct: kELM BGC mode needs the NO_LEAP calendar, not '// &
                 trim(calendar))
         end if
         call kelm_bgc_streams_init('lnd_in'//trim(inst_suffix), logunit_lnd, gsMap_lnd, dom_l, &
                                    nlon_g, nlat_g, calendar)
       end block
    end if

    ! Initialize cpl -> kELM attribute vector
    call mct_aVect_init(x2l_l, rList=seq_flds_x2l_fields, lsize=lsize)
    call mct_aVect_zero(x2l_l)

    ! Initialize kELM -> cpl attribute vector
    call mct_aVect_init(l2x_l, rList=seq_flds_l2x_fields, lsize=lsize)
    call mct_aVect_zero(l2x_l)

#ifdef HAVE_MOAB
    allocate(x2l_lm(mct_aVect_nRattr(x2l_l), lsize), l2x_lm(mct_aVect_nRattr(l2x_l), lsize))
    x2l_lm = 0._r8
    l2x_lm = 0._r8
#endif

    ! Resolve the coupler field indices now that both attribute vectors exist.
    call kelm_cpl_indices_set(x2l_l, l2x_l)

    !----------------------------------------------------------------------------
    ! Fill infodata that needs to be returned from kELM
    !----------------------------------------------------------------------------

    call seq_infodata_PutData( infodata, lnd_present=.true., lnd_prognostic=.true., &
         lnd_nx=nlon_g, lnd_ny=nlat_g)
#ifdef HAVE_MOAB
    ! The coupler reads its own land mesh from this file. driver-mct's
    ! seq_infodata_PutData has no lnd_domain argument.
    call seq_infodata_PutData( infodata, lnd_domain=fatmlndfrc )
#endif

    !----------------------------------------------------------------------------
    ! Reset shr logging to original values
    !----------------------------------------------------------------------------


    ! The export at init, as ELM's lnd_init_mct sends one: the atmosphere's
    ! first radiation step reads these albedos and Sl_t.
    ! A continue/branch run sends the export its restart carries.
    call kelm_lnd_export_init(kelm_state, num_cells_owned, l2x_l, logunit_lnd)
    if (.not. kelm_restart_load_export(logunit_lnd)) then
       ! Cold start: ELM's veg_ef_init sets every patch's outgoing longwave to
       ! sb * t_grnd**4 before the first lnd2atm reads it (the export's Sl_t
       ! and Fall_lwup, and under fineTOP the first step's terrain longwave).
       call kELMSeedEflxLwradOutColdStart(kelm_state, SHR_CONST_STEBOL, ierr_seed)
       if (ierr_seed /= 0) call shr_sys_abort('lnd_init_mct: kELMSeedEflxLwradOutColdStart failed')
       call kelm_kokkos_pull_lnd2atm(kelm_state)
    end if
#ifdef HAVE_MOAB
    call kelm_lnd_export(l2x_lm)
    call moab_export()
#else
    call kelm_lnd_export(l2x_l%rattr)
#endif

    ! End-of-initialization lines, as ELM writes them (elm_initializeMod.F90
    ! and elm lnd_comp_mct.F90). kELM steps at the coupling interval, so its
    ! own step size is dtime_sync and the two always align.
    if (masterproc) then
       block
         integer :: i, dt, rc1, cyr, cmon, cdy, ctod
         type(ESMF_Time) :: t_now
         call ESMF_ClockGet(EClock, currTime=t_now, rc=rc1)
         call chkrc(rc1, 'lnd::lnd_init_mct: ESMF_ClockGet currTime')
         call ESMF_TimeGet(t_now, yy=cyr, mm=cmon, dd=cdy, s=ctod, rc=rc1)
         call chkrc(rc1, 'lnd::lnd_init_mct: ESMF_TimeGet currTime')
         dt = get_step_size(EClock)
         write(logunit_lnd,*) 'Successfully initialized the land model'
         if (kelm_from_restart) then
            write(logunit_lnd,*) 'begin continuation run at:'
         else
            write(logunit_lnd,*) 'begin initial run at: '
         end if
         write(logunit_lnd,*) '   nstep= ',kelm_nstep, ' year= ',cyr,' month= ',cmon, &
              ' day= ',cdy,' seconds= ',ctod
         write(logunit_lnd,*)
         write(logunit_lnd,'(72a1)') ("*",i=1,60)
         write(logunit_lnd,*)
         write(logunit_lnd,*) 'dtime_sync= ',dt,' dtime_elm= ',dt,' mod = ',mod(dt,dt)
       end block
    end if

    call shr_sys_flush(logunit_lnd)

    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)

  end subroutine lnd_init_mct

  !===============================================================================
  ! !IROUTINE: lnd_run_mct
  !
  ! !DESCRIPTION:
  !     Advance kELM by one coupling interval. Atmospheric forcing is imported
  !     from x2l_l; l2x_l is filled once, after the last model step of the
  !     interval (ELM's lnd_export follows its substep loop too).
  !===============================================================================

  subroutine lnd_run_mct( EClock, cdata, x2l_l, l2x_l )

    implicit none

    ! !INPUT/OUTPUT PARAMETERS:

    type(ESMF_Clock)            ,intent(inout) :: EClock
    type(seq_cdata)             ,intent(inout) :: cdata
    type(mct_aVect)             ,intent(inout) :: x2l_l, l2x_l

    !--- local ---
    integer :: coupling_dt_in_sec
    integer :: month, day
    type(seq_infodata_type), pointer :: infodata
    real(r8) :: nextsw_cday      ! calendar day of the NEXT radiation step
    real(r8) :: declinp1         ! solar declination for that step, radians
    real(r8) :: calday           ! calendar day of the model clock during the step
    real(r8) :: declinm1_init    ! declination one step before initialization
    type(ESMF_Time) :: t_init    ! the clock as initialization reads it
    real(r8) :: declin           ! solar declination for it, radians (ELM's declin)
    real(r8) :: eccen, obliqr, lambm0, mvelpp, eccf
    type(ESMF_TimeInterval) :: kelm_step
    type(ESMF_Time) :: hist_time
    logical  :: dosend, doalb_step
    integer :: npass                 ! kelm_run passes so far in this call
    integer  :: rc, cyr, cmon, cday, ctod, cymd
    integer  :: hist_year, hist_month, hist_day, hist_tod
    character(len=256) :: step_date  ! model date for the per-step log lines
    !-------------------------------------------------------------------------------

    if (.not. do_kelm) return

    coupling_dt_in_sec = get_step_size(EClock)
    ! month and day (satellite phenology) are set per step in the loop below.

    ! Orbital state for SurfaceAlbedo. Taken from the coupler rather than
    ! recomputed from the model clock: nextsw_cday is the day of the
    ! ATMOSPHERE's next radiation step, and the land albedo has to be
    ! computed for that instant or the two drift apart. This is exactly what
    ! ELM's lnd_comp_mct hands to elm_drv.
    call seq_cdata_setptrs(cdata, infodata=infodata)
    call seq_infodata_GetData(infodata, nextsw_cday=nextsw_cday, &
         orb_eccen=eccen, orb_mvelpp=mvelpp, &
         orb_lambm0=lambm0, orb_obliqr=obliqr)
    call shr_orb_decl(nextsw_cday, eccen, mvelpp, lambm0, obliqr, declinp1, eccf)

    call kelm_t_start('lc_lnd_import')
#ifdef HAVE_MOAB
    call moab_import()
    call kelm_import(logunit_lnd, x2l_lm)
#else
    call kelm_import(logunit_lnd, x2l_l%rattr)
#endif
    call kelm_t_stop('lc_lnd_import')

    ! Advance over model steps until kELM's clock catches the coupler's, the
    ! way ELM's lnd_run_mct does. On the first coupling call the clock starts
    ! at the run start while EClock is already at the end of the interval, so
    ! this runs twice -- nstep 0 then nstep 1 -- and once per call thereafter.
    ! Running once unconditionally left kELM a physics pass behind ELM and
    ! also broke as soon as l_ncpl stopped matching the model timestep.
    if (.not. kelm_clock_started .and. kelm_from_restart) then
       ! The first step of a continued run ends at the coupler's current time.
       call ESMF_ClockGet(EClock, currTime=kelm_clock_time, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_ClockGet currTime')
       kelm_clock_started = .true.
    end if
    if (.not. kelm_clock_started) then
       call ESMF_ClockGet(EClock, startTime=kelm_clock_time, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_ClockGet startTime')
       kelm_clock_started = .true.
    end if
    call ESMF_ClockGet(EClock, timeStep=kelm_step, rc=rc)
    call chkrc(rc, 'lnd::lnd_run_mct: ESMF_ClockGet timeStep')

    ! ELM's init_orbd (elm_initialize, for InitDaylength): the declination at
    ! the clock as initialization reads it -- the start time, or on a
    ! continue the restart time, one step before the first step's end -- and
    ! one step before that.
    if (.not. kelm_init_declin_set) then
       t_init = kelm_clock_time
       if (kelm_from_restart) t_init = kelm_clock_time - kelm_step
       call ESMF_TimeGet(t_init, dayOfYear_r8=calday, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_TimeGet init calday')
       call shr_orb_decl(calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)
       call ESMF_TimeGet(t_init - kelm_step, dayOfYear_r8=calday, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_TimeGet init calday-1')
       call shr_orb_decl(calday, eccen, mvelpp, lambm0, obliqr, declinm1_init, eccf)
       call kelm_set_init_declin(declin, declinm1_init)
       kelm_init_declin_set = .true.
    end if

    npass = 0
    dosend = .false.
    do while (.not. dosend)

       call ESMF_TimeGet(kelm_clock_time, yy=cyr, mm=cmon, dd=cday, s=ctod, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_TimeGet model clock')
       cymd = cyr*10000 + cmon*100 + cday
       dosend = seq_timemgr_EClockDateInSync(EClock, cymd, ctod)

       ! ELM's doalb, exactly: no albedo on the nstep-0 pass; at nstep 1 only
       ! if the atmosphere's next radiation day is this step's next day; after
       ! that whenever the coupler supplies a valid nextsw_cday.
       if (kelm_nstep == 0) then
          doalb_step = .false.
       else if (kelm_nstep == 1) then
          doalb_step = (abs(nextsw_cday - kelm_caldayp1(kelm_clock_time, kelm_step)) < 1.e-10_r8)
       else
          doalb_step = (nextsw_cday >= -0.5_r8)
       end if

       ! History's month-end trigger needs the per-substep END time, as a
       ! separate argument from month/day (those drive phenology, below).
       !
       ! That end time IS kelm_clock_time, not clock + step: because of the
       ! duplicate nstep-0 pass, the clock during step n already reads
       ! start + n*dt, the end of step n's forcing interval -- the stamp ELM
       ! gives step n (it advances its clock after elm_drv,
       ! lnd_comp_mct.F90:656). Adding a step put every sample one step late,
       ! so each monthly h0 held steps ending 00:00 day 1 .. 23:30 last day
       ! instead of 00:30 day 1 .. 00:00 next day: April H2OCAN was 3.9e-3
       ! off ELM purely from a rain event ramping canopy water at month end.
       hist_time = kelm_clock_time
       call ESMF_TimeGet(hist_time, yy=hist_year, mm=hist_month, dd=hist_day, &
                         s=hist_tod, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_TimeGet hist_time')

       ! Satellite phenology date: ELM's interpMonthlyVeg uses
       ! get_curr_date(offset=dtime), i.e. its clock PLUS one step, and its
       ! clock during step n already reads start + n*dt (as ours does, see
       ! above). The EClock date used before was therefore one step behind
       ! ELM at every day boundary, which shifted the monthly LAI/SAI weights
       ! and left January ELAI 2.8e-5 and ESAI 8.6e-6 off ELM.
       call ESMF_TimeGet(kelm_clock_time + kelm_step, mm=month, dd=day, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_TimeGet phenology date')

       ! ELM's per-step lines (elm_driver.F90). Both carry the clock as it
       ! reads during the step, which is what ELM prints on both lines too.
       if (masterproc .and. kelm_perf_ncells == 0) then
          call ESMF_TimeGet(kelm_clock_time, timeString=step_date, rc=rc)
          call chkrc(rc, 'lnd::lnd_run_mct: ESMF_TimeGet timeString')
          write(logunit_lnd,*) 'Beginning timestep   : ',trim(step_date)
          call shr_sys_flush(logunit_lnd)
       end if

       ! ELM's declin (lnd_comp_mct: shr_orb_decl(get_curr_calday())): the
       ! declination at the clock as it reads during the step -- the step's
       ! END, like ELM's (see hist_time above). UpdateDaylength turns it into
       ! grc_pp%dayl, which photosynthesis' dayl_factor reads. declinp1 is
       ! the atmosphere's next radiation step: equal to declin under DATM
       ! except on the nstep-0 pass, but hours ahead under an atmosphere
       ! that runs radiation less often. Checked on brazil (2026-12-18):
       ! day length from this declin equals ELM's recorded grc_pp%dayl bit
       ! for bit at nstep 0..6; declinp1's misses at nstep 0.
       call ESMF_TimeGet(kelm_clock_time, dayOfYear_r8=calday, rc=rc)
       call chkrc(rc, 'lnd::lnd_run_mct: ESMF_TimeGet calday')
       call shr_orb_decl(calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)

       call kelm_t_start('kelm_run')
       call kelm_run(logunit_lnd, coupling_dt_in_sec, month, day, &
                      nextsw_cday, declinp1, declin, doalb=doalb_step, &
                      hist_year=hist_year, hist_month=hist_month, &
                      hist_day=hist_day, hist_tod=hist_tod, &
                      repeat_pass=(npass > 0))
       call kelm_t_stop('kelm_run')
       npass = npass + 1

       ! lnd2atm after every pass, as ELM's elm_drv ends with lnd2atm: on the
       ! first call's nstep-1 pass, fineTOP's reflected terms then use the
       ! nstep-0 surface (l2a_lwup, l2a_albd/albi), not the cold-start seed.
       ! Every later call has one pass, so this is still one pull per call.
       call kelm_t_start('lc_lnd_export')
       call kelm_kokkos_pull_lnd2atm(kelm_state)
       call kelm_t_stop('lc_lnd_export')

       if (masterproc .and. kelm_perf_ncells == 0) then
          write(logunit_lnd,*) '   Completed timestep: ',trim(step_date)
          call shr_sys_flush(logunit_lnd)
       end if

       ! Restart at the end of the coupling interval the alarm rings in, dated
       ! with this step's end time (ELM: rstwr = rstwr_sync .and. dosend).
       if (dosend .and. seq_timemgr_RestartAlarmIsOn(EClock)) then
          call kelm_t_start('elm_drv_io_wrest')
          call kelm_restart_write(inst_suffix, hist_year, hist_month, hist_day, &
                                   hist_tod, logunit_lnd)
          call kelm_t_stop('elm_drv_io_wrest')
       end if

       kelm_nstep = kelm_nstep + 1
       kelm_clock_time = kelm_clock_time + kelm_step
    end do

    call kelm_t_start('lc_lnd_export')
#ifdef HAVE_MOAB
    call kelm_lnd_export(l2x_lm)
    call moab_export()
#else
    call kelm_lnd_export(l2x_l%rattr)
#endif
    call kelm_t_stop('lc_lnd_export')

  end subroutine lnd_run_mct

  !===============================================================================
  ! !IROUTINE: lnd_final_mct
  !
  ! !DESCRIPTION:
  !     Finalize kELM
  !===============================================================================

  subroutine lnd_final_mct( EClock, cdata, x2l_l, l2x_l)

    implicit none

    ! !INPUT/OUTPUT PARAMETERS:

    type(ESMF_Clock)            ,intent(inout) :: EClock
    type(seq_cdata)             ,intent(inout) :: cdata
    type(mct_aVect)             ,intent(inout) :: x2l_l, l2x_l
    !-------------------------------------------------------------------------------
    type(ESMF_Time) :: current_time
    integer :: rc, year, month, day, tod

    if (.not. do_kelm) return

    ! EClock is received but was otherwise unused here; history's partial-
    ! month flush needs an end time for the trailing (possibly incomplete)
    ! interval, so extract it the same way get_clock_date does.
    call ESMF_ClockGet(EClock, currTime=current_time, rc=rc)
    call chkrc(rc, 'lnd::lnd_final_mct: error return from ESMF_ClockGet')
    call ESMF_TimeGet(current_time, yy=year, mm=month, dd=day, s=tod, rc=rc)
    call chkrc(rc, 'lnd::lnd_final_mct: error return from ESMF_TimeGet')

    call kelm_final(year, month, day, tod)
#ifdef HAVE_MOAB
    if (allocated(x2l_lm)) deallocate(x2l_lm)
    if (allocated(l2x_lm)) deallocate(l2x_lm)
#endif

    if (masterproc .and. logunit_lnd /= 6) close (logunit_lnd)

  end subroutine lnd_final_mct

  !===============================================================================
  ! !IROUTINE: lnd_SetgsMap_mct
  !
  ! !DESCRIPTION:
  !     Build the MCT global segment map from the kELM decomposition.
  !
  !     The segments cover only the active land cells (mask == 1), but the gsMap
  !     global size is the full ni*nj grid. That is exactly what ELM does
  !     (lnd_setgsmap_mct passes gindex = ldecomp%gdc2glo over numg land cells
  !     with gsize = ldomain%ni * ldomain%nj), and the coupler requires the
  !     global size to match the atm grid when the atm and lnd grids are the
  !     same (seq_domain_mct.F90 aborts on gatmsize /= glndsize).
  !===============================================================================

  subroutine lnd_SetgsMap_mct( gsMap_lnd )

    implicit none
    !
    type(mct_gsMap), intent(inout) :: gsMap_lnd   ! MCT gsmap for the land model
    !
    ! LOCAL VARIABLES
    integer :: i
    integer, allocatable :: gindex(:)
    character(len=32), parameter :: sub = 'lnd_SetgsMap_mct'
    !-----------------------------------------------------

    lsize = num_cells_owned

    allocate(gindex(lsize))
    do i = 1, lsize
       gindex(i) = natural_id_cells_owned(i)
    end do

    ! gsize is the full ni*nj grid, NOT num_cells_global (which counts only the
    ! active land cells). The segments cover just the land cells, but the gsMap
    ! global size must still match the atm grid -- see the note above.
    call mct_gsMap_init( gsMap_lnd, gindex, mpicom_lnd, LNDID, lsize, nlon_g*nlat_g )

    deallocate(gindex)

  end subroutine lnd_SetgsMap_mct

  !===============================================================================
  ! !IROUTINE: lnd_domain_mct
  !
  ! !DESCRIPTION:
  !     Send the land model domain information to the coupler.
  !
  !     lat/lon in degrees, area in radians^2, mask is 1 (land), 0 (non-land).
  !     In addition land carries around landfrac for the purposes of domain
  !     checking. aream is deliberately left at its initialized special value --
  !     it is filled in by the atm-lnd mapper, exactly as in ELM.
  !===============================================================================

  subroutine lnd_domain_mct( lsz, gsMap_lnd, dom_lnd )

    implicit none
    !
    integer        , intent(in)    :: lsz
    type(mct_gsMap), intent(in)    :: gsMap_lnd
    type(mct_gGrid), intent(inout) :: dom_lnd
    !
    ! LOCAL VARIABLES
    integer :: n, ni
    integer , pointer :: idata(:) ! temporary
    real(r8), pointer :: data(:)  ! temporary
    character(len=32), parameter :: sub = 'lnd_domain_mct'
    !-----------------------------------------------------

    call mct_gGrid_init( GGrid=dom_lnd, CoordChars=trim(seq_flds_dom_coord), &
         OtherChars=trim(seq_flds_dom_other), lsize=lsz )

    ! Allocate memory
    allocate(data(lsz))

    ! Determine global gridpoint number attribute, GlobGridNum, which is set automatically by MCT
    call mct_gsMap_orderedPoints(gsMap_lnd, iam, idata)
    call mct_gGrid_importIAttr(dom_lnd,'GlobGridNum',idata,lsz)

    ! Initialize attribute vector with special value
    data(:) = -9999.0_R8
    call mct_gGrid_importRAttr(dom_lnd,"lat"  ,data,lsz)
    call mct_gGrid_importRAttr(dom_lnd,"lon"  ,data,lsz)
    call mct_gGrid_importRAttr(dom_lnd,"area" ,data,lsz)
    call mct_gGrid_importRAttr(dom_lnd,"aream",data,lsz)
    data(:) = 0.0_R8
    call mct_gGrid_importRAttr(dom_lnd,"mask" ,data,lsz)

    ! Fill in correct values for domain components from the global grid
    do n = 1, lsz
       ni = natural_id_cells_owned(n)
       data(n) = lonc_g(ni)
    end do
    call mct_gGrid_importRattr(dom_lnd,"lon",data,lsz)

    do n = 1, lsz
       ni = natural_id_cells_owned(n)
       data(n) = latc_g(ni)
    end do
    call mct_gGrid_importRattr(dom_lnd,"lat",data,lsz)

    do n = 1, lsz
       ni = natural_id_cells_owned(n)
       data(n) = areac_g(ni)
    end do
    call mct_gGrid_importRattr(dom_lnd,"area",data,lsz)

    do n = 1, lsz
       ni = natural_id_cells_owned(n)
       data(n) = maskc_g(ni)
    end do
    call mct_gGrid_importRattr(dom_lnd,"mask",data,lsz)

    do n = 1, lsz
       ni = natural_id_cells_owned(n)
       data(n) = fracc_g(ni)
    end do
    call mct_gGrid_importRattr(dom_lnd,"frac",data,lsz)

    deallocate(data)
    deallocate(idata)

  end subroutine lnd_domain_mct

  !===============================================================================

  real(r8) function kelm_caldayp1(now, step)

    ! Calendar day of the NEXT model step, i.e. ELM's
    ! get_curr_calday(offset=dtime). Day-of-year plus the fraction of the day
    ! elapsed, 1-based, matching the convention nextsw_cday uses.

    type(ESMF_Time)        , intent(in) :: now
    type(ESMF_TimeInterval), intent(in) :: step

    type(ESMF_Time) :: nxt
    integer :: rc, doy, hh, mm, ss

    ! ESMF_TimeGet's h/m/s are COMPONENTS, not seconds-of-day: asking for s
    ! alone on 00:30:00 returns 0, not 1800.
    nxt = now + step
    call ESMF_TimeGet(nxt, dayOfYear=doy, h=hh, m=mm, s=ss, rc=rc)
    call chkrc(rc, 'lnd::kelm_caldayp1: ESMF_TimeGet')
    kelm_caldayp1 = real(doy, r8) + real(hh*3600 + mm*60 + ss, r8)/86400._r8

  end function kelm_caldayp1

  !===============================================================================

  integer function get_step_size(EClock)

    ! Return the step size in seconds.

    type(ESMF_Clock) :: EClock

    type(ESMF_TimeInterval)     :: step_size       ! timestep size
    integer                     :: rc
    character(len=*), parameter :: sub = 'lnd::get_step_size'

    call ESMF_ClockGet(EClock, timeStep=step_size, rc=rc)
    call chkrc(rc, sub//': error return from ESMF_ClockGet')

    call ESMF_TimeIntervalGet(step_size, s=get_step_size, rc=rc)
    call chkrc(rc, sub//': error return from ESMF_ClockTimeIntervalGet')

  end function get_step_size

  !===============================================================================

  subroutine get_clock_date(EClock, month, day, year, tod)

    ! Extract the component clock date (used at initialization).
    !
    ! year is optional and, until history needed it, was computed here and
    ! discarded -- kelm_init's hist_year argument now uses it.

    type(ESMF_Clock), intent(inout) :: EClock
    integer, intent(out) :: month, day
    integer, intent(out), optional :: year, tod
    type(ESMF_Time) :: current_time
    integer :: rc, yy, seconds

    call ESMF_ClockGet(EClock, currTime=current_time, rc=rc)
    call chkrc(rc, 'lnd::get_clock_date: error return from ESMF_ClockGet')
    call ESMF_TimeGet(current_time, yy=yy, mm=month, dd=day, s=seconds, rc=rc)
    call chkrc(rc, 'lnd::get_clock_date: error return from ESMF_TimeGet')
    if (present(year)) year = yy
    if (present(tod))  tod  = seconds

  end subroutine get_clock_date

  !===============================================================================

  subroutine log_define_run(infodata)

    ! The "define run:" block of ELM's control_print (controlMod.F90), filled
    ! from the coupler's infodata the way ELM fills it. Master only.

    type(seq_infodata_type), intent(in) :: infodata

    character(len=CL) :: case_desc, model_version, username, hostname
    character(len=CS) :: start_type, run_type

    call seq_infodata_GetData(infodata, case_desc=case_desc, &
         model_version=model_version, username=username, hostname=hostname, &
         start_type=start_type)

    ! ELM's runtyp names for its nsrest values.
    select case (trim(start_type))
    case ('continue')
       run_type = 'restart'
    case ('branch')
       run_type = 'branch'
    case default
       run_type = 'initial'
    end select

    write(logunit_lnd,*) 'define run:'
    write(logunit_lnd,*) '   source                = ','E3SM Land Model (kELM)'
    write(logunit_lnd,*) '   model_version         = ',trim(model_version)
    write(logunit_lnd,*) '   run type              = ',trim(run_type)
    write(logunit_lnd,*) '   case title            = ',trim(case_desc)
    write(logunit_lnd,*) '   username              = ',trim(username)
    write(logunit_lnd,*) '   hostname              = ',trim(hostname)
    call shr_sys_flush(logunit_lnd)

  end subroutine log_define_run

  !===============================================================================

  subroutine log_time_manager(EClock)

    ! ELM's timemgr_print block (elm_time_manager.F90), taken from the
    ! coupler clock that kELM steps on. ELM's "Ending step number" is left
    ! out: ELM never sets it either and prints its fill value. Master only.

    type(ESMF_Clock), intent(in) :: EClock

    character(len=CS) :: calendar
    integer :: dtime, start_ymd, start_tod, stop_ymd, stop_tod
    integer :: ref_ymd, ref_tod, curr_ymd, curr_tod

    call seq_timemgr_EClockGetData(EClock, calendar=calendar, dtime=dtime, &
         start_ymd=start_ymd, start_tod=start_tod, stop_ymd=stop_ymd, &
         stop_tod=stop_tod, ref_ymd=ref_ymd, ref_tod=ref_tod, &
         curr_ymd=curr_ymd, curr_tod=curr_tod)

    write(logunit_lnd,*)' ******** CLM Time Manager Configuration ********'
    write(logunit_lnd,*)'  Calendar type:            ',trim(calendar)
    write(logunit_lnd,*)'  Timestep size (seconds):  ', dtime
    write(logunit_lnd,*)'  Start date (yr mon day tod):     ', start_ymd/10000, &
         mod(start_ymd/100,100), mod(start_ymd,100), start_tod
    write(logunit_lnd,*)'  Stop date (yr mon day tod):      ', stop_ymd/10000, &
         mod(stop_ymd/100,100), mod(stop_ymd,100), stop_tod
    write(logunit_lnd,*)'  Reference date (yr mon day tod): ', ref_ymd/10000, &
         mod(ref_ymd/100,100), mod(ref_ymd,100), ref_tod
    write(logunit_lnd,*)'  Current step number:      ', kelm_nstep
    write(logunit_lnd,*)'  Current date (yr mon day tod):   ', curr_ymd/10000, &
         mod(curr_ymd/100,100), mod(curr_ymd,100), curr_tod
    write(logunit_lnd,*)' ************************************************'
    call shr_sys_flush(logunit_lnd)

  end subroutine log_time_manager

  !===============================================================================

  subroutine chkrc(rc, mes)

    integer, intent(in)          :: rc   ! return code from time management library
    character(len=*), intent(in) :: mes  ! error message

    if ( rc == ESMF_SUCCESS ) return

    write(logunit_lnd,*) mes

    call shr_sys_abort ('CHKRC')

  end subroutine chkrc

  !===============================================================================

#ifdef HAVE_MOAB

  subroutine init_moab_land()

    ! ELM: lnd_comp_mct :: init_moab_land. Register kELM with MOAB and describe
    ! the owned land cells as a point cloud: coordinates on the unit sphere,
    ! global grid IDs (the gsMap's), the domain fields, and a tag for every
    ! coupler field. The coupler matches its own land mesh, read from the domain
    ! file (lnd_domain) without the mask = 0 cells, by global ID.
    !
    ! areac_g is already radians^2, so it goes over as it is. aream is only
    ! defined here; the coupler fills it.

    use iMOAB, only : iMOAB_RegisterApplication, iMOAB_CreateVertices, &
         iMOAB_DefineTagStorage, iMOAB_SetIntTagStorage, iMOAB_SetDoubleTagStorage, &
         iMOAB_ResolveSharedEntities, iMOAB_UpdateMeshInfo

    integer  :: n, ni, ierr, tagindex
    real(r8) :: lonv, latv
    integer , allocatable :: ids(:)
    real(r8), allocatable :: xyz(:), dom(:,:)
    character(CXX) :: tagname

    ierr = iMOAB_RegisterApplication('LNDMB'//C_NULL_CHAR, mpicom_lnd, LNDID, mlnid)
    call chkmoab(ierr, 'register the land app')
    if (masterproc) write(logunit_lnd,*) 'register MOAB app: LNDMB  mlnid= ', mlnid

    allocate(ids(lsize), xyz(3*lsize), dom(lsize,5))
    do n = 1, lsize
       ni = natural_id_cells_owned(n)
       ids(n) = ni
       lonv = lonc_g(ni)*SHR_CONST_PI/180._r8
       latv = latc_g(ni)*SHR_CONST_PI/180._r8
       xyz(3*n-2) = cos(latv)*cos(lonv)
       xyz(3*n-1) = cos(latv)*sin(lonv)
       xyz(3*n  ) = sin(latv)
       dom(n,1) = latc_g(ni)
       dom(n,2) = lonc_g(ni)
       dom(n,3) = areac_g(ni)
       dom(n,4) = fracc_g(ni)
       dom(n,5) = maskc_g(ni)
    end do

    ierr = iMOAB_CreateVertices(mlnid, 3*lsize, 3, xyz)
    call chkmoab(ierr, 'create the vertices')

    tagname = 'GLOBAL_ID'//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, MB_DENSE_INT, 1, tagindex)
    call chkmoab(ierr, 'define GLOBAL_ID')
    ierr = iMOAB_SetIntTagStorage(mlnid, tagname, lsize, MB_VERTEX, ids)
    call chkmoab(ierr, 'set GLOBAL_ID')
    ierr = iMOAB_ResolveSharedEntities(mlnid, lsize, ids)
    call chkmoab(ierr, 'resolve shared entities')

    ! The rank of each cell, to look at the decomposition in a mesh file.
    tagname = 'partition'//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, MB_DENSE_INT, 1, tagindex)
    call chkmoab(ierr, 'define partition')
    ids(:) = iam
    ierr = iMOAB_SetIntTagStorage(mlnid, tagname, lsize, MB_VERTEX, ids)
    call chkmoab(ierr, 'set partition')

    ierr = iMOAB_UpdateMeshInfo(mlnid)
    call chkmoab(ierr, 'update the mesh info')

    tagname = 'lat:lon:area:frac:mask:aream:hgt'//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, MB_DENSE_DOUBLE, 1, tagindex)
    call chkmoab(ierr, 'define the domain tags')
    tagname = 'lat:lon:area:frac:mask'//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage(mlnid, tagname, 5*lsize, MB_VERTEX, dom)
    call chkmoab(ierr, 'set the domain tags')

    tagname = trim(seq_flds_l2x_fields)//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, MB_DENSE_DOUBLE, 1, tagindex)
    call chkmoab(ierr, 'define the l2x tags')
    tagname = trim(seq_flds_x2l_fields)//C_NULL_CHAR
    ierr = iMOAB_DefineTagStorage(mlnid, tagname, MB_DENSE_DOUBLE, 1, tagindex)
    call chkmoab(ierr, 'define the x2l tags')

    deallocate(ids, xyz, dom)

  end subroutine init_moab_land

  !===============================================================================

  subroutine moab_import()

    ! x2l_lm from the land app's tags.

    use iMOAB, only : iMOAB_GetDoubleTagStorage

    integer :: ierr
    character(CXX) :: tagname
    real(r8), allocatable :: tags(:,:)   ! (cell, field)

    allocate(tags(size(x2l_lm,2), size(x2l_lm,1)))
    tagname = trim(seq_flds_x2l_fields)//C_NULL_CHAR
    ierr = iMOAB_GetDoubleTagStorage(mlnid, tagname, size(tags), MB_VERTEX, tags)
    call chkmoab(ierr, 'get the x2l tags')
    x2l_lm(:,:) = transpose(tags)

  end subroutine moab_import

  !===============================================================================

  subroutine moab_export()

    ! l2x_lm to the land app's tags.

    use iMOAB, only : iMOAB_SetDoubleTagStorage

    integer :: ierr
    character(CXX) :: tagname
    real(r8), allocatable :: tags(:,:)   ! (cell, field)

    allocate(tags(size(l2x_lm,2), size(l2x_lm,1)))
    tags(:,:) = transpose(l2x_lm)
    tagname = trim(seq_flds_l2x_fields)//C_NULL_CHAR
    ierr = iMOAB_SetDoubleTagStorage(mlnid, tagname, size(tags), MB_VERTEX, tags)
    call chkmoab(ierr, 'set the l2x tags')

  end subroutine moab_export

  !===============================================================================

  subroutine chkmoab(ierr, what)

    integer, intent(in)          :: ierr   ! iMOAB return code
    character(len=*), intent(in) :: what

    if (ierr /= 0) call shr_sys_abort('(lnd_comp_mct) ERROR: MOAB failed to '//what)

  end subroutine chkmoab

  !===============================================================================
#endif

end module lnd_comp_mct

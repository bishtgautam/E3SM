module lnd_comp_mct

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! MCT coupling layer for jaxELM. Structured after components/kelm's.
  !
  ! The coupler's field lists and arrays go to Python as they are;
  ! jaxelm/coupled.py picks the fields it needs by name.
  !-----------------------------------------------------------------------

  use esmf
  use mct_mod
  use seq_flds_mod
  use seq_cdata_mod   , only : seq_cdata, seq_cdata_setptrs
  use seq_infodata_mod, only : seq_infodata_type, seq_infodata_PutData, seq_infodata_GetData
  use seq_comm_mct    , only : seq_comm_name, seq_comm_suffix
  use seq_timemgr_mod , only : seq_timemgr_RestartAlarmIsOn, seq_timemgr_EClockGetData
  use shr_kind_mod    , only : r8 => shr_kind_r8, CS => shr_kind_CS, CL => shr_kind_CL
  use shr_sys_mod     , only : shr_sys_abort, shr_sys_flush
  use shr_file_mod    , only : shr_file_getunit, shr_file_getlogunit, shr_file_getloglevel
  use shr_file_mod    , only : shr_file_setlogunit, shr_file_setloglevel, shr_file_setio
  use perf_mod        , only : t_startf, t_stopf
  use jaxelmPythonMod , only : jaxelm_py_get_export
  use jaxelmMod
  use jaxelmBgcStreamsMod, only : jaxelm_streams_init, jaxelm_streams_advance

  implicit none
  save
  private

  public :: lnd_init_mct
  public :: lnd_run_mct
  public :: lnd_final_mct

  integer :: LNDID
  integer :: nstep = 0   ! the next step

contains

  !===============================================================================
  subroutine lnd_init_mct(EClock, cdata, x2l_l, l2x_l, NLFilename)

    type(ESMF_Clock)          , intent(inout) :: EClock
    type(seq_cdata)           , intent(inout) :: cdata
    type(mct_aVect)           , intent(inout) :: x2l_l, l2x_l
    character(len=*), optional, intent(in)    :: NLFilename

    type(seq_infodata_type), pointer :: infodata
    type(mct_gsMap)        , pointer :: gsMap_lnd
    type(mct_gGrid)        , pointer :: dom_l
    integer :: shrlogunit, shrloglev, ierr, dtime, start_ymd, last
    logical :: exists, continues
    character(len=CL) :: case_name
    character(len=CS) :: start_type, calendar

    call seq_cdata_setptrs(cdata, id=LNDID, mpicom=mpicom_lnd, gsMap=gsMap_lnd, dom=dom_l, &
         infodata=infodata)
    call mpi_comm_rank(mpicom_lnd, iam, ierr)
    call mpi_comm_size(mpicom_lnd, npes, ierr)
    masterproc = (iam == 0)

    call shr_file_getLogUnit(shrlogunit)
    call shr_file_getLogLevel(shrloglev)
    iulog = shrlogunit
    if (masterproc) then
       inquire(file='lnd_modelio.nml'//trim(seq_comm_suffix(LNDID)), exist=exists)
       if (exists) then
          iulog = shr_file_getUnit()
          call shr_file_setIO('lnd_modelio.nml'//trim(seq_comm_suffix(LNDID)), iulog)
       end if
       write(iulog,*) 'jaxELM land model initialization'
    end if
    call shr_file_setLogUnit(iulog)

    call seq_infodata_GetData(infodata, case_name=case_name, start_type=start_type)
    call seq_timemgr_EClockGetData(EClock, calendar=calendar, dtime=dtime, start_ymd=start_ymd)
    if (trim(calendar) /= 'NO_LEAP') &
         call shr_sys_abort('jaxELM: needs the NO_LEAP calendar, not '//trim(calendar))

    call t_startf('jaxelm_init')
    continues = trim(start_type) /= 'startup'
    call jaxelm_init(seq_comm_name(LNDID), case_name, dtime, start_ymd, continues, &
         seq_flds_x2l_fields, seq_flds_l2x_fields)
    if (continues) then
       call jaxelm_read_restart(last)
       nstep = last + 1
    end if
    call jaxelm_open_history(continues)
    call t_stopf('jaxelm_init')

    ! The segments cover the land cells only, but the size is that of the whole grid:
    ! the coupler compares it with the atmosphere's.
    call mct_gsMap_init(gsMap_lnd, cells, mpicom_lnd, LNDID, ncell, ni*nj)
    call lnd_domain_mct(gsMap_lnd, dom_l)
    if (use_bgc) call jaxelm_streams_init(LNDID, gsMap_lnd, dom_l, calendar)

    call mct_aVect_init(x2l_l, rList=seq_flds_x2l_fields, lsize=ncell)
    call mct_aVect_zero(x2l_l)
    call mct_aVect_init(l2x_l, rList=seq_flds_l2x_fields, lsize=ncell)
    call mct_aVect_zero(l2x_l)
    if (jaxelm_py_get_export(l2x_l%rAttr, size(l2x_l%rAttr)) /= 0) &
         call shr_sys_abort('jaxELM: no export at initialization')

    call seq_infodata_PutData(infodata, lnd_present=.true., lnd_prognostic=.true., &
         lnd_nx=ni, lnd_ny=nj)

    if (masterproc) then
       write(iulog,*) 'jaxELM: initialized, next step ', nstep
       call shr_sys_flush(iulog)
    end if
    call shr_file_setLogUnit(shrlogunit)
    call shr_file_setLogLevel(shrloglev)

  end subroutine lnd_init_mct

  !===============================================================================
  subroutine lnd_run_mct(EClock, cdata, x2l_l, l2x_l)
    !
    ! Advance one coupling interval, which is one jaxELM step. EClock is at its end.
    ! As ELM, the first call of a cold start runs step 0 and step 1 with the same forcing.
    !
    type(ESMF_Clock), intent(inout) :: EClock
    type(seq_cdata) , intent(inout) :: cdata
    type(mct_aVect) , intent(inout) :: x2l_l, l2x_l

    type(seq_infodata_type), pointer :: infodata
    type(ESMF_Time) :: now, start
    real(r8) :: next_sw_calday, orbit(4)
    real(r8), allocatable :: supply(:,:)
    integer  :: rc, ymd, tod

    call seq_cdata_setptrs(cdata, infodata=infodata)
    call seq_infodata_GetData(infodata, nextsw_cday=next_sw_calday, orb_eccen=orbit(1), &
         orb_obliqr=orbit(2), orb_lambm0=orbit(3), orb_mvelpp=orbit(4))
    call ESMF_ClockGet(EClock, currTime=now, startTime=start, rc=rc)
    if (rc /= ESMF_SUCCESS) call shr_sys_abort('jaxELM: ESMF_ClockGet failed')

    allocate(supply(4, merge(ncell, 0, use_bgc)))
    call t_startf('jaxelm_run')
    if (nstep == 0) call advance(start)
    call advance(now)
    call t_stopf('jaxelm_run')

    if (seq_timemgr_RestartAlarmIsOn(EClock)) then
       call t_startf('jaxelm_restart')
       call jaxelm_write_restart(nstep - 1, ymd, tod)
       call t_stopf('jaxelm_restart')
    end if

  contains

    subroutine advance(time)
      type(ESMF_Time), intent(in) :: time
      integer :: year, month, day_of_month, day
      call ESMF_TimeGet(time, yy=year, mm=month, dd=day_of_month, s=tod, rc=rc)
      if (rc == ESMF_SUCCESS) call ESMF_TimeGet(time, dayOfYear=day, rc=rc)
      if (rc /= ESMF_SUCCESS) call shr_sys_abort('jaxELM: ESMF_TimeGet failed')
      ymd = year*10000 + month*100 + day_of_month
      if (use_bgc) call jaxelm_streams_advance(ymd, tod, supply)
      call jaxelm_run(x2l_l%rAttr, l2x_l%rAttr, nstep, ymd, tod, day, next_sw_calday, &
           orbit, supply)
      if (masterproc .and. (nstep == 0 .or. tod == 0)) then
         write(iulog,'(a,i9,a,i9.8,a,i6)') ' jaxELM: step ', nstep, ' ends ', ymd, ' ', tod
         call shr_sys_flush(iulog)
      end if
      nstep = nstep + 1
    end subroutine advance

  end subroutine lnd_run_mct

  !===============================================================================
  subroutine lnd_final_mct(EClock, cdata, x2l_l, l2x_l)

    type(ESMF_Clock), intent(inout) :: EClock
    type(seq_cdata) , intent(inout) :: cdata
    type(mct_aVect) , intent(inout) :: x2l_l, l2x_l

    call jaxelm_final()

  end subroutine lnd_final_mct

  !===============================================================================
  subroutine lnd_domain_mct(gsMap_lnd, dom_l)
    !
    ! Straight from the domain file, with the area in radians^2 as the coupler wants it.
    ! aream stays at the special value; the coupler's mapper fills it in.
    !
    type(mct_gsMap), intent(in)    :: gsMap_lnd
    type(mct_gGrid), intent(inout) :: dom_l
    integer, pointer :: points(:)

    call mct_gGrid_init(GGrid=dom_l, CoordChars=trim(seq_flds_dom_coord), &
         OtherChars=trim(seq_flds_dom_other), lsize=ncell)
    call mct_gsMap_orderedPoints(gsMap_lnd, iam, points)
    call mct_gGrid_importIAttr(dom_l, 'GlobGridNum', points, ncell)
    deallocate(points)

    call put('lon'  , lon_g(cells))
    call put('lat'  , lat_g(cells))
    call put('area' , area_g(cells))
    call put('mask' , mask_g(cells))
    call put('frac' , frac_g(cells))
    call put('aream', spread(-9999.0_r8, 1, ncell))

  contains

    subroutine put(name, values)
      character(len=*), intent(in) :: name
      real(r8)        , intent(in) :: values(:)
      real(r8), pointer :: data(:)
      allocate(data(ncell))
      data = values
      call mct_gGrid_importRAttr(dom_l, name, data, ncell)
      deallocate(data)
    end subroutine put

  end subroutine lnd_domain_mct

end module lnd_comp_mct

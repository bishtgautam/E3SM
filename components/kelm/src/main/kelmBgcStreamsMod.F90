module kelmBgcStreamsMod

  !-----------------------------------------------------------------------
  ! BGC mode (B7d): the four host forcing streams ELM's BGC reads, through
  ! the same shr_strdata calls with the same settings, so kELM sees the
  ! values ELM sees:
  !   ndep    ELM: ndepStreamMod   (ndepdyn_nml)   NDEP_year -> forc_ndep_grc
  !   pdep    ELM: pdepStreamMod   (pdepdyn_nml)   PDEP_year -> forc_pdep_grc
  !   hdm     ELM: FireDataBaseType (popd_streams) hdm       -> forc_hdm
  !   lnfm    ELM: FireDataBaseType (light_streams) lnfm     -> forc_lnfm
  ! The namelist groups are ELM's, by name and member, in lnd_in.
  !
  ! The streams are created on the coupler's land gsMap and domain
  ! (lnd_comp_mct), which carry the fields ELM's elm_domain_mct builds.
  ! kelm_bgc_streams_advance is called before each step with the date at the
  ! END of the step (ELM's get_curr_date inside elm_drv) and pushes the
  ! per-cell values (kELMSetBgcCellForcing).
  !-----------------------------------------------------------------------

  use shr_kind_mod    , only : r8 => shr_kind_r8, CL => shr_kind_CL, CS => shr_kind_CS
  use shr_sys_mod     , only : shr_sys_abort, shr_sys_flush
  use shr_nl_mod      , only : shr_nl_find_group_name
  use shr_file_mod    , only : shr_file_getunit, shr_file_freeunit
  use shr_strdata_mod , only : shr_strdata_type, shr_strdata_create, shr_strdata_print, &
                               shr_strdata_advance
  use mct_mod         , only : mct_gsMap, mct_gGrid
  use mpi
  use kelmIO          , only : io_type, pio_subsystem
  use kelmSpmdMod     , only : masterproc, mpicom_lnd, LNDID
  use kelm_mod        , only : kELMType, kELMSetBgcCellForcing, KELM_SUCCESS
  use iso_c_binding   , only : c_int, c_double

  implicit none
  private

  public :: kelm_bgc_streams_init
  public :: kelm_bgc_streams_advance

  type(shr_strdata_type) :: sdat_ndep, sdat_pdep, sdat_hdm, sdat_lnfm
  integer :: lsize = 0
  logical :: initialized = .false.
  logical :: logged_first = .false.

  real(r8), parameter :: secspday = 86400._r8   ! ELM: elm_varcon secspday

contains

  !-----------------------------------------------------------------------
  subroutine kelm_bgc_streams_init(nlfilename, logunit, gsmap, dom, nxg, nyg, calendar)
    !
    ! Read ELM's four stream namelist groups and create the streams.
    !
    character(len=*), intent(in)    :: nlfilename
    integer         , intent(in)    :: logunit
    type(mct_gsMap) , intent(in)    :: gsmap
    type(mct_gGrid) , intent(in)    :: dom
    integer         , intent(in)    :: nxg, nyg
    character(len=*), intent(in)    :: calendar
    !
    ! ELM: ndepStreamMod ndepdyn_nml
    integer           :: stream_year_first_ndep, stream_year_last_ndep, model_year_align_ndep
    character(len=CL) :: stream_fldfilename_ndep, ndepmapalgo
    ! ELM: pdepStreamMod pdepdyn_nml
    integer           :: stream_year_first_pdep, stream_year_last_pdep, model_year_align_pdep
    character(len=CL) :: stream_fldfilename_pdep, pdepmapalgo
    ! ELM: FireDataBaseType popd_streams
    integer           :: stream_year_first_popdens, stream_year_last_popdens, model_year_align_popdens
    character(len=CL) :: stream_fldfilename_popdens, popdensmapalgo, popdens_tintalgo
    ! ELM: FireDataBaseType light_streams
    integer           :: stream_year_first_lightng, stream_year_last_lightng, model_year_align_lightng
    character(len=CL) :: stream_fldfilename_lightng, lightngmapalgo, lightng_tintalgo
    !
    namelist /ndepdyn_nml/ stream_year_first_ndep, stream_year_last_ndep, model_year_align_ndep, &
         ndepmapalgo, stream_fldfilename_ndep
    namelist /pdepdyn_nml/ stream_year_first_pdep, stream_year_last_pdep, model_year_align_pdep, &
         pdepmapalgo, stream_fldfilename_pdep
    namelist /popd_streams/ stream_year_first_popdens, stream_year_last_popdens, &
         model_year_align_popdens, popdensmapalgo, stream_fldfilename_popdens, popdens_tintalgo
    namelist /light_streams/ stream_year_first_lightng, stream_year_last_lightng, &
         model_year_align_lightng, lightngmapalgo, stream_fldfilename_lightng, lightng_tintalgo
    !
    integer :: unitn, ier
    character(len=*), parameter :: subname = '(kelm_bgc_streams_init) '

    ! ELM's defaults (the modules above)
    stream_year_first_ndep = 1; stream_year_last_ndep = 1; model_year_align_ndep = 1
    stream_fldfilename_ndep = ' '; ndepmapalgo = 'bilinear'
    stream_year_first_pdep = 1; stream_year_last_pdep = 1; model_year_align_pdep = 1
    stream_fldfilename_pdep = ' '; pdepmapalgo = 'bilinear'
    stream_year_first_popdens = 1; stream_year_last_popdens = 1; model_year_align_popdens = 1
    stream_fldfilename_popdens = ' '; popdensmapalgo = 'bilinear'; popdens_tintalgo = 'nearest'
    stream_year_first_lightng = 1; stream_year_last_lightng = 1; model_year_align_lightng = 1
    stream_fldfilename_lightng = ' '; lightngmapalgo = 'bilinear'; lightng_tintalgo = 'linear'

    if (masterproc) then
       unitn = shr_file_getunit()
       open(unitn, file=trim(nlfilename), status='old', iostat=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR opening '//trim(nlfilename))
       call shr_nl_find_group_name(unitn, 'ndepdyn_nml', status=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR: ndepdyn_nml not in '//trim(nlfilename))
       read(unitn, nml=ndepdyn_nml, iostat=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR reading ndepdyn_nml')
       call shr_nl_find_group_name(unitn, 'pdepdyn_nml', status=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR: pdepdyn_nml not in '//trim(nlfilename))
       read(unitn, nml=pdepdyn_nml, iostat=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR reading pdepdyn_nml')
       call shr_nl_find_group_name(unitn, 'popd_streams', status=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR: popd_streams not in '//trim(nlfilename))
       read(unitn, nml=popd_streams, iostat=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR reading popd_streams')
       call shr_nl_find_group_name(unitn, 'light_streams', status=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR: light_streams not in '//trim(nlfilename))
       read(unitn, nml=light_streams, iostat=ier)
       if (ier /= 0) call shr_sys_abort(subname//'ERROR reading light_streams')
       close(unitn)
       call shr_file_freeunit(unitn)
       if (len_trim(stream_fldfilename_ndep) == 0 .or. len_trim(stream_fldfilename_pdep) == 0 .or. &
           len_trim(stream_fldfilename_popdens) == 0 .or. len_trim(stream_fldfilename_lightng) == 0) &
          call shr_sys_abort(subname//'ERROR: a BGC stream file is not set')
    end if
    call bcast_i(stream_year_first_ndep); call bcast_i(stream_year_last_ndep); call bcast_i(model_year_align_ndep)
    call bcast_c(stream_fldfilename_ndep); call bcast_c(ndepmapalgo)
    call bcast_i(stream_year_first_pdep); call bcast_i(stream_year_last_pdep); call bcast_i(model_year_align_pdep)
    call bcast_c(stream_fldfilename_pdep); call bcast_c(pdepmapalgo)
    call bcast_i(stream_year_first_popdens); call bcast_i(stream_year_last_popdens)
    call bcast_i(model_year_align_popdens)
    call bcast_c(stream_fldfilename_popdens); call bcast_c(popdensmapalgo); call bcast_c(popdens_tintalgo)
    call bcast_i(stream_year_first_lightng); call bcast_i(stream_year_last_lightng)
    call bcast_i(model_year_align_lightng)
    call bcast_c(stream_fldfilename_lightng); call bcast_c(lightngmapalgo); call bcast_c(lightng_tintalgo)

    if (masterproc) then
       write(logunit,*) subname,'ndep    ',trim(stream_fldfilename_ndep),' years ', &
            stream_year_first_ndep,stream_year_last_ndep,' align ',model_year_align_ndep,' map ',trim(ndepmapalgo)
       write(logunit,*) subname,'pdep    ',trim(stream_fldfilename_pdep),' years ', &
            stream_year_first_pdep,stream_year_last_pdep,' align ',model_year_align_pdep,' map ',trim(pdepmapalgo)
       write(logunit,*) subname,'popdens ',trim(stream_fldfilename_popdens),' years ', &
            stream_year_first_popdens,stream_year_last_popdens,' align ',model_year_align_popdens, &
            ' map ',trim(popdensmapalgo),' tint ',trim(popdens_tintalgo)
       write(logunit,*) subname,'lightng ',trim(stream_fldfilename_lightng),' years ', &
            stream_year_first_lightng,stream_year_last_lightng,' align ',model_year_align_lightng, &
            ' map ',trim(lightngmapalgo),' tint ',trim(lightng_tintalgo)
       call shr_sys_flush(logunit)
    end if

    ! ELM: ndepStreamMod :: ndep_init
    call shr_strdata_create(sdat_ndep, name="elmndep", &
         pio_subsystem=pio_subsystem, pio_iotype=io_type, &
         mpicom=mpicom_lnd, compid=LNDID, gsmap=gsmap, ggrid=dom, nxg=nxg, nyg=nyg, &
         yearFirst=stream_year_first_ndep, yearLast=stream_year_last_ndep, &
         yearAlign=model_year_align_ndep, offset=0, &
         domFilePath='', domFileName=trim(stream_fldfilename_ndep), domTvarName='time', &
         domXvarName='lon', domYvarName='lat', domAreaName='area', domMaskName='mask', &
         filePath='', filename=(/trim(stream_fldfilename_ndep)/), &
         fldListFile='NDEP_year', fldListModel='NDEP_year', fillalgo='none', &
         mapalgo=ndepmapalgo, calendar=calendar, taxmode='extend')
    ! ELM: pdepStreamMod :: pdep_init
    call shr_strdata_create(sdat_pdep, name="elmpdep", &
         pio_subsystem=pio_subsystem, pio_iotype=io_type, &
         mpicom=mpicom_lnd, compid=LNDID, gsmap=gsmap, ggrid=dom, nxg=nxg, nyg=nyg, &
         yearFirst=stream_year_first_pdep, yearLast=stream_year_last_pdep, &
         yearAlign=model_year_align_pdep, offset=0, &
         domFilePath='', domFileName=trim(stream_fldfilename_pdep), domTvarName='time', &
         domXvarName='lon', domYvarName='lat', domAreaName='area', domMaskName='mask', &
         filePath='', filename=(/trim(stream_fldfilename_pdep)/), &
         fldListFile='PDEP_year', fldListModel='PDEP_year', fillalgo='none', &
         mapalgo=pdepmapalgo, calendar=calendar, taxmode='extend')
    ! ELM: FireDataBaseType :: hdm_init
    call shr_strdata_create(sdat_hdm, name="clmhdm", &
         pio_subsystem=pio_subsystem, pio_iotype=io_type, &
         mpicom=mpicom_lnd, compid=LNDID, gsmap=gsmap, ggrid=dom, nxg=nxg, nyg=nyg, &
         yearFirst=stream_year_first_popdens, yearLast=stream_year_last_popdens, &
         yearAlign=model_year_align_popdens, offset=0, &
         domFilePath='', domFileName=trim(stream_fldfilename_popdens), domTvarName='time', &
         domXvarName='lon', domYvarName='lat', domAreaName='area', domMaskName='mask', &
         filePath='', filename=(/trim(stream_fldfilename_popdens)/), &
         fldListFile='hdm', fldListModel='hdm', fillalgo='none', &
         mapalgo=popdensmapalgo, calendar=calendar, tintalgo=popdens_tintalgo, taxmode='extend')
    ! ELM: FireDataBaseType :: lnfm_init
    call shr_strdata_create(sdat_lnfm, name="clmlnfm", &
         pio_subsystem=pio_subsystem, pio_iotype=io_type, &
         mpicom=mpicom_lnd, compid=LNDID, gsmap=gsmap, ggrid=dom, nxg=nxg, nyg=nyg, &
         yearFirst=stream_year_first_lightng, yearLast=stream_year_last_lightng, &
         yearAlign=model_year_align_lightng, offset=0, &
         domFilePath='', domFileName=trim(stream_fldfilename_lightng), domTvarName='time', &
         domXvarName='lon', domYvarName='lat', domAreaName='area', domMaskName='mask', &
         filePath='', filename=(/trim(stream_fldfilename_lightng)/), &
         fldListFile='lnfm', fldListModel='lnfm', fillalgo='none', &
         tintalgo=lightng_tintalgo, mapalgo=lightngmapalgo, calendar=calendar, taxmode='cycle')

    if (masterproc) then
       call shr_strdata_print(sdat_ndep, 'KELM NDEP data')
       call shr_strdata_print(sdat_pdep, 'KELM PDEP data')
       call shr_strdata_print(sdat_hdm , 'KELM population density data')
       call shr_strdata_print(sdat_lnfm, 'KELM Lightning data')
    end if
    lsize = size(sdat_ndep%avs(1)%rAttr, 2)
    initialized = .true.

  end subroutine kelm_bgc_streams_init

  !-----------------------------------------------------------------------
  subroutine kelm_bgc_streams_advance(elm, year, mon, day, sec, dayspyr, ncell, logunit)
    !
    ! Advance the streams to (year, mon, day, sec), the END of the step about
    ! to run, and push the per-cell values. The cells are the coupler's
    ! (gsMap order), which is kELM's cell order.
    !
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: year, mon, day, sec
    real(r8)      , intent(in) :: dayspyr
    integer       , intent(in) :: ncell
    integer       , intent(in) :: logunit
    !
    integer :: mcdate, status
    real(c_double), allocatable :: ndep(:), pdep(:), hdm(:), lnfm(:)
    character(len=*), parameter :: subname = '(kelm_bgc_streams_advance) '

    if (.not. initialized) call shr_sys_abort(subname//'ERROR: streams not initialized')
    if (ncell /= lsize) then
       write(logunit,*) subname,'ERROR: ',ncell,' cells, the streams have ',lsize
       call shr_sys_abort(subname//'ERROR: cell count mismatch')
    end if
    mcdate = year*10000 + mon*100 + day
    ! ELM: elm_driver order (ndep_interp, FireInterp: hdm then lnfm, pdep_interp)
    call shr_strdata_advance(sdat_ndep, mcdate, sec, mpicom_lnd, 'ndepdyn')
    call shr_strdata_advance(sdat_hdm , mcdate, sec, mpicom_lnd, 'hdmdyn')
    call shr_strdata_advance(sdat_lnfm, mcdate, sec, mpicom_lnd, 'lnfmdyn')
    call shr_strdata_advance(sdat_pdep, mcdate, sec, mpicom_lnd, 'pdepdyn')
    allocate(ndep(ncell), pdep(ncell), hdm(ncell), lnfm(ncell))
    ! ELM: ndep_interp / pdep_interp divide the yearly value by the year's
    ! seconds (get_days_per_year, an integer there).
    ndep = sdat_ndep%avs(1)%rAttr(1, 1:ncell) / (secspday * dayspyr)
    pdep = sdat_pdep%avs(1)%rAttr(1, 1:ncell) / (secspday * dayspyr)
    hdm  = sdat_hdm%avs(1)%rAttr(1, 1:ncell)
    lnfm = sdat_lnfm%avs(1)%rAttr(1, 1:ncell)
    if (masterproc .and. .not. logged_first .and. ncell > 0) then
       write(logunit,'(a,i8.8,1x,i5,4(1x,es24.16))') ' (kelm_bgc_streams_advance) first step ', mcdate, sec, &
            ndep(1), pdep(1), hdm(1), lnfm(1)
       call shr_sys_flush(logunit)
       logged_first = .true.
    end if
    call kELMSetBgcCellForcing(elm, ndep, pdep, hdm, lnfm, status)
    if (status /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMSetBgcCellForcing')
    deallocate(ndep, pdep, hdm, lnfm)

  end subroutine kelm_bgc_streams_advance

  !-----------------------------------------------------------------------
  subroutine bcast_i(v)
    integer, intent(inout) :: v
    integer :: ier
    call mpi_bcast(v, 1, MPI_INTEGER, 0, mpicom_lnd, ier)
  end subroutine bcast_i

  subroutine bcast_c(v)
    character(len=*), intent(inout) :: v
    integer :: ier
    call mpi_bcast(v, len(v), MPI_CHARACTER, 0, mpicom_lnd, ier)
  end subroutine bcast_c

end module kelmBgcStreamsMod

module jaxelmBgcStreamsMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! The four files that the carbon and nutrient cycles read through a run:
  ! deposition of nitrogen and phosphorus, population and lightning.
  ! They go through E3SM's stream library with ELM's settings, so that jaxELM
  ! gets the values ELM gets. Structured after kELM's kelmBgcStreamsMod.
  ! ELM: ndepStreamMod, pdepStreamMod, FireDataBaseType
  !-----------------------------------------------------------------------

  use shr_kind_mod   , only : r8 => shr_kind_r8, CL => shr_kind_CL, CS => shr_kind_CS
  use shr_sys_mod    , only : shr_sys_abort
  use shr_strdata_mod, only : shr_strdata_type, shr_strdata_create, shr_strdata_print, &
                              shr_strdata_advance
  use mct_mod        , only : mct_gsMap, mct_gGrid
  use jaxelmMod      , only : mpicom_lnd, masterproc, ncell, ni, nj

  implicit none
  save
  private

  public :: jaxelm_streams_init, jaxelm_streams_advance

  ! In the order of SUPPLY in jaxelm/coupled.py
  integer, parameter :: nstream = 4
  character(len=*), parameter :: labels(nstream) = &
       ['jaxelmndep', 'jaxelmpdep', 'jaxelmhdm ', 'jaxelmlnfm']
  character(len=*), parameter :: fields(nstream) = &
       ['NDEP_year', 'PDEP_year', 'hdm      ', 'lnfm     ']
  character(len=*), parameter :: in_time(nstream) = &    ! interpolation
       ['linear ', 'linear ', 'nearest', 'linear ']
  character(len=*), parameter :: outside(nstream) = &    ! of the years of the file
       ['extend', 'extend', 'extend', 'cycle ']
  ! Deposition is given by year. With carbon, ELM's years have 365 days.
  real(r8), parameter :: seconds(nstream) = &
       [86400._r8*365._r8, 86400._r8*365._r8, 1._r8, 1._r8]

  type(shr_strdata_type) :: streams(nstream)

contains

  !-----------------------------------------------------------------------
  subroutine jaxelm_streams_init(lndid, gsMap, dom, calendar)
    !
    ! gsMap, dom: the coupler's description of the land cells
    !
    integer         , intent(in) :: lndid
    character(len=*), intent(in) :: calendar
    type(mct_gsMap) , intent(in) :: gsMap
    type(mct_gGrid) , intent(in) :: dom

    character(len=CL) :: stream_fldfilename_ndep, stream_fldfilename_pdep
    character(len=CL) :: stream_fldfilename_popdens, stream_fldfilename_lightng
    character(len=CS) :: ndepmapalgo, pdepmapalgo, popdensmapalgo, lightngmapalgo
    integer :: stream_year_first_ndep, stream_year_last_ndep, model_year_align_ndep
    integer :: stream_year_first_pdep, stream_year_last_pdep, model_year_align_pdep
    integer :: stream_year_first_popdens, stream_year_last_popdens, model_year_align_popdens
    integer :: stream_year_first_lightng, stream_year_last_lightng, model_year_align_lightng
    namelist /jaxelm_streams/ &
         stream_fldfilename_ndep, stream_fldfilename_pdep, &
         stream_fldfilename_popdens, stream_fldfilename_lightng, &
         ndepmapalgo, pdepmapalgo, popdensmapalgo, lightngmapalgo, &
         stream_year_first_ndep, stream_year_last_ndep, model_year_align_ndep, &
         stream_year_first_pdep, stream_year_last_pdep, model_year_align_pdep, &
         stream_year_first_popdens, stream_year_last_popdens, model_year_align_popdens, &
         stream_year_first_lightng, stream_year_last_lightng, model_year_align_lightng

    character(len=CL) :: files(nstream)
    character(len=CS) :: maps(nstream)
    integer :: first(nstream), last(nstream), align(nstream), unit, ierr, k

    ! Every rank reads the small file itself.
    open(newunit=unit, file='lnd_in', status='old', action='read', iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('jaxELM: cannot open lnd_in')
    read(unit, nml=jaxelm_streams, iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('jaxELM: cannot read jaxelm_streams in lnd_in')
    close(unit)

    files(1) = stream_fldfilename_ndep
    files(2) = stream_fldfilename_pdep
    files(3) = stream_fldfilename_popdens
    files(4) = stream_fldfilename_lightng
    maps  = [ndepmapalgo, pdepmapalgo, popdensmapalgo, lightngmapalgo]
    first = [stream_year_first_ndep, stream_year_first_pdep, stream_year_first_popdens, &
         stream_year_first_lightng]
    last  = [stream_year_last_ndep, stream_year_last_pdep, stream_year_last_popdens, &
         stream_year_last_lightng]
    align = [model_year_align_ndep, model_year_align_pdep, model_year_align_popdens, &
         model_year_align_lightng]

    do k = 1, nstream
       call shr_strdata_create(streams(k), name=trim(labels(k)), &
            mpicom=mpicom_lnd, compid=lndid, gsmap=gsMap, ggrid=dom, nxg=ni, nyg=nj, &
            yearFirst=first(k), yearLast=last(k), yearAlign=align(k), offset=0, &
            domFilePath='', domFileName=trim(files(k)), domTvarName='time', &
            domXvarName='lon', domYvarName='lat', domAreaName='area', domMaskName='mask', &
            filePath='', filename=[files(k)], &
            fldListFile=trim(fields(k)), fldListModel=trim(fields(k)), fillalgo='none', &
            mapalgo=trim(maps(k)), tintalgo=trim(in_time(k)), calendar=calendar, &
            taxmode=trim(outside(k)))
       if (masterproc) call shr_strdata_print(streams(k), 'jaxELM '//trim(fields(k)))
    end do

  end subroutine jaxelm_streams_init

  !-----------------------------------------------------------------------
  subroutine jaxelm_streams_advance(ymd, tod, supply)
    !
    ! Values for the step that ends at this date and second.
    !
    integer , intent(in)  :: ymd, tod
    real(r8), intent(out) :: supply(nstream, ncell)
    integer :: k

    do k = 1, nstream
       call shr_strdata_advance(streams(k), ymd, tod, mpicom_lnd, trim(labels(k)))
       supply(k,:) = streams(k)%avs(1)%rAttr(1,1:ncell) / seconds(k)
    end do

  end subroutine jaxelm_streams_advance

end module jaxelmBgcStreamsMod

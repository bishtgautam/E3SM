module kelmLaiStreamMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Year-by-year monthly LAI and SAI (use_lai_streams), replacing the
  ! climatological MONTHLY_LAI and MONTHLY_SAI of the surface dataset.
  !
  ! ELM's lai_streams reads LAI only and maps it from a lat-lon stream grid.
  ! Here both LAI and SAI come from files on the land grid itself, one per
  ! year: LAI(time, gridcell) and SAI(time, gridcell) with 12 monthly means
  ! and the gridcell dimension of fsurdat. The file name holds "%y", which
  ! becomes the four-digit stream year. tools/make_lai_sai_stream.py writes
  ! them.
  !
  ! The device keeps its twelve month slots and SatellitePhenology keeps
  ! interpolating between two of them with ELM's mid-month weights. This module
  ! only decides WHICH YEAR each of the two slots in use holds: before
  ! mid-January the first slot is December of the previous year, after
  ! mid-December the second is January of the next. A slot is read when its
  ! year changes, so a run reads one month at each mid-month.
  !
  ! Years cycle over stream_year_first_lai..stream_year_last_lai, with
  ! model_year_align_lai the model year that uses stream_year_first_lai, as
  ! ELM's streams do (taxmode = 'cycle'). The December before the first year
  ! is therefore the December of the last year.
  !
  ! A file gives one value per cell, so it belongs to the cell's one PFT
  ! (PFT_TYPE on fsurdat). Patches of any other PFT get zero, as they do from
  ! a reduced-dimension fsurdat. Vegetation heights stay fsurdat's.
  !
  ! Nothing here is restarted: the first step of a continue run has no slot
  ! loaded and reads the two it needs.
  !-----------------------------------------------------------------------

  use shr_kind_mod       , only : r8 => shr_kind_r8
  use shr_sys_mod        , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod        , only : masterproc
  use kelmIO             , only : io_type, pio_subsystem
  use kelmSurfaceStateMod, only : kelm_phenology_weights
  use kelm_mod           , only : kELMType
  use kelmKokkosStateMod , only : kelm_push_lai_sai
  use pio

  implicit none
  save
  private

  ! Namelist (&kelm_inparm), read in kelmMod
  logical           , public :: use_lai_streams        = .false.
  character(len=256), public :: stream_fldfilename_lai = ' '
  integer           , public :: stream_year_first_lai  = 0
  integer           , public :: stream_year_last_lai   = 0
  integer           , public :: model_year_align_lai   = 0

  integer, parameter :: nmon = 12
  integer, parameter :: not_loaded = -huge(1)

  integer :: slot_year(nmon) = not_loaded        ! stream year each slot holds
  integer :: pushed(2) = 0                       ! slots now on the device
  real(r8), allocatable :: lai_slot(:,:)         ! (ncells, nmon)
  real(r8), allocatable :: sai_slot(:,:)         ! (ncells, nmon)
  type(io_desc_t) :: iodesc
  logical :: iodesc_built = .false.

  public :: kelm_lai_stream_check
  public :: kelm_lai_stream_year
  public :: kelm_lai_stream_advance
  public :: kelm_lai_stream_clean

contains

  !-----------------------------------------------------------------------
  subroutine kelm_lai_stream_check()
    !
    ! Stop on settings that cannot work, before anything is read.
    !
    character(len=*), parameter :: subname = '(kelm_lai_stream_check) '

    if (.not. use_lai_streams) return
    if (index(stream_fldfilename_lai, '%y') == 0) call shr_sys_abort(subname// &
         'ERROR: stream_fldfilename_lai must hold %y, for the year')
    if (stream_year_first_lai <= 0 .or. stream_year_last_lai < stream_year_first_lai) &
         call shr_sys_abort(subname//'ERROR: set stream_year_first_lai <= stream_year_last_lai')

  end subroutine kelm_lai_stream_check

  !-----------------------------------------------------------------------
  integer function kelm_lai_stream_year(model_year)
    !
    ! The stream year a model year uses.
    !
    integer, intent(in) :: model_year

    kelm_lai_stream_year = stream_year_first_lai + &
         modulo(model_year - model_year_align_lai, &
                stream_year_last_lai - stream_year_first_lai + 1)

  end function kelm_lai_stream_year

  !-----------------------------------------------------------------------
  subroutine kelm_lai_stream_advance(elm, logunit, year, month, day, gsize, cell_ids)
    !
    ! Have the device hold the two months the phenology of this date uses.
    ! Costs nothing on a step that needs no new month.
    !
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer, intent(in) :: year, month, day   ! the phenology date
    integer, intent(in) :: gsize              ! ni*nj
    integer, intent(in) :: cell_ids(:)        ! 1-based global grid IDs owned here

    integer  :: slot(2), want(2), k
    real(r8) :: w1, w2
    logical  :: fresh

    call kelm_phenology_weights(month, day, slot(1), slot(2), w1, w2)
    slot = slot + 1                            ! 1-based here

    want = year
    if (month == 1  .and. slot(1) == 12) want(1) = year - 1
    if (month == 12 .and. slot(2) == 1 ) want(2) = year + 1

    if (.not. allocated(lai_slot)) then
       allocate(lai_slot(size(cell_ids), nmon), sai_slot(size(cell_ids), nmon))
       lai_slot = 0.0_r8
       sai_slot = 0.0_r8
    end if

    fresh = .false.
    do k = 1, 2
       want(k) = kelm_lai_stream_year(want(k))
       if (slot_year(slot(k)) /= want(k)) then
          call read_month(logunit, want(k), slot(k), gsize, cell_ids)
          slot_year(slot(k)) = want(k)
          fresh = .true.
       end if
    end do

    if (fresh .or. any(slot /= pushed)) then
       ! Only the two slots in use go over; the others are zero there, so the
       ! device (and a restart file) does not depend on where the run began.
       call kelm_push_lai_sai(elm, lai_slot, sai_slot, slot)
       pushed = slot
    end if

  end subroutine kelm_lai_stream_advance

  !-----------------------------------------------------------------------
  subroutine read_month(logunit, syear, mon, gsize, cell_ids)
    !
    ! Read one month of LAI and SAI for the owned cells.
    !
    integer, intent(in) :: logunit, syear, mon, gsize
    integer, intent(in) :: cell_ids(:)

    type(file_desc_t)  :: ncid
    character(len=512) :: fname
    integer :: status, dimid, n, i
    character(len=*), parameter :: subname = '(kelm_lai_stream read_month) '

    i = index(stream_fldfilename_lai, '%y')
    write(fname,'(A,I4.4,A)') stream_fldfilename_lai(1:i-1), syear, &
                              trim(stream_fldfilename_lai(i+2:))

    if (masterproc) then
       write(logunit,'(1X,2A,I4.4,A,I2.2,2A)') subname, 'reading LAI and SAI of ', &
            syear, '-', mon, ' from ', trim(fname)
       call shr_sys_flush(logunit)
    end if

    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot open '//trim(fname))

    ! cell_ids index the full grid, as they do for fsurdat.
    status = pio_inq_dimid(ncid, 'gridcell', dimid)
    if (status == PIO_NOERR) status = pio_inq_dimlen(ncid, dimid, n)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no gridcell on '//trim(fname))
    if (n /= gsize) call shr_sys_abort(subname//'ERROR: gridcell does not match the domain on ' &
         //trim(fname))
    status = pio_inq_dimid(ncid, 'time', dimid)
    if (status == PIO_NOERR) status = pio_inq_dimlen(ncid, dimid, n)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no time on '//trim(fname))
    if (n /= nmon) call shr_sys_abort(subname//'ERROR: time is not 12 months on '//trim(fname))

    if (.not. iodesc_built) then
       call pio_initdecomp(pio_subsystem, PIO_DOUBLE, (/gsize/), &
                           int(cell_ids, PIO_OFFSET_KIND), iodesc)
       iodesc_built = .true.
    end if

    call read_field('LAI', lai_slot(:,mon))
    call read_field('SAI', sai_slot(:,mon))
    call pio_closefile(ncid)

  contains

    subroutine read_field(varname, out)
      character(len=*), intent(in)    :: varname
      real(r8)        , intent(inout) :: out(:)
      type(var_desc_t) :: vardesc
      integer :: st

      st = pio_inq_varid(ncid, varname, vardesc)
      if (st /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no '//varname//' on '//trim(fname))
      ! The files are float; netCDF and PnetCDF convert to the buffer's double.
      call pio_setframe(ncid, vardesc, int(mon, PIO_OFFSET_KIND))
      call pio_read_darray(ncid, vardesc, iodesc, out, st)
      if (st /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot read '//varname// &
           ' from '//trim(fname))
      ! A fill value or NaN would otherwise run on as a leaf area. Written so
      ! that a NaN fails it.
      if (.not. all(out >= 0.0_r8 .and. out < 100.0_r8)) call shr_sys_abort(subname// &
           'ERROR: '//varname//' outside [0, 100) on '//trim(fname))
    end subroutine read_field

  end subroutine read_month

  !-----------------------------------------------------------------------
  subroutine kelm_lai_stream_clean()

    if (allocated(lai_slot)) deallocate(lai_slot, sai_slot)
    if (iodesc_built) call pio_freedecomp(pio_subsystem, iodesc)
    iodesc_built = .false.
    slot_year = not_loaded
    pushed = 0

  end subroutine kelm_lai_stream_clean

end module kelmLaiStreamMod

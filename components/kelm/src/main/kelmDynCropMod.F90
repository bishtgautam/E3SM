module kelmDynCropMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Transient crop areas: the yearly PCT_CROP, PCT_CFT, FERTNITRO_CFT and
  ! FERTPHOSP_CFT of flanduse_timeseries, and the landunit weights they imply.
  !
  ! ELM: dyncropFileMod, with dynLandunitAreaMod's adjustment of the other
  ! landunits. Not interpolated: the areas jump at the first step of a year.
  ! This module owns the host's weights (lun_wtgcell, col_wtlunit, wt_cft) and
  ! hands the library the areas to move to; the library keeps the ones in
  ! force and moves water, heat, C, N and P between them (dyn_subgrid).
  !
  ! The natural landunit takes what the crop landunit leaves, starting from
  ! its current area, so its weight depends on the path at roundoff: a restart
  ! brings it back (kelm_dyncrop_restart).
  !-----------------------------------------------------------------------

  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_sys_mod       , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod       , only : masterproc
  use kelmSurfdataMod   , only : ncft, kelm_read_landuse_years, kelm_read_landuse_crop
  use kelmCropMod       , only : wt_cft, kelm_crop_weights_update
  use kelmSubgridMod    , only : num_landunits, num_columns, lun_gridcell, lun_itype, lun_wtgcell, &
                                 col_landunit, col_itype, col_wtlunit, istsoil, istcrop, &
                                 transient_crop
  use kelmKokkosStateMod, only : n_kokkos_col, col_of_kcol, n_crop_col, col_of_kcrop, &
                                 kelm_kokkos_select_soil_surface, kelm_kokkos_push_crop_phenology, kelm_kokkos_push_crop_hist_weights
  use kelm_mod          , only : kELMType, KELM_SUCCESS, kELMSetDynCropWeights, &
                                 kELMGetDynCropNaturalWeight, kELMGetDynCropHistWeights

  implicit none
  save
  private

  public :: kelm_dyncrop_init      ! the weights of the init date, right after the subgrid is built
  public :: kelm_dyncrop_push      ! hand the weights to the library
  public :: kelm_dyncrop_advance   ! before each step: new weights if the year changed
  public :: kelm_dyncrop_restart   ! after a restart read: the file's natural weight
  public :: kelm_dyncrop_hist      ! a history record's mean landunit and CFT shares
  public :: kelm_dyncrop_clean

  integer, parameter :: max_lunit = 9            ! ELM: landunit_varcon max_lunit
  ! ELM declares it real(r8) :: tol = 1.e-14, a single precision literal.
  real(r8), parameter :: tol = 1.e-14            ! ELM: dynLandunitAreaMod tol

  character(len=256)    :: fname = ' '
  integer               :: gsize = 0
  integer , allocatable :: cell_ids(:)      ! owned cells, 1-based global grid IDs
  integer , allocatable :: years(:)
  integer               :: nt_cur = 0       ! the file's time in force
  integer               :: init_date(4) = 0 ! year, month, day, tod at init

contains

  !-----------------------------------------------------------------------
  integer function start_year(year, month, day, tod, first)
    !
    ! The year at the START of the step that ends at year/month/day/tod. A
    ! run's first step (first) has no start before the run: its own year.
    ! ELM: dynTimeInfoMod :: get_year, YEAR_POSITION_START_OF_TIMESTEP
    !
    integer, intent(in) :: year, month, day, tod
    logical, intent(in) :: first

    start_year = year
    if (.not. first .and. month == 1 .and. day == 1 .and. tod == 0) start_year = year - 1
  end function start_year

  !-----------------------------------------------------------------------
  integer function time_index(year)
    ! ELM: dynTimeInfoMod :: set_info_from_year (time_index_lower)
    integer, intent(in) :: year
    integer :: n, nyears

    nyears = size(years)
    time_index = 0
    if (year < years(1)) then
       time_index = 1
    else if (year >= years(nyears)) then
       time_index = nyears
    else
       do n = 1, nyears - 1
          if (year == years(n)) time_index = n
       end do
       if (time_index == 0) call shr_sys_abort('(kelm_dyncrop) ERROR: a model year inside the '// &
            'range of '//trim(fname)//' is missing from its YEAR')
    end if
  end function time_index

  !-----------------------------------------------------------------------
  subroutine kelm_dyncrop_init(logunit, file, ngrid, cells, year, month, day, tod)
    !
    ! The run's first step takes the start date's year. Whether the run reads a
    ! restart is not known yet: kelm_dyncrop_restart then revises the weights.
    ! ELM: dyncrop_init, and dynSubgrid_init's first interpolation
    !
    integer         , intent(in) :: logunit, ngrid
    character(len=*), intent(in) :: file
    integer         , intent(in) :: cells(:)
    integer         , intent(in) :: year, month, day, tod

    fname = file
    gsize = ngrid
    allocate(cell_ids(size(cells)))
    cell_ids = cells
    call kelm_read_landuse_years(logunit, fname, gsize, years)
    transient_crop = .true.
    init_date = (/year, month, day, tod/)
    call set_weights(logunit, start_year(year, month, day, tod, .true.))
  end subroutine kelm_dyncrop_init

  !-----------------------------------------------------------------------
  subroutine set_weights(logunit, year)
    !
    ! Read a year's crop areas and set the host's landunit and column weights.
    ! ELM: dyncropFileMod :: dyncrop_interp, dynLandunitAreaMod :: update_landunit_weights
    !
    integer, intent(in) :: logunit, year
    real(r8), allocatable :: pct_crop(:), pct_cft(:,:), nfert(:,:), pfert(:,:)
    real(r8), allocatable :: w(:,:)      ! ELM: landunit_weights, (landunit type, cell)
    integer :: ncell, l, c, g, nt

    nt = time_index(year)
    ncell = size(cell_ids)
    allocate(pct_crop(ncell), pct_cft(ncell, ncft), nfert(ncell, ncft), pfert(ncell, ncft))
    call kelm_read_landuse_crop(logunit, fname, gsize, cell_ids, nt, pct_crop, pct_cft, nfert, pfert)
    call kelm_crop_weights_update(pct_cft, nfert, pfert)

    allocate(w(max_lunit, ncell))
    w = 0._r8
    do l = 1, num_landunits
       w(lun_itype(l), lun_gridcell(l)) = lun_wtgcell(l)
    end do
    do g = 1, ncell
       w(istcrop, g) = pct_crop(g) / 100._r8
       call update_landunit_weights(w(:,g), cell_ids(g), year)
    end do
    do l = 1, num_landunits
       if (lun_itype(l) == istsoil .or. lun_itype(l) == istcrop) &
            lun_wtgcell(l) = w(lun_itype(l), lun_gridcell(l))
    end do
    do c = 1, num_columns
       l = col_landunit(c)
       ! col_itype is ELM's istcrop*100 + CFT
       if (lun_itype(l) == istcrop) &
            col_wtlunit(c) = wt_cft(lun_gridcell(l), col_itype(c) - istcrop*100)
    end do
    nt_cur = nt
    if (masterproc) then
       write(logunit,*) '(kelm_dyncrop) model year ', year, ': crop areas of ', years(nt)
       if (ncell > 0) write(logunit,*) '(kelm_dyncrop) cell 1 natural, crop landunit weights ', &
            w(istsoil,1), w(istcrop,1)
       call shr_sys_flush(logunit)
    end if
    deallocate(pct_crop, pct_cft, nfert, pfert, w)
  end subroutine set_weights

  !-----------------------------------------------------------------------
  subroutine update_landunit_weights(w, cell, year)
    !
    ! Make a cell's landunit weights sum to 1: natural vegetation grows into a
    ! gap; an excess comes off natural vegetation. ELM would go on to crop,
    ! urban, wetland, lake and glacier; the crop step is kept, and kELM stops
    ! where another landunit would have to shrink.
    ! ELM: dynLandunitAreaMod :: update_landunit_weights_one_topounit
    !
    real(r8), intent(inout) :: w(max_lunit)
    integer , intent(in)    :: cell, year
    integer , parameter :: decrease_order(2) = (/istsoil, istcrop/)
    integer  :: i
    real(r8) :: excess, total

    total = sum(w)
    if (abs(total - 1._r8) <= tol) return
    if (total < 1._r8) then
       w(istsoil) = w(istsoil) + (1._r8 - total)
       return
    end if
    excess = total - 1._r8
    do i = 1, size(decrease_order)
       if (excess <= tol) exit
       w(decrease_order(i)) = w(decrease_order(i)) - excess
       if (w(decrease_order(i)) < 0._r8) w(decrease_order(i)) = 0._r8
       total  = sum(w)
       excess = total - 1._r8
    end do
    if (excess > tol) then
       write(*,*) '(kelm_dyncrop) grid cell ', cell, ' year ', year, ' landunit weights ', w
       call shr_sys_abort('(kelm_dyncrop) ERROR: the crop area of '//trim(fname)// &
            ' needs an urban, lake or glacier landunit to shrink, which kELM does not support')
    end if
  end subroutine update_landunit_weights

  !-----------------------------------------------------------------------
  subroutine kelm_dyncrop_push(elm, logunit)
    !
    ! The host's weights to the library, and everything the host derives from
    ! them. The first call, after the crop surface is seeded, also makes them
    ! the weights in force. A rank without crop columns has nothing to move.
    !
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: logunit
    real(r8), allocatable :: wn(:), wc(:)
    integer :: k, c, ierr

    if (n_crop_col <= 0) return
    allocate(wn(n_kokkos_col), wc(n_crop_col))
    do k = 1, n_kokkos_col
       c = col_of_kcol(k)
       wn(k) = lun_wtgcell(col_landunit(c)) * col_wtlunit(c)
    end do
    do k = 1, n_crop_col
       c = col_of_kcrop(k)
       wc(k) = lun_wtgcell(col_landunit(c)) * col_wtlunit(c)
    end do
    call kELMSetDynCropWeights(elm, wn, wc, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_dyncrop_push) ERROR: kELMSetDynCropWeights failed')
    call kelm_kokkos_push_crop_hist_weights(elm, logunit)
    call kelm_kokkos_select_soil_surface(elm, 1)
    call kelm_kokkos_push_crop_phenology(elm, logunit)
    call kelm_kokkos_select_soil_surface(elm, 0)
    deallocate(wn, wc)
  end subroutine kelm_dyncrop_push

  !-----------------------------------------------------------------------
  subroutine kelm_dyncrop_advance(elm, logunit, year, month, day, tod, first)
    ! The date is the step's end; first marks the run's nstep 0.
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: logunit, year, month, day, tod
    logical       , intent(in) :: first
    integer :: y

    y = start_year(year, month, day, tod, first)
    if (time_index(y) == nt_cur) return
    call set_weights(logunit, y)
    call kelm_dyncrop_push(elm, logunit)
  end subroutine kelm_dyncrop_advance

  !-----------------------------------------------------------------------
  subroutine kelm_dyncrop_restart(elm, logunit)
    ! The weights at the end of the step that wrote the restart: on 1 January,
    ! still the old year's. The natural landunit's is the file's.
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: logunit
    real(r8), allocatable :: wn(:)
    integer :: k, y, ierr

    y = start_year(init_date(1), init_date(2), init_date(3), init_date(4), .false.)
    if (time_index(y) /= nt_cur) call set_weights(logunit, y)
    if (n_crop_col > 0) then
       allocate(wn(n_kokkos_col))
       call kELMGetDynCropNaturalWeight(elm, wn, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_dyncrop_restart) ERROR: kELMGetDynCropNaturalWeight')
       do k = 1, n_kokkos_col
          lun_wtgcell(col_landunit(col_of_kcol(k))) = wn(k)
       end do
       deallocate(wn)
    end if
    call kelm_dyncrop_push(elm, logunit)
  end subroutine kelm_dyncrop_restart

  !-----------------------------------------------------------------------
  subroutine kelm_dyncrop_hist(elm, pct_landunit, pct_cft)
    !
    ! The open record's mean PCT_LANDUNIT of the soil and crop landunits and
    ! PCT_CFT; the other landunits' keep their constant values.
    ! ELM: subgridWeightsMod :: set_pct_landunit_diagnostics, set_pct_pft_diagnostics
    !
    type(kELMType), intent(in)    :: elm
    real(r8)      , intent(inout) :: pct_landunit(:,:)   ! (cell, landunit type)
    real(r8)      , intent(inout) :: pct_cft(:,:)        ! (cell, CFT)
    real(r8) :: wn(n_kokkos_col), wc(n_crop_col), wl(n_crop_col)
    integer  :: k, c, g, ierr

    if (n_crop_col <= 0) return
    call kELMGetDynCropHistWeights(elm, wn, wc, wl, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_dyncrop_hist) ERROR: kELMGetDynCropHistWeights failed')
    pct_landunit(:, istcrop) = 0._r8
    pct_cft = 0._r8
    do k = 1, n_kokkos_col
       g = lun_gridcell(col_landunit(col_of_kcol(k)))
       pct_landunit(g, istsoil) = 100._r8 * wn(k)
    end do
    do k = 1, n_crop_col
       c = col_of_kcrop(k)
       g = lun_gridcell(col_landunit(c))
       pct_landunit(g, istcrop) = pct_landunit(g, istcrop) + 100._r8 * wc(k)
       ! col_itype is ELM's istcrop*100 + CFT; the file's CFTs are the last ones
       pct_cft(g, col_itype(c) - istcrop*100 - lbound(wt_cft,2) + 1) = 100._r8 * wl(k)
    end do
  end subroutine kelm_dyncrop_hist

  !-----------------------------------------------------------------------
  subroutine kelm_dyncrop_clean()
    if (.not. transient_crop) return
    deallocate(cell_ids, years)
    nt_cur = 0
    transient_crop = .false.
  end subroutine kelm_dyncrop_clean

end module kelmDynCropMod

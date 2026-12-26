module kelmDynPftMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Transient land use: the yearly PCT_NAT_PFT of flanduse_timeseries.
  !
  ! ELM: dynpftFileMod, with dynTimeInfoMod's choice of the two years. The
  ! library interpolates between them every step (dyn_subgrid in kELM); this
  ! module reads them, hands them over when the year changes, and keeps the
  ! host's patch_wtcol where the host itself needs the weights: at init, and
  ! for the h1 tape's metadata.
  !
  ! Only natural PFT weights change, as in ELM without a transient crop
  ! landunit; PCT_NATVEG and the other landunits are fixed. SP mode only.
  !-----------------------------------------------------------------------

  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_sys_mod       , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod       , only : masterproc
  use kelmSurfdataMod   , only : natpft, kelm_read_landuse_years, kelm_read_landuse_pft
  use kelmSubgridMod    , only : num_patches, patch_column, patch_itype, patch_wtcol, &
                                 col_landunit, lun_itype, lun_gridcell, istsoil, transient_pft
  use kelmKokkosStateMod, only : n_kokkos_patch, patch_of_kpatch
  use kelm_mod          , only : kELMType, KELM_SUCCESS, kELMSetDynPftSlices, &
                                 kELMInterpDynPftWeights, kELMGetDynPftWeights

  implicit none
  save
  private

  public :: kelm_dynpft_init      ! read the first slices; patch_wtcol for the init date
  public :: kelm_dynpft_push      ! hand the slices to the library
  public :: kelm_dynpft_advance   ! before each step: new slices if the year changed
  public :: kelm_dynpft_weights   ! the library's natural patch weights, by host patch
  public :: kelm_dynpft_clean

  character(len=256)    :: fname = ' '
  integer               :: gsize = 0
  integer , allocatable :: cell_ids(:)      ! owned cells, 1-based global grid IDs
  integer , allocatable :: years(:)         ! ELM: dyn_time_info years
  integer               :: nt_lower = 0, nt_upper = 0
  real(r8), allocatable :: pct_lower(:,:), pct_upper(:,:)   ! (cell, pft), fractions

contains

  !-----------------------------------------------------------------------
  subroutine time_indices(year, lower, upper)
    !
    ! The file's times bracketing a model year.
    ! ELM: dynTimeInfoMod :: set_info_from_year
    !
    integer, intent(in)  :: year
    integer, intent(out) :: lower, upper
    integer :: n, nyears

    nyears = size(years)
    if (year < years(1)) then
       lower = 1; upper = 1
    else if (year >= years(nyears)) then
       lower = nyears; upper = nyears
    else
       lower = 0
       do n = 1, nyears - 1
          if (year == years(n)) then
             lower = n; upper = n + 1
             exit
          end if
       end do
       if (lower == 0) call shr_sys_abort('(kelm_dynpft) ERROR: a model year inside the '// &
            'range of '//trim(fname)//' is missing from its YEAR')
    end if
  end subroutine time_indices

  !-----------------------------------------------------------------------
  subroutine read_slices(logunit, year)
    integer, intent(in) :: logunit, year
    integer :: lower, upper

    call time_indices(year, lower, upper)
    if (lower == nt_lower .and. upper == nt_upper) return
    if (lower == nt_upper .and. nt_upper > 0) then
       pct_lower = pct_upper            ! the year just moved on by one
    else
       call read_slice(lower, pct_lower)
    end if
    if (upper == lower) then
       pct_upper = pct_lower
    else
       call read_slice(upper, pct_upper)
    end if
    nt_lower = lower; nt_upper = upper
    if (masterproc) then
       write(logunit,*) '(kelm_dynpft) model year ', year, ': PCT_NAT_PFT between ', &
            years(lower), ' and ', years(upper)
       call shr_sys_flush(logunit)
    end if
  end subroutine read_slices

  !-----------------------------------------------------------------------
  subroutine read_slice(nt, pct)
    ! ELM: dynVarTimeInterpMod :: read_variable, with conversion and sum check
    integer , intent(in)  :: nt
    real(r8), intent(out) :: pct(:,:)
    integer :: g

    call kelm_read_landuse_pft(fname, gsize, cell_ids, nt, pct)
    pct = pct / 100._r8
    do g = 1, size(pct, 1)
       ! ELM: surfrdUtilsMod :: check_sums_equal_1, its tolerance
       if (abs(sum(pct(g,:)) - 1._r8) > 1.e-14_r8) then
          write(*,*) '(kelm_dynpft) grid cell ', cell_ids(g), ' year ', years(nt), &
               ' sum of PCT_NAT_PFT/100 - 1 = ', sum(pct(g,:)) - 1._r8
          call shr_sys_abort('(kelm_dynpft) ERROR: PCT_NAT_PFT does not sum to 100 in '//trim(fname))
       end if
    end do
  end subroutine read_slice

  !-----------------------------------------------------------------------
  subroutine kelm_dynpft_init(logunit, file, ngrid, cells, year, month, day, tod)
    !
    ! Read the slices for the clock at init (the start date, or a restart's
    ! date) and give patch_wtcol that date's weights, right after the subgrid
    ! is built and before anything copies them.
    ! ELM: dynpft_init, and dynSubgrid_init's first interpolation
    !
    integer         , intent(in) :: logunit, ngrid
    character(len=*), intent(in) :: file
    integer         , intent(in) :: cells(:)
    integer         , intent(in) :: year, month, day, tod
    integer  :: p, l, g, ierr
    real(r8) :: lo(1), up(1), w(1)
    real(r8) :: dmax

    fname = file
    gsize = ngrid
    allocate(cell_ids(size(cells)))
    cell_ids = cells
    call kelm_read_landuse_years(logunit, fname, gsize, years)
    allocate(pct_lower(size(cells), natpft), pct_upper(size(cells), natpft))
    call read_slices(logunit, year)

    dmax = 0._r8
    do p = 1, num_patches
       l = col_landunit(patch_column(p))
       if (lun_itype(l) /= istsoil) cycle
       g = lun_gridcell(l)
       lo(1) = pct_lower(g, patch_itype(p)+1)
       up(1) = pct_upper(g, patch_itype(p)+1)
       call kELMInterpDynPftWeights(lo, up, month, day, tod, w, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_dynpft_init) ERROR: kELMInterpDynPftWeights')
       dmax = max(dmax, abs(w(1) - patch_wtcol(p)))
       patch_wtcol(p) = w(1)
    end do
    transient_pft = .true.
    write(logunit,*) '(kelm_dynpft_init) patch weights set for ', year, month, day, tod, &
         '; largest change from fsurdat on this rank ', dmax
    call shr_sys_flush(logunit)
  end subroutine kelm_dynpft_init

  !-----------------------------------------------------------------------
  subroutine kelm_dynpft_push(elm)
    type(kELMType), intent(in) :: elm
    real(r8), allocatable :: lo(:), up(:)
    integer :: kp, p, g, ierr

    allocate(lo(n_kokkos_patch), up(n_kokkos_patch))
    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp)
       g = lun_gridcell(col_landunit(patch_column(p)))
       lo(kp) = pct_lower(g, patch_itype(p)+1)
       up(kp) = pct_upper(g, patch_itype(p)+1)
    end do
    call kELMSetDynPftSlices(elm, lo, up, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_dynpft_push) ERROR: kELMSetDynPftSlices failed')
  end subroutine kelm_dynpft_push

  !-----------------------------------------------------------------------
  subroutine kelm_dynpft_advance(elm, logunit, year)
    !
    ! year is the clock's during the step, i.e. at the step's end (ELM's
    ! get_curr_date), so the step ending at 00Z on January 1 reads new slices.
    !
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: logunit, year
    integer :: lower, upper

    call time_indices(year, lower, upper)
    if (lower == nt_lower .and. upper == nt_upper) return
    call read_slices(logunit, year)
    call kelm_dynpft_push(elm)
  end subroutine kelm_dynpft_advance

  !-----------------------------------------------------------------------
  subroutine kelm_dynpft_weights(elm, mean, wt)
    !
    ! wt(p) of every natural patch p: the weight now, or its mean over the
    ! history interval. Other patches' entries are left alone.
    !
    type(kELMType), intent(in)    :: elm
    logical       , intent(in)    :: mean
    real(r8)      , intent(inout) :: wt(:)
    real(r8), allocatable :: w(:)
    integer :: kp, ierr

    allocate(w(n_kokkos_patch))
    call kELMGetDynPftWeights(elm, mean, w, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_dynpft_weights) ERROR: kELMGetDynPftWeights failed')
    do kp = 1, n_kokkos_patch
       wt(patch_of_kpatch(kp)) = w(kp)
    end do
  end subroutine kelm_dynpft_weights

  !-----------------------------------------------------------------------
  subroutine kelm_dynpft_clean()
    if (.not. transient_pft) return
    deallocate(cell_ids, years, pct_lower, pct_upper)
    nt_lower = 0; nt_upper = 0
    transient_pft = .false.
  end subroutine kelm_dynpft_clean

end module kelmDynPftMod

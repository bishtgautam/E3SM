module kelmHistMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Minimal h0-equivalent history output for kELM: monthly by default, or
  ! every N hours (kelm_hist_nhtfrq < 0), kelm_hist_mfilt records per file.
  !
  ! Thinner than a port of histFileMod.F90: per-step accumulation lives in
  ! C++ (History.cpp, driven through kelm_mod's kELMHistory* bindings).
  ! This module's job is exactly histFileMod's hist_htapes_wrapup minus its
  ! per-step half: parse the namelist additions, drive one accumulate call
  ! per step, and at each interval's end pull the normalized means and
  ! write them through a real PIO decomposed write.
  !
  ! See plans/active/2026_08_23_kelm_history_output_plan.md for the design.
  !
  ! THE SUBGRID TAPE, h1 (kelm_hist_fincl2; ELM's tape 2 with hist_dov2xy =
  ! .false.): the fields it names per patch or per column, with ELM's
  ! dimensions, order and land1d_/cols1d_/pfts1d_ metadata, so a tool pairs
  ! the two models' files entry by entry. It shares h0's interval and
  ! records per file. A field sits on the level ELM keeps it on, but for the
  ! ones ELM holds per landunit, topounit or cell: those are on the column
  ! (TBUILD, RAIN, ...), except FSH, which is per patch (ELM's per-patch
  ! sensible heat is FSH_NODYNLNDUSE).
  !-----------------------------------------------------------------------

  use shr_kind_mod , only : r8 => shr_kind_r8, r4 => shr_kind_r4
  use shr_sys_mod  , only : shr_sys_abort, shr_sys_flush
  use shr_const_mod, only : SHR_CONST_REARTH
  use shr_cal_mod  , only : shr_cal_ymd2julian, shr_cal_numDaysInYear, shr_cal_noleap
  use kelmSpmdMod , only : masterproc, iam, npes
  use kelmIO      , only : pio_subsystem, io_type, io_format
  use kelmSubgridMod, only : num_landunits, lun_itype, lun_wtgcell, lun_gridcell, &
                             istsoil, istdlak, istice, isturb_tbd, isturb_md, istcrop, &
                             num_patches, patch_column, patch_itype, patch_wtcol, &
                             col_landunit
  use kelmSubgridMod, only : num_columns, col_itype, col_wtlunit, &
                             icol_roof, kelm_subgrid_global_pos
  use kelmKokkosStateMod, only : kcol_of_col, kpatch_of_patch, kurb_of_lun, &
                             kcrop_of_col, kcropp_of_patch, n_crop_col
  use kelmLakeMod   , only : n_lake, col_of_klake
  use kelmGlacierMod, only : n_glc, col_of_kglc
  use kelmSurfdataMod, only : natpft, ncft
  use kelmSubgridMod, only : transient_pft, transient_crop
  use kelmDynPftMod , only : kelm_dynpft_weights
  use kelmDynCropMod, only : kelm_dyncrop_hist
  use kelm_mod    , only : kELMType, KELM_SUCCESS, &
                             kELMHistoryActivateDefaults, kELMHistoryActivate, &
                             kELMHistoryActiveCount, kELMHistoryActiveName, &
                             kELMHistoryActiveUnits, kELMHistoryActiveLongName, &
                             kELMHistoryActiveIsAvg, kELMHistoryAccumulate, &
                             kELMHistoryNormalize, kELMHistoryGetField, &
                             kELMHistoryReset, kELMHistoryActiveNlev, &
                             kELMHistoryActiveLevDim, &
                             kELMHistorySubgridSetLayout, kELMHistorySubgridActivate, &
                             kELMHistorySubgridCount, kELMHistorySubgridInfo, &
                             kELMHistorySubgridGet
  use pio

  implicit none
  save
  private

  public :: kelm_hist_init
  public :: kelm_hist_step
  public :: kelm_hist_write_if_due
  public :: kelm_hist_final
  public :: kelm_hist_get_restart_state
  public :: kelm_hist_set_restart_state
  public :: kelm_hist_set_base_date
  public :: kelm_hist_check_natveg_weight

  !--------------------------------------------------------------------------
  ! Module state. One instance only -- kELM runs one land model per
  ! process, same assumption kelmMod itself makes for kelm_state.
  !--------------------------------------------------------------------------
  logical            :: hist_init_done = .false.
  character(len=256) :: hist_caseid    = ' '
  integer            :: n_local        = 0   ! local (this-rank) natural-column count
  integer            :: num_global     = 0   ! lndgrid dimension size
  integer            :: nfields        = 0

  character(len=32) , allocatable :: field_name(:)
  character(len=128), allocatable :: field_units(:)
  character(len=256), allocatable :: field_long_name(:)
  logical            , allocatable :: field_is_avg(:)
  real(r8)           , allocatable :: hist_buf(:,:)   ! (n_local, nfields), pulled at month-end
  integer            , allocatable :: field_nlev(:)   ! 0, or the field's level extent
  integer            , allocatable :: field_levdim(:) ! 0, or its index into levdim_*

  ! A multi-level field's month-end values, (n_local, nlev). Single-level
  ! fields stay in hist_buf. Each level dimension the file carries (levgrnd,
  ! levlak, and the subgrid ltype/natpft) has one size and one decomposition.
  type :: hist_lev_buf_t
     real(r8), allocatable :: v(:,:)
  end type hist_lev_buf_t
  type(hist_lev_buf_t), allocatable :: hist_buf2(:)    ! (nfields)
  integer, parameter :: MAX_LEVDIM = 8
  integer            :: nlevdim = 0
  character(len=16)  :: levdim_name(MAX_LEVDIM) = ' '
  integer            :: levdim_n(MAX_LEVDIM) = 0
  type(io_desc_t)    :: levdim_iodesc(MAX_LEVDIM)

  ! ELM's time-constant subgrid fractions, written into every file:
  ! PCT_LANDUNIT on ltype (ELM's max_lunit landunit types) and PCT_NAT_PFT
  ! on natpft, both (n_local, n) in percent.
  integer, parameter :: MAX_LUNIT = 9
  integer :: ilev_ltype = 0, ilev_natpft = 0, ilev_cft = 0
  real(r8), allocatable :: pct_landunit(:,:), pct_nat_pft(:,:), pct_cft(:,:)
  ! With transient land use PCT_NAT_PFT is a record's mean, written with it.
  type(var_desc_t) :: hv_pctp
  ! With transient crop, PCT_LANDUNIT and PCT_CFT too.
  type(var_desc_t) :: hv_pctl, hv_pctc

  ! The run's start date (the driver clock's startTime) as days since
  ! 0001-01-01, ELM's base day for mdcur/mscur.
  real(r8) :: hist_base_days = 0.0_r8

  real(r8), allocatable :: hist_lon(:), hist_lat(:), hist_area(:)  ! (n_local), time-constant
  integer , allocatable :: hist_dof(:)                             ! (n_local), 1-based lndgrid position

  type(io_desc_t) :: hist_iodesc

  integer :: hist_start_year  = 0
  integer :: hist_start_month = 0
  integer :: hist_start_day   = 0
  integer :: hist_nacs        = 0   ! this module's own step counter, mirrors C++ hist.nacs
  ! The open interval's start time of day [s]. Not in the restart file: a
  ! restart resumes it as 0, which is exact for monthly and daily output.
  integer :: hist_start_tod   = 0
  ! Start of the open interval in days since the epoch when it does not begin
  ! at hist_start_* (ELM's nstep-0 record on a sub-monthly tape is bounded
  ! [start - dtime, start], negative at a 0001-01-01 start), used when
  ! hist_start_override is set.
  real(r8) :: hist_start_days_override = 0.0_r8
  logical  :: hist_start_override      = .false.

  ! Output frequency and file size, ELM's hist_nhtfrq/hist_mfilt for tape 1:
  ! 0 = monthly; < 0 = every -hist_nhtfrq hours (a divisor of 24).
  integer :: hist_nhtfrq = 0
  integer :: hist_mfilt  = 1

  ! The file being filled, open from its first record until it holds
  ! hist_mfilt records (or the run ends).
  logical            :: hist_file_open = .false.
  integer            :: hist_nrec      = 0
  character(len=256) :: hist_fname     = ' '
  type(file_desc_t)  :: hist_file
  ! A file's per-record time variables.
  type :: time_vars_t
     type(var_desc_t) :: time, time_bounds, mcdate, mcsec, mdcur, mscur
  end type time_vars_t
  type(time_vars_t)  :: hv_time
  type(var_desc_t), allocatable :: hv_field(:)

  real(r4), parameter :: HIST_FILL = 1.0e36_r4

  ! The subgrid tape h1. nfields1 = 0: no such tape.
  integer :: nfields1 = 0
  type :: sub_field_t
     character(len=32)  :: name = ' '
     character(len=128) :: units = ' '
     character(len=256) :: long_name = ' '
     integer :: is_patch = 0, nlev = 0, avgflag = 0
     integer :: ilev = 0, idec = 0      ! into sub_levdim_*, sub_iodesc
     type(var_desc_t) :: vid
  end type sub_field_t
  type(sub_field_t), allocatable :: field1(:)
  character(len=16) :: sub_levdim_name(MAX_LEVDIM) = ' '
  integer           :: sub_levdim_n(MAX_LEVDIM) = 0
  integer           :: nsub_levdim = 0
  ! Global positions and counts of this rank's landunits, columns, patches.
  integer, parameter :: LEV_LUN = 1, LEV_COL = 2, LEV_PCH = 3
  character(len=8), parameter :: sub_dimname(3) = (/ 'landunit', 'column  ', 'pft     ' /)
  type :: sub_dim_t
     integer :: n = 0, nglob = 0
     integer, allocatable :: pos(:)
     type(io_desc_t) :: io_int, io_dbl
  end type sub_dim_t
  type(sub_dim_t) :: sub_dim(3)
  logical, allocatable :: lun_active(:), col_active(:), pch_active(:)
  type(io_desc_t) :: sub_iodesc(2*(MAX_LEVDIM+1))   ! (level, single or levdim)
  logical         :: sub_iodesc_built(2*(MAX_LEVDIM+1)) = .false.
  integer, allocatable :: hist_ixy(:), hist_jxy(:)   ! (n_local), ELM's 2-d cell indices
  character(len=256) :: hist_fname1 = ' '
  type(file_desc_t)  :: hist_file1
  type(time_vars_t)  :: hv_time1

contains

  !-----------------------------------------------------------------------
  ! Restart (Stage 6): the Fortran half of the history state -- the open
  ! interval's start date and this module's own sample count. The device
  ! accumulators and the C++ nacs cross through the restart field registry.
  !-----------------------------------------------------------------------
  subroutine kelm_hist_get_restart_state(nacs, start_year, start_month, start_day)
    integer, intent(out) :: nacs, start_year, start_month, start_day
    nacs = hist_nacs
    start_year = hist_start_year; start_month = hist_start_month
    start_day = hist_start_day
  end subroutine kelm_hist_get_restart_state

  subroutine kelm_hist_set_restart_state(nacs, start_year, start_month, start_day)
    integer, intent(in) :: nacs, start_year, start_month, start_day
    hist_nacs = nacs
    hist_start_year = start_year; hist_start_month = start_month
    hist_start_day = start_day
  end subroutine kelm_hist_set_restart_state

  !-----------------------------------------------------------------------
  ! The run's start date, ELM's base day for mdcur/mscur. The driver clock's
  ! startTime is the case's RUN_STARTDATE on a continue run too, so a
  ! restarted run writes the same mdcur as a straight one.
  !-----------------------------------------------------------------------
  subroutine kelm_hist_set_base_date(year, month, day, tod)
    integer, intent(in) :: year, month, day, tod
    hist_base_days = kelm_hist_days_since_epoch(year, month, day, tod)
  end subroutine kelm_hist_set_base_date

  !-----------------------------------------------------------------------
  ! Index of level dimension `name` with `n` levels, added on first use.
  !-----------------------------------------------------------------------
  function kelm_hist_levdim(name, n) result(k)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    integer :: k
    do k = 1, nlevdim
       if (trim(levdim_name(k)) == trim(name)) then
          if (levdim_n(k) /= n) call shr_sys_abort('(kelm_hist_levdim) ERROR: level '// &
               'dimension '//trim(name)//' used with two different sizes')
          return
       end if
    end do
    if (nlevdim == MAX_LEVDIM) call shr_sys_abort('(kelm_hist_levdim) ERROR: too many '// &
         'level dimensions')
    nlevdim = nlevdim + 1
    k = nlevdim
    levdim_name(k) = name
    levdim_n(k) = n
  end function kelm_hist_levdim

  !-----------------------------------------------------------------------
  subroutine kelm_hist_init(kelm_state, logunit, caseid, kelm_hist_fincl, &
                             hist_year, month, day, n_local_cells, num_cells_global_in, &
                             natural_id_cells_owned, lonc_g, latc_g, areac_g, &
                             nhtfrq, mfilt, empty_htapes, fincl2, nlon_g)
    !
    ! Activate the C++-side default fields plus any namelist additions,
    ! build the local staging buffers and the PIO decomposed-write map, and
    ! record the interval start.
    !
    implicit none
    type(kELMType)    , intent(in) :: kelm_state
    integer             , intent(in) :: logunit
    character(len=*)    , intent(in) :: caseid
    character(len=*)    , intent(in) :: kelm_hist_fincl
    integer             , intent(in) :: hist_year, month, day
    integer             , intent(in) :: n_local_cells
    integer             , intent(in) :: num_cells_global_in
    integer             , intent(in) :: natural_id_cells_owned(:)  ! (n_local_cells,), full-grid indices
    real(r8)            , intent(in) :: lonc_g(:), latc_g(:), areac_g(:)  ! (ni*nj,)
    integer             , intent(in) :: nhtfrq        ! 0 monthly, < 0 every -nhtfrq hours
    integer             , intent(in) :: mfilt         ! records per file
    logical             , intent(in) :: empty_htapes  ! only kelm_hist_fincl's fields
    character(len=*)    , intent(in) :: fincl2        ! the h1 tape's fields, blank for none
    integer             , intent(in) :: nlon_g        ! the domain's ni

    integer :: ierr, i, is_avg, l, c, p, g
    real(r8) :: re_km
    character(len=16) :: levname
    character(len=*), parameter :: subname = '(kelm_hist_init) '

    if (hist_init_done) call shr_sys_abort(subname//'ERROR: kelm_hist_init called twice')

    hist_caseid = caseid
    n_local     = n_local_cells
    num_global  = num_cells_global_in

    if (nhtfrq > 0) call shr_sys_abort(subname//'ERROR: kelm_hist_nhtfrq > 0 (a number '// &
         'of time steps) is not supported; use 0 (monthly) or -N (every N hours)')
    if (nhtfrq < 0) then
       if (mod(24, -nhtfrq) /= 0) call shr_sys_abort(subname//'ERROR: kelm_hist_nhtfrq = -N '// &
            'needs N to divide 24, so every interval ends at the same times each day')
    end if
    if (mfilt < 1) call shr_sys_abort(subname//'ERROR: kelm_hist_mfilt must be >= 1')
    hist_nhtfrq = nhtfrq
    hist_mfilt  = mfilt

    if (.not. empty_htapes) then
       call kELMHistoryActivateDefaults(kelm_state, ierr)
       if (ierr /= KELM_SUCCESS) &
            call shr_sys_abort(subname//'ERROR: kELMHistoryActivateDefaults failed')
    end if

    call kelm_hist_fincl_parse(kelm_state, kelm_hist_fincl, 1, logunit)

    nfields = kELMHistoryActiveCount(kelm_state, ierr)
    if (ierr /= KELM_SUCCESS) &
         call shr_sys_abort(subname//'ERROR: kELMHistoryActiveCount failed')

    if (nfields == 0) then
       if (masterproc) write(logunit,*) subname,'no history fields active; history output disabled'
       if (len_trim(fincl2) > 0) call shr_sys_abort(subname//'ERROR: kelm_hist_fincl2 needs '// &
            'at least one h0 field')
       return
    end if

    allocate(field_name(nfields), field_units(nfields), field_long_name(nfields), &
             field_is_avg(nfields), field_nlev(nfields), field_levdim(nfields), &
             hist_buf2(nfields))
    do i = 1, nfields
       field_name(i) = ' '; field_units(i) = ' '; field_long_name(i) = ' '
       call kELMHistoryActiveName(kelm_state, i-1, field_name(i), ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryActiveName failed')
       call kELMHistoryActiveUnits(kelm_state, i-1, field_units(i), ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryActiveUnits failed')
       call kELMHistoryActiveLongName(kelm_state, i-1, field_long_name(i), ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryActiveLongName failed')
       is_avg = kELMHistoryActiveIsAvg(kelm_state, i-1, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryActiveIsAvg failed')
       field_is_avg(i) = (is_avg /= 0)
       field_nlev(i) = kELMHistoryActiveNlev(kelm_state, i-1, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryActiveNlev failed')
       field_levdim(i) = 0
       if (field_nlev(i) > 0) then
          levname = ' '
          call kELMHistoryActiveLevDim(kelm_state, i-1, levname, ierr)
          if (ierr /= KELM_SUCCESS .or. len_trim(levname) == 0) &
               call shr_sys_abort(subname//'ERROR: kELMHistoryActiveLevDim failed for '// &
               trim(field_name(i)))
          field_levdim(i) = kelm_hist_levdim(levname, field_nlev(i))
          allocate(hist_buf2(i)%v(n_local, field_nlev(i)))
          hist_buf2(i)%v = 0.0_r8
       end if
    end do

    ! PCT_LANDUNIT / PCT_NAT_PFT, from the subgrid kELM built (ELM writes
    ! them every month; they are constant without dynamic land use). Local
    ! cell g of the subgrid is history cell g.
    ilev_ltype  = kelm_hist_levdim('ltype', MAX_LUNIT)
    ilev_natpft = kelm_hist_levdim('natpft', natpft)
    allocate(pct_landunit(n_local, MAX_LUNIT), pct_nat_pft(n_local, natpft))
    ! ELM: subgridWeightsMod adds PCT_CFT only where the surface file has CFTs.
    if (ncft > 0) then
       ilev_cft = kelm_hist_levdim('cft', ncft)
       allocate(pct_cft(n_local, ncft))
       pct_cft = 0.0_r8
    end if
    pct_landunit = 0.0_r8
    pct_nat_pft  = 0.0_r8
    do l = 1, num_landunits
       g = lun_gridcell(l)
       if (g < 1 .or. g > n_local) cycle
       if (lun_itype(l) >= 1 .and. lun_itype(l) <= MAX_LUNIT) &
            pct_landunit(g, lun_itype(l)) = pct_landunit(g, lun_itype(l)) + 100.0_r8*lun_wtgcell(l)
    end do
    do p = 1, num_patches
       c = patch_column(p)
       l = col_landunit(c)
       g = lun_gridcell(l)
       if (g < 1 .or. g > n_local) cycle
       if (ilev_cft > 0 .and. lun_itype(l) == istcrop) then
          if (patch_itype(p) >= natpft .and. patch_itype(p) < natpft + ncft) &
               pct_cft(g, patch_itype(p)-natpft+1) = pct_cft(g, patch_itype(p)-natpft+1) + &
               100.0_r8*col_wtlunit(c)*patch_wtcol(p)
       end if
       if (lun_itype(l) /= istsoil) cycle
       if (patch_itype(p) >= 0 .and. patch_itype(p) < natpft) &
            pct_nat_pft(g, patch_itype(p)+1) = pct_nat_pft(g, patch_itype(p)+1) + &
            100.0_r8*patch_wtcol(p)
    end do

    allocate(hist_buf(n_local, nfields))
    hist_buf = 0.0_r8

    ! Natural-vegetation-landunit-weight-on-gridcell == 1 guard: PATCH_TO_COL
    ! fields are natural-column values, which coincide with ELM's gridcell h0
    ! values only when the natural-veg landunit covers the whole cell (true
    ! on 1x1_brazil/1x1_glc, not in general -- see the plan's "This is
    ! natural-landunit output, not gridcell output" section).
    call kelm_hist_check_natveg_weight(logunit)

    ! Time-constant per-cell fields, looked up once via the full-grid arrays.
    ! area converts the coupler's radians^2 to h0's conventional km^2, the
    ! same re*re conversion CIME's domain/history tooling uses.
    re_km = SHR_CONST_REARTH * 1.0e-3_r8
    allocate(hist_lon(n_local), hist_lat(n_local), hist_area(n_local))
    do i = 1, n_local
       hist_lon(i)  = lonc_g(natural_id_cells_owned(i))
       hist_lat(i)  = latc_g(natural_id_cells_owned(i))
       hist_area(i) = areac_g(natural_id_cells_owned(i)) * re_km * re_km
    end do

    ! Decomposed-write map: rank iam's i-th owned cell sits at the
    ! iam+1+(i-1)*npes ascending position among the num_global active land
    ! cells -- the compact lndgrid ordinal, NOT natural_id_cells_owned(i)
    ! (which indexes the sparse, ocean-inclusive full grid). See the plan's
    ! "PIO schema" section for why the two are easy to conflate.
    allocate(hist_dof(n_local))
    do i = 1, n_local
       hist_dof(i) = iam + 1 + (i-1)*npes
    end do
    call PIO_initdecomp(pio_subsystem, PIO_real, (/num_global/), hist_dof, hist_iodesc)

    ! Each (lndgrid, level) decomposition: local element (i, l), stored at
    ! (l-1)*n_local + i, is global (hist_dof(i), l).
    do g = 1, nlevdim
       block
         integer, allocatable :: dof2(:)
         integer :: nl
         nl = levdim_n(g)
         allocate(dof2(n_local*nl))
         do l = 1, nl
            do i = 1, n_local
               dof2((l-1)*n_local + i) = (l-1)*num_global + hist_dof(i)
            end do
         end do
         call PIO_initdecomp(pio_subsystem, PIO_real, (/num_global, nl/), dof2, levdim_iodesc(g))
         deallocate(dof2)
       end block
    end do

    if (len_trim(fincl2) > 0) then
       allocate(hist_ixy(n_local), hist_jxy(n_local))
       do i = 1, n_local
          hist_ixy(i) = mod(natural_id_cells_owned(i) - 1, nlon_g) + 1
          hist_jxy(i) = (natural_id_cells_owned(i) - 1) / nlon_g + 1
       end do
       call kelm_hist_sub_init(kelm_state, fincl2, logunit)
    end if

    hist_start_year  = hist_year
    hist_start_month = month
    hist_start_day   = day
    hist_start_tod   = 0
    hist_nacs        = 0

    hist_init_done = .true.

    if (masterproc) then
       write(logunit,*) subname,'kelm_hist_nhtfrq = ',hist_nhtfrq,', kelm_hist_mfilt = ', &
            hist_mfilt,', kelm_hist_empty_htapes = ',empty_htapes
       write(logunit,*) subname,nfields,' history fields active:'
       do i = 1, nfields
          write(logunit,*) subname,'   ',trim(field_name(i)),' [',trim(field_units(i)),'] ', &
               trim(field_long_name(i))
       end do
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_hist_init

  !-----------------------------------------------------------------------
  subroutine kelm_hist_fincl_parse(kelm_state, spec, tape, logunit)
    !
    ! kelm_hist_fincl names fields to activate BEYOND the C++-side
    ! defaults -- additions/overrides, not a full restatement;
    ! kelm_hist_fincl2 (tape 2) names every field of the subgrid tape. Same
    ! comma-separated-string shape as kelm_kernels_parse
    ! (kelmKernelMod.F90), reused deliberately.
    !
    implicit none
    type(kELMType) , intent(in) :: kelm_state
    character(len=*), intent(in) :: spec
    integer          , intent(in) :: tape      ! 1: h0, 2: the subgrid tape h1
    integer          , intent(in) :: logunit

    integer :: ib, ie, n, ierr
    character(len=32) :: token
    character(len=*), parameter :: subname = '(kelm_hist_fincl_parse) '

    n = len_trim(spec)
    if (n == 0) return

    ib = 1
    do while (ib <= n)
       ie = index(spec(ib:n), ',')
       if (ie == 0) then
          ie = n
       else
          ie = ib + ie - 2
       end if

       token = adjustl(spec(ib:ie))
       if (len_trim(token) > 0) then
          if (tape == 1) then
             call kELMHistoryActivate(kelm_state, trim(token), ierr)
          else
             call kELMHistorySubgridActivate(kelm_state, trim(token), ierr)
          end if
          if (ierr /= KELM_SUCCESS) then
             write(logunit,*) subname,'ERROR: could not activate "',trim(token), &
                  '" from the fincl list of tape ',tape,' -- unknown field name or already active'
             call shr_sys_flush(logunit)
             call shr_sys_abort(subname//'ERROR: kelm_hist_fincl or kelm_hist_fincl2 names an unknown '// &
                  'or duplicate field: "'//trim(token)//'"')
          end if
       end if

       ib = ie + 2
    end do

  end subroutine kelm_hist_fincl_parse

  !-----------------------------------------------------------------------
  subroutine kelm_hist_check_natveg_weight(logunit)
    !
    ! See kelm_hist_init's comment at the call site. Since Stage 6.5 a cell's
    ! h0 value is the landunit-weighted mean over its natural and LAKE
    ! landunits (kELMHistorySetLandunitWeights, pushed by kelmLakeMod), and
    ! since Stage 6.7 its URBAN ones too (kELMHistorySetUrbanWeights, pushed
    ! by kelmUrbanMod), and its GLACIER one (kELMHistorySetGlacierWeights,
    ! kelmGlacierMod), so the guard is that those cover the cell: weight on
    ! a landunit kELM does not model (wetland) would make the mean a
    ! mislabelled partial one. Crop joins through kELMHistorySetCropWeights
    ! (crop plan C5).
    !
    implicit none
    integer, intent(in) :: logunit
    integer :: l, g, ncell
    real(r8), allocatable :: wsum(:)
    real(r8), parameter :: tol = 1.0e-6_r8
    character(len=*), parameter :: subname = '(kelm_hist_check_natveg_weight) '

    ncell = maxval(lun_gridcell(1:num_landunits))
    allocate(wsum(ncell))
    wsum = 0.0_r8
    do l = 1, num_landunits
       if (lun_itype(l) == istsoil .or. lun_itype(l) == istdlak .or. lun_itype(l) == istcrop .or. &
           lun_itype(l) == istice .or. &
           (lun_itype(l) >= isturb_tbd .and. lun_itype(l) <= isturb_md)) then
          wsum(lun_gridcell(l)) = wsum(lun_gridcell(l)) + lun_wtgcell(l)
       end if
    end do
    do g = 1, ncell
       if (abs(wsum(g) - 1.0_r8) > tol) then
          write(logunit,*) subname,'ERROR: natural + crop + lake + urban + glacier landunit weight on local cell ', &
               g,' = ',wsum(g),' != 1.0 -- h0 is the mean over those landunits only'
          call shr_sys_flush(logunit)
          call shr_sys_abort(subname//'ERROR: natural + crop + lake + urban + glacier landunit weight-on-gridcell '// &
               '/= 1.0; history output would silently mislabel a partial mean '// &
               'as a gridcell value')
       end if
    end do
    deallocate(wsum)

  end subroutine kelm_hist_check_natveg_weight

  !-----------------------------------------------------------------------
  subroutine kelm_hist_step(kelm_state, logunit)
    !
    ! One call per internal step. Pure device work on the C++ side -- see
    ! the plan for why this must run after phenology/SurfaceAlbedo, not
    ! before.
    !
    implicit none
    type(kELMType), intent(in) :: kelm_state
    integer         , intent(in) :: logunit
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_hist_step) '

    if (.not. hist_init_done) return

    call kELMHistoryAccumulate(kelm_state, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryAccumulate failed')
    hist_nacs = hist_nacs + 1

  end subroutine kelm_hist_step

  !-----------------------------------------------------------------------
  subroutine kelm_hist_write_if_due(kelm_state, year, month, day, tod, logunit, &
                                    first_step, step_sec)
    !
    ! (year, month, day, tod) is the END time of the step just taken. An
    ! interval closes at a month boundary (day==1 .and. tod==0) for
    ! hist_nhtfrq == 0, or every -hist_nhtfrq hours of the day for
    ! hist_nhtfrq < 0 (ELM's hist_nhtfrq convention). The closed interval's
    ! mean is appended to the open file as its next record; the file is
    ! closed once it holds hist_mfilt records.
    !
    ! first_step (the cold start's nstep-0 pass), as ELM's hist_htapes_wrapup
    ! (histFileMod.F90:3418-3428): a monthly tape skips it, so nstep 0 joins
    ! the first month; any other tape closes it as its own one-sample record,
    ! since mod(0, nhtfrq) = 0, dated at the run start and bounded
    ! [start - step_sec, start]. The first day then holds 48 samples, not 49.
    !
    implicit none
    type(kELMType), intent(in) :: kelm_state
    integer         , intent(in) :: year, month, day, tod
    integer         , intent(in) :: logunit
    logical, intent(in), optional :: first_step
    integer, intent(in), optional :: step_sec   ! model step [s], with first_step

    integer :: ierr
    logical :: due, first
    character(len=*), parameter :: subname = '(kelm_hist_write_if_due) '

    if (.not. hist_init_done) return
    first = .false.
    if (present(first_step)) first = first_step
    if (first) then
       if (hist_nhtfrq == 0) return
       due = .true.
       if (.not. present(step_sec)) call shr_sys_abort(subname// &
            'ERROR: first_step needs step_sec')
       hist_start_days_override = kelm_hist_days_since_epoch(year, month, day, tod) &
                                  - real(step_sec, r8) / 86400.0_r8
       hist_start_override = .true.
    else if (hist_nhtfrq == 0) then
       due = (day == 1 .and. tod == 0)
    else
       due = (mod(tod, -hist_nhtfrq*3600) == 0)
    end if
    if (.not. due) return

    if (hist_nacs == 0) then
       write(logunit,*) subname,'WARNING: history interval closed with no accumulated ', &
            'samples; skipping the record starting ',hist_start_year,'-',hist_start_month, &
            '-',hist_start_day
       call shr_sys_flush(logunit)
       hist_start_year = year; hist_start_month = month; hist_start_day = day
       hist_start_tod = tod
       return
    end if

    call kELMHistoryNormalize(kelm_state, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryNormalize failed')

    call kelm_hist_pull(kelm_state)
    if (transient_pft) call kelm_hist_dynpft(kelm_state)

    if (.not. hist_file_open) call kelm_hist_open_file(logunit, year, month, day, tod)
    hist_nrec = hist_nrec + 1
    call kelm_hist_write_record(year, month, day, tod, logunit)
    if (nfields1 > 0) call kelm_hist_sub_write_record(kelm_state, logunit)

    call kELMHistoryReset(kelm_state, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistoryReset failed')
    hist_nacs = 0

    if (hist_nrec == hist_mfilt) call kelm_hist_close_file(logunit)

    ! The interval that just closed started at hist_start_*; the next one
    ! starts exactly here.
    hist_start_year = year; hist_start_month = month; hist_start_day = day
    hist_start_tod = tod

  end subroutine kelm_hist_write_if_due

  !-----------------------------------------------------------------------
  subroutine set_active()
    !
    ! ELM's subgridWeightsMod is_active_{l,c,p}: a landunit with weight, or the
    ! natural one unless the cell is all glacier; every column of an active
    ! urban landunit, else a column with weight; a patch with weight on an
    ! active column.
    !
    real(r8) :: wt_ice(n_local)
    integer  :: l, c, p

    wt_ice = 0.0_r8
    do l = 1, num_landunits
       if (lun_itype(l) == istice) wt_ice(lun_gridcell(l)) = lun_wtgcell(l)
    end do
    do l = 1, num_landunits
       lun_active(l) = lun_wtgcell(l) > 0.0_r8 .or. &
            (lun_itype(l) == istsoil .and. wt_ice(lun_gridcell(l)) /= 1.0_r8)
    end do
    do c = 1, num_columns
       l = col_landunit(c)
       col_active(c) = lun_active(l) .and. (col_wtlunit(c) > 0.0_r8 .or. &
            (lun_itype(l) >= isturb_tbd .and. lun_itype(l) <= isturb_md))
    end do
    do p = 1, num_patches
       pch_active(p) = col_active(patch_column(p)) .and. patch_wtcol(p) > 0.0_r8
    end do
  end subroutine set_active

  !-----------------------------------------------------------------------
  subroutine kelm_hist_dynpft(kelm_state)
    !
    ! Transient land use: the closing record's mean PCT_NAT_PFT, and the
    ! weights and flags of this moment, which a file opened now gets as its
    ! h1 metadata (ELM's hfields_1dinfo writes the current ones).
    !
    implicit none
    type(kELMType), intent(in) :: kelm_state
    real(r8), allocatable :: w(:)
    integer :: p, c, l, g

    allocate(w(num_patches))
    w = 0.0_r8
    call kelm_dynpft_weights(kelm_state, .true., w)
    call kelm_dynpft_weights(kelm_state, .false., patch_wtcol)
    if (transient_crop) call kelm_dyncrop_hist(kelm_state, pct_landunit, pct_cft)
    if (transient_crop .and. allocated(lun_active)) call set_active()
    pct_nat_pft = 0.0_r8
    do p = 1, num_patches
       c = patch_column(p)
       l = col_landunit(c)
       if (lun_itype(l) /= istsoil) cycle
       g = lun_gridcell(l)
       pct_nat_pft(g, patch_itype(p)+1) = 100.0_r8*w(p)
       if (allocated(pch_active)) pch_active(p) = col_active(c) .and. patch_wtcol(p) > 0.0_r8
    end do
  end subroutine kelm_hist_dynpft

  !-----------------------------------------------------------------------
  subroutine kelm_hist_pull(kelm_state)
    !
    ! Copy every active field's normalized accumulator into the staging
    ! buffers: hist_buf for single-level fields, hist_buf2 for multi-level.
    !
    implicit none
    type(kELMType), intent(in) :: kelm_state
    integer :: ierr, ifld
    character(len=*), parameter :: subname = '(kelm_hist_pull) '

    do ifld = 1, nfields
       if (field_nlev(ifld) > 0) then
          call kELMHistoryGetField(kelm_state, trim(field_name(ifld)), hist_buf2(ifld)%v, &
               n_local*field_nlev(ifld), ierr)
       else
          call kELMHistoryGetField(kelm_state, trim(field_name(ifld)), hist_buf(:,ifld), &
               n_local, ierr)
       end if
       if (ierr /= KELM_SUCCESS) &
            call shr_sys_abort(subname//'ERROR: kELMHistoryGetField failed for '// &
            trim(field_name(ifld)))
    end do

  end subroutine kelm_hist_pull

  !-----------------------------------------------------------------------
  subroutine kelm_hist_open_file(logunit, end_year, end_month, end_day, end_tod)
    !
    ! Create the next history file and write what does not change between
    ! its records: dimensions, variable definitions, lon/lat/area and the
    ! subgrid fractions. Named as ELM names it: YYYY-MM of the month its
    ! first record averages for monthly files; otherwise YYYY-MM-DD-SSSSS of
    ! the time the file is opened, i.e. its first record's END (ELM opens it
    ! in hist_htapes_wrapup with the current date, histFileMod.F90).
    !
    ! PCT_LANDUNIT/PCT_NAT_PFT are time-constant (but see hv_pctp). A one-record file keeps
    ! ELM's h0 layout (lndgrid, lev, time); a multi-record file stores them
    ! once, without the time dimension, rather than repeating them in every
    ! record (on a 16M-cell grid that repeat alone is ~1.7 GB per record).
    !
    implicit none
    integer, intent(in) :: logunit
    integer, intent(in) :: end_year, end_month, end_day, end_tod

    type(var_desc_t)  :: vid_lon, vid_lat, vid_area, vid_pctl, vid_pctp, vid_pctc
    integer :: dimid_lndgrid, dimid_time, dimid_histint, dimid_lev(MAX_LEVDIM)
    integer :: ierr, ifld, k
    logical :: pct_has_time
    character(len=16)  :: cdate
    real(r4), allocatable :: wbuf(:), wbuf2(:)
    character(len=*), parameter :: subname = '(kelm_hist_open_file) '

    if (hist_nhtfrq == 0) then
       write(cdate,'(i4.4,"-",i2.2)') hist_start_year, hist_start_month
    else
       write(cdate,'(i4.4,"-",i2.2,"-",i2.2,"-",i5.5)') end_year, end_month, &
            end_day, end_tod
    end if
    hist_fname = trim(hist_caseid)//'.kelm.h0.'//trim(cdate)//'.nc'
    pct_has_time = (hist_mfilt == 1)

    ierr = PIO_createfile(pio_subsystem, hist_file, io_type, trim(hist_fname), &
         ior(PIO_CLOBBER, io_format))
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_createfile failed for '// &
         trim(hist_fname))

    ierr = PIO_def_dim(hist_file, 'lndgrid', num_global, dimid_lndgrid)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_dim lndgrid failed')
    ierr = PIO_def_dim(hist_file, 'time', PIO_UNLIMITED, dimid_time)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_dim time failed')
    ierr = PIO_def_dim(hist_file, 'hist_interval', 2, dimid_histint)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_dim hist_interval failed')
    do k = 1, nlevdim
       ierr = PIO_def_dim(hist_file, trim(levdim_name(k)), levdim_n(k), dimid_lev(k))
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_dim '// &
            trim(levdim_name(k))//' failed')
    end do

    ! Time-constant per-cell fields.
    ierr = PIO_def_var(hist_file, 'lon', PIO_real, (/dimid_lndgrid/), vid_lon)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var lon failed')
    ierr = PIO_put_att(hist_file, vid_lon, 'units', 'degrees_east')
    ierr = PIO_def_var(hist_file, 'lat', PIO_real, (/dimid_lndgrid/), vid_lat)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var lat failed')
    ierr = PIO_put_att(hist_file, vid_lat, 'units', 'degrees_north')
    ierr = PIO_def_var(hist_file, 'area', PIO_real, (/dimid_lndgrid/), vid_area)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var area failed')
    ierr = PIO_put_att(hist_file, vid_area, 'units', 'km^2')

    call kelm_hist_def_time(hist_file, dimid_time, dimid_histint, hv_time)

    ! Subgrid fractions.
    if (pct_has_time .or. transient_crop) then
       ierr = PIO_def_var(hist_file, 'PCT_LANDUNIT', PIO_real, &
            (/dimid_lndgrid, dimid_lev(ilev_ltype), dimid_time/), vid_pctl)
    else
       ierr = PIO_def_var(hist_file, 'PCT_LANDUNIT', PIO_real, &
            (/dimid_lndgrid, dimid_lev(ilev_ltype)/), vid_pctl)
    end if
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var PCT_LANDUNIT failed')
    ierr = PIO_put_att(hist_file, vid_pctl, 'units', '%')
    ierr = PIO_put_att(hist_file, vid_pctl, 'long_name', '% of each landunit on topounit')
    ierr = PIO_put_att(hist_file, vid_pctl, '_FillValue', HIST_FILL)
    ierr = PIO_put_att(hist_file, vid_pctl, 'missing_value', HIST_FILL)
    if (pct_has_time .or. transient_pft) then
       ierr = PIO_def_var(hist_file, 'PCT_NAT_PFT', PIO_real, &
            (/dimid_lndgrid, dimid_lev(ilev_natpft), dimid_time/), vid_pctp)
    else
       ierr = PIO_def_var(hist_file, 'PCT_NAT_PFT', PIO_real, &
            (/dimid_lndgrid, dimid_lev(ilev_natpft)/), vid_pctp)
    end if
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var PCT_NAT_PFT failed')
    ierr = PIO_put_att(hist_file, vid_pctp, 'units', '%')
    ierr = PIO_put_att(hist_file, vid_pctp, 'long_name', &
         '% of each PFT on the natural vegetation (i.e., soil) landunit')
    ierr = PIO_put_att(hist_file, vid_pctp, '_FillValue', HIST_FILL)
    ierr = PIO_put_att(hist_file, vid_pctp, 'missing_value', HIST_FILL)
    if (ilev_cft > 0) then
       if (pct_has_time .or. transient_crop) then
          ierr = PIO_def_var(hist_file, 'PCT_CFT', PIO_real, &
               (/dimid_lndgrid, dimid_lev(ilev_cft), dimid_time/), vid_pctc)
       else
          ierr = PIO_def_var(hist_file, 'PCT_CFT', PIO_real, &
               (/dimid_lndgrid, dimid_lev(ilev_cft)/), vid_pctc)
       end if
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var PCT_CFT failed')
       ierr = PIO_put_att(hist_file, vid_pctc, 'units', '%')
       ierr = PIO_put_att(hist_file, vid_pctc, 'long_name', '% of each crop on the crop landunit')
       ierr = PIO_put_att(hist_file, vid_pctc, '_FillValue', HIST_FILL)
       ierr = PIO_put_att(hist_file, vid_pctc, 'missing_value', HIST_FILL)
    end if

    ! Accumulating fields.
    if (allocated(hv_field)) deallocate(hv_field)
    allocate(hv_field(nfields))
    do ifld = 1, nfields
       if (field_nlev(ifld) > 0) then
          ierr = PIO_def_var(hist_file, trim(field_name(ifld)), PIO_real, &
               (/dimid_lndgrid, dimid_lev(field_levdim(ifld)), dimid_time/), hv_field(ifld))
       else
          ierr = PIO_def_var(hist_file, trim(field_name(ifld)), PIO_real, &
               (/dimid_lndgrid, dimid_time/), hv_field(ifld))
       end if
       if (ierr /= PIO_NOERR) &
            call shr_sys_abort(subname//'ERROR: PIO_def_var failed for '//trim(field_name(ifld)))
       ierr = PIO_put_att(hist_file, hv_field(ifld), 'units', trim(field_units(ifld)))
       ierr = PIO_put_att(hist_file, hv_field(ifld), 'long_name', trim(field_long_name(ifld)))
       ierr = PIO_put_att(hist_file, hv_field(ifld), '_FillValue', HIST_FILL)
       ierr = PIO_put_att(hist_file, hv_field(ifld), 'missing_value', HIST_FILL)
       if (field_is_avg(ifld)) then
          ierr = PIO_put_att(hist_file, hv_field(ifld), 'cell_methods', 'time: mean')
       end if
    end do

    ierr = PIO_enddef(hist_file)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_enddef failed for '// &
         trim(hist_fname))

    ! Time-constant, decomposed fields -- once per file (each file is
    ! self-contained), not once for the whole run.
    allocate(wbuf(n_local))
    wbuf = real(hist_lon, r4)
    call PIO_write_darray(hist_file, vid_lon, hist_iodesc, wbuf, ierr)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray lon failed')
    wbuf = real(hist_lat, r4)
    call PIO_write_darray(hist_file, vid_lat, hist_iodesc, wbuf, ierr)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray lat failed')
    wbuf = real(hist_area, r4)
    call PIO_write_darray(hist_file, vid_area, hist_iodesc, wbuf, ierr)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray area failed')
    deallocate(wbuf)

    hv_pctl = vid_pctl
    if (.not. transient_crop) then
       if (pct_has_time) call PIO_setframe(hist_file, vid_pctl, 1_PIO_OFFSET_KIND, ierr)
       allocate(wbuf2(n_local*MAX_LUNIT))
       wbuf2 = real(reshape(pct_landunit, (/n_local*MAX_LUNIT/)), r4)
       call PIO_write_darray(hist_file, vid_pctl, levdim_iodesc(ilev_ltype), wbuf2, ierr)
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray PCT_LANDUNIT failed')
       deallocate(wbuf2)
    end if
    hv_pctp = vid_pctp
    if (.not. transient_pft) then
       if (pct_has_time) call PIO_setframe(hist_file, vid_pctp, 1_PIO_OFFSET_KIND, ierr)
       allocate(wbuf2(n_local*natpft))
       wbuf2 = real(reshape(pct_nat_pft, (/n_local*natpft/)), r4)
       call PIO_write_darray(hist_file, vid_pctp, levdim_iodesc(ilev_natpft), wbuf2, ierr)
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray PCT_NAT_PFT failed')
       deallocate(wbuf2)
    end if
    if (ilev_cft > 0) hv_pctc = vid_pctc
    if (ilev_cft > 0 .and. .not. transient_crop) then
       if (pct_has_time) call PIO_setframe(hist_file, vid_pctc, 1_PIO_OFFSET_KIND, ierr)
       allocate(wbuf2(n_local*ncft))
       wbuf2 = real(reshape(pct_cft, (/n_local*ncft/)), r4)
       call PIO_write_darray(hist_file, vid_pctc, levdim_iodesc(ilev_cft), wbuf2, ierr)
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray PCT_CFT failed')
       deallocate(wbuf2)
    end if

    if (nfields1 > 0) then
       hist_fname1 = trim(hist_caseid)//'.kelm.h1.'//trim(cdate)//'.nc'
       call kelm_hist_sub_open_file()
    end if

    hist_file_open = .true.
    hist_nrec = 0

  end subroutine kelm_hist_open_file

  !-----------------------------------------------------------------------
  subroutine kelm_hist_def_time(file, dimid_time, dimid_histint, v)
    !
    ! Define a file's time, time_bounds and ELM's per-record date metadata
    ! (at the record's end time). One value per record, written collectively
    ! by kelm_hist_put_time.
    !
    type(file_desc_t), intent(inout) :: file
    integer          , intent(in)    :: dimid_time, dimid_histint
    type(time_vars_t), intent(inout) :: v
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_hist_def_time) '

    ierr = PIO_def_var(file, 'time', PIO_double, (/dimid_time/), v%time)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var time failed')
    ierr = PIO_put_att(file, v%time, 'units', 'days since 0001-01-01 00:00:00')
    ierr = PIO_put_att(file, v%time, 'calendar', trim(shr_cal_noleap))
    ierr = PIO_put_att(file, v%time, 'bounds', 'time_bounds')
    ierr = PIO_def_var(file, 'time_bounds', PIO_double, (/dimid_histint, dimid_time/), &
         v%time_bounds)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var time_bounds failed')

    ierr = PIO_def_var(file, 'mcdate', PIO_int, (/dimid_time/), v%mcdate)
    ierr = PIO_put_att(file, v%mcdate, 'long_name', 'current date (YYYYMMDD)')
    ierr = PIO_def_var(file, 'mcsec', PIO_int, (/dimid_time/), v%mcsec)
    ierr = PIO_put_att(file, v%mcsec, 'long_name', 'current seconds of current date')
    ierr = PIO_put_att(file, v%mcsec, 'units', 's')
    ierr = PIO_def_var(file, 'mdcur', PIO_int, (/dimid_time/), v%mdcur)
    ierr = PIO_put_att(file, v%mdcur, 'long_name', 'current day (from base day)')
    ierr = PIO_def_var(file, 'mscur', PIO_int, (/dimid_time/), v%mscur)
    ierr = PIO_put_att(file, v%mscur, 'long_name', 'current seconds of current day')
  end subroutine kelm_hist_def_time

  !-----------------------------------------------------------------------
  subroutine kelm_hist_put_time(file, v, start_days, end_days, year, month, day, tod)
    !
    ! Record hist_nrec's time metadata; (year, month, day, tod) is its end.
    !
    type(file_desc_t), intent(inout) :: file
    type(time_vars_t), intent(inout) :: v
    real(r8), intent(in) :: start_days, end_days   ! days since 0001-01-01
    integer , intent(in) :: year, month, day, tod
    integer  :: ierr, ival(1)
    real(r8) :: tb(2,1), tval(1)
    character(len=*), parameter :: subname = '(kelm_hist_put_time) '

    tval(1) = end_days
    tb(1,1) = start_days
    tb(2,1) = end_days
    ierr = PIO_put_var(file, v%time, (/hist_nrec/), tval(1))
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_put_var time failed')
    ierr = PIO_put_var(file, v%time_bounds, (/1,hist_nrec/), (/2,1/), tb)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_put_var time_bounds failed')
    ival(1) = year*10000 + month*100 + day
    ierr = PIO_put_var(file, v%mcdate, (/hist_nrec/), ival(1))
    ival(1) = tod
    ierr = PIO_put_var(file, v%mcsec, (/hist_nrec/), ival(1))
    ! Whole days and seconds since the base date, as ELM's get_curr_time.
    ival(1) = int(end_days - hist_base_days + 1.0e-9_r8)
    ierr = PIO_put_var(file, v%mdcur, (/hist_nrec/), ival(1))
    ival(1) = nint((end_days - hist_base_days - real(int(end_days - hist_base_days + &
         1.0e-9_r8), r8)) * 86400.0_r8)
    ierr = PIO_put_var(file, v%mscur, (/hist_nrec/), ival(1))
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_put_var date metadata failed')
  end subroutine kelm_hist_put_time

  !-----------------------------------------------------------------------
  subroutine kelm_hist_sub_init(kelm_state, fincl2, logunit)
    !
    ! The subgrid tape: hand the library ELM's column and patch lists,
    ! activate the fields fincl2 names, and build the global positions
    ! and decompositions of the file's subgrid dimensions.
    !
    type(kELMType)  , intent(in) :: kelm_state
    character(len=*), intent(in) :: fincl2
    integer         , intent(in) :: logunit

    integer, allocatable :: csurf(:), cidx(:), ccell(:), cact(:), psurf(:), pidx(:), pact(:)
    integer, allocatable :: cell(:), dof(:)
    character(len=16) :: levname
    integer :: l, c, p, k, i, d, n, nl, ierr
    character(len=*), parameter :: subname = '(kelm_hist_sub_init) '

    allocate(lun_active(num_landunits), col_active(num_columns), pch_active(num_patches))
    call set_active()

    allocate(csurf(num_columns), cidx(num_columns), ccell(num_columns), cact(num_columns), &
             psurf(num_patches), pidx(num_patches), pact(num_patches))
    cidx = -1
    do k = 1, n_lake
       csurf(col_of_klake(k)) = 2; cidx(col_of_klake(k)) = k - 1
    end do
    do k = 1, n_glc
       csurf(col_of_kglc(k)) = 3; cidx(col_of_kglc(k)) = k - 1
    end do
    do c = 1, num_columns
       l = col_landunit(c)
       if (lun_itype(l) == istsoil) then
          csurf(c) = 0; cidx(c) = kcol_of_col(c)
       else if (lun_itype(l) == istcrop .and. n_crop_col > 0) then
          csurf(c) = 1; cidx(c) = kcrop_of_col(c)
       else if (lun_itype(l) >= isturb_tbd .and. lun_itype(l) <= isturb_md) then
          csurf(c) = 4 + col_itype(c) - icol_roof; cidx(c) = kurb_of_lun(l)
       end if
       ccell(c) = lun_gridcell(l) - 1
       if (cidx(c) < 0) then
          ! A column no kELM surface holds: zero weight, skipped at allocation.
          if (col_active(c)) call shr_sys_abort(subname//'ERROR: an active column is on '// &
               'no kELM surface')
          csurf(c) = 0; cidx(c) = 0
       end if
    end do
    do p = 1, num_patches
       c = patch_column(p)
       psurf(p) = csurf(c)
       pidx(p)  = cidx(c)
       if (lun_itype(col_landunit(c)) == istsoil) pidx(p) = kpatch_of_patch(p)
       if (lun_itype(col_landunit(c)) == istcrop .and. psurf(p) == 1) pidx(p) = kcropp_of_patch(p)
    end do
    cact = merge(1, 0, col_active)
    pact = merge(1, 0, pch_active)
    call kELMHistorySubgridSetLayout(kelm_state, num_columns, csurf, cidx, ccell, cact, &
         num_patches, psurf, pidx, patch_column(1:num_patches) - 1, pact, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistorySubgridSetLayout failed')

    call kelm_hist_fincl_parse(kelm_state, fincl2, 2, logunit)
    nfields1 = kELMHistorySubgridCount(kelm_state, ierr)

    ! The subgrid dimensions: ELM's order, on any rank layout.
    sub_dim(LEV_LUN)%n = num_landunits
    sub_dim(LEV_COL)%n = num_columns
    sub_dim(LEV_PCH)%n = num_patches
    do d = 1, 3
       n = sub_dim(d)%n
       allocate(cell(n), sub_dim(d)%pos(n))
       do i = 1, n
          select case (d)
          case (LEV_LUN); cell(i) = lun_gridcell(i)
          case (LEV_COL); cell(i) = lun_gridcell(col_landunit(i))
          case (LEV_PCH); cell(i) = lun_gridcell(col_landunit(patch_column(i)))
          end select
       end do
       call kelm_subgrid_global_pos(n, cell, n_local, num_global, sub_dim(d)%pos, sub_dim(d)%nglob)
       call PIO_initdecomp(pio_subsystem, PIO_int, (/sub_dim(d)%nglob/), sub_dim(d)%pos, &
            sub_dim(d)%io_int)
       call PIO_initdecomp(pio_subsystem, PIO_double, (/sub_dim(d)%nglob/), sub_dim(d)%pos, &
            sub_dim(d)%io_dbl)
       deallocate(cell)
    end do

    allocate(field1(nfields1))
    do i = 1, nfields1
       levname = ' '
       call kELMHistorySubgridInfo(kelm_state, i-1, field1(i)%name, field1(i)%units, &
            field1(i)%long_name, levname, field1(i)%is_patch, field1(i)%nlev, &
            field1(i)%avgflag, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistorySubgridInfo failed')
       if (field1(i)%nlev > 0) then
          do k = 1, nsub_levdim
             if (sub_levdim_name(k) == levname) exit
          end do
          if (k > nsub_levdim) then
             if (k > MAX_LEVDIM) call shr_sys_abort(subname//'ERROR: too many level dimensions')
             nsub_levdim = k
             sub_levdim_name(k) = levname
             sub_levdim_n(k) = field1(i)%nlev
          end if
          if (sub_levdim_n(k) /= field1(i)%nlev) call shr_sys_abort(subname//'ERROR: level '// &
               'dimension '//trim(levname)//' used with two different sizes')
          field1(i)%ilev = k
       end if
       ! One real decomposition per (column or patch, level dimension) in use.
       k = 1 + field1(i)%ilev + field1(i)%is_patch * (MAX_LEVDIM + 1)
       field1(i)%idec = k
       if (sub_iodesc_built(k)) cycle
       d = LEV_COL + field1(i)%is_patch
       nl = max(field1(i)%nlev, 1)
       n = sub_dim(d)%n
       allocate(dof(n*nl))
       do l = 1, nl
          dof((l-1)*n+1 : l*n) = (l-1)*sub_dim(d)%nglob + sub_dim(d)%pos(1:n)
       end do
       if (field1(i)%nlev > 0) then
          call PIO_initdecomp(pio_subsystem, PIO_real, (/sub_dim(d)%nglob, nl/), dof, sub_iodesc(k))
       else
          call PIO_initdecomp(pio_subsystem, PIO_real, (/sub_dim(d)%nglob/), dof, sub_iodesc(k))
       end if
       sub_iodesc_built(k) = .true.
       deallocate(dof)
    end do

    if (masterproc) then
       write(logunit,*) subname,'h1, the subgrid tape: ',nfields1,' fields on ', &
            sub_dim(LEV_COL)%nglob,' columns and ',sub_dim(LEV_PCH)%nglob,' patches'
       do i = 1, nfields1
          write(logunit,*) subname,'   ',trim(field1(i)%name),' per ', &
               trim(sub_dimname(LEV_COL + field1(i)%is_patch)),' [',trim(field1(i)%units),']'
       end do
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_hist_sub_init

  !-----------------------------------------------------------------------
  subroutine kelm_hist_sub_open_file()
    !
    ! Create the h1 file: dimensions, ELM's per-entry metadata
    ! (hfields_1dinfo's land1d_*, cols1d_*, pfts1d_*) and the fields.
    !
    type(var_desc_t) :: vint(3,6), vdbl(3,5)
    integer :: dimid(3), dimid_lev(MAX_LEVDIM), dimid_time, dimid_histint
    integer :: ierr, i, k, d, n
    character(len=7), parameter :: pre(3) = (/ 'land1d_', 'cols1d_', 'pfts1d_' /)
    character(len=8), parameter :: what(3) = (/ 'landunit', 'column  ', 'pft     ' /)
    integer , allocatable :: ib(:)
    real(r8), allocatable :: db(:)
    character(len=*), parameter :: subname = '(kelm_hist_sub_open_file) '

    ierr = PIO_createfile(pio_subsystem, hist_file1, io_type, trim(hist_fname1), &
         ior(PIO_CLOBBER, io_format))
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_createfile failed for '// &
         trim(hist_fname1))
    do d = 1, 3
       ierr = PIO_def_dim(hist_file1, trim(sub_dimname(d)), sub_dim(d)%nglob, dimid(d))
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_dim failed')
    end do
    do k = 1, nsub_levdim
       ierr = PIO_def_dim(hist_file1, trim(sub_levdim_name(k)), sub_levdim_n(k), dimid_lev(k))
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_dim failed')
    end do
    ierr = PIO_def_dim(hist_file1, 'time', PIO_UNLIMITED, dimid_time)
    ierr = PIO_def_dim(hist_file1, 'hist_interval', 2, dimid_histint)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_dim failed')
    call kelm_hist_def_time(hist_file1, dimid_time, dimid_histint, hv_time1)

    do d = 1, 3
       call defd(d, 1, 'lon', 'longitude', 'degrees_east')
       call defd(d, 2, 'lat', 'latitude', 'degrees_north')
       call defd(d, 3, 'wtgcell', 'weight relative to corresponding gridcell', ' ')
       call defi(d, 1, 'ixy', '2d longitude index of corresponding '//trim(what(d)))
       call defi(d, 2, 'jxy', '2d latitude index of corresponding '//trim(what(d)))
       call defi(d, 3, 'active', 'true => do computations on this '//trim(what(d)))
       if (d == LEV_LUN) then
          call defi(d, 4, 'ityplunit', 'landunit type (vegetated,urban,lake,wetland,glacier or glacier_mec)')
       else
          call defd(d, 4, 'wtlunit', 'weight relative to corresponding landunit', ' ')
          call defi(d, 4, 'itype_lunit', 'landunit type (vegetated,urban,lake,wetland,glacier or glacier_mec)')
       end if
       if (d == LEV_PCH) then
          call defd(d, 5, 'wtcol', 'weight relative to corresponding column', ' ')
          call defi(d, 5, 'itype_veg', 'pft vegetation type')
       end if
    end do

    do i = 1, nfields1
       d = LEV_COL + field1(i)%is_patch
       if (field1(i)%nlev > 0) then
          ierr = PIO_def_var(hist_file1, trim(field1(i)%name), PIO_real, &
               (/dimid(d), dimid_lev(field1(i)%ilev), dimid_time/), field1(i)%vid)
       else
          ierr = PIO_def_var(hist_file1, trim(field1(i)%name), PIO_real, &
               (/dimid(d), dimid_time/), field1(i)%vid)
       end if
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var failed for '// &
            trim(field1(i)%name))
       ierr = PIO_put_att(hist_file1, field1(i)%vid, 'long_name', trim(field1(i)%long_name))
       ierr = PIO_put_att(hist_file1, field1(i)%vid, 'units', trim(field1(i)%units))
       select case (field1(i)%avgflag)
       case (0); ierr = PIO_put_att(hist_file1, field1(i)%vid, 'cell_methods', 'time: mean')
       case (2); ierr = PIO_put_att(hist_file1, field1(i)%vid, 'cell_methods', 'time: maximum')
       case (3); ierr = PIO_put_att(hist_file1, field1(i)%vid, 'cell_methods', 'time: minimum')
       end select
       ierr = PIO_put_att(hist_file1, field1(i)%vid, '_FillValue', HIST_FILL)
       ierr = PIO_put_att(hist_file1, field1(i)%vid, 'missing_value', HIST_FILL)
    end do
    ierr = PIO_enddef(hist_file1)
    if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_enddef failed for '// &
         trim(hist_fname1))

    do d = 1, 3
       n = sub_dim(d)%n
       allocate(ib(n), db(n))
       do k = 1, 5
          if (d < LEV_PCH .and. k == 5) cycle
          if (.not. (d == LEV_LUN .and. k == 4)) then
             do i = 1, n
                db(i) = meta_d(d, k, i)
             end do
             call PIO_write_darray(hist_file1, vdbl(d,k), sub_dim(d)%io_dbl, db, ierr)
             if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: writing the 1d metadata')
          end if
          do i = 1, n
             ib(i) = meta_i(d, k, i)
          end do
          call PIO_write_darray(hist_file1, vint(d,k), sub_dim(d)%io_int, ib, ierr)
          if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: writing the 1d metadata')
       end do
       deallocate(ib, db)
    end do

  contains

    subroutine defd(d, k, name, long_name, units)
      integer, intent(in) :: d, k
      character(len=*), intent(in) :: name, long_name, units
      integer :: rc
      rc = PIO_def_var(hist_file1, pre(d)//name, PIO_double, (/dimid(d)/), vdbl(d,k))
      if (rc /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var '//pre(d)//name)
      rc = PIO_put_att(hist_file1, vdbl(d,k), 'long_name', trim(what(d))//' '//long_name)
      if (len_trim(units) > 0) rc = PIO_put_att(hist_file1, vdbl(d,k), 'units', units)
    end subroutine defd

    subroutine defi(d, k, name, long_name)
      integer, intent(in) :: d, k
      character(len=*), intent(in) :: name, long_name
      integer :: rc
      rc = PIO_def_var(hist_file1, pre(d)//name, PIO_int, (/dimid(d)/), vint(d,k))
      if (rc /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_def_var '//pre(d)//name)
      rc = PIO_put_att(hist_file1, vint(d,k), 'long_name', long_name)
    end subroutine defi

    ! Local landunit, column (0 on the landunit dimension) of entry i.
    subroutine owners(d, i, l, c)
      integer, intent(in)  :: d, i
      integer, intent(out) :: l, c
      c = 0
      if (d == LEV_LUN) then
         l = i
      else
         c = i
         if (d == LEV_PCH) c = patch_column(i)
         l = col_landunit(c)
      end if
    end subroutine owners

    real(r8) function meta_d(d, k, i)
      integer, intent(in) :: d, k, i
      integer  :: l, c
      real(r8) :: wl    ! weight on the landunit
      call owners(d, i, l, c)
      wl = 1.0_r8
      if (d >= LEV_COL) wl = col_wtlunit(c)
      if (d == LEV_PCH) wl = patch_wtcol(i) * wl
      select case (k)
      case (1); meta_d = hist_lon(lun_gridcell(l))
      case (2); meta_d = hist_lat(lun_gridcell(l))
      case (3); meta_d = wl * lun_wtgcell(l)
      case (4); meta_d = wl
      case default; meta_d = patch_wtcol(i)
      end select
    end function meta_d

    integer function meta_i(d, k, i)
      integer, intent(in) :: d, k, i
      integer :: l, c
      call owners(d, i, l, c)
      select case (k)
      case (1); meta_i = hist_ixy(lun_gridcell(l))
      case (2); meta_i = hist_jxy(lun_gridcell(l))
      case (3)
         if (d == LEV_LUN) meta_i = merge(1, 0, lun_active(i))
         if (d == LEV_COL) meta_i = merge(1, 0, col_active(i))
         if (d == LEV_PCH) meta_i = merge(1, 0, pch_active(i))
      case (4); meta_i = lun_itype(l)
      case default; meta_i = patch_itype(i)
      end select
    end function meta_i

  end subroutine kelm_hist_sub_open_file

  !-----------------------------------------------------------------------
  subroutine kelm_hist_sub_write_record(kelm_state, logunit)
    !
    ! Append record hist_nrec of every h1 field (its time metadata is
    ! written with h0's). Call before kELMHistoryReset.
    !
    type(kELMType), intent(in) :: kelm_state
    integer       , intent(in) :: logunit
    integer :: i, n, ierr
    real(r8), allocatable :: v(:)
    real(r4), allocatable :: w(:)
    character(len=*), parameter :: subname = '(kelm_hist_sub_write_record) '

    do i = 1, nfields1
       n = sub_dim(LEV_COL + field1(i)%is_patch)%n * max(field1(i)%nlev, 1)
       allocate(v(n), w(n))
       call kELMHistorySubgridGet(kelm_state, i-1, v, n, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistorySubgridGet '// &
            'failed for '//trim(field1(i)%name))
       w = real(v, r4)
       call PIO_setframe(hist_file1, field1(i)%vid, int(hist_nrec, PIO_OFFSET_KIND), ierr)
       call PIO_write_darray(hist_file1, field1(i)%vid, sub_iodesc(field1(i)%idec), w, ierr)
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray failed for '// &
            trim(field1(i)%name))
       deallocate(v, w)
    end do
    call PIO_syncfile(hist_file1)
    if (masterproc) then
       write(logunit,*) subname,'wrote record ',hist_nrec,' of ',trim(hist_fname1),' (', &
            nfields1,' fields)'
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_hist_sub_write_record

  !-----------------------------------------------------------------------
  subroutine kelm_hist_write_record(end_year, end_month, end_day, end_tod, logunit)
    !
    ! Append record hist_nrec (already incremented) to the open file: its
    ! time metadata and every active field's interval mean.
    !
    implicit none
    integer, intent(in) :: end_year, end_month, end_day, end_tod
    integer, intent(in) :: logunit

    integer :: ierr, ifld
    real(r8) :: start_days, end_days
    real(r4), allocatable :: wbuf(:), wbuf2(:)
    character(len=*), parameter :: subname = '(kelm_hist_write_record) '

    ! Time / time_bounds: absolute days since the twin case's own epoch
    ! (0001-01-01 00:00:00, noleap) -- not run-relative, so a kELM h0 file
    ! overlays its ELM twin without a conversion step.
    start_days = kelm_hist_days_since_epoch(hist_start_year, hist_start_month, &
         hist_start_day, hist_start_tod)
    if (hist_start_override) then
       start_days = hist_start_days_override
       hist_start_override = .false.
    end if
    end_days   = kelm_hist_days_since_epoch(end_year, end_month, end_day, end_tod)
    call kelm_hist_put_time(hist_file, hv_time, start_days, end_days, end_year, end_month, &
         end_day, end_tod)
    if (nfields1 > 0) call kelm_hist_put_time(hist_file1, hv_time1, start_days, end_days, &
         end_year, end_month, end_day, end_tod)

    allocate(wbuf(n_local))
    do ifld = 1, nfields
       call PIO_setframe(hist_file, hv_field(ifld), int(hist_nrec, PIO_OFFSET_KIND), ierr)
       if (ierr /= PIO_NOERR) &
            call shr_sys_abort(subname//'ERROR: PIO_setframe failed for '//trim(field_name(ifld)))
       if (field_nlev(ifld) > 0) then
          allocate(wbuf2(n_local*field_nlev(ifld)))
          wbuf2 = real(reshape(hist_buf2(ifld)%v, (/n_local*field_nlev(ifld)/)), r4)
          call PIO_write_darray(hist_file, hv_field(ifld), levdim_iodesc(field_levdim(ifld)), &
               wbuf2, ierr)
          deallocate(wbuf2)
       else
          wbuf = real(hist_buf(:,ifld), r4)
          call PIO_write_darray(hist_file, hv_field(ifld), hist_iodesc, wbuf, ierr)
       end if
       if (ierr /= PIO_NOERR) &
            call shr_sys_abort(subname//'ERROR: PIO_write_darray failed for '//trim(field_name(ifld)))
    end do
    deallocate(wbuf)
    if (transient_pft) then
       call PIO_setframe(hist_file, hv_pctp, int(hist_nrec, PIO_OFFSET_KIND), ierr)
       allocate(wbuf2(n_local*natpft))
       wbuf2 = real(reshape(pct_nat_pft, (/n_local*natpft/)), r4)
       call PIO_write_darray(hist_file, hv_pctp, levdim_iodesc(ilev_natpft), wbuf2, ierr)
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray PCT_NAT_PFT failed')
       deallocate(wbuf2)
    end if
    if (transient_crop) then
       call PIO_setframe(hist_file, hv_pctl, int(hist_nrec, PIO_OFFSET_KIND), ierr)
       allocate(wbuf2(n_local*MAX_LUNIT))
       wbuf2 = real(reshape(pct_landunit, (/n_local*MAX_LUNIT/)), r4)
       call PIO_write_darray(hist_file, hv_pctl, levdim_iodesc(ilev_ltype), wbuf2, ierr)
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray PCT_LANDUNIT failed')
       deallocate(wbuf2)
       call PIO_setframe(hist_file, hv_pctc, int(hist_nrec, PIO_OFFSET_KIND), ierr)
       allocate(wbuf2(n_local*ncft))
       wbuf2 = real(reshape(pct_cft, (/n_local*ncft/)), r4)
       call PIO_write_darray(hist_file, hv_pctc, levdim_iodesc(ilev_cft), wbuf2, ierr)
       if (ierr /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: PIO_write_darray PCT_CFT failed')
       deallocate(wbuf2)
    end if

    ! Each record is complete on disk before the next interval starts, so a
    ! run that dies mid-file leaves the records before it readable.
    call PIO_syncfile(hist_file)

    if (masterproc) then
       write(logunit,*) subname,'wrote record ',hist_nrec,' of ',trim(hist_fname),' (', &
            nfields,' fields, ',hist_nacs,' samples)'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_hist_write_record

  !-----------------------------------------------------------------------
  subroutine kelm_hist_close_file(logunit)
    implicit none
    integer, intent(in) :: logunit
    if (.not. hist_file_open) return
    call PIO_closefile(hist_file)
    if (nfields1 > 0) call PIO_closefile(hist_file1)
    hist_file_open = .false.
    if (masterproc) then
       write(logunit,*) '(kelm_hist_close_file) closed ',trim(hist_fname),' with ', &
            hist_nrec,' records'
       call shr_sys_flush(logunit)
    end if
    hist_nrec = 0
  end subroutine kelm_hist_close_file

  !-----------------------------------------------------------------------
  function kelm_hist_days_since_epoch(year, month, day, tod) result(days)
    !
    ! Days since 0001-01-01 00:00:00, calendar-aware (not hardcoded to
    ! noleap's 365, even though that is the only calendar the target twins
    ! use today -- see the plan's time-metadata note).
    !
    implicit none
    integer, intent(in) :: year, month, day, tod
    real(r8) :: days
    real(r8) :: jday
    integer  :: y

    days = 0.0_r8
    do y = 1, year - 1
       days = days + real(shr_cal_numDaysInYear(y, shr_cal_noleap), r8)
    end do
    call shr_cal_ymd2julian(year, month, day, tod, jday, shr_cal_noleap)
    days = days + (jday - 1.0_r8)

  end function kelm_hist_days_since_epoch

  !-----------------------------------------------------------------------
  subroutine kelm_hist_final(kelm_state, year, month, day, tod, logunit)
    !
    ! Release history's resources. A partial trailing interval (nacs > 0) is
    ! dropped, not written: ELM writes a record only when its interval
    ! closes, never at the end of a run that stops mid-interval. A file
    ! holding fewer than hist_mfilt complete records is closed as it is.
    ! Must run BEFORE kELMDestroy -- kelm_final calls this first, ahead of
    ! tearing the object down.
    !
    implicit none
    type(kELMType), intent(in) :: kelm_state
    integer         , intent(in) :: year, month, day, tod
    integer         , intent(in) :: logunit
    integer :: k

    if (.not. hist_init_done) return

    if (hist_nacs > 0 .and. masterproc) then
       write(logunit,*) '(kelm_hist_final) partial interval not written (as ELM): ', &
            hist_nacs,' samples since ',hist_start_year,'-',hist_start_month,'-',hist_start_day
       call shr_sys_flush(logunit)
    end if
    hist_nacs = 0

    call kelm_hist_close_file(logunit)

    call PIO_freedecomp(pio_subsystem, hist_iodesc)
    do k = 1, nlevdim
       call PIO_freedecomp(pio_subsystem, levdim_iodesc(k))
    end do
    if (nfields1 > 0) then
       do k = 1, size(sub_iodesc)
          if (sub_iodesc_built(k)) call PIO_freedecomp(pio_subsystem, sub_iodesc(k))
       end do
       do k = 1, 3
          call PIO_freedecomp(pio_subsystem, sub_dim(k)%io_int)
          call PIO_freedecomp(pio_subsystem, sub_dim(k)%io_dbl)
       end do
    end if
    hist_init_done = .false.

  end subroutine kelm_hist_final

end module kelmHistMod

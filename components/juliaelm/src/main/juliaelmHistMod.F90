module juliaelmHistMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! JuliaELM's history files, written with PIO across ranks, as kELM's kelmHistMod does:
  ! the library computes and averages the values (juliaelm_pack), each rank writes its own
  ! cells (pio_write_darray), and the library never opens a file.
  !
  ! h0, ELM's tape 1: the cell means of the fields juliaelm_names('h0') lists (the
  ! namelist's hist_fincl1 and hist_empty_htapes choose them, as in ELM), averaged over
  ! each interval: a month (hist_nhtfrq = 0), -hist_nhtfrq hours (< 0) or hist_nhtfrq
  ! steps (> 0); hist_mfilt records per file. As ELM's histFileMod: on the whole grid
  ! (lndgrid when it is one row, else lon and lat), fill value 1e36 off land and where a
  ! cell holds no value, time in days since the start date, a record of step 0 alone on a
  ! tape that is not monthly, and files named <case>.juliaelm.h0.<date>.nc after the month
  ! of their first record (monthly) or the end of their first record.
  !
  ! h1: JuliaELM's tape of each land cell's subgrid values after a step (every hist_nsteps
  ! steps, or at the start of each month with hist_monthly), the file JuliaELM's own
  ! add_history writes for hosts without PIO: cell, lat, lon and the plant types and
  ! weights of the patches, then each variable of juliaelm_names('history') by its values
  ! (juliaelm_names('history_dims')), cell and time.
  !
  ! The running sums of h0 are part of JuliaELM's restart; a continued run opens new files.
  !-----------------------------------------------------------------------

  use shr_kind_mod  , only : r8 => shr_kind_r8, CL => shr_kind_CL
  use shr_sys_mod   , only : shr_sys_abort
  use shr_const_mod , only : SHR_CONST_REARTH
  use iso_c_binding , only : c_null_char
  use juliaelm_mod     , only : juliaelm_pack
  use juliaelmDecompMod, only : iosys, iotype, ioformat, ncell_file, iod, cell_iodesc, CELL_FIRST, &
                             VALUE_FIRST, library_names, library_sizes, check_pio
  use pio

  implicit none
  save
  private

  public :: juliaelm_hist_init, juliaelm_hist_step, juliaelm_hist_final

  real(r8), parameter :: FILL = 1.0e36_r8
  integer , parameter :: CUMDAYS(12) = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]

  type :: tape_t
     type(file_desc_t) :: file
     logical :: open = .false.
     integer :: nrec = 0
     character(len=CL) :: path = ' '
     type(var_desc_t) :: v_time, v_bounds, v_mcdate, v_mcsec, v_mdcur, v_mscur, v_nstep
     type(var_desc_t), allocatable :: vars(:)
  end type tape_t

  type(tape_t) :: h0, h1
  character(len=CL) :: case_name
  integer  :: dtime, base_ymd, npatch
  real(r8) :: base_days

  ! The grid and this rank's cells in it
  integer :: ni, nj
  integer, allocatable :: cells(:)
  real(r8), allocatable :: lon_g(:), lat_g(:), area_g(:), frac_g(:), mask_g(:)

  ! h0: fields, their units, long names, level dimension ('-': none), levels; output
  integer :: nhtfrq = 0, mfilt = 1
  character(len=64) , allocatable :: f_name(:), f_level(:)
  character(len=256), allocatable :: f_units(:), f_long(:)
  integer, allocatable :: f_nlev(:)
  integer :: nlevdim = 0
  character(len=64) :: levdim_name(4)
  integer :: levdim_n(4)
  type(io_desc_t) :: levdim_iod(4)    ! grid decompositions of 1 value and of each level dimension

  ! h1: variables, their dimensions ('-': one value) and sizes
  integer :: h1_every = 0
  logical :: h1_monthly = .false.
  character(len=64), allocatable :: v_name(:), v_dim(:)
  integer, allocatable :: v_size(:)

contains

  !-----------------------------------------------------------------------
  subroutine juliaelm_hist_init(case, step_seconds, start_ymd, hist_nhtfrq, hist_mfilt, hist_nsteps, &
       hist_monthly, grid_ni, grid_nj, lon, lat, area, frac, mask, my_cells, patches)
    !
    ! After juliaelm_build. lon, lat, area (radians^2), frac and mask: of the whole grid;
    ! my_cells: this rank's land cells in it; patches: the most patches of a cell.
    !
    character(len=*), intent(in) :: case
    integer         , intent(in) :: step_seconds, start_ymd, hist_nhtfrq, hist_mfilt, hist_nsteps
    logical         , intent(in) :: hist_monthly
    integer         , intent(in) :: grid_ni, grid_nj
    real(r8)        , intent(in) :: lon(:), lat(:), area(:), frac(:), mask(:)
    integer         , intent(in) :: my_cells(:)
    integer         , intent(in) :: patches
    integer :: k

    case_name = case
    dtime = step_seconds
    base_ymd = start_ymd
    base_days = days_of(start_ymd, 0)
    nhtfrq = hist_nhtfrq
    mfilt = hist_mfilt
    h1_every = hist_nsteps
    h1_monthly = hist_monthly
    npatch = patches
    ni = grid_ni
    nj = grid_nj
    cells = my_cells
    lon_g = lon
    lat_g = lat
    area_g = area
    frac_g = frac
    mask_g = mask
    if (mfilt < 1) call shr_sys_abort('JuliaELM: hist_mfilt must be at least 1')
    if (nhtfrq < 0) then
       if (mod(-nhtfrq*3600, dtime) /= 0) call shr_sys_abort('JuliaELM: -hist_nhtfrq hours must be whole steps')
    end if

    call split(library_names('h0'), f_name)
    call split(library_names('h0_levels'), f_level)
    call split_long(library_names('h0_units'), f_units)
    call split_long(library_names('h0_long_names'), f_long)
    call library_sizes('h0', size(f_name), f_nlev)
    if (size(f_level) /= size(f_name) .or. size(f_units) /= size(f_name) .or. size(f_long) /= size(f_name)) &
         call shr_sys_abort('JuliaELM: the library describes its h0 fields inconsistently')
    nlevdim = 1
    levdim_name(1) = '-'
    levdim_n(1) = 1
    do k = 1, size(f_name)
       if (levdim(f_level(k), f_nlev(k)) == 0) then
          nlevdim = nlevdim + 1
          if (nlevdim > size(levdim_name)) call shr_sys_abort('JuliaELM: too many h0 level dimensions')
          levdim_name(nlevdim) = f_level(k)
          levdim_n(nlevdim) = f_nlev(k)
       end if
    end do
    if (size(f_name) > 0) then
       do k = 1, nlevdim
          call grid_iodesc(levdim_n(k), levdim_iod(k))
       end do
    end if

    call split(library_names('history'), v_name)
    call split(library_names('history_dims'), v_dim)
    call library_sizes('history', size(v_name), v_size)

  end subroutine juliaelm_hist_init

  !-----------------------------------------------------------------------
  subroutine juliaelm_hist_step(nstep, ymd, tod)
    !
    ! After each step, which ends at date ymd and second tod.
    !
    integer, intent(in) :: nstep, ymd, tod
    logical :: due

    if (size(f_name) > 0) then
       if (nhtfrq == 0) then
          due = nstep > 0 .and. mod(ymd, 100) == 1 .and. tod == 0
       else if (nhtfrq < 0) then
          due = mod(int(nstep, 8)*dtime, int(-nhtfrq, 8)*3600) == 0
       else
          due = mod(nstep, nhtfrq) == 0
       end if
       if (due) call write_h0(nstep, ymd, tod)
    end if

    if (h1_monthly) then
       due = nstep > 0 .and. mod(ymd, 100) == 1 .and. tod == 0
    else
       due = h1_every > 0
       if (due) due = mod(nstep, h1_every) == 0
    end if
    if (due) call write_h1(nstep, ymd, tod)

  end subroutine juliaelm_hist_step

  !-----------------------------------------------------------------------
  subroutine juliaelm_hist_final()
    if (h0%open) call pio_closefile(h0%file)
    if (h1%open) call pio_closefile(h1%file)
    h0%open = .false.
    h1%open = .false.
  end subroutine juliaelm_hist_final

  !-----------------------------------------------------------------------
  subroutine write_h0(nstep, ymd, tod)

    integer, intent(in) :: nstep, ymd, tod
    real(r8), allocatable :: data(:,:), buf(:)
    real(r8) :: t1, t0
    integer :: k, l, at, n, status, ncell

    ncell = size(cells)
    allocate(data(sum(f_nlev), ncell))
    if (juliaelm_pack('h0'//c_null_char, data, size(data)) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in pack h0; its backtrace is in the e3sm log')

    t1 = days_of(ymd, tod)
    if (nstep == 0) then
       t0 = t1 - real(dtime, r8)/86400.0_r8
    else if (nhtfrq < 0) then
       t0 = t1 - real(-nhtfrq, r8)/24.0_r8
    else if (nhtfrq > 0) then
       t0 = t1 - real(nhtfrq, r8)*real(dtime, r8)/86400.0_r8
    else
       t0 = max(days_of(previous_month(ymd), 0), base_days)
    end if
    if (.not. h0%open) call open_h0(ymd, tod, t0)
    h0%nrec = h0%nrec + 1
    call put_time(h0, nstep, ymd, tod, t0, t1)

    at = 0
    do k = 1, size(f_name)
       n = f_nlev(k)
       allocate(buf(ncell*n))
       do l = 1, n
          buf((l-1)*ncell+1 : l*ncell) = data(at+l, :)
       end do
       where (buf /= buf) buf = FILL    ! NaN: no value
       call pio_setframe(h0%file, h0%vars(k), int(h0%nrec, PIO_OFFSET_KIND))
       call pio_write_darray(h0%file, h0%vars(k), levdim_iod(levdim(f_level(k), n)), buf, status, fillval=FILL)
       call check_pio(status, h0%path, f_name(k))
       deallocate(buf)
       at = at + n
    end do
    call pio_syncfile(h0%file)
    if (h0%nrec == mfilt) then
       call pio_closefile(h0%file)
       h0%open = .false.
    end if

  end subroutine write_h0

  !-----------------------------------------------------------------------
  subroutine open_h0(ymd, tod, t0)
    !
    ! A new h0 file, for a first record that ends at ymd, tod and starts at t0 [days].
    !
    integer , intent(in) :: ymd, tod
    real(r8), intent(in) :: t0
    character(len=16) :: date
    character(len=64) :: units
    type(var_desc_t) :: v_lon, v_lat, v_area, v_frac, v_mask
    integer :: grid(2), ngriddim, time_dim, bounds_dim, lev(4), k, y, m, d, start

    if (nhtfrq == 0) then
       start = ymd_of(t0)
       write(date,'(i4.4,"-",i2.2)') start/10000, mod(start/100, 100)
    else
       write(date,'(i4.4,2("-",i2.2),"-",i5.5)') ymd/10000, mod(ymd/100, 100), mod(ymd, 100), tod
    end if
    h0%path = trim(case_name)//'.juliaelm.h0.'//trim(date)//'.nc'
    h0%nrec = 0
    associate (f => h0%file, p => h0%path)
      call check_pio(pio_createfile(iosys, f, iotype, trim(p), ior(PIO_CLOBBER, ioformat)), p, 'create')
      call check_pio(pio_put_att(f, PIO_GLOBAL, 'source', 'JuliaELM'), p, 'source')
      call check_pio(pio_put_att(f, PIO_GLOBAL, 'case_id', trim(case_name)), p, 'case_id')
      call check_pio(pio_put_att(f, PIO_GLOBAL, 'title', 'JuliaELM history file: cell means'), p, 'title')
      if (nj == 1) then
         ngriddim = 1
         call check_pio(pio_def_dim(f, 'lndgrid', ni, grid(1)), p, 'lndgrid')
      else
         ngriddim = 2
         call check_pio(pio_def_dim(f, 'lon', ni, grid(1)), p, 'lon')
         call check_pio(pio_def_dim(f, 'lat', nj, grid(2)), p, 'lat')
      end if
      do k = 2, nlevdim
         call check_pio(pio_def_dim(f, trim(levdim_name(k)), levdim_n(k), lev(k)), p, levdim_name(k))
      end do
      call check_pio(pio_def_dim(f, 'time', PIO_UNLIMITED, time_dim), p, 'time')
      call check_pio(pio_def_dim(f, 'hist_interval', 2, bounds_dim), p, 'hist_interval')

      y = base_ymd/10000
      m = mod(base_ymd/100, 100)
      d = mod(base_ymd, 100)
      write(units,'("days since ",i4.4,2("-",i2.2)," 00:00:00")') y, m, d
      call define_time(h0, f, p, time_dim, bounds_dim, units)
      if (ngriddim == 1) then
         call coordinate(f, p, 'lon', grid(1:1), 'coordinate longitude', 'degrees_east', v_lon)
         call coordinate(f, p, 'lat', grid(1:1), 'coordinate latitude', 'degrees_north', v_lat)
      else
         call coordinate(f, p, 'lon', grid(1:1), 'coordinate longitude', 'degrees_east', v_lon)
         call coordinate(f, p, 'lat', grid(2:2), 'coordinate latitude', 'degrees_north', v_lat)
      end if
      call coordinate(f, p, 'area', grid(1:ngriddim), 'grid cell areas', 'km^2', v_area)
      call coordinate(f, p, 'landfrac', grid(1:ngriddim), 'land fraction', 'unitless', v_frac)
      call check_pio(pio_def_var(f, 'landmask', PIO_INT, grid(1:ngriddim), v_mask), p, 'landmask')
      call check_pio(pio_put_att(f, v_mask, 'long_name', 'land/ocean mask (0.=ocean and 1.=land)'), p, 'landmask')

      if (allocated(h0%vars)) deallocate(h0%vars)
      allocate(h0%vars(size(f_name)))
      do k = 1, size(f_name)
         if (f_nlev(k) == 1) then
            call check_pio(pio_def_var(f, trim(f_name(k)), PIO_DOUBLE, [grid(1:ngriddim), time_dim], &
                 h0%vars(k)), p, f_name(k))
         else
            call check_pio(pio_def_var(f, trim(f_name(k)), PIO_DOUBLE, &
                 [grid(1:ngriddim), lev(levdim(f_level(k), f_nlev(k))), time_dim], h0%vars(k)), p, f_name(k))
         end if
         call check_pio(pio_put_att(f, h0%vars(k), 'long_name', trim(f_long(k))), p, f_name(k))
         call check_pio(pio_put_att(f, h0%vars(k), 'units', trim(f_units(k))), p, f_name(k))
         call check_pio(pio_put_att(f, h0%vars(k), 'cell_methods', 'time: mean'), p, f_name(k))
         call check_pio(pio_put_att(f, h0%vars(k), '_FillValue', FILL), p, f_name(k))
         call check_pio(pio_put_att(f, h0%vars(k), 'missing_value', FILL), p, f_name(k))
      end do
      call check_pio(pio_enddef(f), p, 'enddef')

      ! The grid, the same on every rank
      if (ngriddim == 1) then
         call check_pio(pio_put_var(f, v_lon, lon_g), p, 'lon')
         call check_pio(pio_put_var(f, v_lat, lat_g), p, 'lat')
         call check_pio(pio_put_var(f, v_area, area_g*(SHR_CONST_REARTH*1.0e-3_r8)**2), p, 'area')
         call check_pio(pio_put_var(f, v_frac, frac_g), p, 'landfrac')
         call check_pio(pio_put_var(f, v_mask, nint(mask_g)), p, 'landmask')
      else
         call check_pio(pio_put_var(f, v_lon, lon_g(1:ni)), p, 'lon')
         call check_pio(pio_put_var(f, v_lat, lat_g(1:ni*nj:ni)), p, 'lat')
         call check_pio(pio_put_var(f, v_area, reshape(area_g*(SHR_CONST_REARTH*1.0e-3_r8)**2, [ni, nj])), &
              p, 'area')
         call check_pio(pio_put_var(f, v_frac, reshape(frac_g, [ni, nj])), p, 'landfrac')
         call check_pio(pio_put_var(f, v_mask, reshape(nint(mask_g), [ni, nj])), p, 'landmask')
      end if
    end associate
    h0%open = .true.

  end subroutine open_h0

  !-----------------------------------------------------------------------
  subroutine write_h1(nstep, ymd, tod)

    integer, intent(in) :: nstep, ymd, tod
    real(r8), allocatable :: data(:,:), buf(:,:)
    integer :: v, at, status, ncell

    ncell = size(cells)
    allocate(data(sum(v_size), ncell))
    if (juliaelm_pack('history'//c_null_char, data, size(data)) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in pack history; its backtrace is in the e3sm log')
    if (.not. h1%open) call open_h1(ymd, tod)
    h1%nrec = h1%nrec + 1
    call put_time(h1, nstep, ymd, tod)
    at = 0
    do v = 1, size(v_name)
       call pio_setframe(h1%file, h1%vars(v), int(h1%nrec, PIO_OFFSET_KIND))
       buf = data(at+1:at+v_size(v), :)
       if (v_size(v) == 1) then
          call pio_write_darray(h1%file, h1%vars(v), iod(cell_iodesc(PIO_DOUBLE, 1, CELL_FIRST)), &
               buf(1, :), status)
       else
          call pio_write_darray(h1%file, h1%vars(v), iod(cell_iodesc(PIO_DOUBLE, v_size(v), VALUE_FIRST)), &
               buf, status)
       end if
       call check_pio(status, h1%path, v_name(v))
       at = at + v_size(v)
    end do
    call pio_syncfile(h1%file)

  end subroutine write_h1

  !-----------------------------------------------------------------------
  subroutine open_h1(ymd, tod)

    integer, intent(in) :: ymd, tod
    character(len=16) :: date
    type(var_desc_t) :: v_cell, v_lat, v_lon, v_ptype, v_pweight
    real(r8), allocatable :: patches(:,:)
    integer :: cell_dim, time_dim, patch_dim, dims(16), ndim, d, v, status
    character(len=64) :: dim_name(16)

    allocate(patches(2*npatch, size(cells)))
    if (juliaelm_pack('patches'//c_null_char, patches, size(patches)) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in pack patches; its backtrace is in the e3sm log')
    write(date,'(i4.4,2("-",i2.2),"-",i5.5)') ymd/10000, mod(ymd/100, 100), mod(ymd, 100), tod
    h1%path = trim(case_name)//'.juliaelm.h1.'//trim(date)//'.nc'
    h1%nrec = 0
    associate (f => h1%file, p => h1%path)
      call check_pio(pio_createfile(iosys, f, iotype, trim(p), ior(PIO_CLOBBER, ioformat)), p, 'create')
      call check_pio(pio_put_att(f, PIO_GLOBAL, 'source', 'JuliaELM'), p, 'source')
      call check_pio(pio_put_att(f, PIO_GLOBAL, 'case', trim(case_name)), p, 'case')
      call check_pio(pio_def_dim(f, 'cell', ncell_file, cell_dim), p, 'cell')
      call check_pio(pio_def_dim(f, 'time', PIO_UNLIMITED, time_dim), p, 'time')
      call check_pio(pio_def_dim(f, 'patch', npatch, patch_dim), p, 'patch')
      ndim = 1
      dim_name(1) = 'patch'
      dims(1) = patch_dim
      call check_pio(pio_def_var(f, 'cell', PIO_INT, [cell_dim], v_cell), p, 'cell')
      call check_pio(pio_put_att(f, v_cell, 'long_name', 'index in the host grid, from 1'), p, 'cell')
      call check_pio(pio_def_var(f, 'lat', PIO_DOUBLE, [cell_dim], v_lat), p, 'lat')
      call check_pio(pio_put_att(f, v_lat, 'units', 'degrees_north'), p, 'lat')
      call check_pio(pio_def_var(f, 'lon', PIO_DOUBLE, [cell_dim], v_lon), p, 'lon')
      call check_pio(pio_put_att(f, v_lon, 'units', 'degrees_east'), p, 'lon')
      call check_pio(pio_def_var(f, 'mcdate', PIO_INT, [time_dim], h1%v_mcdate), p, 'mcdate')
      call check_pio(pio_put_att(f, h1%v_mcdate, 'long_name', 'date at the end of the step'), p, 'mcdate')
      call check_pio(pio_def_var(f, 'mcsec', PIO_INT, [time_dim], h1%v_mcsec), p, 'mcsec')
      call check_pio(pio_put_att(f, h1%v_mcsec, 'long_name', 'seconds of the day'), p, 'mcsec')
      call check_pio(pio_def_var(f, 'nstep', PIO_INT, [time_dim], h1%v_nstep), p, 'nstep')
      call check_pio(pio_def_var(f, 'patch_type', PIO_DOUBLE, [patch_dim, cell_dim], v_ptype), p, 'patch_type')
      call check_pio(pio_put_att(f, v_ptype, 'long_name', 'plant type, 0 = bare, -1 = none'), p, 'patch_type')
      call check_pio(pio_def_var(f, 'patch_weight', PIO_DOUBLE, [patch_dim, cell_dim], v_pweight), p, &
           'patch_weight')
      call check_pio(pio_put_att(f, v_pweight, 'long_name', 'share of the soil column'), p, 'patch_weight')
      if (allocated(h1%vars)) deallocate(h1%vars)
      allocate(h1%vars(size(v_name)))
      do v = 1, size(v_name)
         if (v_size(v) == 1) then
            call check_pio(pio_def_var(f, trim(v_name(v)), PIO_DOUBLE, [cell_dim, time_dim], h1%vars(v)), &
                 p, v_name(v))
            cycle
         end if
         d = findloc(dim_name(1:ndim), v_dim(v), 1)
         if (d == 0) then
            ndim = ndim + 1
            if (ndim > size(dims)) call shr_sys_abort('JuliaELM: too many h1 dimensions')
            d = ndim
            dim_name(d) = v_dim(v)
            call check_pio(pio_def_dim(f, trim(v_dim(v)), v_size(v), dims(d)), p, v_dim(v))
         end if
         call check_pio(pio_def_var(f, trim(v_name(v)), PIO_DOUBLE, [dims(d), cell_dim, time_dim], &
              h1%vars(v)), p, v_name(v))
      end do
      call check_pio(pio_enddef(f), p, 'enddef')

      call pio_write_darray(f, v_cell, iod(cell_iodesc(PIO_INT, 1, CELL_FIRST)), cells, status)
      call check_pio(status, p, 'cell')
      call pio_write_darray(f, v_lat, iod(cell_iodesc(PIO_DOUBLE, 1, CELL_FIRST)), lat_g(cells), status)
      call check_pio(status, p, 'lat')
      call pio_write_darray(f, v_lon, iod(cell_iodesc(PIO_DOUBLE, 1, CELL_FIRST)), lon_g(cells), status)
      call check_pio(status, p, 'lon')
      call pio_write_darray(f, v_ptype, iod(cell_iodesc(PIO_DOUBLE, npatch, VALUE_FIRST)), &
           patches(1:npatch, :), status)
      call check_pio(status, p, 'patch_type')
      call pio_write_darray(f, v_pweight, iod(cell_iodesc(PIO_DOUBLE, npatch, VALUE_FIRST)), &
           patches(npatch+1:2*npatch, :), status)
      call check_pio(status, p, 'patch_weight')
    end associate
    h1%open = .true.

  end subroutine open_h1

  !-----------------------------------------------------------------------
  subroutine define_time(t, f, p, time_dim, bounds_dim, units)
    !
    ! ELM's time variables of a tape.
    !
    type(tape_t)     , intent(inout) :: t
    type(file_desc_t), intent(inout) :: f
    character(len=*) , intent(in)    :: p, units
    integer          , intent(in)    :: time_dim, bounds_dim

    call check_pio(pio_def_var(f, 'time', PIO_DOUBLE, [time_dim], t%v_time), p, 'time')
    call check_pio(pio_put_att(f, t%v_time, 'long_name', 'time'), p, 'time')
    call check_pio(pio_put_att(f, t%v_time, 'units', trim(units)), p, 'time')
    call check_pio(pio_put_att(f, t%v_time, 'calendar', 'noleap'), p, 'time')
    call check_pio(pio_put_att(f, t%v_time, 'bounds', 'time_bounds'), p, 'time')
    call check_pio(pio_def_var(f, 'mcdate', PIO_INT, [time_dim], t%v_mcdate), p, 'mcdate')
    call check_pio(pio_put_att(f, t%v_mcdate, 'long_name', 'current date (YYYYMMDD)'), p, 'mcdate')
    call check_pio(pio_def_var(f, 'mcsec', PIO_INT, [time_dim], t%v_mcsec), p, 'mcsec')
    call check_pio(pio_put_att(f, t%v_mcsec, 'long_name', 'current seconds of current date'), p, 'mcsec')
    call check_pio(pio_put_att(f, t%v_mcsec, 'units', 's'), p, 'mcsec')
    call check_pio(pio_def_var(f, 'mdcur', PIO_INT, [time_dim], t%v_mdcur), p, 'mdcur')
    call check_pio(pio_put_att(f, t%v_mdcur, 'long_name', 'current day (from base day)'), p, 'mdcur')
    call check_pio(pio_def_var(f, 'mscur', PIO_INT, [time_dim], t%v_mscur), p, 'mscur')
    call check_pio(pio_put_att(f, t%v_mscur, 'long_name', 'current seconds of current day'), p, 'mscur')
    call check_pio(pio_def_var(f, 'nstep', PIO_INT, [time_dim], t%v_nstep), p, 'nstep')
    call check_pio(pio_put_att(f, t%v_nstep, 'long_name', 'time step'), p, 'nstep')
    call check_pio(pio_def_var(f, 'time_bounds', PIO_DOUBLE, [bounds_dim, time_dim], t%v_bounds), p, &
         'time_bounds')
    call check_pio(pio_put_att(f, t%v_bounds, 'long_name', 'history time interval endpoints'), p, 'time_bounds')

  end subroutine define_time

  !-----------------------------------------------------------------------
  subroutine put_time(t, nstep, ymd, tod, t0, t1)
    !
    ! The time variables of record t%nrec; h1 has only mcdate, mcsec and nstep.
    !
    type(tape_t), intent(inout) :: t
    integer     , intent(in)    :: nstep, ymd, tod
    real(r8)    , intent(in), optional :: t0, t1
    integer :: r, whole

    r = t%nrec
    call check_pio(pio_put_var(t%file, t%v_mcdate, [r], ymd), t%path, 'mcdate')
    call check_pio(pio_put_var(t%file, t%v_mcsec, [r], tod), t%path, 'mcsec')
    call check_pio(pio_put_var(t%file, t%v_nstep, [r], nstep), t%path, 'nstep')
    if (.not. present(t1)) return
    whole = int(t1 - base_days + 1.0e-9_r8)
    call check_pio(pio_put_var(t%file, t%v_time, [r], t1 - base_days), t%path, 'time')
    call check_pio(pio_put_var(t%file, t%v_bounds, [1, r], [2, 1], &
         reshape([t0 - base_days, t1 - base_days], [2, 1])), t%path, 'time_bounds')
    call check_pio(pio_put_var(t%file, t%v_mdcur, [r], whole), t%path, 'mdcur')
    call check_pio(pio_put_var(t%file, t%v_mscur, [r], nint((t1 - base_days - whole)*86400.0_r8)), &
         t%path, 'mscur')

  end subroutine put_time

  !-----------------------------------------------------------------------
  subroutine coordinate(f, p, name, dims, long_name, units, v)
    type(file_desc_t), intent(inout) :: f
    character(len=*) , intent(in)    :: p, name, long_name, units
    integer          , intent(in)    :: dims(:)
    type(var_desc_t) , intent(out)   :: v
    call check_pio(pio_def_var(f, name, PIO_DOUBLE, dims, v), p, name)
    call check_pio(pio_put_att(f, v, 'long_name', long_name), p, name)
    call check_pio(pio_put_att(f, v, 'units', units), p, name)
    call check_pio(pio_put_att(f, v, '_FillValue', FILL), p, name)
    call check_pio(pio_put_att(f, v, 'missing_value', FILL), p, name)
  end subroutine coordinate

  !-----------------------------------------------------------------------
  subroutine grid_iodesc(n, desc)
    !
    ! This rank's cells, n values each, of a variable on the whole grid (then n levels).
    !
    integer        , intent(in)  :: n
    type(io_desc_t), intent(out) :: desc
    integer(PIO_OFFSET_KIND), allocatable :: compdof(:)
    integer :: k, l, ncell

    ncell = size(cells)
    allocate(compdof(ncell*n))
    do l = 1, n
       do k = 1, ncell
          compdof((l-1)*ncell + k) = int(l-1, PIO_OFFSET_KIND)*int(ni, PIO_OFFSET_KIND)*int(nj, PIO_OFFSET_KIND) &
               + int(cells(k), PIO_OFFSET_KIND)
       end do
    end do
    if (nj == 1) then
       if (n == 1) then
          call pio_initdecomp(iosys, PIO_DOUBLE, [ni], compdof, desc)
       else
          call pio_initdecomp(iosys, PIO_DOUBLE, [ni, n], compdof, desc)
       end if
    else
       if (n == 1) then
          call pio_initdecomp(iosys, PIO_DOUBLE, [ni, nj], compdof, desc)
       else
          call pio_initdecomp(iosys, PIO_DOUBLE, [ni, nj, n], compdof, desc)
       end if
    end if

  end subroutine grid_iodesc

  !-----------------------------------------------------------------------
  integer function levdim(name, n)
    !
    ! Index of the level dimension `name` ('-': none) of n levels; 0 if not yet known.
    !
    character(len=*), intent(in) :: name
    integer         , intent(in) :: n
    do levdim = 1, nlevdim
       if (trim(levdim_name(levdim)) == trim(name)) then
          if (levdim_n(levdim) /= n) call shr_sys_abort('JuliaELM: h0 level dimension '//trim(name)// &
               ' with two sizes')
          return
       end if
    end do
    levdim = 0
  end function levdim

  !-----------------------------------------------------------------------
  real(r8) function days_of(ymd, tod)
    !
    ! Days since 0001-01-01 00:00 of the noleap calendar.
    !
    integer, intent(in) :: ymd, tod
    days_of = 365.0_r8*real(ymd/10000 - 1, r8) + real(CUMDAYS(mod(ymd/100, 100)) + mod(ymd, 100) - 1, r8) + &
         real(tod, r8)/86400.0_r8
  end function days_of

  !-----------------------------------------------------------------------
  integer function ymd_of(days)
    !
    ! The date of `days` since 0001-01-01 (noleap).
    !
    real(r8), intent(in) :: days
    integer :: whole, y, m, d
    whole = int(days + 1.0e-9_r8)
    y = whole/365 + 1
    d = mod(whole, 365)
    do m = 12, 1, -1
       if (CUMDAYS(m) <= d) exit
    end do
    ymd_of = y*10000 + m*100 + d - CUMDAYS(m) + 1
  end function ymd_of

  !-----------------------------------------------------------------------
  integer function previous_month(ymd)
    !
    ! The first day of the month before that of ymd.
    !
    integer, intent(in) :: ymd
    integer :: y, m
    y = ymd/10000
    m = mod(ymd/100, 100) - 1
    if (m == 0) then
       y = y - 1
       m = 12
    end if
    previous_month = y*10000 + m*100 + 1
  end function previous_month

  !-----------------------------------------------------------------------
  subroutine split(names, list)
    ! 'a:b:c' -> ['a', 'b', 'c']
    character(len=*)              , intent(in)  :: names
    character(len=64), allocatable, intent(out) :: list(:)
    character(len=256), allocatable :: long(:)
    call split_long(names, long)
    allocate(list(size(long)))
    list = long
  end subroutine split

  !-----------------------------------------------------------------------
  subroutine split_long(names, list)
    character(len=*)               , intent(in)  :: names
    character(len=256), allocatable, intent(out) :: list(:)
    integer :: n, first, last, k

    n = 0
    if (len(names) > 0) n = count([(names(k:k) == ':', k = 1, len(names))]) + 1
    allocate(list(n))
    first = 1
    do k = 1, n
       last = index(names(first:), ':')
       if (last == 0) then
          list(k) = names(first:)
       else
          list(k) = names(first:first+last-2)
          first = first + last
       end if
    end do
  end subroutine split_long

end module juliaelmHistMod

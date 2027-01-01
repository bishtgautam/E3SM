module juliaelmMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! The parts of JuliaELM that belong to E3SM: namelist, domain, decomposition, the
  ! input files (juliaelmInputMod: read with PIO, each rank its own cells, as kELM's
  ! wrappers do), restart (juliaelmRestMod) and history (juliaelmHistMod), all with PIO across
  ! ranks: the library never opens a file in E3SM. The land model itself is Julia (the JuliaELM
  ! package in external_models/juliaELM), reached through its Fortran bindings
  ! juliaelm_mod (external_models/juliaELM/include/juliaelm_mod.F90).
  !
  ! Structured after components/jelm's jelmMod.F90.
  !-----------------------------------------------------------------------

  use shr_kind_mod , only : r8 => shr_kind_r8, CL => shr_kind_CL, CXX => shr_kind_CXX
  use shr_sys_mod  , only : shr_sys_abort, shr_sys_flush
  use shr_pio_mod  , only : shr_pio_getiosys, shr_pio_getiotype
  use iso_c_binding, only : c_null_char
  use juliaelm_mod
  use juliaelmInputMod, only : juliaelm_read_inputs, juliaelm_read_finidat
  use juliaelmDecompMod, only : decomp_init
  use juliaelmRestMod , only : juliaelm_rest_write, juliaelm_rest_read
  use juliaelmHistMod , only : juliaelm_hist_init, juliaelm_hist_step, juliaelm_hist_final
  use pio
  use mpi

  implicit none
  save
  private

  public :: juliaelm_lnd_init, juliaelm_lnd_run, juliaelm_lnd_final
  public :: juliaelm_write_restart, juliaelm_read_restart, juliaelm_lnd_open_history

  logical , public :: masterproc = .false.
  integer , public :: mpicom_lnd, iam, npes
  integer , public :: iulog = 6

  ! Domain file, whole grid: degrees, radians^2, 0 or 1, land fraction
  integer , public :: ni = 0, nj = 0
  real(r8), public, allocatable :: lon_g(:), lat_g(:), area_g(:), mask_g(:), frac_g(:)

  ! Land cells of this rank: index in the whole grid, from 1
  integer , public :: ncell = 0
  integer , public, allocatable :: cells(:)

  integer :: ncell_all = 0             ! land cells of all ranks
  integer, allocatable :: counts(:), starts(:)
  integer, allocatable :: positions(:) ! of this rank's cells among all land cells, by grid index
  integer :: npatch, nrestart, nhistory  ! patches by cell, and values by cell
  integer :: hist_nsteps = 48          ! h1 tape (juliaelmHistMod)
  logical :: hist_monthly = .false.
  integer :: hist_nhtfrq = 0, hist_mfilt = 1   ! h0 tape
  integer :: start_ymd_run = 0, dtime_run = 0
  character(len=CL) :: case_name

contains

  !-----------------------------------------------------------------------
  subroutine juliaelm_lnd_init(inst_name, case, dtime, start_ymd, continues, x2l_names, l2x_names)
    !
    ! Read the namelist and domain, share out the land cells, start Julia and the
    ! model (cold). If this run continues, its restart file is read later.
    !
    character(len=*), intent(in) :: inst_name, case
    integer         , intent(in) :: dtime, start_ymd
    logical         , intent(in) :: continues
    character(len=*), intent(in) :: x2l_names, l2x_names

    character(len=CL)  :: fatmlndfrc, fsurdat, paramfile, fsnowoptics, fsnowaging
    character(len=CL)  :: finidat, juliaelm_path, juliaelm_depot
    real(r8)           :: co2_ppmv
    logical            :: use_top_solar_rad, use_finetop_rad
    logical            :: use_soil_freezing_fix, use_lake_snow_sublimation_fix, use_frost_dew_roundoff_fix, use_modified_infil
    logical            :: use_all_plant_types
    character(len=CXX) :: options
    character(len=64)  :: numbers(6)
    character(len=64)  :: hist_fincl1(200)
    character(len=CXX) :: fields
    logical            :: hist_empty_htapes, use_gpu
    integer :: unit, ierr, mine, kinds, all_kinds, k, comm_node, node_rank
    namelist /juliaelm_inparm/ fatmlndfrc, fsurdat, paramfile, fsnowoptics, fsnowaging, &
         co2_ppmv, hist_nsteps, hist_monthly, finidat, juliaelm_path, juliaelm_depot, use_top_solar_rad, &
         use_finetop_rad, use_soil_freezing_fix, use_lake_snow_sublimation_fix, &
         use_frost_dew_roundoff_fix, use_modified_infil, use_all_plant_types, hist_fincl1, hist_empty_htapes, hist_nhtfrq, &
         hist_mfilt, use_gpu

    case_name = case
    finidat = ' '
    fsurdat = ' '
    juliaelm_depot = ' '
    use_top_solar_rad = .false.
    use_finetop_rad = .false.
    use_soil_freezing_fix = .false.
    use_lake_snow_sublimation_fix = .false.
    use_frost_dew_roundoff_fix = .false.
    use_modified_infil = .false.
    use_all_plant_types = .false.
    hist_fincl1 = ' '
    hist_empty_htapes = .false.
    use_gpu = .false.
    start_ymd_run = start_ymd
    dtime_run = dtime

    ! Every rank reads the small file itself.
    open(newunit=unit, file='lnd_in', status='old', action='read', iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('JuliaELM: cannot open lnd_in')
    read(unit, nml=juliaelm_inparm, iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('JuliaELM: cannot read juliaelm_inparm in lnd_in')
    close(unit)

    if (use_gpu) then   ! the h1 tape is only written from the CPU
       hist_nsteps = 0
       hist_monthly = .false.
    end if
    ! Ranks of a node take its GPUs in turn.
    call mpi_comm_split_type(mpicom_lnd, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, comm_node, ierr)
    call mpi_comm_rank(comm_node, node_rank, ierr)
    call mpi_comm_free(comm_node, ierr)

    if (continues) finidat = ' '  ! the state comes from the restart file of this run

    call read_domain(inst_name, fatmlndfrc)
    call decompose()
    call decomp_init(inst_name, ncell_all, positions)

    if (masterproc) then
       write(iulog,*) 'JuliaELM: package      = ', trim(juliaelm_path)
       write(iulog,*) 'JuliaELM: depot        = ', trim(juliaelm_depot)
       write(iulog,*) 'JuliaELM: surface data = ', trim(fsurdat)
       write(iulog,*) 'JuliaELM: land cells   = ', ncell_all, ' of ', ni*nj, ' on ', npes, ' ranks'
       if (finidat /= ' ') write(iulog,*) 'JuliaELM: starts from  = ', trim(finidat)
       if (use_gpu) write(iulog,*) 'JuliaELM: steps on GPUs (use_gpu), no h1 tape'
       if (use_top_solar_rad) write(iulog,*) 'JuliaELM: TOP          = on (use_top_solar_rad)'
       if (use_finetop_rad)   write(iulog,*) 'JuliaELM: fineTOP      = on (use_finetop_rad)'
       if (use_soil_freezing_fix)         write(iulog,*) 'JuliaELM: use_soil_freezing_fix = on'
       if (use_lake_snow_sublimation_fix) write(iulog,*) 'JuliaELM: use_lake_snow_sublimation_fix = on'
       if (use_frost_dew_roundoff_fix)    write(iulog,*) 'JuliaELM: use_frost_dew_roundoff_fix = on'
       if (use_modified_infil)            write(iulog,*) 'JuliaELM: use_modified_infil = on'
       if (use_all_plant_types)           write(iulog,*) 'JuliaELM: use_all_plant_types = on'
       call shr_sys_flush(iulog)
    end if

    fields = ' '
    do k = 1, size(hist_fincl1)
       if (hist_fincl1(k) /= ' ') fields = trim(fields)//','//trim(adjustl(hist_fincl1(k)))
    end do
    write(numbers(1),'(es24.16)') co2_ppmv
    write(numbers(2),'(i0)') dtime
    write(numbers(3),'(i0)') ni
    write(numbers(4),'(i0)') start_ymd
    write(numbers(5),'(i0)') nj
    write(numbers(6),'(i0)') node_rank
    options = 'case_name='//trim(case)//new_line('a')// &
         'fatmlndfrc='//trim(fatmlndfrc)//new_line('a')// &
         'fsurdat='//trim(fsurdat)//new_line('a')// &
         'paramfile='//trim(paramfile)//new_line('a')// &
         'fsnowoptics='//trim(fsnowoptics)//new_line('a')// &
         'fsnowaging='//trim(fsnowaging)//new_line('a')// &
         'co2_ppmv='//trim(adjustl(numbers(1)))//new_line('a')// &
         'dtime='//trim(numbers(2))//new_line('a')// &
         'nlon='//trim(numbers(3))//new_line('a')// &
         'nlat='//trim(numbers(5))//new_line('a')// &
         'start_ymd='//trim(numbers(4))//new_line('a')// &
         'finidat='//trim(finidat)//new_line('a')// &
         'use_top_solar_rad='//merge('1', '0', use_top_solar_rad)//new_line('a')// &
         'use_finetop_rad='//merge('1', '0', use_finetop_rad)//new_line('a')// &
         'use_soil_freezing_fix='//merge('1', '0', use_soil_freezing_fix)//new_line('a')// &
         'use_lake_snow_sublimation_fix='//merge('1', '0', use_lake_snow_sublimation_fix)//new_line('a')// &
         'use_frost_dew_roundoff_fix='//merge('1', '0', use_frost_dew_roundoff_fix)//new_line('a')// &
         'use_modified_infil='//merge('1', '0', use_modified_infil)//new_line('a')// &
         'use_all_plant_types='//merge('1', '0', use_all_plant_types)//new_line('a')// &
         'hist_fincl1='//trim(fields)//new_line('a')// &
         'hist_empty_htapes='//merge('1', '0', hist_empty_htapes)//new_line('a')// &
         'use_gpu='//merge('1', '0', use_gpu)//new_line('a')// &
         'node_rank='//trim(numbers(6))//new_line('a')

    call check(juliaelm_start(trim(juliaelm_path)//c_null_char, trim(juliaelm_depot)//c_null_char), &
         'start')
    ! The library opens no file: the input files are read here and handed over.
    if (fsurdat /= ' ') call juliaelm_read_inputs(inst_name, fsurdat, paramfile, fsnowoptics, &
         fsnowaging, ni*nj, cells)
    if (fsurdat /= ' ' .and. finidat /= ' ') call juliaelm_read_finidat(inst_name, finidat, ni, cells)
    call check(juliaelm_init(trim(options)//c_null_char, ncell, lat_g(cells), lon_g(cells), &
         cells, trim(x2l_names)//c_null_char, trim(l2x_names)//c_null_char, mine, kinds), 'init')
    call mpi_allreduce(mine, npatch, 1, MPI_INTEGER, MPI_MAX, mpicom_lnd, ierr)
    call mpi_allreduce(kinds, all_kinds, 1, MPI_INTEGER, MPI_BOR, mpicom_lnd, ierr)
    call check(juliaelm_build(npatch, all_kinds, nrestart, nhistory), 'build')

  end subroutine juliaelm_lnd_init

  !-----------------------------------------------------------------------
  subroutine juliaelm_lnd_run(x2l, l2x, nstep, ymd, tod, day, next_sw_calday, orbit)
    !
    ! One step, which ends at the given date, seconds and day of the year.
    !
    real(r8), intent(in)    :: x2l(:,:)   ! by field and cell
    real(r8), intent(inout) :: l2x(:,:)
    integer , intent(in)    :: nstep, ymd, tod, day
    real(r8), intent(in)    :: next_sw_calday
    real(r8), intent(in)    :: orbit(4)

    call check(juliaelm_step(x2l, size(x2l), l2x, size(l2x), nstep, ymd, tod, day, &
         next_sw_calday, orbit), 'step')
    call juliaelm_hist_step(nstep, ymd, tod)

  end subroutine juliaelm_lnd_run

  !-----------------------------------------------------------------------
  subroutine juliaelm_lnd_open_history(continues)
    !
    ! The history tapes (juliaelmHistMod); a continued run opens new files.
    !
    logical, intent(in) :: continues

    call juliaelm_hist_init(case_name, dtime_run, start_ymd_run, hist_nhtfrq, hist_mfilt, hist_nsteps, &
         hist_monthly, ni, nj, lon_g, lat_g, area_g, frac_g, mask_g, cells, npatch)

  end subroutine juliaelm_lnd_open_history

  !-----------------------------------------------------------------------
  subroutine juliaelm_write_restart(nstep, ymd, tod)

    integer, intent(in) :: nstep, ymd, tod
    character(len=CL) :: path
    integer :: unit

    write(path,'(2a,i4.4,2("-",i2.2),"-",i5.5,a)') trim(case_name), '.juliaelm.r.', ymd/10000, &
         mod(ymd/100,100), mod(ymd,100), tod, '.nc'
    call juliaelm_rest_write(path, nstep, cells, lat_g(cells), lon_g(cells))
    if (.not. masterproc) return
    open(newunit=unit, file='rpointer.lnd', action='write', status='replace')
    write(unit,'(a)') trim(path)
    close(unit)
    write(iulog,*) 'JuliaELM: wrote restart ', trim(path)
    call shr_sys_flush(iulog)

  end subroutine juliaelm_write_restart

  !-----------------------------------------------------------------------
  subroutine juliaelm_read_restart(nstep)
    !
    ! Every rank reads its own cells from the file that rpointer.lnd names (PIO).
    !
    integer, intent(out) :: nstep
    character(len=CL) :: path
    integer :: unit, ierr

    open(newunit=unit, file='rpointer.lnd', action='read', status='old', iostat=ierr)
    if (ierr == 0) read(unit,'(a)',iostat=ierr) path
    if (ierr /= 0) call shr_sys_abort('JuliaELM: cannot read rpointer.lnd')
    close(unit)
    call juliaelm_rest_read(path, nstep, cells)
    if (masterproc) write(iulog,*) 'JuliaELM: read restart ', trim(path), ', step ', nstep

  end subroutine juliaelm_read_restart

  !-----------------------------------------------------------------------
  subroutine juliaelm_lnd_final()
    call juliaelm_hist_final()
    call check(juliaelm_finish(), 'finish')
  end subroutine juliaelm_lnd_final

  !-----------------------------------------------------------------------
  subroutine check(status, what)
    integer         , intent(in) :: status
    character(len=*), intent(in) :: what
    if (status /= 0) call shr_sys_abort('JuliaELM: Julia failed in '//what// &
         '; its backtrace is in the e3sm log')
  end subroutine check

  !-----------------------------------------------------------------------
  subroutine decompose()
    !
    ! Deal out the land cells (mask = 1) one by one, so that each rank gets cells from
    ! everywhere: the time a cell takes depends on its climate and kinds of land.
    ! Results must not depend on it.
    !
    integer :: n, i, first
    integer, allocatable :: land(:), owner(:)

    land = pack([(i, i = 1, ni*nj)], mask_g > 0.5_r8)
    ncell_all = size(land)
    if (npes > ncell_all) call shr_sys_abort('JuliaELM: more ranks than land cells')

    owner = [(mod(i-1, npes), i = 1, ncell_all)]
    cells = pack(land, owner == iam)
    positions = pack([(i, i = 1, ncell_all)], owner == iam)
    ncell = size(cells)

    allocate(counts(npes), starts(npes))
    first = 0
    do n = 1, npes
       counts(n) = count(owner == n-1)
       starts(n) = first
       first = first + counts(n)
    end do

  end subroutine decompose

  !-----------------------------------------------------------------------
  subroutine read_domain(inst_name, path)

    character(len=*), intent(in) :: inst_name, path
    type(iosystem_desc_t), pointer :: iosys
    type(file_desc_t) :: file
    integer :: dimid, varid, status
    integer, allocatable :: mask(:,:)

    iosys => shr_pio_getiosys(inst_name)
    status = pio_openfile(iosys, file, shr_pio_getiotype(inst_name), trim(path), pio_nowrite)
    call check_pio(status, 'open')
    call check_pio(pio_inq_dimid(file, 'ni', dimid), 'ni')
    call check_pio(pio_inq_dimlen(file, dimid, ni), 'ni')
    call check_pio(pio_inq_dimid(file, 'nj', dimid), 'nj')
    call check_pio(pio_inq_dimlen(file, dimid, nj), 'nj')
    call read_real('xc'  , lon_g)
    call read_real('yc'  , lat_g)
    call read_real('area', area_g)
    call read_real('frac', frac_g)
    allocate(mask(ni,nj))
    call check_pio(pio_inq_varid(file, 'mask', varid), 'mask')
    call check_pio(pio_get_var(file, varid, mask), 'mask')
    mask_g = real(reshape(mask, [ni*nj]), r8)
    call pio_closefile(file)

  contains

    subroutine read_real(name, values)
      character(len=*)     , intent(in)  :: name
      real(r8), allocatable, intent(out) :: values(:)
      real(r8) :: grid(ni,nj)
      call check_pio(pio_inq_varid(file, name, varid), name)
      call check_pio(pio_get_var(file, varid, grid), name)
      values = reshape(grid, [ni*nj])
    end subroutine read_real

    subroutine check_pio(error, what)
      integer         , intent(in) :: error
      character(len=*), intent(in) :: what
      if (error /= PIO_NOERR) call shr_sys_abort('JuliaELM: cannot read '//what//' of '//trim(path))
    end subroutine check_pio

  end subroutine read_domain

end module juliaelmMod

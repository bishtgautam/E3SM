module juelmMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! The parts of JuELM that belong to E3SM: namelist, domain, decomposition, the
  ! input files (juelmInputMod: read with PIO, each rank its own cells, as kELM's
  ! wrappers do), and restart (juelmRestMod) and history across ranks. The land model itself is Julia (the JuELM
  ! package in external_models/JuELM), reached through its Fortran bindings
  ! juelm_mod (external_models/JuELM/include/juelm_mod.F90).
  !
  ! Structured after components/jelm's jelmMod.F90.
  !-----------------------------------------------------------------------

  use shr_kind_mod , only : r8 => shr_kind_r8, CL => shr_kind_CL, CXX => shr_kind_CXX
  use shr_sys_mod  , only : shr_sys_abort, shr_sys_flush
  use shr_pio_mod  , only : shr_pio_getiosys, shr_pio_getiotype
  use iso_c_binding, only : c_null_char
  use juelm_mod
  use juelmInputMod, only : juelm_read_inputs
  use juelmDecompMod, only : decomp_init
  use juelmRestMod , only : juelm_rest_write, juelm_rest_read
  use pio
  use mpi

  implicit none
  save
  private

  public :: juelm_lnd_init, juelm_lnd_run, juelm_lnd_final
  public :: juelm_write_restart, juelm_read_restart, juelm_lnd_open_history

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
  integer :: hist_nsteps = 48
  logical :: hist_monthly = .false.
  character(len=CL) :: case_name

contains

  !-----------------------------------------------------------------------
  subroutine juelm_lnd_init(inst_name, case, dtime, start_ymd, continues, x2l_names, l2x_names)
    !
    ! Read the namelist and domain, share out the land cells, start Julia and the
    ! model (cold). If this run continues, its restart file is read later.
    !
    character(len=*), intent(in) :: inst_name, case
    integer         , intent(in) :: dtime, start_ymd
    logical         , intent(in) :: continues
    character(len=*), intent(in) :: x2l_names, l2x_names

    character(len=CL)  :: fatmlndfrc, fsurdat, paramfile, fsnowoptics, fsnowaging
    character(len=CL)  :: finidat, juelm_path, juelm_depot
    real(r8)           :: co2_ppmv
    logical            :: use_top_solar_rad, use_finetop_rad
    character(len=CXX) :: options
    character(len=64)  :: numbers(5)
    integer :: unit, ierr, mine, kinds, all_kinds
    namelist /juelm_inparm/ fatmlndfrc, fsurdat, paramfile, fsnowoptics, fsnowaging, &
         co2_ppmv, hist_nsteps, hist_monthly, finidat, juelm_path, juelm_depot, use_top_solar_rad, &
         use_finetop_rad

    case_name = case
    finidat = ' '
    fsurdat = ' '
    juelm_depot = ' '
    use_top_solar_rad = .false.
    use_finetop_rad = .false.

    ! Every rank reads the small file itself.
    open(newunit=unit, file='lnd_in', status='old', action='read', iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('JuELM: cannot open lnd_in')
    read(unit, nml=juelm_inparm, iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('JuELM: cannot read juelm_inparm in lnd_in')
    close(unit)

    if (continues) finidat = ' '  ! the state comes from the restart file of this run

    call read_domain(inst_name, fatmlndfrc)
    call decompose()
    call decomp_init(inst_name, ncell_all, positions)

    if (masterproc) then
       write(iulog,*) 'JuELM: package      = ', trim(juelm_path)
       write(iulog,*) 'JuELM: depot        = ', trim(juelm_depot)
       write(iulog,*) 'JuELM: surface data = ', trim(fsurdat)
       write(iulog,*) 'JuELM: land cells   = ', ncell_all, ' of ', ni*nj, ' on ', npes, ' ranks'
       if (finidat /= ' ') write(iulog,*) 'JuELM: starts from  = ', trim(finidat)
       if (use_top_solar_rad) write(iulog,*) 'JuELM: TOP          = on (use_top_solar_rad)'
       if (use_finetop_rad)   write(iulog,*) 'JuELM: fineTOP      = on (use_finetop_rad)'
       call shr_sys_flush(iulog)
    end if

    write(numbers(1),'(es24.16)') co2_ppmv
    write(numbers(2),'(i0)') dtime
    write(numbers(3),'(i0)') ni
    write(numbers(4),'(i0)') start_ymd
    write(numbers(5),'(i0)') nj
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
         'use_finetop_rad='//merge('1', '0', use_finetop_rad)//new_line('a')

    call check(juelm_start(trim(juelm_path)//c_null_char, trim(juelm_depot)//c_null_char), &
         'start')
    ! The library opens no file: the input files are read here and handed over.
    if (fsurdat /= ' ') call juelm_read_inputs(inst_name, fsurdat, paramfile, fsnowoptics, &
         fsnowaging, ni*nj, cells)
    call check(juelm_init(trim(options)//c_null_char, ncell, lat_g(cells), lon_g(cells), &
         cells, trim(x2l_names)//c_null_char, trim(l2x_names)//c_null_char, mine, kinds), 'init')
    call mpi_allreduce(mine, npatch, 1, MPI_INTEGER, MPI_MAX, mpicom_lnd, ierr)
    call mpi_allreduce(kinds, all_kinds, 1, MPI_INTEGER, MPI_BOR, mpicom_lnd, ierr)
    call check(juelm_build(npatch, all_kinds, nrestart, nhistory), 'build')

  end subroutine juelm_lnd_init

  !-----------------------------------------------------------------------
  subroutine juelm_lnd_run(x2l, l2x, nstep, ymd, tod, day, next_sw_calday, orbit)
    !
    ! One step, which ends at the given date, seconds and day of the year.
    !
    real(r8), intent(in)    :: x2l(:,:)   ! by field and cell
    real(r8), intent(inout) :: l2x(:,:)
    integer , intent(in)    :: nstep, ymd, tod, day
    real(r8), intent(in)    :: next_sw_calday
    real(r8), intent(in)    :: orbit(4)

    real(r8), allocatable :: all_cells(:,:)
    logical :: write_history

    call check(juelm_step(x2l, size(x2l), l2x, size(l2x), nstep, ymd, tod, day, &
         next_sw_calday, orbit), 'step')

    if (hist_monthly) then
       write_history = nstep > 0 .and. mod(ymd, 100) == 1 .and. tod == 0
    else
       write_history = .false.
       if (hist_nsteps > 0) write_history = mod(nstep, hist_nsteps) == 0
    end if
    if (write_history) then
       call gather('history', nhistory, all_cells)
       if (masterproc) call check(juelm_add_history(all_cells, size(all_cells), nstep, &
            ymd, tod, day), 'add_history')
    end if

  end subroutine juelm_lnd_run

  !-----------------------------------------------------------------------
  subroutine juelm_lnd_open_history(continues)
    !
    ! Also needed for restarts: the first rank learns the grid of all ranks.
    !
    logical, intent(in) :: continues
    real(r8), allocatable :: patches(:,:)
    integer , allocatable :: all_cells(:)
    integer :: ierr

    call gather('patches', 2*npatch, patches)
    allocate(all_cells(merge(ncell_all, 0, masterproc)))
    call mpi_gatherv(cells, ncell, MPI_INTEGER, all_cells, counts, starts, MPI_INTEGER, 0, &
         mpicom_lnd, ierr)
    if (masterproc) call check(juelm_open_history(patches, size(patches), all_cells, &
         lat_g(all_cells), lon_g(all_cells), ncell_all, merge(1, 0, continues)), 'open_history')

  end subroutine juelm_lnd_open_history

  !-----------------------------------------------------------------------
  subroutine juelm_write_restart(nstep, ymd, tod)

    integer, intent(in) :: nstep, ymd, tod
    character(len=CL) :: path
    integer :: unit

    write(path,'(2a,i4.4,2("-",i2.2),"-",i5.5,a)') trim(case_name), '.juelm.r.', ymd/10000, &
         mod(ymd/100,100), mod(ymd,100), tod, '.nc'
    call juelm_rest_write(path, nstep, cells, lat_g(cells), lon_g(cells))
    if (.not. masterproc) return
    open(newunit=unit, file='rpointer.lnd', action='write', status='replace')
    write(unit,'(a)') trim(path)
    close(unit)
    write(iulog,*) 'JuELM: wrote restart ', trim(path)
    call shr_sys_flush(iulog)

  end subroutine juelm_write_restart

  !-----------------------------------------------------------------------
  subroutine juelm_read_restart(nstep)
    !
    ! Every rank reads its own cells from the file that rpointer.lnd names (PIO).
    !
    integer, intent(out) :: nstep
    character(len=CL) :: path
    integer :: unit, ierr

    open(newunit=unit, file='rpointer.lnd', action='read', status='old', iostat=ierr)
    if (ierr == 0) read(unit,'(a)',iostat=ierr) path
    if (ierr /= 0) call shr_sys_abort('JuELM: cannot read rpointer.lnd')
    close(unit)
    call juelm_rest_read(path, nstep, cells)
    if (masterproc) write(iulog,*) 'JuELM: read restart ', trim(path), ', step ', nstep

  end subroutine juelm_read_restart

  !-----------------------------------------------------------------------
  subroutine juelm_lnd_final()
    call check(juelm_finish(), 'finish')
  end subroutine juelm_lnd_final

  !-----------------------------------------------------------------------
  subroutine check(status, what)
    integer         , intent(in) :: status
    character(len=*), intent(in) :: what
    if (status /= 0) call shr_sys_abort('JuELM: Julia failed in '//what// &
         '; its backtrace is in the e3sm log')
  end subroutine check

  !-----------------------------------------------------------------------
  subroutine gather(kind, nvalue, all_cells)
    !
    ! Data of all ranks' cells on the first rank; empty on the others.
    !
    character(len=*)     , intent(in)  :: kind
    integer              , intent(in)  :: nvalue
    real(r8), allocatable, intent(out) :: all_cells(:,:)
    real(r8) :: mine(nvalue, ncell)
    integer  :: ierr

    call check(juelm_pack(kind//c_null_char, mine, size(mine)), 'pack')
    allocate(all_cells(nvalue, merge(ncell_all, 0, masterproc)))
    call mpi_gatherv(mine, size(mine), MPI_REAL8, all_cells, nvalue*counts, nvalue*starts, &
         MPI_REAL8, 0, mpicom_lnd, ierr)

  end subroutine gather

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
    if (npes > ncell_all) call shr_sys_abort('JuELM: more ranks than land cells')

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
      if (error /= PIO_NOERR) call shr_sys_abort('JuELM: cannot read '//what//' of '//trim(path))
    end subroutine check_pio

  end subroutine read_domain

end module juelmMod

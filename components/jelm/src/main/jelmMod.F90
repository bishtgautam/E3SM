module jelmMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! The parts of jELM that belong to E3SM: namelist, domain, decomposition,
  ! and restart and history across ranks. The land model itself is Python
  ! (jelm/coupled.py), reached through jelmPythonMod.
  !-----------------------------------------------------------------------

  use shr_kind_mod , only : r8 => shr_kind_r8, CL => shr_kind_CL, CXX => shr_kind_CXX
  use shr_sys_mod  , only : shr_sys_abort, shr_sys_flush
  use shr_pio_mod  , only : shr_pio_getiosys, shr_pio_getiotype
  use iso_c_binding, only : c_null_char
  use jelmPythonMod
  use pio
  use mpi

  implicit none
  save
  private

  public :: jelm_init, jelm_run, jelm_final
  public :: jelm_write_restart, jelm_read_restart, jelm_open_history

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
  integer :: npatch, nrestart, nhistory  ! patches by cell, and values by cell
  integer :: hist_nsteps = 48
  logical :: hist_monthly = .false.
  logical , public :: use_bgc = .false.  ! carbon and nutrient cycles
  logical :: use_crop = .false.          ! managed crops
  character(len=CL) :: case_name

contains

  !-----------------------------------------------------------------------
  subroutine jelm_init(inst_name, case, dtime, start_ymd, continues, x2l_names, l2x_names)
    !
    ! Read the namelist and domain, share out the land cells, and start the model, cold or
    ! from finidat. If this run continues, its restart file is read later.
    !
    character(len=*), intent(in) :: inst_name, case
    integer         , intent(in) :: dtime, start_ymd
    logical         , intent(in) :: continues
    character(len=*), intent(in) :: x2l_names, l2x_names

    character(len=CL)  :: fatmlndfrc, fsurdat, paramfile, fsnowoptics, fsnowaging
    character(len=CL)  :: jelm_python, jelm_path, fsoilordercon, finidat
    real(r8)           :: co2_ppmv
    character(len=CXX) :: options
    logical            :: use_finetop_rad, use_top_solar_rad
    logical            :: hist_means, hist_by_land
    character(len=32)  :: hist_fields(300)
    character(len=64)  :: numbers(11)
    integer :: unit, ierr, mine, spinup_state, hist_ndens, n
    namelist /jelm_inparm/ fatmlndfrc, fsurdat, paramfile, fsnowoptics, fsnowaging, &
         co2_ppmv, hist_nsteps, hist_monthly, hist_by_land, hist_means, hist_fields, hist_ndens, &
         use_finetop_rad, use_top_solar_rad, &
         use_bgc, use_crop, fsoilordercon, spinup_state, finidat, jelm_python, jelm_path

    case_name = case
    use_finetop_rad = .false.
    use_top_solar_rad = .false.
    hist_means = .false.
    hist_by_land = .false.
    hist_ndens = 2
    hist_fields = ' '
    fsoilordercon = ' '
    finidat = ' '
    spinup_state = 0

    ! Every rank reads the small file itself.
    open(newunit=unit, file='lnd_in', status='old', action='read', iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('jELM: cannot open lnd_in')
    read(unit, nml=jelm_inparm, iostat=ierr)
    if (ierr /= 0) call shr_sys_abort('jELM: cannot read jelm_inparm in lnd_in')
    close(unit)

    if (continues) finidat = ' '  ! the state comes from the restart file of this run

    if (use_finetop_rad .and. use_top_solar_rad) call shr_sys_abort( &
         'jELM: use_finetop_rad and use_top_solar_rad cannot both be true')
    if (use_bgc .and. .not. hist_by_land) call shr_sys_abort( &
         'jELM: use_bgc needs hist_by_land = .true.')
    if (use_bgc .and. use_finetop_rad) call shr_sys_abort( &
         'jELM: use_bgc does not work with use_finetop_rad yet')
    if (use_crop .and. .not. use_bgc) call shr_sys_abort('jELM: use_crop needs use_bgc')
    if (use_crop .and. finidat /= ' ') call shr_sys_abort( &
         'jELM: use_crop does not work with finidat yet')

    call read_domain(inst_name, fatmlndfrc)
    call decompose()

    if (masterproc) then
       write(iulog,*) 'jELM: python       = ', trim(jelm_python)
       write(iulog,*) 'jELM: source       = ', trim(jelm_path)
       write(iulog,*) 'jELM: surface data = ', trim(fsurdat)
       write(iulog,*) 'jELM: land cells   = ', ncell_all, ' of ', ni*nj, ' on ', npes, ' ranks'
       write(iulog,*) 'jELM: fineTOP, TOP   = ', use_finetop_rad, use_top_solar_rad
       write(iulog,*) 'jELM: BGC, spinup    = ', use_bgc, spinup_state
       write(iulog,*) 'jELM: managed crops  = ', use_crop
       if (finidat /= ' ') write(iulog,*) 'jELM: starts from  = ', trim(finidat)
       call shr_sys_flush(iulog)
    end if

    write(numbers(1),'(es24.16)') co2_ppmv
    write(numbers(2),'(i0)') dtime
    write(numbers(3),'(i0)') ni
    write(numbers(4),'(i0)') start_ymd
    write(numbers(5),'(i0)') hist_nsteps
    write(numbers(6),'(i0)') merge(1, 0, use_finetop_rad)
    write(numbers(7),'(i0)') merge(1, 0, use_top_solar_rad)
    write(numbers(8),'(i0)') merge(1, 0, use_bgc)
    write(numbers(9),'(i0)') spinup_state
    write(numbers(10),'(i0)') merge(1, 0, hist_monthly)
    write(numbers(11),'(i0)') hist_ndens
    options = 'case_name='//trim(case)//new_line('a')// &
         'fatmlndfrc='//trim(fatmlndfrc)//new_line('a')// &
         'fsurdat='//trim(fsurdat)//new_line('a')// &
         'paramfile='//trim(paramfile)//new_line('a')// &
         'fsnowoptics='//trim(fsnowoptics)//new_line('a')// &
         'fsnowaging='//trim(fsnowaging)//new_line('a')// &
         'co2_ppmv='//trim(adjustl(numbers(1)))//new_line('a')// &
         'dtime='//trim(numbers(2))//new_line('a')// &
         'nlon='//trim(numbers(3))//new_line('a')// &
         'start_ymd='//trim(numbers(4))//new_line('a')// &
         'hist_nsteps='//trim(numbers(5))//new_line('a')// &
         'use_finetop_rad='//trim(numbers(6))//new_line('a')// &
         'use_top_solar_rad='//trim(numbers(7))//new_line('a')// &
         'use_bgc='//trim(numbers(8))//new_line('a')// &
         'use_crop='//merge('1', '0', use_crop)//new_line('a')// &
         'fsoilordercon='//trim(fsoilordercon)//new_line('a')// &
         'spinup_state='//trim(numbers(9))//new_line('a')// &
         'hist_monthly='//trim(numbers(10))//new_line('a')// &
         'finidat='//trim(finidat)//new_line('a')// &
         'hist_means='//merge('1', '0', hist_means)//new_line('a')// &
         'hist_by_land='//merge('1', '0', hist_by_land)//new_line('a')// &
         'hist_ndens='//trim(numbers(11))//new_line('a')// &
         'hist_fields='
    do n = 1, size(hist_fields)
       if (hist_fields(n) == ' ') cycle
       if (len_trim(options) + len_trim(hist_fields(n)) + 1 > len(options)) &
            call shr_sys_abort('jELM: hist_fields is too long')
       options = trim(options)//trim(hist_fields(n))//','
    end do

    call check(jelm_py_start(trim(jelm_python)//c_null_char, trim(jelm_path)//c_null_char), &
         'start')
    call check(jelm_py_init(trim(options)//c_null_char, ncell, lat_g(cells), lon_g(cells), &
         cells, trim(x2l_names)//c_null_char, trim(l2x_names)//c_null_char, mine), 'init')
    call mpi_allreduce(mine, npatch, 1, MPI_INTEGER, MPI_MAX, mpicom_lnd, ierr)
    call check(jelm_py_build(npatch, nrestart, nhistory), 'build')

  end subroutine jelm_init

  !-----------------------------------------------------------------------
  subroutine jelm_run(x2l, l2x, nstep, ymd, tod, day, next_sw_calday, orbit, supply)
    !
    ! One step, which ends at the given date, seconds and day of the year.
    !
    real(r8), intent(in)    :: x2l(:,:)   ! by field and cell
    real(r8), intent(inout) :: l2x(:,:)
    integer , intent(in)    :: nstep, ymd, tod, day
    real(r8), intent(in)    :: next_sw_calday
    real(r8), intent(in)    :: orbit(4)
    real(r8), intent(in)    :: supply(:,:)  ! from jelmBgcStreamsMod; empty without use_bgc

    real(r8), allocatable :: all_cells(:,:)
    logical :: write_history

    call check(jelm_py_step(x2l, size(x2l), l2x, size(l2x), nstep, ymd, tod, day, &
         next_sw_calday, orbit, supply, size(supply)), 'step')

    if (hist_monthly) then
       write_history = nstep > 0 .and. mod(ymd, 100) == 1 .and. tod == 0
    else
       write_history = .false.
       if (hist_nsteps > 0) write_history = mod(nstep, hist_nsteps) == 0
    end if
    if (write_history) then
       call gather('history', nhistory, all_cells)
       if (masterproc) call check(jelm_py_add_history(all_cells, size(all_cells), nstep, &
            ymd, tod, day), 'add_history')
    end if

  end subroutine jelm_run

  !-----------------------------------------------------------------------
  subroutine jelm_open_history(continues)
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
    if (masterproc) call check(jelm_py_open_history(patches, size(patches), all_cells, &
         lat_g(all_cells), lon_g(all_cells), ncell_all, merge(1, 0, continues)), 'open_history')

  end subroutine jelm_open_history

  !-----------------------------------------------------------------------
  subroutine jelm_write_restart(nstep, ymd, tod)

    integer, intent(in) :: nstep, ymd, tod
    real(r8), allocatable :: all_cells(:,:)
    character(len=CL) :: path
    integer :: unit

    call gather('restart', nrestart, all_cells)
    if (.not. masterproc) return
    write(path,'(2a,i4.4,2("-",i2.2),"-",i5.5,a)') trim(case_name), '.jelm.r.', ymd/10000, &
         mod(ymd/100,100), mod(ymd,100), tod, '.nc'
    call check(jelm_py_save_restart(trim(path)//c_null_char, all_cells, size(all_cells), &
         nstep), 'save_restart')
    open(newunit=unit, file='rpointer.lnd', action='write', status='replace')
    write(unit,'(a)') trim(path)
    close(unit)
    write(iulog,*) 'jELM: wrote restart ', trim(path)
    call shr_sys_flush(iulog)

  end subroutine jelm_write_restart

  !-----------------------------------------------------------------------
  subroutine jelm_read_restart(nstep)
    !
    ! Every rank reads its own cells from the file that rpointer.lnd names.
    !
    integer, intent(out) :: nstep
    character(len=CL) :: path
    integer :: unit, ierr

    open(newunit=unit, file='rpointer.lnd', action='read', status='old', iostat=ierr)
    if (ierr == 0) read(unit,'(a)',iostat=ierr) path
    if (ierr /= 0) call shr_sys_abort('jELM: cannot read rpointer.lnd')
    close(unit)
    call check(jelm_py_load_restart(trim(path)//c_null_char, nstep), 'load_restart')
    if (masterproc) write(iulog,*) 'jELM: read restart ', trim(path), ', step ', nstep

  end subroutine jelm_read_restart

  !-----------------------------------------------------------------------
  subroutine jelm_final()
    call check(jelm_py_finish(), 'finish')
  end subroutine jelm_final

  !-----------------------------------------------------------------------
  subroutine check(status, what)
    integer         , intent(in) :: status
    character(len=*), intent(in) :: what
    if (status /= 0) call shr_sys_abort('jELM: Python failed in '//what// &
         '; its traceback is in the e3sm log')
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

    call check(jelm_py_pack(kind//c_null_char, mine, size(mine)), 'pack')
    allocate(all_cells(nvalue, merge(ncell_all, 0, masterproc)))
    call mpi_gatherv(mine, size(mine), MPI_REAL8, all_cells, nvalue*counts, nvalue*starts, &
         MPI_REAL8, 0, mpicom_lnd, ierr)

  end subroutine gather

  !-----------------------------------------------------------------------
  subroutine decompose()
    !
    ! Deal out the land cells (mask = 1) one by one, so that each rank gets cells from
    ! everywhere: the time a cell takes depends on its climate and kinds of land.
    !
    ! On CPUs, jELM's Python computes a cell in the lane mod(index in the grid, from 0; LANES)
    ! of a block. The cells of one lane are dealt out before those of the next one, so that a
    ! rank has equally many in all lanes and its blocks are full. Results don't depend on it.
    !
    integer, parameter :: LANES = 8   ! as in jelm/numerics.py
    integer :: n, i, first, lane, dealt
    integer, allocatable :: land(:), owner(:)

    land = pack([(i, i = 1, ni*nj)], mask_g > 0.5_r8)
    ncell_all = size(land)
    if (npes > ncell_all) call shr_sys_abort('jELM: more ranks than land cells')

    allocate(owner(ncell_all))
    dealt = 0
    do lane = 0, LANES-1
       do i = 1, ncell_all
          if (mod(land(i)-1, LANES) /= lane) cycle
          owner(i) = mod(dealt, npes)
          dealt = dealt + 1
       end do
    end do
    cells = pack(land, owner == iam)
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
      if (error /= PIO_NOERR) call shr_sys_abort('jELM: cannot read '//what//' of '//trim(path))
    end subroutine check_pio

  end subroutine read_domain

end module jelmMod

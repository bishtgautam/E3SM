module juelmInputMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Reads JuELM's input files with PIO and hands the arrays to the library
  ! (juelm_put_input), as kELM's Fortran wrappers do (kelmSurfdataMod,
  ! kelmPftconMod, kelmSnicarMod): the library opens no file.
  !
  ! The surface dataset is read for the cells this rank owns only, with
  ! pio_read_darray and a decomposition built from their grid indices, so memory
  ! and I/O per rank follow the owned cells, not the global grid. A field goes to
  ! JuELM as (cell, other dimensions...), in the order of `cells`. Which fields:
  ! the library's list (juelm_names); those missing on the file are left out,
  ! and JuELM decides whether it needs them.
  !
  ! Two grid conventions, detected per field as kelmSurfdataMod does:
  !   unstructured  `gridcell` first,             e.g. PCT_NAT_PFT(gridcell, natpft)
  !   structured    `lsmlon`, `lsmlat` first,     e.g. PCT_NAT_PFT(lsmlon, lsmlat, natpft)
  ! (dimensions in Fortran order). Both flatten to the domain file's ni x nj order,
  ! longitude fastest, so a cell's grid index addresses either. A slowest dimension
  ! named `time` (the monthly fields; unlimited on some files) is read by frame, since
  ! PIO decompositions leave it out, as ELM's ncd_io does.
  !
  ! The plant parameter file and the SNICAR tables are small: every numeric variable
  ! is read whole (pio_get_var, which reads on the I/O tasks and broadcasts).
  !
  ! Values that a file marks as missing (_FillValue, missing_value) become NaN, as
  ! JuELM's own readers (NCDatasets) give them.
  !-----------------------------------------------------------------------

  use shr_kind_mod , only : r8 => shr_kind_r8, CL => shr_kind_CL
  use shr_sys_mod  , only : shr_sys_abort
  use shr_pio_mod  , only : shr_pio_getiosys, shr_pio_getiotype
  use iso_c_binding, only : c_null_char, c_int
  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
  use juelm_mod    , only : juelm_put_input
  use juelmDecompMod, only : library_names
  use pio

  implicit none
  save
  private

  public :: juelm_read_inputs

  integer, parameter :: MAX_DIMS = 8

  ! PIO decompositions, one per (type, dimensions), built on first use
  integer, parameter :: MAX_IOD = 32
  type(io_desc_t) :: iod(MAX_IOD)
  integer :: iod_type(MAX_IOD), iod_ndims(MAX_IOD), iod_dims(MAX_DIMS, MAX_IOD)
  integer :: n_iod = 0

  type(iosystem_desc_t), pointer :: iosys
  integer :: iotype

contains

  !-----------------------------------------------------------------------
  subroutine juelm_read_inputs(inst_name, fsurdat, paramfile, fsnowoptics, fsnowaging, &
       ngrid, cells)
    !
    ! Read the four input files and hand them to JuELM, before juelm_init.
    ! ngrid: cells of the whole grid (ni*nj); cells: this rank's, grid index from 1.
    !
    character(len=*), intent(in) :: inst_name, fsurdat, paramfile, fsnowoptics, fsnowaging
    integer         , intent(in) :: ngrid
    integer         , intent(in) :: cells(:)

    iosys  => shr_pio_getiosys(inst_name)
    iotype =  shr_pio_getiotype(inst_name)

    call read_whole('paramfile'  , paramfile)
    call read_whole('fsnowoptics', fsnowoptics)
    call read_whole('fsnowaging' , fsnowaging)
    call read_surface(fsurdat, ngrid, cells)

    call free_iodescs()

  end subroutine juelm_read_inputs

  !-----------------------------------------------------------------------
  subroutine read_surface(path, ngrid, cells)
    !
    ! The fields of JuELM's list, for this rank's cells.
    !
    character(len=*), intent(in) :: path
    integer         , intent(in) :: ngrid
    integer         , intent(in) :: cells(:)

    type(file_desc_t) :: file
    type(var_desc_t)  :: var
    character(len=:), allocatable :: names
    character(len=64) :: name, dimname(MAX_DIMS)
    integer :: dimlen(MAX_DIMS), dimids(MAX_DIMS)
    integer :: ndims, xtype, status, first, last, ngriddims, nextra, ntime, nlev, ncell
    integer :: frame, i, varid, idx
    logical :: has_time
    integer , allocatable :: shape(:), ibuf(:)
    real(r8), allocatable :: buf(:), values(:)

    call check(pio_openfile(iosys, file, iotype, trim(path), pio_nowrite), path, 'open')
    names = library_names('fsurdat')
    ncell = size(cells)

    first = 1
    do while (first <= len(names))
       last = index(names(first:), ':')
       last = merge(len(names), first + last - 2, last == 0)
       name = names(first:last)
       first = last + 2

       call pio_seterrorhandling(file, PIO_BCAST_ERROR)
       status = pio_inq_varid(file, trim(name), varid)
       call pio_seterrorhandling(file, PIO_INTERNAL_ERROR)
       if (status /= PIO_NOERR) cycle   ! not on this file: JuELM decides
       call check(pio_inq_varid(file, trim(name), var), path, name)

       call describe(file, var, path, name, xtype, ndims, dimids, dimname, dimlen)
       if (xtype == PIO_CHAR) cycle

       ! Grid dimensions first (Fortran order), then the others, then maybe time.
       if (ndims >= 1 .and. dimname(1) == 'gridcell') then
          ngriddims = 1
       else if (ndims >= 2 .and. dimname(1) == 'lsmlon' .and. dimname(2) == 'lsmlat') then
          ngriddims = 2
       else
          call shr_sys_abort('JuELM: '//trim(name)//' of '//trim(path)// &
               ' does not start with gridcell or lsmlon, lsmlat')
       end if
       if (product(dimlen(1:ngriddims)) /= ngrid) call shr_sys_abort('JuELM: the grid of '// &
            trim(path)//' is not that of the domain file')
       nextra = ndims - ngriddims
       has_time = .false.
       if (nextra > 0) has_time = dimname(ndims) == 'time'
       ntime = 1
       if (has_time) then
          ntime = dimlen(ndims)
          nextra = nextra - 1
       end if
       nlev = product(dimlen(ngriddims+1:ngriddims+nextra))

       allocate(values(ncell*nlev*ntime), buf(ncell*nlev))
       if (xtype == PIO_INT) allocate(ibuf(ncell*nlev))
       idx = iodesc(merge(PIO_INT, PIO_DOUBLE, allocated(ibuf)), ngrid, dimlen(1:ngriddims), &
            dimlen(ngriddims+1:ngriddims+nextra), cells)
       do frame = 1, ntime
          if (has_time) call pio_setframe(file, var, int(frame, PIO_OFFSET_KIND))
          if (allocated(ibuf)) then
             call pio_read_darray(file, var, iod(idx), ibuf, status)
             buf = real(ibuf, r8)
          else
             call pio_read_darray(file, var, iod(idx), buf, status)
          end if
          call check(status, path, name)
          values((frame-1)*ncell*nlev+1 : frame*ncell*nlev) = buf
       end do
       call mark_missing(file, varid, values)

       ! (cell, other dimensions..., [time])
       allocate(shape(1 + nextra + merge(1, 0, has_time)))
       shape(1) = ncell
       do i = 1, nextra
          shape(1+i) = dimlen(ngriddims+i)
       end do
       if (has_time) shape(size(shape)) = ntime
       call put('fsurdat', name, values, shape)
       deallocate(values, buf, shape)
       if (allocated(ibuf)) deallocate(ibuf)
    end do

    call pio_closefile(file)

  end subroutine read_surface

  !-----------------------------------------------------------------------
  subroutine read_whole(kind, path)
    !
    ! Every numeric variable of a small file, whole.
    !
    character(len=*), intent(in) :: kind, path

    type(file_desc_t) :: file
    type(var_desc_t)  :: var
    character(len=64) :: name, dimname(MAX_DIMS)
    integer :: dimlen(MAX_DIMS), dimids(MAX_DIMS), start(MAX_DIMS)
    integer :: nvars, varid, ndims, xtype, n
    real(r8) :: scalar(1)
    real(r8), allocatable :: values(:)

    call check(pio_openfile(iosys, file, iotype, trim(path), pio_nowrite), path, 'open')
    call check(pio_inquire(file, nVariables=nvars), path, 'variables')
    start = 1
    do varid = 1, nvars
       call check(pio_inquire_variable(file, varid, name=name), path, 'variable name')
       call check(pio_inq_varid(file, trim(name), var), path, name)
       call describe(file, var, path, name, xtype, ndims, dimids, dimname, dimlen)
       if (xtype == PIO_CHAR) cycle
       if (ndims == 0) then
          call check(pio_get_var(file, varid, scalar(1)), path, name)
          call mark_missing(file, varid, scalar)
          call put(kind, name, scalar, [integer ::])
       else
          n = product(dimlen(1:ndims))
          if (n == 0) cycle
          allocate(values(n))
          call check(pio_get_var(file, varid, start(1:ndims), dimlen(1:ndims), values), path, name)
          call mark_missing(file, varid, values)
          call put(kind, name, values, dimlen(1:ndims))
          deallocate(values)
       end if
    end do
    call pio_closefile(file)

  end subroutine read_whole

  !-----------------------------------------------------------------------
  subroutine describe(file, var, path, name, xtype, ndims, dimids, dimname, dimlen)
    !
    ! Type and dimensions of a variable, in Fortran order (fastest first).
    !
    type(file_desc_t), intent(inout) :: file
    type(var_desc_t) , intent(inout) :: var
    character(len=*) , intent(in)    :: path, name
    integer          , intent(out)   :: xtype, ndims, dimids(MAX_DIMS), dimlen(MAX_DIMS)
    character(len=*) , intent(out)   :: dimname(MAX_DIMS)
    integer :: d

    call check(pio_inq_vartype(file, var, xtype), path, name)
    call check(pio_inq_varndims(file, var, ndims), path, name)
    if (ndims > MAX_DIMS) call shr_sys_abort('JuELM: too many dimensions in '//trim(name))
    if (ndims > 0) call check(pio_inq_vardimid(file, var, dimids(1:ndims)), path, name)
    do d = 1, ndims
       call check(pio_inq_dimname(file, dimids(d), dimname(d)), path, name)
       call check(pio_inq_dimlen(file, dimids(d), dimlen(d)), path, name)
    end do

  end subroutine describe

  !-----------------------------------------------------------------------
  subroutine mark_missing(file, varid, values)
    !
    ! NaN where the file says a value is missing.
    !
    type(file_desc_t), intent(inout) :: file
    integer          , intent(in)    :: varid
    real(r8)         , intent(inout) :: values(:)
    character(len=13), parameter :: ATTS(2) = [character(len=13) :: '_FillValue', 'missing_value']
    real(r8) :: missing
    integer  :: a, status

    do a = 1, size(ATTS)
       call pio_seterrorhandling(file, PIO_BCAST_ERROR)
       status = pio_get_att(file, varid, trim(ATTS(a)), missing)
       call pio_seterrorhandling(file, PIO_INTERNAL_ERROR)
       if (status == PIO_NOERR) where (values == missing) values = ieee_value(missing, ieee_quiet_nan)
    end do

  end subroutine mark_missing

  !-----------------------------------------------------------------------
  function iodesc(xtype, ngrid, griddims, extra, cells) result(idx)
    !
    ! The decomposition of a field with these grid and other dimensions (no time),
    ! built the first time: each level repeats this rank's cells, offset by a level of
    ! the whole grid, so the buffer comes back as (cell, extra...) -- kelmSurfdataMod's
    ! get_iodesc. Returns its slot in iod.
    !
    integer, intent(in) :: xtype, ngrid
    integer, intent(in) :: griddims(:), extra(:), cells(:)
    integer :: idx

    integer, allocatable :: dims(:)
    integer(PIO_OFFSET_KIND), allocatable :: compdof(:)
    integer :: i, n, nlev, ncell

    dims = [griddims, extra]
    do idx = 1, n_iod
       if (iod_type(idx) == xtype .and. iod_ndims(idx) == size(dims)) then
          if (all(iod_dims(1:size(dims), idx) == dims)) return
       end if
    end do

    if (n_iod == MAX_IOD) call shr_sys_abort('JuELM: too many PIO decompositions')
    n_iod = n_iod + 1
    idx = n_iod
    iod_type(idx) = xtype
    iod_ndims(idx) = size(dims)
    iod_dims(1:size(dims), idx) = dims

    ncell = size(cells)
    nlev = product(extra)
    allocate(compdof(ncell*nlev))
    do n = 1, nlev
       do i = 1, ncell
          compdof((n-1)*ncell + i) = int(n-1, PIO_OFFSET_KIND) * int(ngrid, PIO_OFFSET_KIND) + &
               int(cells(i), PIO_OFFSET_KIND)
       end do
    end do
    call pio_initdecomp(iosys, xtype, dims, compdof, iod(idx))

  end function iodesc

  !-----------------------------------------------------------------------
  subroutine free_iodescs()
    integer :: idx
    do idx = 1, n_iod
       call pio_freedecomp(iosys, iod(idx))
    end do
    n_iod = 0
  end subroutine free_iodescs

  !-----------------------------------------------------------------------
  subroutine put(kind, name, values, shape)
    character(len=*), intent(in) :: kind, name
    real(r8)        , intent(in) :: values(:)
    integer         , intent(in) :: shape(:)
    integer(c_int) :: dims(max(size(shape), 1))

    dims(1:size(shape)) = shape
    if (juelm_put_input(kind//c_null_char, trim(name)//c_null_char, values, size(values), &
         dims, size(shape)) /= 0) &
         call shr_sys_abort('JuELM: Julia failed in put_input of '//trim(name)// &
         '; its backtrace is in the e3sm log')

  end subroutine put

  !-----------------------------------------------------------------------
  subroutine check(status, path, what)
    integer         , intent(in) :: status
    character(len=*), intent(in) :: path, what
    if (status /= PIO_NOERR) call shr_sys_abort('JuELM: cannot read '//trim(what)//' of '//trim(path))
  end subroutine check

end module juelmInputMod

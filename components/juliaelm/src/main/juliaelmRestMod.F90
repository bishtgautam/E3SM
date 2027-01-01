module juliaelmRestMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! JuliaELM's restart files, written and read with PIO across ranks, as kELM's
  ! kelmRestMod does: each rank writes and reads its own cells (pio_write_darray,
  ! pio_read_darray); the library only packs and unpacks values (juliaelm_pack,
  ! juliaelm_unpack) and never opens the file.
  !
  ! The file is the one JuliaELM's own save_restart writes (for hosts without PIO), so
  ! either can read the other's:
  !   global attributes  source = "JuliaELM", nstep, l2x_fields (juliaelm_names('restart_tag'))
  !   cell(cell), lat(cell), lon(cell)    the land cells of all ranks, by grid index
  !   <name>(cell) or <name>(cell, n_<name>)   for each variable of juliaelm_names('restart')
  ! (dimensions in Fortran order). The cells are in grid order, so a run on any number
  ! of ranks reads it.
  !-----------------------------------------------------------------------

  use shr_kind_mod  , only : r8 => shr_kind_r8
  use shr_sys_mod   , only : shr_sys_abort
  use iso_c_binding , only : c_null_char
  use juliaelm_mod     , only : juliaelm_pack, juliaelm_unpack
  use juliaelmDecompMod, only : iosys, iotype, ioformat, ncell_file, iod, cell_iodesc, CELL_FIRST, &
                             library_names, library_sizes, split_names, check_pio
  use pio

  implicit none
  save
  private

  public :: juliaelm_rest_write, juliaelm_rest_read

contains

  !-----------------------------------------------------------------------
  subroutine juliaelm_rest_write(path, nstep, cells, lat, lon)
    !
    ! Write this rank's cells (grid index `cells`, coordinates `lat`, `lon`) to `path`.
    !
    character(len=*), intent(in) :: path
    integer         , intent(in) :: nstep
    integer         , intent(in) :: cells(:)
    real(r8)        , intent(in) :: lat(:), lon(:)

    type(file_desc_t) :: file
    type(var_desc_t)  :: var_cell, var_lat, var_lon
    type(var_desc_t), allocatable :: vars(:)
    character(len=64), allocatable :: names(:)
    character(len=:), allocatable :: tag
    integer, allocatable :: sizes(:)
    real(r8), allocatable :: data(:,:), buf(:,:)
    integer :: cell_dim, dim, v, at, status, ncell, i

    call layout(names, sizes)
    ncell = size(cells)
    allocate(data(sum(sizes), ncell))
    if (juliaelm_pack('restart'//c_null_char, data, size(data)) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in pack restart; its backtrace is in the e3sm log')
    tag = library_names('restart_tag')

    call check_pio(pio_createfile(iosys, file, iotype, trim(path), ior(PIO_CLOBBER, ioformat)), &
         path, 'create')
    call check_pio(pio_put_att(file, PIO_GLOBAL, 'source', 'JuliaELM'), path, 'source')
    call check_pio(pio_put_att(file, PIO_GLOBAL, 'nstep', nstep), path, 'nstep')
    if (len(tag) > 0) call check_pio(pio_put_att(file, PIO_GLOBAL, 'l2x_fields', tag), path, 'l2x_fields')
    call check_pio(pio_def_dim(file, 'cell', ncell_file, cell_dim), path, 'cell')
    call check_pio(pio_def_var(file, 'cell', PIO_INT, [cell_dim], var_cell), path, 'cell')
    call check_pio(pio_put_att(file, var_cell, 'long_name', 'index in the host grid, from 1'), path, 'cell')
    call check_pio(pio_def_var(file, 'lat', PIO_DOUBLE, [cell_dim], var_lat), path, 'lat')
    call check_pio(pio_put_att(file, var_lat, 'units', 'degrees_north'), path, 'lat')
    call check_pio(pio_def_var(file, 'lon', PIO_DOUBLE, [cell_dim], var_lon), path, 'lon')
    call check_pio(pio_put_att(file, var_lon, 'units', 'degrees_east'), path, 'lon')
    allocate(vars(size(names)))
    do v = 1, size(names)
       if (sizes(v) == 1) then
          call check_pio(pio_def_var(file, trim(names(v)), PIO_DOUBLE, [cell_dim], vars(v)), path, names(v))
       else
          call check_pio(pio_def_dim(file, 'n_'//trim(names(v)), sizes(v), dim), path, names(v))
          call check_pio(pio_def_var(file, trim(names(v)), PIO_DOUBLE, [cell_dim, dim], vars(v)), &
               path, names(v))
       end if
    end do
    call check_pio(pio_enddef(file), path, 'enddef')

    call pio_write_darray(file, var_cell, iod(cell_iodesc(PIO_INT, 1, CELL_FIRST)), cells, status)
    call check_pio(status, path, 'cell')
    call pio_write_darray(file, var_lat, iod(cell_iodesc(PIO_DOUBLE, 1, CELL_FIRST)), lat, status)
    call check_pio(status, path, 'lat')
    call pio_write_darray(file, var_lon, iod(cell_iodesc(PIO_DOUBLE, 1, CELL_FIRST)), lon, status)
    call check_pio(status, path, 'lon')
    at = 0
    do v = 1, size(names)
       allocate(buf(ncell, sizes(v)))
       do i = 1, sizes(v)
          buf(:, i) = data(at+i, :)
       end do
       call pio_write_darray(file, vars(v), iod(cell_iodesc(PIO_DOUBLE, sizes(v), CELL_FIRST)), buf, status)
       call check_pio(status, path, names(v))
       deallocate(buf)
       at = at + sizes(v)
    end do
    call pio_closefile(file)

  end subroutine juliaelm_rest_write

  !-----------------------------------------------------------------------
  subroutine juliaelm_rest_read(path, nstep, cells)
    !
    ! Read this rank's cells (grid index `cells`) from `path`; nstep: the step it was
    ! written after.
    !
    character(len=*), intent(in)  :: path
    integer         , intent(out) :: nstep
    integer         , intent(in)  :: cells(:)

    type(file_desc_t) :: file
    type(var_desc_t)  :: var
    character(len=64), allocatable :: names(:)
    character(len=:), allocatable :: tag
    integer, allocatable :: sizes(:), got(:)
    real(r8), allocatable :: data(:,:), buf(:,:)
    integer :: dimid, n, v, at, status, ncell, i, ndims, dimids(2)
    integer(PIO_OFFSET_KIND) :: taglen

    call layout(names, sizes)
    ncell = size(cells)
    allocate(data(sum(sizes), ncell))

    call check_pio(pio_openfile(iosys, file, iotype, trim(path), PIO_NOWRITE), path, 'open')
    call check_pio(pio_get_att(file, PIO_GLOBAL, 'nstep', nstep), path, 'nstep')
    call pio_seterrorhandling(file, PIO_BCAST_ERROR)
    status = pio_inq_attlen(file, PIO_GLOBAL, 'l2x_fields', taglen)
    call pio_seterrorhandling(file, PIO_INTERNAL_ERROR)
    if (status == PIO_NOERR) then
       allocate(character(len=int(taglen)) :: tag)
       call check_pio(pio_get_att(file, PIO_GLOBAL, 'l2x_fields', tag), path, 'l2x_fields')
    else
       tag = ''
    end if

    call check_pio(pio_inq_dimid(file, 'cell', dimid), path, 'cell')
    call check_pio(pio_inq_dimlen(file, dimid, n), path, 'cell')
    if (n /= ncell_file) call shr_sys_abort('JuliaELM: '//trim(path)//' has other land cells than this run')
    allocate(got(ncell))
    call check_pio(pio_inq_varid(file, 'cell', var), path, 'cell')
    call pio_read_darray(file, var, iod(cell_iodesc(PIO_INT, 1, CELL_FIRST)), got, status)
    call check_pio(status, path, 'cell')
    if (any(got /= cells)) call shr_sys_abort('JuliaELM: '//trim(path)//' has other land cells than this run')

    at = 0
    do v = 1, size(names)
       call pio_seterrorhandling(file, PIO_BCAST_ERROR)
       status = pio_inq_varid(file, trim(names(v)), var)
       call pio_seterrorhandling(file, PIO_INTERNAL_ERROR)
       if (status /= PIO_NOERR) call shr_sys_abort('JuliaELM: '//trim(path)//' has no '//trim(names(v)))
       call check_pio(pio_inq_varndims(file, var, ndims), path, names(v))
       n = 1
       if (ndims == 2) then
          call check_pio(pio_inq_vardimid(file, var, dimids), path, names(v))
          call check_pio(pio_inq_dimlen(file, dimids(2), n), path, names(v))
       end if
       if (n /= sizes(v)) call shr_sys_abort('JuliaELM: '//trim(names(v))//' of '//trim(path)// &
            ' has another size than this run''s')
       allocate(buf(ncell, sizes(v)))
       call pio_read_darray(file, var, iod(cell_iodesc(PIO_DOUBLE, sizes(v), CELL_FIRST)), buf, status)
       call check_pio(status, path, names(v))
       do i = 1, sizes(v)
          data(at+i, :) = buf(:, i)
       end do
       deallocate(buf)
       at = at + sizes(v)
    end do
    call pio_closefile(file)

    if (juliaelm_unpack('restart'//c_null_char, data, size(data), tag//c_null_char) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in unpack restart; its backtrace is in the e3sm log')

  end subroutine juliaelm_rest_read

  !-----------------------------------------------------------------------
  subroutine layout(names, sizes)
    character(len=64), allocatable, intent(out) :: names(:)
    integer          , allocatable, intent(out) :: sizes(:)
    call split_names(library_names('restart'), names)
    call library_sizes('restart', size(names), sizes)
  end subroutine layout

end module juliaelmRestMod

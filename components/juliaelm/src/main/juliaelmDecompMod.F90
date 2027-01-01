module juliaelmDecompMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! PIO decompositions over the land cells, for the files JuliaELM's wrappers write
  ! and read across ranks (restart, history). A file lists the land cells of all
  ! ranks in the order of their grid index (dimension `cell`), so it does not
  ! depend on the number of ranks; `positions` places this rank's cells in it.
  !
  ! A variable of n values per cell is laid out either
  !   CELL_FIRST  (cell, n)   in Fortran order -- restart files, as JuliaELM's own
  !                           save_restart writes them; buffer (ncell, n)
  !   VALUE_FIRST (n, cell)   -- history files; buffer (n, ncell), which is what
  !                           juliaelm_pack gives for one variable
  ! and the decomposition of each (type, n, layout) is built on first use.
  !
  ! Also the library's names and sizes (juliaelm_names, juliaelm_sizes) as Fortran
  ! strings and arrays.
  !-----------------------------------------------------------------------

  use shr_kind_mod , only : r8 => shr_kind_r8
  use shr_sys_mod  , only : shr_sys_abort
  use shr_pio_mod  , only : shr_pio_getiosys, shr_pio_getiotype, shr_pio_getioformat
  use iso_c_binding, only : c_null_char, c_int
  use juliaelm_mod    , only : juliaelm_names, juliaelm_sizes
  use pio

  implicit none
  save
  private

  public :: decomp_init, cell_iodesc, library_names, library_sizes, split_names, check_pio

  integer, parameter, public :: CELL_FIRST = 1, VALUE_FIRST = 2

  type(iosystem_desc_t), pointer, public :: iosys
  integer, public :: iotype, ioformat
  integer, public :: ncell_file = 0                ! land cells of all ranks
  integer, public, allocatable :: positions(:)     ! of this rank's cells in files, from 1

  integer, parameter :: MAX_IOD = 64
  type(io_desc_t), public :: iod(MAX_IOD)
  integer :: iod_type(MAX_IOD), iod_n(MAX_IOD), iod_layout(MAX_IOD)
  integer :: n_iod = 0

contains

  !-----------------------------------------------------------------------
  subroutine decomp_init(inst_name, nall, where)
    character(len=*), intent(in) :: inst_name
    integer         , intent(in) :: nall       ! land cells of all ranks
    integer         , intent(in) :: where(:)   ! positions of this rank's cells
    iosys    => shr_pio_getiosys(inst_name)
    iotype   =  shr_pio_getiotype(inst_name)
    ioformat =  shr_pio_getioformat(inst_name)
    ncell_file = nall
    positions = where
  end subroutine decomp_init

  !-----------------------------------------------------------------------
  function cell_iodesc(xtype, n, layout) result(idx)
    !
    ! Slot in iod of the decomposition of n values per cell in this layout.
    !
    integer, intent(in) :: xtype, n, layout
    integer :: idx
    integer(PIO_OFFSET_KIND), allocatable :: compdof(:)
    integer :: i, k, ncell

    do idx = 1, n_iod
       if (iod_type(idx) == xtype .and. iod_n(idx) == n .and. iod_layout(idx) == layout) return
    end do
    if (n_iod == MAX_IOD) call shr_sys_abort('JuliaELM: too many PIO decompositions')
    n_iod = n_iod + 1
    idx = n_iod
    iod_type(idx) = xtype
    iod_n(idx) = n
    iod_layout(idx) = layout

    ncell = size(positions)
    allocate(compdof(ncell*n))
    if (layout == CELL_FIRST) then
       do i = 1, n
          do k = 1, ncell
             compdof((i-1)*ncell + k) = int(i-1, PIO_OFFSET_KIND) * int(ncell_file, PIO_OFFSET_KIND) + &
                  int(positions(k), PIO_OFFSET_KIND)
          end do
       end do
       call pio_initdecomp(iosys, xtype, [ncell_file, n], compdof, iod(idx))
    else
       do k = 1, ncell
          do i = 1, n
             compdof((k-1)*n + i) = int(positions(k)-1, PIO_OFFSET_KIND) * int(n, PIO_OFFSET_KIND) + &
                  int(i, PIO_OFFSET_KIND)
          end do
       end do
       call pio_initdecomp(iosys, xtype, [n, ncell_file], compdof, iod(idx))
    end if

  end function cell_iodesc

  !-----------------------------------------------------------------------
  function library_names(what) result(names)
    !
    ! juliaelm_names(what) as a Fortran string.
    !
    character(len=*), intent(in)  :: what
    character(len=:), allocatable :: names
    character(len=1), allocatable :: chars(:)
    integer(c_int) :: needed
    integer :: n

    allocate(chars(1))
    if (juliaelm_names(what//c_null_char, chars, 1_c_int, needed) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in names of '//what//'; its backtrace is in the e3sm log')
    deallocate(chars)
    allocate(chars(needed))
    if (juliaelm_names(what//c_null_char, chars, needed, needed) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in names of '//what//'; its backtrace is in the e3sm log')
    allocate(character(len=needed-1) :: names)
    do n = 1, needed - 1
       names(n:n) = chars(n)
    end do

  end function library_names

  !-----------------------------------------------------------------------
  subroutine library_sizes(what, nvar, sizes)
    character(len=*)    , intent(in)  :: what
    integer             , intent(in)  :: nvar
    integer, allocatable, intent(out) :: sizes(:)
    integer(c_int) :: got(max(nvar, 1))
    if (juliaelm_sizes(what//c_null_char, got, nvar) /= 0) &
         call shr_sys_abort('JuliaELM: Julia failed in sizes of '//what//'; its backtrace is in the e3sm log')
    sizes = got(1:nvar)
  end subroutine library_sizes

  !-----------------------------------------------------------------------
  subroutine split_names(names, list)
    !
    ! 'a:b:c' -> ['a', 'b', 'c']
    !
    character(len=*)              , intent(in)  :: names
    character(len=64), allocatable, intent(out) :: list(:)
    integer :: n, first, last

    allocate(list(0))
    if (len_trim(names) == 0) return
    first = 1
    do
       last = index(names(first:), ':')
       if (last == 0) then
          list = [character(len=64) :: list, names(first:)]
          exit
       end if
       list = [character(len=64) :: list, names(first:first+last-2)]
       first = first + last
    end do
    do n = 1, size(list)
       list(n) = adjustl(list(n))
    end do

  end subroutine split_names

  !-----------------------------------------------------------------------
  subroutine check_pio(status, path, what)
    integer         , intent(in) :: status
    character(len=*), intent(in) :: path, what
    if (status /= PIO_NOERR) call shr_sys_abort('JuliaELM: PIO failed on '//trim(what)//' of '//trim(path))
  end subroutine check_pio

end module juliaelmDecompMod

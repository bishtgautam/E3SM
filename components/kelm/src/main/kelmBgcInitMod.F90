module kelmBgcInitMod

  !-----------------------------------------------------------------------
  ! BGC mode: the BGC column state that comes from the surface dataset
  ! (B7d), set on each natural column from its cell's value through the
  ! restart registry (by name, as kelmLakeMod seeds lake). These are ELM's
  ! CNStateType InitCold reads, which ELM makes on every startup, finidat
  ! or not, and never restarts.
  !-----------------------------------------------------------------------

  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_sys_mod       , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod       , only : masterproc
  use kelm_mod          , only : kELMType, KELM_SUCCESS, kELMRestartFieldFind, &
                                 kELMRestartFieldInfo, kELMRestartFieldSet
  use kelmKokkosStateMod, only : n_kokkos_col, col_of_kcol
  use kelmSubgridMod    , only : col_landunit, lun_gridcell
  use kelmSurfdataMod   , only : bgc_gdp, bgc_peatf, bgc_abm, bgc_soilorder, &
                                 bgc_labp, bgc_secp, bgc_occp, bgc_prip

  implicit none
  private

  public :: kelm_bgc_push_surface

contains

  !-----------------------------------------------------------------------
  subroutine kelm_bgc_push_surface(elm, logunit)
    !
    ! ELM: CNStateType :: InitCold (gdp, peatf, abm, SOIL_ORDER, the P pools):
    ! each soil column takes its gridcell's value.
    !
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: logunit
    character(len=*), parameter :: subname = '(kelm_bgc_push_surface) '

    if (.not. associated(bgc_gdp)) call shr_sys_abort(subname//'ERROR: BGC surface fields not read')
    call set_col(elm, 'bgccol:cnstate.gdp_lf'    , bgc_gdp)
    call set_col(elm, 'bgccol:cnstate.peatf_lf'  , bgc_peatf)
    call set_col(elm, 'bgccol:cnstate.abm_lf'    , bgc_abm)
    call set_col(elm, 'bgccol:biophys.isoilorder', real(nint(bgc_soilorder), r8))
    call set_col(elm, 'bgccol:biophys.labp'      , bgc_labp)
    call set_col(elm, 'bgccol:biophys.secp'      , bgc_secp)
    call set_col(elm, 'bgccol:biophys.occp'      , bgc_occp)
    call set_col(elm, 'bgccol:biophys.prip'      , bgc_prip)
    if (masterproc) then
       write(logunit,*) subname,'gdp, peatf, abm, soil order and P pools on ',n_kokkos_col,' natural columns'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_bgc_push_surface

  !-----------------------------------------------------------------------
  ! A per-cell value onto every natural column of the cell, by registry name.
  subroutine set_col(elm, name, cellv)
    type(kELMType)  , intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8)        , intent(in) :: cellv(:)
    real(r8), allocatable :: v(:)
    integer :: k, i, m1, m2, kind, ierr
    character(len=128) :: got
    allocate(v(n_kokkos_col))
    do k = 1, n_kokkos_col
       v(k) = cellv(lun_gridcell(col_landunit(col_of_kcol(k))))
    end do
    call kELMRestartFieldFind(elm, name, i, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_bgc_push_surface) ERROR: no registry field '//trim(name))
    call kELMRestartFieldInfo(elm, i, got, m1, m2, kind, ierr)
    if (m1 /= n_kokkos_col .or. m2 /= 0) then
       call shr_sys_abort('(kelm_bgc_push_surface) ERROR: extent mismatch on '//trim(name))
    end if
    call kELMRestartFieldSet(elm, i, v, size(v), ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_bgc_push_surface) ERROR: set '//trim(name))
    deallocate(v)
  end subroutine set_col

end module kelmBgcInitMod

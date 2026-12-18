module kelmBgcInitMod

  !-----------------------------------------------------------------------
  ! BGC mode: the BGC column state that comes from the surface dataset
  ! (B7d), set on each natural column from its cell's value through the
  ! restart registry (by name, as kelmLakeMod seeds lake). These are ELM's
  ! CNStateType InitCold reads, which ELM makes on every startup, finidat
  ! or not, and never restarts.
  !
  ! And the BGC state from an ELM restart used as finidat (B7e, owner
  ! decision B-7), by name: kelmBgcFinidatMap.inc pairs each registry field
  ! with ELM's restart variable (generated and checked by value by
  ! tools/gen_bgc_finidat_map.py). One rank, like kelm_finidat_read: host
  ! column/patch index = the file's.
  !-----------------------------------------------------------------------

  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_sys_mod       , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod       , only : masterproc, npes
  use kelmIO            , only : io_type, pio_subsystem
  use pio
  use iso_c_binding     , only : c_ptr, c_int, c_loc
  use kelm_mod          , only : kELMType, KELM_SUCCESS, kELMRestartFieldFind, &
                                 kELMRestartFieldInfo, kELMRestartFieldSet, &
                                 kELMRestartFieldGet, kELMRestartFieldCount
  use kelmKokkosStateMod, only : n_kokkos_col, col_of_kcol, n_kokkos_patch, patch_of_kpatch
  use kelmSubgridMod    , only : col_landunit, lun_gridcell, lun_wtgcell, col_wtlunit
  use kelmSoilPropMod   , only : bd_soi, cellorg_soi
  use kelmBgcParamsMod  , only : dcn_rf, dcn_cwd_fcel, dcn_cwd_flig
  use kelmSurfdataMod   , only : bgc_gdp, bgc_peatf, bgc_abm, bgc_soilorder, &
                                 bgc_labp, bgc_secp, bgc_occp, bgc_prip

  implicit none
  private

  public :: kelm_bgc_push_surface
  public :: kelm_bgc_apply_finidat
  public :: kelm_bgc_dump_registry

  integer, parameter :: KIND_NATCOL = 2, KIND_NATPATCH = 3   ! kELM.h KELM_RESTART_KIND_*

  ! The converged photosynthesis per canopy half (PhotosynthesisCNData, not
  ! in the registry): written into the step dump for validation.
  interface
     subroutine kelm_get_photo_c(elm, values, length, status) bind(C, name="kELMGetLmrsun")
       import :: c_ptr, c_int
       type(c_ptr), value :: elm, values
       integer(c_int), value :: length
       integer(c_int) :: status
     end subroutine kelm_get_photo_c
     subroutine kelm_get_lmrsha_c(elm, values, length, status) bind(C, name="kELMGetLmrsha")
       import :: c_ptr, c_int
       type(c_ptr), value :: elm, values
       integer(c_int), value :: length
       integer(c_int) :: status
     end subroutine kelm_get_lmrsha_c
  end interface

  ! The BGC dimensions (kELMAllocateBgc): ELM's nlevdecomp, nlevdecomp_full,
  ! ndecomp_pools and ndecomp_cascade_transitions for use_vertsoilc and the
  ! CN (not century) decomposition.
  integer, parameter, public :: bgc_nlevdecomp = 10, bgc_nlevdecomp_full = 15
  integer, parameter, public :: bgc_npools = 8, bgc_ntrans = 9
  real(r8), parameter :: spval = 1.e36_r8

  ! ELM's InitCold values for members it never restarts and the step reads
  ! before it writes them (found by tools/check_bgc_finidat.py --tag on the
  ! first step, all 0 or 1 in every ELM recording): the ELM type's InitCold
  ! (or InitAllocate) named after each.
  integer, parameter :: ncold = 29
  character(len=48), parameter :: cold_field(ncold) = [character(len=48) :: &
       'bgcpatch:cf.gpp',                           & ! VegetationDataType veg_cf InitCold
       'bgcpatch:ns.plant_n_buffer',                & ! veg_ns InitCold: 1
       'bgcpatch:nf.nutrient.supplement_to_plant',  & ! veg_nf InitCold
       'bgcpatch:pf.nutrient.supplement_to_plant',  & ! veg_pf InitCold
       'bgcpatch:cnstate.r_mort_cal',               & ! CNStateType InitCold
       'bgcpatch:cnstate.lfpftd',                   & ! CNStateType InitCold
       'bgccol:ns.plant_n_buffer',                  & ! col_ns InitCold: 1
       'bgccol:cf.base.prod1_loss',                 & ! col_cf InitCold
       'bgccol:cf.base.prod10_loss',                &
       'bgccol:cf.base.prod100_loss',               &
       'bgccol:cf.base.dwt_conv_flux',              &
       'bgccol:cf.base.dwt_loss',                   &
       'bgccol:nf.base.dwt_conv_flux',              & ! col_nf InitCold
       'bgccol:nf.base.plant_to_litter_flux',       &
       'bgccol:pf.base.dwt_conv_flux',              & ! col_pf InitCold
       'bgccol:pf.base.plant_to_litter_flux',       &
       'bgccol:pf.nutrient.col_plant_demand_vr',    &
       'bgccol:cnstate.som_adv_coef',               & ! CNStateType InitCold
       'bgccol:cnstate.lgdp',                       &
       'bgccol:cnstate.lgdp1',                      &
       'bgccol:cnstate.lpop',                       &
       'bgccol:cnstate.trotr1',                     &
       'bgccol:cnstate.trotr2',                     &
       'bgccol:cnstate.dtrotr',                     &
       'bgccol:cnstate.baf_crop',                   &
       'bgccol:cnstate.baf_peatf',                  &
       'bgccol:cnstate.fbac',                       &
       'bgccol:cnstate.fbac1',                      &
       'bgccol:cnstate.farea_burned' ]
  real(r8), parameter :: cold_value(ncold) = [ 0._r8, 1._r8, 0._r8, 0._r8, 0._r8, 0._r8, 1._r8, &
       0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, &
       0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8 ]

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
    call push_init_cold(elm)
    if (masterproc) then
       write(logunit,*) subname,'gdp, peatf, abm, soil order and P pools on ',n_kokkos_col,' natural columns'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_bgc_push_surface

  !-----------------------------------------------------------------------
  subroutine push_init_cold(elm)
    !
    ! What ELM sets at initialization, startup or restart, and never
    ! restarts, for the members the BGC step reads before writing:
    ! - ELM: DecompCascadeCNMod :: init_decompcascade_cn -- rf_ and
    !   pathfrac_decomp_cascade_col on nlevdecomp layers (InitAllocate's
    !   spval below), from the paramfile's rf_* and cwd_fcel/cwd_flig.
    ! - ELM: SoilStateType :: InitCold -- bd_col, cellorg_col.
    ! - ELM: ColumnType col_pp%wttopounit (one topounit per gridcell: the
    !   column's weight on the gridcell).
    ! - The InitCold constants of cold_field.
    !
    type(kELMType), intent(in) :: elm
    real(r8), allocatable :: buf(:)
    real(r8) :: rf(bgc_ntrans), pf(bgc_ntrans)
    integer :: k, j, t, i, m1, m2, kind, ierr, c

    ! ELM's transition order: l1s1 l2s2 l3s3 s1s2 s2s3 s3s4 s4atm cwdl2 cwdl3.
    rf = [dcn_rf(1:6), 1._r8, 0._r8, 0._r8]
    pf = [1._r8, 1._r8, 1._r8, 1._r8, 1._r8, 1._r8, 1._r8, dcn_cwd_fcel, dcn_cwd_flig]
    call cascade('bgccol:cnstate.rf_decomp_cascade', rf)
    call cascade('bgccol:cnstate.pathfrac_decomp_cascade', pf)

    call find(elm, 'bgccol:biophys.bd', i, m1, m2, kind)
    allocate(buf(m1*m2))
    do k = 1, m1
       buf((k-1)*m2+1:k*m2) = bd_soi(col_of_kcol(k), 1:m2)
    end do
    call kELMRestartFieldSet(elm, i, buf, size(buf), ierr)
    call find(elm, 'bgccol:biophys.cellorg', i, m1, m2, kind)
    do k = 1, m1
       buf((k-1)*m2+1:k*m2) = cellorg_soi(col_of_kcol(k), 1:m2)
    end do
    call kELMRestartFieldSet(elm, i, buf, size(buf), ierr)
    deallocate(buf)

    call find(elm, 'bgccol:biophys.wttopounit', i, m1, m2, kind)
    allocate(buf(m1))
    do k = 1, m1
       c = col_of_kcol(k)
       buf(k) = lun_wtgcell(col_landunit(c)) * col_wtlunit(c)
    end do
    call kELMRestartFieldSet(elm, i, buf, size(buf), ierr)
    deallocate(buf)

    do t = 1, ncold
       call find(elm, cold_field(t), i, m1, m2, kind)
       allocate(buf(m1*max(m2,1)))
       buf = cold_value(t)
       call kELMRestartFieldSet(elm, i, buf, size(buf), ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_bgc_push_surface) ERROR: set '//trim(cold_field(t)))
       deallocate(buf)
    end do

  contains

    subroutine cascade(name, v)
      character(len=*), intent(in) :: name
      real(r8), intent(in) :: v(bgc_ntrans)
      call find(elm, name, i, m1, m2, kind)
      if (m2 /= bgc_nlevdecomp_full*bgc_ntrans) call shr_sys_abort('(kelm_bgc_push_surface) ERROR: extent '//name)
      allocate(buf(m1*m2))
      do k = 1, m1
         do j = 1, bgc_nlevdecomp_full
            do t = 1, bgc_ntrans
               if (j <= bgc_nlevdecomp) then
                  buf(((k-1)*bgc_nlevdecomp_full + (j-1))*bgc_ntrans + t) = v(t)
               else
                  buf(((k-1)*bgc_nlevdecomp_full + (j-1))*bgc_ntrans + t) = spval
               end if
            end do
         end do
      end do
      call kELMRestartFieldSet(elm, i, buf, size(buf), ierr)
      if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_bgc_push_surface) ERROR: set '//name)
      deallocate(buf)
    end subroutine cascade

  end subroutine push_init_cold

  subroutine find(elm, name, idx, n1, n2, knd)
    type(kELMType)  , intent(in)  :: elm
    character(len=*), intent(in)  :: name
    integer         , intent(out) :: idx, n1, n2, knd
    integer :: e
    character(len=128) :: nm
    call kELMRestartFieldFind(elm, trim(name), idx, e)
    if (e /= KELM_SUCCESS) call shr_sys_abort('(kelm_bgc_push_surface) ERROR: no registry field '//trim(name))
    call kELMRestartFieldInfo(elm, idx, nm, n1, n2, knd, e)
  end subroutine find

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

  !-----------------------------------------------------------------------
  subroutine kelm_bgc_apply_finidat(elm, fname, spinup_state, logunit, dump_file)
    !
    ! ELM: restFileMod :: restFile_read, the BGC types' Restart methods
    ! (veg_cs/ns/ps, col_cs/ns/ps and their fluxes, cnstate_vars, ch4_vars,
    ! canopystate_vars, the PREC10D/PREC60D accumulators): every registry BGC
    ! STATE field the map pairs, read by name and set through the registry.
    ! What ELM does not restart: the state totals come from BgcStateSummary
    ! at the top of every step, dayl/prev_dayl from InitDaylength on the
    ! first step, and the crop- and tundra-only records take ELM's InitCold
    ! constants.
    !
    type(kELMType)  , intent(in) :: elm
    character(len=*), intent(in) :: fname
    integer         , intent(in) :: spinup_state     ! this run's (namelist)
    integer         , intent(in) :: logunit
    character(len=*), intent(in) :: dump_file        ! ' ': none
    integer :: nmap, nconst
    character(len=48), allocatable :: map_field(:), const_field(:)
    character(len=32), allocatable :: map_var(:)
    integer          , allocatable :: map_pool(:)
    real(r8)         , allocatable :: const_value(:)
    type(file_desc_t) :: ncid
    integer :: status, m, ifld, m1, m2, kind, ierr, file_spinup, varid, k, j, nlev, npool, ncol_f, ntop_f
    integer :: ngrc_f, dumpu
    real(r8), allocatable :: buf(:), v1(:), v2(:,:)
    character(len=128) :: got
    character(len=*), parameter :: subname = '(kelm_bgc_apply_finidat) '

#include "kelmBgcFinidatMap.inc"

    if (npes /= 1) call shr_sys_abort(subname//'ERROR: the BGC finidat read is single-rank')
    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot open '//trim(fname))

    ! ELM: CNEcosystemDynInit/restart -- the file's spinup state against this
    ! run's. Entering or leaving AD changes the pools (SpinupTransition, B8).
    status = pio_inq_varid(ncid, 'spinup_state', varid)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no spinup_state on '//trim(fname))
    status = pio_get_var(ncid, varid, file_spinup)
    if (file_spinup /= spinup_state) then
       write(logunit,*) subname,'finidat spinup_state =',file_spinup,', this run =',spinup_state
       call shr_sys_abort(subname//'ERROR: spinup_state differs from the finidat; '// &
            'the AD enter/exit transform is not applied yet (B8)')
    end if
    ncol_f = dimlen(ncid, 'column')
    ntop_f = dimlen(ncid, 'topounit')
    ngrc_f = dimlen(ncid, 'gridcell')
    nlev = dimlen(ncid, 'levgrnd')
    if (ntop_f /= ngrc_f) call shr_sys_abort(subname//'ERROR: one topounit per gridcell expected')

    do m = 1, nmap
       call field(map_field(m), ifld, m1, m2, kind)
       if (map_pool(m) > 0) then
          ! A pool slice of a (n, nlevdecomp_full, npools) view: buf((i*nlev+j)*npool+k).
          if (m2 == 0 .or. mod(m2, nlev) /= 0) call shr_sys_abort(subname//'ERROR: pool extent '//trim(map_field(m)))
          npool = m2 / nlev
          allocate(buf(m1*m2), v2(nlev, ncol_f))
          call kELMRestartFieldGet(elm, ifld, buf, size(buf), ierr)
          call read_2d(ncid, map_var(m), v2)
          do k = 1, m1
             do j = 1, nlev
                buf(((k-1)*nlev + (j-1))*npool + map_pool(m)) = v2(j, col_of_kcol(k))
             end do
          end do
          call put(ifld, buf, map_field(m))
          deallocate(buf, v2)
       else if (m2 > 0) then
          if (kind /= KIND_NATCOL .or. m2 /= nlev) call shr_sys_abort(subname//'ERROR: shape '//trim(map_field(m)))
          allocate(buf(m1*m2), v2(nlev, ncol_f))
          call read_2d(ncid, map_var(m), v2)
          do k = 1, m1
             buf((k-1)*m2+1:k*m2) = v2(:, col_of_kcol(k))
          end do
          call put(ifld, buf, map_field(m))
          deallocate(buf, v2)
       else
          allocate(buf(m1))
          if (var_dim(ncid, map_var(m)) == 'topounit') then
             ! An accumulator kept per topounit (one per gridcell): ELM reads
             ! it through the patch's or column's topounit.
             allocate(v1(ntop_f))
             call read_1d(ncid, map_var(m), v1)
             do k = 1, m1
                if (kind == KIND_NATCOL) then
                   buf(k) = v1(lun_gridcell(col_landunit(col_of_kcol(k))))
                else
                   call shr_sys_abort(subname//'ERROR: topounit record on a patch field '//trim(map_field(m)))
                end if
             end do
          else if (kind == KIND_NATPATCH) then
             if (m1 /= n_kokkos_patch) call shr_sys_abort(subname//'ERROR: extent '//trim(map_field(m)))
             allocate(v1(dimlen(ncid, 'pft')))
             call read_1d(ncid, map_var(m), v1)
             do k = 1, m1
                buf(k) = v1(patch_of_kpatch(k))
             end do
          else if (kind == KIND_NATCOL) then
             if (m1 /= n_kokkos_col) call shr_sys_abort(subname//'ERROR: extent '//trim(map_field(m)))
             allocate(v1(ncol_f))
             call read_1d(ncid, map_var(m), v1)
             do k = 1, m1
                buf(k) = v1(col_of_kcol(k))
             end do
          else
             call shr_sys_abort(subname//'ERROR: kind of '//trim(map_field(m)))
          end if
          call put(ifld, buf, map_field(m))
          deallocate(buf, v1)
       end if
    end do
    call pio_closefile(ncid)

    do m = 1, nconst
       call field(const_field(m), ifld, m1, m2, kind)
       allocate(buf(m1*max(m2,1)))
       buf = const_value(m)
       call put(ifld, buf, const_field(m))
       deallocate(buf)
    end do

    if (masterproc) then
       write(logunit,*) subname,nmap,' BGC fields and ',nconst,' constants from ',trim(fname), &
            ' (spinup_state',file_spinup,')'
       call shr_sys_flush(logunit)
    end if

    ! Validation dump (tools/check_bgc_finidat.py): every mapped field as set,
    ! with the host patch and column of each entry.
    if (len_trim(dump_file) > 0 .and. masterproc) then
       open(newunit=dumpu, file=trim(dump_file), status='replace', action='write')
       write(dumpu,'(a,i0)') 'patch_of_kpatch ', n_kokkos_patch
       write(dumpu,'(10i6)') patch_of_kpatch(1:n_kokkos_patch)
       write(dumpu,'(a,i0)') 'col_of_kcol ', n_kokkos_col
       write(dumpu,'(10i6)') col_of_kcol(1:n_kokkos_col)
       do m = 1, nmap + nconst
          if (m <= nmap) then
             got = map_field(m)
          else
             got = const_field(m - nmap)
          end if
          if (m > 1 .and. m <= nmap) then
             if (map_field(m) == map_field(m-1)) cycle   ! pool slices: once per view
          end if
          call field(got, ifld, m1, m2, kind)
          allocate(buf(m1*max(m2,1)))
          call kELMRestartFieldGet(elm, ifld, buf, size(buf), ierr)
          write(dumpu,'(a,1x,i0,1x,i0)') trim(got), m1, m2
          write(dumpu,'(4es25.16e3)') buf
          deallocate(buf)
       end do
       ! Then every other BGC registry field (INIT and SCRATCH too), so a
       ! member the read leaves at its allocation value can be found.
       call dump_unmapped(elm, dumpu, map_field, const_field)
       close(dumpu)
    end if

  contains

    subroutine field(name, idx, n1, n2, knd)
      character(len=*), intent(in) :: name
      integer, intent(out) :: idx, n1, n2, knd
      integer :: e
      character(len=128) :: nm
      call kELMRestartFieldFind(elm, trim(name), idx, e)
      if (e /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: no registry field '//trim(name))
      call kELMRestartFieldInfo(elm, idx, nm, n1, n2, knd, e)
      if (e /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: info '//trim(name))
    end subroutine field

    subroutine put(idx, b, name)
      integer, intent(in) :: idx
      real(r8), intent(in) :: b(:)
      character(len=*), intent(in) :: name
      integer :: e
      call kELMRestartFieldSet(elm, idx, b, size(b), e)
      if (e /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: set '//trim(name))
    end subroutine put

  end subroutine kelm_bgc_apply_finidat

  !-----------------------------------------------------------------------
  ! Every BGC registry field, for tools/check_bgc_finidat.py --tag (on a
  ! failed BGC step: the state ELM's end-of-step records are compared with).
  subroutine kelm_bgc_dump_registry(elm, fname)
    type(kELMType)  , intent(in) :: elm
    character(len=*), intent(in) :: fname
    character(len=48) :: none(0)
    integer :: u
    if (.not. masterproc) return
    open(newunit=u, file=trim(fname), status='replace', action='write')
    write(u,'(a,i0)') 'patch_of_kpatch ', n_kokkos_patch
    write(u,'(10i6)') patch_of_kpatch(1:n_kokkos_patch)
    write(u,'(a,i0)') 'col_of_kcol ', n_kokkos_col
    write(u,'(10i6)') col_of_kcol(1:n_kokkos_col)
    call dump_unmapped(elm, u, none, none, .true.)
    block
      real(r8), target, allocatable :: v(:)
      integer(c_int) :: st
      allocate(v(n_kokkos_patch))
      call kelm_get_photo_c(elm%ptr, c_loc(v), int(n_kokkos_patch, c_int), st)
      write(u,'(a,1x,i0,1x,i0)') 'unmapped natpatch:photoCN.lmrsun', n_kokkos_patch, 0
      write(u,'(4es25.16e3)') v
      call kelm_get_lmrsha_c(elm%ptr, c_loc(v), int(n_kokkos_patch, c_int), st)
      write(u,'(a,1x,i0,1x,i0)') 'unmapped natpatch:photoCN.lmrsha', n_kokkos_patch, 0
      write(u,'(4es25.16e3)') v
    end block
    close(u)
  end subroutine kelm_bgc_dump_registry

  subroutine dump_unmapped(elm, u, skip1, skip2, with_natpatch)
    type(kELMType)   , intent(in) :: elm
    integer          , intent(in) :: u
    character(len=48), intent(in) :: skip1(:), skip2(:)
    logical, optional, intent(in) :: with_natpatch   ! the natural patches' fields too
    integer :: nfld, ifld, m1, m2, kind, ierr
    character(len=128) :: got
    real(r8), allocatable :: buf(:)
    call kELMRestartFieldCount(elm, nfld, ierr)
    do ifld = 0, nfld - 1
       call kELMRestartFieldInfo(elm, ifld, got, m1, m2, kind, ierr)
       if (got(1:3) /= 'bgc') then
          if (.not. present(with_natpatch)) cycle
          if (got(1:9) /= 'natpatch:' .and. got(1:7) /= 'natcol:') cycle
       end if
       if (any(skip1 == got) .or. any(skip2 == got)) cycle
       allocate(buf(m1*max(m2,1)))
       call kELMRestartFieldGet(elm, ifld, buf, size(buf), ierr)
       write(u,'(a,1x,i0,1x,i0)') 'unmapped '//trim(got), m1, m2
       write(u,'(4es25.16e3)') buf
       deallocate(buf)
    end do
  end subroutine dump_unmapped

  !-----------------------------------------------------------------------
  integer function dimlen(ncid, name)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: name
    integer :: dimid, status
    status = pio_inq_dimid(ncid, trim(name), dimid)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_apply_finidat) ERROR: no dimension '//trim(name))
    status = pio_inq_dimlen(ncid, dimid, dimlen)
  end function dimlen

  ! The name of a variable's first (netCDF-order) dimension.
  character(len=32) function var_dim(ncid, name)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: name
    integer :: varid, status, ndims, dimids(4)
    status = pio_inq_varid(ncid, trim(name), varid)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_apply_finidat) ERROR: no '//trim(name))
    status = pio_inq_varndims(ncid, varid, ndims)
    status = pio_inq_vardimid(ncid, varid, dimids(1:ndims))
    ! netCDF order is the reverse of Fortran's: the first netCDF dim is the last here.
    status = pio_inq_dimname(ncid, dimids(ndims), var_dim)
  end function var_dim

  ! An integer or double record, read as double (ELM's ncd_int flags and counters).
  subroutine read_1d(ncid, name, out)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: name
    real(r8)         , intent(out)   :: out(:)
    integer :: varid, status, xtype
    integer, allocatable :: iv(:)
    status = pio_inq_varid(ncid, trim(name), varid)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_apply_finidat) ERROR: no '//trim(name))
    status = pio_inq_vartype(ncid, varid, xtype)
    if (xtype == PIO_int) then
       allocate(iv(size(out)))
       status = pio_get_var(ncid, varid, iv)
       out = real(iv, r8)
    else
       status = pio_get_var(ncid, varid, out)
    end if
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_apply_finidat) ERROR: cannot read '//trim(name))
  end subroutine read_1d

  subroutine read_2d(ncid, name, out)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: name
    real(r8)         , intent(out)   :: out(:,:)
    integer :: varid, status
    status = pio_inq_varid(ncid, trim(name), varid)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_apply_finidat) ERROR: no '//trim(name))
    status = pio_get_var(ncid, varid, out)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_apply_finidat) ERROR: cannot read '//trim(name))
  end subroutine read_2d

end module kelmBgcInitMod

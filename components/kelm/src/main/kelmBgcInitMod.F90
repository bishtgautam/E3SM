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
  ! tools/gen_bgc_finidat_map.py). kelm_finidat_get returns this rank's
  ! columns and patches in host order (kelmFinidatMod's map; call after
  ! kelm_finidat_read).
  !-----------------------------------------------------------------------

  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_sys_mod       , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod       , only : masterproc
  use kelmIO            , only : io_type, pio_subsystem
  use pio
  use iso_c_binding     , only : c_ptr, c_int, c_loc
  use kelm_mod          , only : kELMType, KELM_SUCCESS, kELMRestartFieldFind, &
                                 kELMRestartFieldInfo, kELMRestartFieldSet, &
                                 kELMRestartFieldGet, kELMRestartFieldCount, &
                                 kELMBgcSpinupTransition
  use kelmKokkosStateMod, only : n_kokkos_col, col_of_kcol, n_kokkos_patch, patch_of_kpatch
  use kelmFinidatMod    , only : fi_ncol, fi_npft, kelm_finidat_get
  use kelmSubgridMod    , only : col_landunit, lun_gridcell, lun_wtgcell, col_wtlunit, patch_itype, &
                                 lun_itype, istcrop
  use kelmSoilPropMod   , only : bd_soi, cellorg_soi, zsoi
  use kelmBgcParamsMod  , only : dcn_rf, dcn_cwd_fcel, dcn_cwd_flig, dcc_initial_cn, dcc_initial_cp, &
                                 vp_evergreen, vp_woody, vp_leafcn, vp_leafcp, vp_deadwdcn, &
                                 vp_deadwdcp, vp_nstor
  use kelmSurfdataMod   , only : bgc_gdp, bgc_peatf, bgc_abm, bgc_soilorder, &
                                 bgc_labp, bgc_secp, bgc_occp, bgc_prip

  implicit none
  private

  public :: kelm_bgc_push_surface
  public :: kelm_bgc_apply_finidat
  public :: kelm_bgc_spinup_transition
  public :: kelm_bgc_cold_start
  public :: kelm_bgc_dump_registry
  public :: kelm_crop_apply_finidat
  public :: kelm_crop_cold_start

  integer, parameter :: KIND_NATCOL = 2, KIND_NATPATCH = 3   ! kELM.h KELM_RESTART_KIND_*
  integer, parameter :: KIND_CROPPATCH = 12

  ! The crop state ELM restarts (crop plan C7), paired with the registry:
  ! CropType's Restart, the crop accumulators (TREFAV, TDM5/10, GDD*,
  ! GDDPLANT, GDDTSOI: their _VALUE), veg_es's t_ref2m_min/max and 20-year GDD
  ! means, cnstate_vars' crop members, and the crop parts of veg_cs/ns/ps
  ! and veg_nf/pf, the grain pools among them (CropPatchData, CP-11). htmx
  ! and peaklai are BGC members only crops use: the finidat map sets them to
  ! 0 on every surface, and this list then reads them on crop.
  integer, parameter :: ncrop = 74
  character(len=40), parameter :: crop_field(ncrop) = [character(len=40) :: &
       'crop:trefav', 'crop:t_ref2m_min', 'crop:t_ref2m_min_inst', 'crop:t_a5min', &
       'crop:t_a10min', 'crop:gdd0', 'crop:gdd8', 'crop:gdd10', 'crop:gdd020', 'crop:gdd820', &
       'crop:gdd1020', 'crop:nyrs_crop_active', 'crop:croplive', 'crop:cropplant', &
       'crop:harvdate', 'crop:gddplant', 'crop:gddtsoi', 'crop:vf', 'crop:cphase', 'crop:cvt', &
       'crop:cvp', 'crop:plantmonth', 'crop:plantday', 'crop:harvday', 'crop:crpyld', &
       'crop:dmyield', 'crop:lt50', 'crop:wdd', 'crop:accfsurv', 'crop:countfsurv', &
       'crop:fsurv', 'crop:tcrown', 'crop:rateh', 'crop:rated', 'crop:rater', 'crop:rates', &
       'crop:xt', 'crop:xp', 'crop:xt_bar', 'crop:xp_bar', 'crop:prev_xt_bar', &
       'crop:prev_xp_bar', 'crop:p2ETo', 'crop:p2ETo_bar', 'crop:prev_p2ETo_bar', &
       'crop:P2E_rm', 'crop:ETo', 'crop:idop', 'crop:gddmaturity', 'crop:huileaf', &
       'crop:huigrain', 'crop:cumvd', 'crop:hdidx', 'crop:cs.base.cropseed_deficit', &
       'crop:ns.base.cropseed_deficit', 'crop:ps.base.cropseed_deficit', 'crop:nf.fert_counter', &
       'crop:nf.synthfert', 'crop:nf.manure', 'crop:pf.fert_p', &
       'crop:cs.base.grain', 'crop:ns.base.grain', 'crop:ps.base.grain', &
       'crop:cs.base.grain_storage', 'crop:ns.base.grain_storage', &
       'crop:ps.base.grain_storage', 'crop:aleaf', 'crop:aleafi', 'crop:astem', &
       'crop:astemi', 'crop:grain_flag', 'bgcpatch:cnstate.htmx', &
       'bgcpatch:cnstate.peaklai', 'crop:t_ref2m_max_inst' ]
  character(len=24), parameter :: crop_var(ncrop) = [character(len=24) :: &
       'TREFAV_VALUE', 'T_REF2M_MIN', 'T_REF2M_MIN_INST', 'TDM5_VALUE', &
       'TDM10_VALUE', 'GDD0_VALUE', 'GDD8_VALUE', 'GDD10_VALUE', 'gdd020', 'gdd820', &
       'gdd1020', 'nyrs_crop_active', 'croplive', 'cropplant', &
       'harvdate', 'GDDPLANT_VALUE', 'GDDTSOI_VALUE', 'vf', 'cphase', 'cvt', &
       'cvp', 'plantmonth', 'plantday', 'harvday', 'crpyld', &
       'dmyield', 'lt50', 'wdd', 'accfsurv', 'countfsurv', &
       'fsurv', 'tcrown', 'rateh', 'rated', 'rater', 'rates', &
       'xt', 'xp', 'xt_bar', 'xp_bar', 'prev_xt_bar', &
       'prev_xp_bar', 'p2ETo', 'p2ETo_bar', 'prev_p2ETo_bar', &
       'P2E_rm', 'ETo', 'idop', 'gddmaturity', 'huileaf', &
       'huigrain', 'cumvd', 'hdidx', 'cropseedc_deficit', &
       'cropseedn_deficit', 'cropseedp_deficit', 'fert_counter', &
       'synthfert', 'manure', 'fert_p', &
       'grainc', 'grainn', 'grainp', &
       'grainc_storage', 'grainn_storage', &
       'grainp_storage', 'aleaf', 'aleafi', 'astem', &
       'astemi', 'grain_flag', 'htmx', &
       'peaklai', 'T_REF2M_MAX_INST' ]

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
  integer, parameter :: ncold = 30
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
       'bgccol:cnstate.farea_burned',               &
       'bgccol:ps.sminp_vr' ]                         ! col_ps InitCold: stays 0 below nlevdecomp
  real(r8), parameter :: cold_value(ncold) = [ 0._r8, 1._r8, 0._r8, 0._r8, 0._r8, 0._r8, 1._r8, &
       0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, &
       0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8, 0._r8 ]

  ! The cold start (kelm_bgc_cold_start) sets every field of the finidat map
  ! to 0 except these. spval is ELM's "not set yet" mark: the CH4, fire and
  ! phenology code test for it on the first step.
  integer, parameter :: ncs = 35
  integer :: ncs_i   ! implied do below
  character(len=48), parameter :: cs_field(ncs) = [character(len=48) :: &
       'bgcpatch:cf.tempavg_agnpp',                 & ! VegetationDataType veg_cf: allocated spval
       'bgcpatch:cf.tempavg_bgnpp',                 &
       'bgcpatch:cf.annavg_agnpp',                  &
       'bgcpatch:cf.annavg_bgnpp',                  &
       'bgcpatch:nf.base.plant_alloc',              & ! veg_nf, veg_pf: allocated spval
       'bgcpatch:nf.nutrient.plant_demand',         &
       'bgcpatch:nf.nutrient.avail_retrans',        &
       'bgcpatch:pf.base.plant_alloc',              &
       'bgcpatch:pf.nutrient.plant_demand',         &
       'bgcpatch:pf.nutrient.avail_retrans',        &
       'bgcpatch:biophys.btran2',                   & ! EnergyFluxType: spval until the canopy runs
       'bgccol:cs.base.endb',                       & ! col_cs, col_cf, col_nf: allocated spval
       'bgccol:cf.t_scalar',                        &
       'bgccol:cf.lag_npp',                         &
       'bgccol:nf.f_nit_vr',                        &
       'bgccol:nf.pot_f_nit_vr',                    &
       'bgccol:cnstate.fpg',                        & ! CNStateType: allocated spval
       'bgccol:cnstate.fpg_p',                      &
       'bgccol:cnstate.scalaravg',                  &
       'bgccol:cnstate.lfc',                        &
       'bgccol:ch4.fsat_bef',                       & ! CH4Mod InitCold: "to detect first time-step"
       'bgccol:ch4.annsum_counter',                 &
       'bgccol:ch4.annavg_somhr',                   &
       'bgccol:ch4.annavg_finrw',                   &
       'bgccol:ch4.tempavg_somhr',                  & ! CH4Mod: allocated nan, set on the first step
       'bgccol:ch4.tempavg_finrw',                  &
       'bgccol:ch4.sat.o2stress',                   & ! CH4Mod InitCold: 1
       'bgccol:ch4.unsat.o2stress',                 &
       'bgccol:ch4.layer_sat_lag',                  &
       'bgcpatch:cnstate.dormant_flag',             & ! CNStateType InitCold: 1
       'bgcpatch:cnstate.annavg_t2m',               & ! CNStateType InitCold: 280 K
       'bgccol:cnstate.annavg_t2m',                 &
       'bgcpatch:cnstate.burndate',                 & ! CNStateType: allocated ispval
       'bgccol:ch4.sat.o2_decomp_depth',            & ! spval on nlevsoi layers, 0 below
       'bgccol:ch4.unsat.o2_decomp_depth' ]
  real(r8), parameter :: cs_value(ncs) = [ (spval, ncs_i = 1, 26), 1._r8, 1._r8, 1._r8, 1._r8, &
       280._r8, 280._r8, -9999._r8, spval, spval ]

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
  subroutine kelm_bgc_spinup_transition(elm, file_spinup, spinup_state, logunit)
    !
    ! ELM: col_cs/ns/ps_restart and veg_cs/ns/ps_restart, the branches for
    ! spinup_state /= restart_file_spinup_state: take the soil and dead wood
    ! pools out of, or into, AD spinup. On leaving AD the mineral P pools
    ! restart from the surface file's (required: kelm_bgc_push_surface).
    ! Call after the state is read and before the first step.
    !
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: file_spinup    ! of the run that wrote the file
    integer       , intent(in) :: spinup_state   ! this run's (namelist)
    integer       , intent(in) :: logunit
    integer :: mode, ierr, i, m1, m2, kind, k, c
    logical :: unset
    real(r8), allocatable :: buf(:)
    character(len=*), parameter :: subname = '(kelm_bgc_spinup_transition) '

    ! Leaving AD divides the slow soil pools by scalaravg, which the AD run
    ! keeps at 0 before year 20 and accumulates over years 20-39
    ! (decomp_rate_constants_cn). ELM would divide by that 0; stop instead.
    ! A zero-weight crop column is inactive in ELM: its scalaravg stays the
    ! fill value and its pools are empty, so it is not looked at.
    if (file_spinup == 1 .and. spinup_state == 0) then
       call find(elm, 'bgccol:cnstate.scalaravg', i, m1, m2, kind)
       allocate(buf(m1*m2))
       call kELMRestartFieldGet(elm, i, buf, size(buf), ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: get scalaravg')
       unset = .false.
       do k = 1, m1
          c = col_of_kcol(k)
          if (lun_itype(col_landunit(c)) == istcrop .and. &
              lun_wtgcell(col_landunit(c)) * col_wtlunit(c) <= 0._r8) cycle
          associate (s => buf((k-1)*m2+1:k*m2))
            if (any(s <= 0._r8) .or. any(s >= 1.e35_r8)) unset = .true.
          end associate
       end do
       if (unset) then
          write(logunit,*) subname,'ERROR: cannot leave AD spinup: scalaravg is not set.', &
               ' An AD run must pass model year 20, and should reach year 40, before normal spinup'
          call shr_sys_flush(logunit)   ! the abort would lose it
          call shr_sys_abort(subname//'ERROR: cannot leave AD spinup before model year 20')
       end if
       deallocate(buf)
    end if

    call kELMBgcSpinupTransition(elm, file_spinup, mode, ierr)
    if (ierr /= KELM_SUCCESS) then
       write(logunit,*) subname,'restart file spinup_state =',file_spinup,', this run =',spinup_state
       call shr_sys_abort(subname//'ERROR: in entering/exiting spinup: do not know what to do')
    end if
    if (masterproc .and. mode /= 0) then
       if (mode == 1) write(logunit,*) subname,'taking SOM, deadwood and mineral P pools out of AD spinup mode'
       if (mode == 2) write(logunit,*) subname,'taking SOM and deadwood pools into AD spinup mode'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_bgc_spinup_transition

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
    integer :: status, m, ifld, m1, m2, kind, ierr, file_spinup, varid, k, j, nlev, npool, dumpu
    real(r8), allocatable :: buf(:), v1(:), v2(:,:)
    character(len=128) :: got
    character(len=*), parameter :: subname = '(kelm_bgc_apply_finidat) '

#include "kelmBgcFinidatMap.inc"

    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot open '//trim(fname))

    ! ELM: col_cs_restart -- the file's spinup state; where it differs from
    ! this run's, the pools are converted once they are all read (below).
    status = pio_inq_varid(ncid, 'spinup_state', varid)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no spinup_state on '//trim(fname))
    status = pio_get_var(ncid, varid, file_spinup)
    nlev = dimlen(ncid, 'levgrnd')

    do m = 1, nmap
       call field(map_field(m), ifld, m1, m2, kind)
       if (map_pool(m) > 0) then
          ! A pool slice of a (n, nlevdecomp_full, npools) view: buf((i*nlev+j)*npool+k).
          if (m2 == 0 .or. mod(m2, nlev) /= 0) call shr_sys_abort(subname//'ERROR: pool extent '//trim(map_field(m)))
          npool = m2 / nlev
          allocate(buf(m1*m2), v2(nlev, fi_ncol))
          call kELMRestartFieldGet(elm, ifld, buf, size(buf), ierr)
          call kelm_finidat_get(ncid, fname, map_var(m), v2)
          do k = 1, m1
             do j = 1, nlev
                buf(((k-1)*nlev + (j-1))*npool + map_pool(m)) = v2(j, col_of_kcol(k))
             end do
          end do
          call put(ifld, buf, map_field(m))
          deallocate(buf, v2)
       else if (m2 > 0) then
          if (kind /= KIND_NATCOL .or. m2 /= nlev) call shr_sys_abort(subname//'ERROR: shape '//trim(map_field(m)))
          allocate(buf(m1*m2), v2(nlev, fi_ncol))
          call kelm_finidat_get(ncid, fname, map_var(m), v2)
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
             allocate(v1(size(bgc_gdp)))      ! this rank's cells
             call kelm_finidat_get(ncid, fname, map_var(m), v1)
             do k = 1, m1
                if (kind == KIND_NATCOL) then
                   buf(k) = v1(lun_gridcell(col_landunit(col_of_kcol(k))))
                else
                   call shr_sys_abort(subname//'ERROR: topounit record on a patch field '//trim(map_field(m)))
                end if
             end do
          else if (kind == KIND_NATPATCH) then
             if (m1 /= n_kokkos_patch) call shr_sys_abort(subname//'ERROR: extent '//trim(map_field(m)))
             allocate(v1(fi_npft))
             call kelm_finidat_get(ncid, fname, map_var(m), v1)
             do k = 1, m1
                buf(k) = v1(patch_of_kpatch(k))
             end do
          else if (kind == KIND_NATCOL) then
             if (m1 /= n_kokkos_col) call shr_sys_abort(subname//'ERROR: extent '//trim(map_field(m)))
             allocate(v1(fi_ncol))
             call kelm_finidat_get(ncid, fname, map_var(m), v1)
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

    call kelm_bgc_spinup_transition(elm, file_spinup, spinup_state, logunit)

    ! Validation dump (tools/check_bgc_finidat.py): every mapped field as set
    ! (after the AD enter/exit conversion, as ELM's bgc_s0 record is),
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
  subroutine kelm_bgc_cold_start(elm, spinup_state, logunit, dump_file)
    !
    ! The BGC state of a run without a finidat. ELM: the cold-start blocks of
    ! veg_cs_init, veg_ns_init, veg_ps_init, veg_cf_init, col_cs_init,
    ! col_ns_init, col_ps_init, col_cf_init, and InitCold of CNStateType,
    ! CH4Mod and CanopyStateType, with nu_com = 'RD' and without crops.
    !
    ! Every field the finidat read sets is set here, from the same list
    ! (kelmBgcFinidatMap.inc): 0, cs_field's value, or the seed pools:
    ! - leaf C: 1 gC/m2 displayed on evergreen PFTs, in storage on the others;
    ! - dead stem C: 0.1 gC/m2 on woody PFTs (a nonzero roughness length);
    ! - leaf and dead stem N and P by the PFT's C:N and C:P; the plant N and P
    !   storage pools 10 and 1 where the PFT has nstor;
    ! - SOM: initial_stock, 10 gC/m3 in soil4 and 0 elsewhere, in the layers
    !   above 0.3 m, with N and P by the pool's initial ratios.
    ! The mineral N and P pools start at 0 and grow from deposition. ELM uses
    ! the surface dataset's P pools only on leaving AD spinup (col_ps_restart;
    ! SpinupTransition). The start does not depend on spinup_state.
    !
    type(kELMType)  , intent(in) :: elm
    integer         , intent(in) :: spinup_state
    integer         , intent(in) :: logunit
    character(len=*), intent(in) :: dump_file        ! ' ': none
    integer, parameter :: i_soil4 = 8                ! pools: litr1-3, cwd, soil1-4
    integer, parameter :: nlevsoi = 10               ! ELM: elm_varpar
    real(r8), parameter :: initial_stock_soil4 = 10._r8  ! ELM: DecompCascadeCNMod init_decompcascade_cn
    integer, parameter :: noveg = 0
    integer :: nmap, nconst
    character(len=48), allocatable :: map_field(:), const_field(:)
    character(len=32), allocatable :: map_var(:)
    integer          , allocatable :: map_pool(:)
    real(r8)         , allocatable :: const_value(:)
    real(r8), allocatable :: leaf(:), leaf_st(:), dstem(:), xn(:), xp(:), pool(:)
    integer :: m, kp, it, nset
    character(len=*), parameter :: subname = '(kelm_bgc_cold_start) '

#include "kelmBgcFinidatMap.inc"

    do m = 1, ncs
       if (.not. any(map_field == cs_field(m))) then
          call shr_sys_abort(subname//'ERROR: not a restarted field '//trim(cs_field(m)))
       end if
    end do
    nset = 0
    do m = 1, nmap
       if (m > 1) then
          if (map_field(m) == map_field(m-1)) cycle   ! pool slices: once per view
       end if
       call fill(map_field(m), 0._r8)
       nset = nset + 1
    end do
    do m = 1, nconst
       call fill(const_field(m), const_value(m))
    end do
    do m = 1, ncs
       call fill(cs_field(m), cs_value(m))
    end do
    call zero_below('bgccol:ch4.sat.o2_decomp_depth')
    call zero_below('bgccol:ch4.unsat.o2_decomp_depth')

    ! ---- vegetation ----
    allocate(leaf(n_kokkos_patch), leaf_st(n_kokkos_patch), dstem(n_kokkos_patch), &
             xn(n_kokkos_patch), xp(n_kokkos_patch), pool(n_kokkos_patch))
    leaf = 0._r8; leaf_st = 0._r8; dstem = 0._r8
    do kp = 1, n_kokkos_patch
       it = patch_itype(patch_of_kpatch(kp))
       if (it > ubound(vp_woody,1)) call shr_sys_abort(subname//'ERROR: PFT beyond the parameter file')
       if (it /= noveg) then
          if (vp_evergreen(it) == 1._r8) then
             leaf(kp) = 1._r8
          else if (is_cft(it)) then
             ! ELM VegetationDataType veg_cs%InitCold: prognostic crop types
             ! start bare (no leaf or storage carbon), planted later.
          else
             leaf_st(kp) = 1._r8
          end if
       end if
       if (vp_woody(it) >= 1._r8) dstem(kp) = 0.1_r8
    end do
    call set_patch('bgcpatch:cs.base.leaf'        , leaf)
    call set_patch('bgcpatch:cs.base.leaf_storage', leaf_st)
    call set_patch('bgcpatch:cs.base.deadstem'    , dstem)
    call ratio(leaf, vp_leafcn, vp_leafcp)
    call set_patch('bgcpatch:ns.base.leaf', xn)
    call set_patch('bgcpatch:ps.base.leaf', xp)
    call ratio(leaf_st, vp_leafcn, vp_leafcp)
    call set_patch('bgcpatch:ns.base.leaf_storage', xn)
    call set_patch('bgcpatch:ps.base.leaf_storage', xp)
    call ratio(dstem, vp_deadwdcn, vp_deadwdcp)
    call set_patch('bgcpatch:ns.base.deadstem', xn)
    call set_patch('bgcpatch:ps.base.deadstem', xp)
    do kp = 1, n_kokkos_patch
       pool(kp) = merge(1._r8, 0._r8, vp_nstor(patch_itype(patch_of_kpatch(kp))) > 1.e-6_r8)
    end do
    call set_patch('bgcpatch:ns.base.pool', 10._r8*pool)
    call set_patch('bgcpatch:ps.base.pool', pool)
    deallocate(leaf, leaf_st, dstem, xn, xp, pool)

    ! ---- soil organic matter ----
    call set_som('bgccol:cs.base.decomp_pools_vr', initial_stock_soil4)
    call set_som('bgccol:ns.base.decomp_pools_vr', initial_stock_soil4/dcc_initial_cn(i_soil4))
    call set_som('bgccol:ps.base.decomp_pools_vr', initial_stock_soil4/dcc_initial_cp(i_soil4))

    if (masterproc) then
       write(logunit,*) subname,'BGC cold start: ',nset,' fields and ',nconst,' constants on ', &
            n_kokkos_patch,' patches and ',n_kokkos_col,' columns (spinup_state',spinup_state,')'
       call shr_sys_flush(logunit)
    end if
    ! Validation dump (tools/check_bgc_finidat.py --tag bgc_s0 --state on).
    if (len_trim(dump_file) > 0) call kelm_bgc_dump_registry(elm, dump_file)

  contains

    logical function is_cft(itype)
      use kelmPftvarconMod, only : pftset, pftset_read
      integer, intent(in) :: itype
      is_cft = .false.
      if (.not. pftset_read) return
      if (itype < lbound(pftset%iscft,1) .or. itype > ubound(pftset%iscft,1)) return
      is_cft = pftset%iscft(itype)
    end function is_cft

    subroutine fill(name, val)
      character(len=*), intent(in) :: name
      real(r8)        , intent(in) :: val
      integer :: i, n1, n2, knd, e
      real(r8), allocatable :: b(:)
      call find(elm, name, i, n1, n2, knd)
      allocate(b(n1*max(n2,1)))
      b = val
      call kELMRestartFieldSet(elm, i, b, size(b), e)
      if (e /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: set '//trim(name))
    end subroutine fill

    ! ELM: CH4Mod InitCold -- layers nlevsoi+1:nlevgrnd are 0 on every column.
    subroutine zero_below(name)
      character(len=*), intent(in) :: name
      integer :: i, n1, n2, knd, e, kc
      real(r8), allocatable :: b(:)
      call find(elm, name, i, n1, n2, knd)
      if (n2 /= bgc_nlevdecomp_full) call shr_sys_abort(subname//'ERROR: extent '//trim(name))
      allocate(b(n1*n2))
      b = spval
      do kc = 1, n1
         b((kc-1)*n2+nlevsoi+1:kc*n2) = 0._r8
      end do
      call kELMRestartFieldSet(elm, i, b, size(b), e)
      if (e /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: set '//trim(name))
    end subroutine zero_below

    subroutine set_patch(name, b)
      character(len=*), intent(in) :: name
      real(r8)        , intent(in) :: b(:)
      integer :: i, n1, n2, knd, e
      call find(elm, name, i, n1, n2, knd)
      if (n1 /= size(b) .or. n2 /= 0) call shr_sys_abort(subname//'ERROR: extent '//trim(name))
      call kELMRestartFieldSet(elm, i, b, size(b), e)
      if (e /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: set '//trim(name))
    end subroutine set_patch

    ! N and P of a C pool by the PFT's C:N and C:P; 0 where there is no C
    ! (bare ground's ratios may be 0).
    subroutine ratio(c, cn, cp)
      real(r8), intent(in) :: c(:)
      real(r8), intent(in) :: cn(0:), cp(0:)
      integer :: k, t
      xn = 0._r8; xp = 0._r8
      do k = 1, n_kokkos_patch
         if (c(k) == 0._r8) cycle
         t = patch_itype(patch_of_kpatch(k))
         xn(k) = c(k) / cn(t)
         xp(k) = c(k) / cp(t)
      end do
    end subroutine ratio

    subroutine set_som(name, stock)
      character(len=*), intent(in) :: name
      real(r8)        , intent(in) :: stock
      integer :: i, n1, n2, knd, e, kc, j
      real(r8), allocatable :: b(:)
      call find(elm, name, i, n1, n2, knd)
      if (n2 /= bgc_nlevdecomp_full*bgc_npools) call shr_sys_abort(subname//'ERROR: extent '//trim(name))
      allocate(b(n1*n2))
      b = 0._r8
      do kc = 1, n1
         do j = 1, bgc_nlevdecomp
            if (zsoi(j) < 0.3_r8) b(((kc-1)*bgc_nlevdecomp_full + (j-1))*bgc_npools + i_soil4) = stock
         end do
      end do
      call kELMRestartFieldSet(elm, i, b, size(b), e)
      if (e /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: set '//trim(name))
    end subroutine set_som

  end subroutine kelm_bgc_cold_start

  !-----------------------------------------------------------------------
  subroutine kelm_crop_apply_finidat(elm, fname, logunit)
    !
    ! ELM: CropType :: Restart, the crop accumulators' restart
    ! (accumulMod, crop_prog), veg_es t_ref2m_min/gdd*20, cnstate_vars'
    ! crop members, and the crop records of veg_cs/ns/ps and veg_nf/pf
    ! (crop plan C7): every crop_field from its ELM restart variable. Call
    ! with the crop surface selected, after kelm_bgc_apply_finidat.
    !
    type(kELMType)  , intent(in) :: elm
    character(len=*), intent(in) :: fname
    integer         , intent(in) :: logunit
    type(file_desc_t) :: ncid
    integer :: status, m, k, ifld, m1, m2, kind, ierr
    real(r8), allocatable :: buf(:), v1(:), v2(:,:)
    character(len=128) :: got
    character(len=*), parameter :: subname = '(kelm_crop_apply_finidat) '

    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot open '//trim(fname))
    do m = 1, ncrop
       call kELMRestartFieldFind(elm, trim(crop_field(m)), ifld, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: no registry field '//trim(crop_field(m)))
       call kELMRestartFieldInfo(elm, ifld, got, m1, m2, kind, ierr)
       if (kind /= KIND_CROPPATCH .and. kind /= KIND_NATPATCH) &
            call shr_sys_abort(subname//'ERROR: not a patch field '//trim(crop_field(m)))
       if (m1 /= n_kokkos_patch) call shr_sys_abort(subname//'ERROR: extent '//trim(crop_field(m)))
       allocate(buf(m1*max(m2,1)))
       if (m2 > 0) then
          allocate(v2(m2, fi_npft))
          call kelm_finidat_get(ncid, fname, crop_var(m), v2)
          do k = 1, m1
             buf((k-1)*m2+1:k*m2) = v2(:, patch_of_kpatch(k))
          end do
          deallocate(v2)
       else
          allocate(v1(fi_npft))
          call kelm_finidat_get(ncid, fname, crop_var(m), v1)
          do k = 1, m1
             buf(k) = v1(patch_of_kpatch(k))
          end do
          deallocate(v1)
       end if
       call kELMRestartFieldSet(elm, ifld, buf, size(buf), ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: set '//trim(crop_field(m)))
       deallocate(buf)
    end do
    call pio_closefile(ncid)
    if (masterproc) then
       write(logunit,*) subname,ncrop,' crop fields on ',n_kokkos_patch,' crop patches from ',trim(fname)
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_crop_apply_finidat

  !-----------------------------------------------------------------------
  subroutine kelm_crop_cold_start(elm, logunit)
    !
    ! ELM: veg_cs/ns/ps_init cold start under crop_prog -- the grain pools
    ! start at 0 on crop patches. Every other crop field starts at its
    ! allocation value, which is ELM's InitAllocate/InitCold value
    ! (CropPatchData). Call with the crop surface selected, after
    ! kelm_bgc_cold_start.
    !
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: logunit
    integer :: m, ifld, m1, m2, kind, ierr
    real(r8), allocatable :: buf(:)
    character(len=128) :: got
    character(len=*), parameter :: subname = '(kelm_crop_cold_start) '
    character(len=26), parameter :: zero_field(6) = [character(len=26) :: &
         'crop:cs.base.grain', 'crop:ns.base.grain', 'crop:ps.base.grain', &
         'crop:cs.base.grain_storage', 'crop:ns.base.grain_storage', 'crop:ps.base.grain_storage' ]

    do m = 1, size(zero_field)
       call kELMRestartFieldFind(elm, trim(zero_field(m)), ifld, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: no registry field '//trim(zero_field(m)))
       call kELMRestartFieldInfo(elm, ifld, got, m1, m2, kind, ierr)
       allocate(buf(m1*max(m2,1)))
       buf = 0._r8
       call kELMRestartFieldSet(elm, ifld, buf, size(buf), ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: set '//trim(zero_field(m)))
       deallocate(buf)
    end do
    if (masterproc) then
       write(logunit,*) subname,'crop cold start on ',n_kokkos_patch,' crop patches'
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_crop_cold_start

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

end module kelmBgcInitMod

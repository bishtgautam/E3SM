module kelmKokkosStateMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Stage 3's persistent-state handshake: the boundary between kELM's Fortran
  ! subgrid and its Kokkos Views.
  !
  ! THREE LAYERS, ONE MAP (plans/STATUS.md F):
  !
  !   1. Kokkos Views        packed per surface type -- naturalCol(0:nkc-1),
  !                          naturalPatch(0:nkp-1), urbanLandunit(0:nku-1).
  !                          Lake, wetland and glacier are absent entirely.
  !   2. Fortran buffers     THIS module. Dimensioned over the whole subgrid
  !                          (num_columns, num_patches, num_landunits) in
  !                          kELM's construction order, which follows ELM's
  !                          begc:endc convention -- clump, landunit type,
  !                          then gridcell.
  !   3. history / restart   written from layer 2, permuted to ELM's on-disk
  !      / l2x               gridcell-major order at write time, the way ELM's
  !                          gsMap does it. Not this module's job.
  !
  ! The maps below are what the plan calls "the ELM<->kELM index maps,
  ! persisted in the kELM object". They are built once, from the subgrid's own
  ! type information, and never from loop-position coincidence -- that is the
  ! URBANxx bug (urbanxx_netShortwave_check reading through the wrong filter)
  ! this whole stage exists to prevent.
  !
  ! TWO CHECKS, NEITHER SUFFICIENT ALONE:
  !   kelm_kokkos_check_map_invariants  semantics, no Kokkos involved --
  !                                      bijection, types, patch->column
  !                                      agreement with the subgrid.
  !   kelm_kokkos_verify_maps           plumbing, through Kokkos -- extents,
  !                                      addressability, no silent rejection.
  ! A consistently wrong map passes the second and fails the first.
  !
  ! WHY A SEPARATE BUFFER LAYER AT ALL. The Kokkos side is packed and skips
  ! landunit types it has no kernels for; the Fortran side must keep every
  ! entity, because the Stage 2 comparison against ELM depends on carrying
  ! zero-weight and out-of-scope landunits. Aliasing one onto the other is only
  ! correct when every gridcell has exactly one landunit, which is the
  ! degenerate single-cell case. Hence: map, do not alias.
  !-----------------------------------------------------------------------

  use shr_kind_mod    , only : r8 => shr_kind_r8
  use shr_sys_mod     , only : shr_sys_abort, shr_sys_flush
  use shr_const_mod   , only : SHR_CONST_PI
  use kelmSpmdMod    , only : masterproc, iam
  use kelmSubgridMod , only : num_landunits, num_columns, num_patches, &
                               lun_gridcell, lun_itype, col_landunit, &
                               col_itype, patch_column, patch_itype, &
                               istsoil, istcrop, isturb_tbd, isturb_hd, isturb_md, &
                               patch_wtcol, lun_wtgcell, col_wtlunit, transient_pft, transient_crop
  use kelmSurfaceStateMod , only : surface_state_built, patch_lai, patch_sai, &
                                    patch_height_top, &
                               col_soil_color, col_albsat, col_albdry, col_pct_clay
  use shr_dust_mod   , only : dust_emis_scheme
  use kelmSurfdataMod, only : topo_std, topo_slope, monthly_lai, monthly_sai, &
                               monthly_height_top, monthly_height_bot, &
                               top_stdev_elev, top_sky_view, top_terrain_config, &
                               top_sinsl_cosas, top_sinsl_sinas, &
                               ft_slope_deg, ft_aspect_deg, ft_sky_view_factor, &
                               ft_terrain_config_factor, ft_horizon_angle_deg
  use kelm_kokkos_interface, only : kELMKokkosIsLayoutRight
  use kelmRootMod    , only : rt_btran => btran, rt_rootr => rootr, &
                               rt_rootfr => rootfr, root_built
  use kelmSoilPropMod, only : soil_prop_built, nlevgrnd, nlevtot, &
                               sp_watsat => watsat, sp_bsw => bsw, &
                               sp_sucsat => sucsat, sp_watfc => watfc, &
                               sp_dz => col_dz, sp_tsoisno => col_t_soisno, &
                               sp_liq => col_h2osoi_liq, sp_ice => col_h2osoi_ice
  use kelmPftconMod  , only : z0mr, displar, dleaf, woody, npft_param, pftcon_read, &
                               pft_smpsc => smpsc, pft_smpso => smpso, &
                               pft_tc_stress => tc_stress, &
                               pft_rsub_top_globalmax => rsub_top_globalmax, &
                               pft_rhol => rhol, pft_rhos => rhos, &
                               pft_taul => taul, pft_taus => taus, pft_xl => xl
  use kelmForcingMod , only : forc_z, forc_u, forc_v, forc_ptem, forc_shum, forc_pbot, &
                               forc_tbot, forc_lwrad, forc_rainc, forc_rainl, &
                               forc_snowc, forc_snowl, &
                               forc_swvdr, forc_swndr, forc_swvdf, forc_swndf, &
                               forc_aer, nforcaer, forc_co2
  use kelm_mod       , only : kELMType, KELM_SUCCESS, &
                               kELMSetUseTopSolarRad, &
                               kELMSetUseFinetopRad, kELMTopographicEffectsOnRadiation, &
                               kELMSetCellCO2, &
                               kELMSetUseModifiedInfil, &
                               kELMSetPatchColumn, &
                               kELMSetElai, kELMSetEsai, kELMSetHtop, &
                               kELMRestartFieldFind, kELMRestartFieldSet, &
                               kELMSetRootrPatch, kELMSetRootfr, &
                               kELMSetSmpsc, kELMSetSmpso, &
                               kELMSetRootStressTcStress, &
                               kELMSetSoilColor, kELMSetSoilAlbedo, kELMSetRhol, kELMSetRhos, &
                               kELMSetCoszen, &
                               kELMSetPhenActive, kELMSetMonthlyLai, kELMSetCropIrrigation, &
                               kELMSetMonthlySai, kELMSetMonthlyHtop, &
                               kELMSetWoody, &
                               kELMSetMonthlyHbot, &
                               kELMSetCellLatRad, kELMSetCellLonRad, &
                               kELMSetColGridcell, &
                               kELMGatherNaturalForcing, kELMGatherNaturalStatics, &
                               kELMRestartFieldFind, kELMRestartFieldInfo, &
                               kELMRestartFieldSet, &
                               kELMComputeForcingDerived, &
                               kELMSetTaul, kELMSetTaus, kELMSetXl, &
                               kELMSetForcTCol, kELMSetForcPbotCol, &
                               kELMSetForcQCol, kELMSetForcLwradCol, &
                               kELMSetForcUCol, kELMSetForcVCol, &
                               kELMSetForcThCol, kELMSetForcT, &
                               kELMSetForcRain, kELMSetForcSnow, &
                               kELMSetSharedForcRain, kELMSetSharedForcSnow, &
                               kELMSetDewmx, kELMSetMicroSigma, kELMSetNMelt, &
                               kELMSetFracVegNosno, kELMSetFwet, kELMSetH2ocan, &
                               kELMSetH2osfc, kELMSetIntSnow, &
                               kELMSetFracH2osfc, kELMSetFracSnoEff, &
                               kELMSetDoCapsnow, &
                               kELMSetWatsat, kELMSetBsw, kELMSetSucsat, &
                               kELMSetDustEmisScheme, kELMSetDustSoilStatics, &
                               kELMSetWatfc, kELMSetDz, kELMSetTSoisno, &
                               kELMSetH2osoiLiq, kELMSetH2osoiIce, &
                               kELMSetSmpmin, kELMSetTH2osfc, &
                               kELMSetPatchItype, kELMSetForcHgtPatch, &
                               kELMSetForcSolad, kELMSetForcSolai, &
                               kELMSetForcAer, &
                               kELMSetBtran, &
                               kELMSetAlbgrd, kELMSetAlbgri, &
                               kELMSetAlbsod, kELMSetAlbsoi, &
                               kELMSetAlbsndHst, kELMSetAlbsniHst, &
                               kELMSetAlbd, kELMSetAlbi, &
                               kELMSetFabd, kELMSetFabi, &
                               kELMSetFtdd, kELMSetFtid, kELMSetFtii, &
                               kELMSetSnicarOptics, kELMSetSnowAgeTables, &
                               kELMSetSnicarAerosolOptics, &
                               kELMSetSnicarBcEnhancement, kELMSetModalAer, &
                               kELMSetMssBcphi, kELMSetMssBcpho, kELMSetMssOcphi, kELMSetMssOcpho, &
                               kELMSetMssDst1, kELMSetMssDst2, kELMSetMssDst3, kELMSetMssDst4, &
                               kELMSetWa, kELMSetZwt, &
                               kELMSetTSoisnoSoi, kELMSetH2osoiLiqSoi, &
                               kELMSetH2osoiIceSoi, kELMSetSnwRds, &
                               kELMGetTSoisnoSno, kELMGetDzSno, &
                               kELMSetTSoisnoSno, kELMSetH2osoiLiqSno, &
                               kELMSetH2osoiIceSno, kELMSetDzSno, &
                               kELMSetQflxSnofrzLyr, &
                               kELMSetFlxAbsdv, kELMSetFlxAbsdn, &
                               kELMSetFlxAbsiv, kELMSetFlxAbsin, &
                               kELMSetSnl        , kELMGetSnl, &
                               kELMSetSnowDepth  , kELMGetSnowDepth, &
                               kELMSetFracSno    , kELMGetFracSno, &
                               kELMSetH2osno     , kELMGetH2osno, &
                               kELMSetTGrnd      , kELMGetTGrnd, &
                               kELMSetTVeg       , kELMGetTVeg, &
                               kELMSetFsun       , kELMGetFsun, &
                               kELMSetUrbanTaf   , kELMGetUrbanTaf, &
                               kELMSetUrbanQaf   , kELMGetUrbanQaf, &
                               kELMSetZ0mrPft    , kELMSetDisplarPft, &
                               kELMSetDleaf      , kELMSetQflxSnowMelt, &
                               kELMSetRssunIter  , kELMSetRsshaIter   , &
                               kELMSetNrad       , kELMSetTlaiZ, &
                               kELMSetFsunZ      , kELMSetFabdSunZ, &
                               kELMSetVcmaxcintSun, kELMSetVcmaxcintSha, kELMSetRsubTopGlobalmax, &
                               kELMSetFabiSunZ   , kELMSetFabdShaZ, &
                               kELMSetFabiShaZ

  implicit none
  save
  private

  !--------------------------------------------------------------------------
  ! The maps. Forward maps are 0-based, because that is what the Kokkos side
  ! indexes with (see patch.patch_column(p) in BareGroundFluxesImpl.h); a -1
  ! marks an entity kELM's C++ side does not carry. Reverse maps are 1-based
  ! Fortran indices.
  !--------------------------------------------------------------------------
  integer, public, pointer :: kcol_of_col(:)     => null()  ! (num_columns)   -> 0-based, or -1
  integer, public, pointer :: col_of_kcol(:)     => null()  ! (n_nat_col)     -> 1-based column
  integer, public, pointer :: kpatch_of_patch(:) => null()  ! (num_patches)   -> 0-based, or -1
  integer, public, pointer :: patch_of_kpatch(:) => null()  ! (n_nat_patch)   -> 1-based patch
  integer, public, pointer :: kurb_of_lun(:)     => null()  ! (num_landunits) -> 0-based, or -1
  integer, public, pointer :: lun_of_kurb(:)     => null()  ! (n_urb_lun)     -> 1-based landunit

  ! The crop surface (crop plan C4): crop columns and patches, packed in
  ! ascending subgrid order, as the natural maps. Empty without a crop landunit.
  integer, public, pointer :: kcrop_of_col(:)    => null()  ! (num_columns)   -> 0-based, or -1
  integer, public, pointer :: col_of_kcrop(:)    => null()  ! (n_crop_col)    -> 1-based column
  integer, public, pointer :: kcropp_of_patch(:) => null()  ! (num_patches)   -> 0-based, or -1
  integer, public, pointer :: patch_of_kcropp(:) => null()  ! (n_crop_patch)  -> 1-based patch
  integer, public :: n_crop_col   = 0
  integer, public :: n_crop_patch = 0
  ! Which soil surface the natural maps above hold now (crop plan C5,
  ! option (a)): 0 natural, 1 crop. kelm_kokkos_select_soil_surface swaps
  ! them with the crop maps and, in the library, naturalCol with cropCol, so
  ! the natural seeding routines rerun unchanged seed crop.
  integer, public :: soil_surface_selected = 0

  integer, public :: n_kokkos_col   = 0
  integer, public :: n_kokkos_patch = 0
  integer, public :: n_kokkos_urb   = 0

  logical, public :: kokkos_state_built = .false.
  logical, private :: latlon_pushed(0:1) = .false.   ! per soil surface

  public :: kelm_kokkos_state_init
  public :: kelm_kokkos_select_soil_surface
  public :: kelm_kokkos_push_crop_hist_weights
  public :: kelm_kokkos_check_map_invariants
  public :: kelm_kokkos_seed_topology
  public :: kelm_kokkos_seed_state
  public :: kelm_kokkos_seed_canopy_hydrology
  public :: kelm_kokkos_push_top_solar_rad
  public :: kelm_kokkos_push_finetop_rad
  public :: kelm_kokkos_set_modified_infil
  logical, private :: finetop_on = .false.   ! kelm_kokkos_push_finetop_rad was called
  public :: kelm_kokkos_seed_soil_properties
  public :: kelm_kokkos_seed_albedo
  public :: kelm_kokkos_seed_pftpar
  public :: kelm_kokkos_seed_stomata_closed
  public :: kelm_kokkos_push_latlon
  public :: kelm_push_monthly_phenology
  public :: kelm_kokkos_push_phen_active
  public :: kelm_kokkos_push_crop_irrigation
  public :: kelm_kokkos_push_crop_phenology
  public :: kelm_kokkos_push_forcing
  public :: kelm_kokkos_push_root_statics
  public :: kelm_kokkos_push_snicar_tables
  public :: kelm_kokkos_set_modal_aer
  public :: kelm_kokkos_push_finidat
  public :: kelm_kokkos_reseed_finidat_snow
  public :: kelm_kokkos_verify_maps
  public :: kelm_kokkos_state_clean

contains

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_state_init(logunit)
    !
    ! Build the packed maps from the subgrid's landunit types. Must agree,
    ! entity for entity, with kelm_count_for_create in kelmMod.F90 -- the
    ! counts it produced are the extents kELMCreate allocated, and a setter
    ! whose length disagrees is rejected with KELM_ERR_SIZE_MISMATCH and
    ! LEAVES THE VIEW UNTOUCHED AT ZERO (STATUS.md E.1). Checked below rather
    ! than assumed.
    !
    implicit none
    integer, intent(in) :: logunit
    integer :: l, c, p, kc, kp, ku
    character(len=*), parameter :: subname = '(kelm_kokkos_state_init) '

    if (num_columns <= 0 .or. num_patches <= 0 .or. num_landunits <= 0) then
       call shr_sys_abort(subname//'ERROR: subgrid is not ready')
    end if

    call kelm_kokkos_state_clean()

    allocate(kcol_of_col(num_columns), kpatch_of_patch(num_patches), &
             kurb_of_lun(num_landunits))
    kcol_of_col = -1; kpatch_of_patch = -1; kurb_of_lun = -1

    ! ---- pass 1: count, in the same order the packed views are laid out ----
    kc = 0; kp = 0; ku = 0
    do c = 1, num_columns
       if (lun_itype(col_landunit(c)) == istsoil) kc = kc + 1
    end do
    do p = 1, num_patches
       if (lun_itype(col_landunit(patch_column(p))) == istsoil) kp = kp + 1
    end do
    do l = 1, num_landunits
       if (is_urban(lun_itype(l))) ku = ku + 1
    end do

    n_kokkos_col = kc; n_kokkos_patch = kp; n_kokkos_urb = ku
    allocate(col_of_kcol(max(kc,1)), patch_of_kpatch(max(kp,1)), &
             lun_of_kurb(max(ku,1)))
    col_of_kcol = 0; patch_of_kpatch = 0; lun_of_kurb = 0

    ! ---- pass 2: assign, ascending in Fortran subgrid order ----
    ! Ascending order is the contract: it is what makes the packed index a
    ! stable function of the subgrid rather than of iteration accident, and it
    ! is what lets the reverse map be a plain gather.
    kc = 0
    do c = 1, num_columns
       if (lun_itype(col_landunit(c)) == istsoil) then
          kcol_of_col(c) = kc          ! 0-based for the Kokkos side
          kc = kc + 1
          col_of_kcol(kc) = c          ! 1-based Fortran column
       end if
    end do

    kp = 0
    do p = 1, num_patches
       if (lun_itype(col_landunit(patch_column(p))) == istsoil) then
          kpatch_of_patch(p) = kp
          kp = kp + 1
          patch_of_kpatch(kp) = p
       end if
    end do

    ku = 0
    do l = 1, num_landunits
       if (is_urban(lun_itype(l))) then
          kurb_of_lun(l) = ku
          ku = ku + 1
          lun_of_kurb(ku) = l
       end if
    end do

    ! ---- the crop surface: the same two passes over istcrop entities ----
    allocate(kcrop_of_col(num_columns), kcropp_of_patch(num_patches))
    kcrop_of_col = -1; kcropp_of_patch = -1
    kc = count(lun_itype(col_landunit(1:num_columns)) == istcrop)
    kp = count(lun_itype(col_landunit(patch_column(1:num_patches))) == istcrop)
    n_crop_col = kc; n_crop_patch = kp
    allocate(col_of_kcrop(max(kc,1)), patch_of_kcropp(max(kp,1)))
    col_of_kcrop = 0; patch_of_kcropp = 0
    kc = 0
    do c = 1, num_columns
       if (lun_itype(col_landunit(c)) == istcrop) then
          kcrop_of_col(c) = kc
          kc = kc + 1
          col_of_kcrop(kc) = c
       end if
    end do
    kp = 0
    do p = 1, num_patches
       if (lun_itype(col_landunit(patch_column(p))) == istcrop) then
          kcropp_of_patch(p) = kp
          kp = kp + 1
          patch_of_kcropp(kp) = p
       end if
    end do

    kokkos_state_built = .true.

    if (n_crop_col > 0) write(logunit,*) subname,'rank ',iam,' packed maps: crop columns ', &
                                         n_crop_col,' crop patches ',n_crop_patch
    write(logunit,*) subname,'rank ',iam,' packed maps: natural columns ', &
                     n_kokkos_col,' natural patches ',n_kokkos_patch, &
                     ' urban landunits ',n_kokkos_urb
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_state_init

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_select_soil_surface(elm, surface)
    !
    ! Select the soil surface (0 natural, 1 crop) on both sides at once: the
    ! library's natural members (kELMSelectSoilSurface) and this module's
    ! packed natural maps. Only a seeding block selects crop; it must
    ! select natural again before anything else runs.
    !
    use kelm_mod, only : kELMSelectSoilSurface
    implicit none
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: surface
    integer :: ierr, itmp
    integer, pointer :: ptmp(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_select_soil_surface) '

    call require_built(subname)
    if (surface == soil_surface_selected) return
    call kELMSelectSoilSurface(elm, surface, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMSelectSoilSurface')
    ptmp => kcol_of_col;     kcol_of_col => kcrop_of_col;        kcrop_of_col => ptmp
    ptmp => col_of_kcol;     col_of_kcol => col_of_kcrop;        col_of_kcrop => ptmp
    ptmp => kpatch_of_patch; kpatch_of_patch => kcropp_of_patch; kcropp_of_patch => ptmp
    ptmp => patch_of_kpatch; patch_of_kpatch => patch_of_kcropp; patch_of_kcropp => ptmp
    itmp = n_kokkos_col;   n_kokkos_col = n_crop_col;     n_crop_col = itmp
    itmp = n_kokkos_patch; n_kokkos_patch = n_crop_patch; n_crop_patch = itmp
    soil_surface_selected = surface
  end subroutine kelm_kokkos_select_soil_surface

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_crop_hist_weights(elm, logunit)
    !
    ! The crop landunit's place in the history and lnd2atm cell means (crop
    ! plan C5): per packed natural column (one per cell), the cell's ACTIVE
    ! crop columns and patches with their weight on the cell -- ELM's
    ! wtgcell, the landunit weight times the column (and patch) weight. A
    ! zero-weight column carries nothing into ELM's c2g and is left out.
    ! Needs the natural landunit weights pushed first (lake, urban or
    ! glacier init; kelm_hist_init pushes them when none of those did).
    !
    use kelm_mod, only : kELMHistorySetCropWeights, kELMSetCropLandunits
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kc, k, c, p, g, ncell, nci, npi, ierr
    integer , allocatable :: kc_of_cell(:), cptr(:), cidx(:), pptr(:), pidx(:), ncol(:), npch(:)
    real(r8), allocatable :: cwt(:), pwt(:), cwtl(:)
    integer , allocatable :: clun(:)
    real(r8) :: w
    character(len=*), parameter :: subname = '(kelm_kokkos_push_crop_hist_weights) '

    call require_built(subname)
    if (soil_surface_selected /= 0) call shr_sys_abort(subname//'ERROR: crop surface selected')
    ncell = maxval(lun_gridcell(1:num_landunits))
    allocate(kc_of_cell(ncell), ncol(n_kokkos_col), npch(n_kokkos_col))
    kc_of_cell = -1; ncol = 0; npch = 0
    do kc = 1, n_kokkos_col
       kc_of_cell(lun_gridcell(col_landunit(col_of_kcol(kc)))) = kc
    end do
    ! Count, then fill, the active crop columns and patches per cell.
    do k = 1, n_crop_col
       c = col_of_kcrop(k); g = lun_gridcell(col_landunit(c))
       if (kc_of_cell(g) < 0) call shr_sys_abort(subname//'ERROR: a crop cell has no natural column')
       if (lun_wtgcell(col_landunit(c))*col_wtlunit(c) > 0._r8) ncol(kc_of_cell(g)) = ncol(kc_of_cell(g)) + 1
    end do
    do k = 1, n_crop_patch
       p = patch_of_kcropp(k); c = patch_column(p); g = lun_gridcell(col_landunit(c))
       if (lun_wtgcell(col_landunit(c))*col_wtlunit(c)*patch_wtcol(p) > 0._r8) &
            npch(kc_of_cell(g)) = npch(kc_of_cell(g)) + 1
    end do
    allocate(cptr(n_kokkos_col+1), pptr(n_kokkos_col+1))
    cptr(1) = 0; pptr(1) = 0
    do kc = 1, n_kokkos_col
       cptr(kc+1) = cptr(kc) + ncol(kc)
       pptr(kc+1) = pptr(kc) + npch(kc)
    end do
    nci = cptr(n_kokkos_col+1); npi = pptr(n_kokkos_col+1)
    allocate(cidx(max(nci,1)), cwt(max(nci,1)), pidx(max(npi,1)), pwt(max(npi,1)))
    ncol = 0; npch = 0
    do k = 1, n_crop_col
       c = col_of_kcrop(k); g = lun_gridcell(col_landunit(c)); kc = kc_of_cell(g)
       w = lun_wtgcell(col_landunit(c))*col_wtlunit(c)
       if (w > 0._r8) then
          ncol(kc) = ncol(kc) + 1
          cidx(cptr(kc) + ncol(kc)) = k - 1
          cwt (cptr(kc) + ncol(kc)) = w
       end if
    end do
    do k = 1, n_crop_patch
       p = patch_of_kcropp(k); c = patch_column(p); g = lun_gridcell(col_landunit(c)); kc = kc_of_cell(g)
       w = lun_wtgcell(col_landunit(c))*col_wtlunit(c)*patch_wtcol(p)
       if (w > 0._r8) then
          npch(kc) = npch(kc) + 1
          pidx(pptr(kc) + npch(kc)) = k - 1
          pwt (pptr(kc) + npch(kc)) = w
       end if
    end do
    ! The crop landunits, for the landunit means the library takes itself.
    allocate(clun(n_crop_col), cwtl(n_crop_col))
    do k = 1, n_crop_col
       c = col_of_kcrop(k)
       cwtl(k) = col_wtlunit(c)
       clun(k) = 0
       if (k > 1) then
          clun(k) = clun(k-1)
          if (col_landunit(c) /= col_landunit(col_of_kcrop(k-1))) clun(k) = clun(k) + 1
       end if
    end do
    call kELMSetCropLandunits(elm, clun, cwtl, n_crop_col, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMSetCropLandunits failed')
    deallocate(clun, cwtl)
    call kELMHistorySetCropWeights(elm, cptr, cidx, cwt, nci, pptr, pidx, pwt, npi, &
                                   n_kokkos_col, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistorySetCropWeights failed')
    if (masterproc) then
       write(logunit,*) subname,'crop in the cell means: ',nci,' active columns, ',npi, &
            ' active patches; first cell crop weight ',sum(cwt(1:cptr(2)))
       call shr_sys_flush(logunit)
    end if
    deallocate(kc_of_cell, ncol, npch, cptr, pptr, cidx, cwt, pidx, pwt)
  end subroutine kelm_kokkos_push_crop_hist_weights

  !-----------------------------------------------------------------------
  logical function is_urban(ltype)
    implicit none
    integer, intent(in) :: ltype
    is_urban = (ltype == isturb_tbd) .or. (ltype == isturb_hd) .or. &
               (ltype == isturb_md)
  end function is_urban

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_check_map_invariants(logunit, nfail)
    !
    ! Check the maps against the subgrid, with no Kokkos in the picture.
    !
    ! This is the half that has teeth about MEANING. Every property below is
    ! checked against kelmSubgridMod's own arrays, so a map that is internally
    ! consistent but wrong about which entity is which fails here even though
    ! it would round-trip cleanly through the Views.
    !
    implicit none
    integer, intent(in)  :: logunit
    integer, intent(out) :: nfail
    integer :: l, c, p, kc, kp, ku, kcol
    integer, allocatable :: hits(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_check_map_invariants) '

    call require_built(subname)
    nfail = 0

    ! ---- 1. forward and reverse are mutual inverses ----------------------
    do kc = 1, n_kokkos_col
       c = col_of_kcol(kc)
       if (c < 1 .or. c > num_columns) then
          call fail(logunit, nfail, subname//'col_of_kcol out of range at packed ', kc-1)
       else if (kcol_of_col(c) /= kc-1) then
          call fail(logunit, nfail, subname//'column map is not invertible at packed ', kc-1)
       end if
    end do
    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp)
       if (p < 1 .or. p > num_patches) then
          call fail(logunit, nfail, subname//'patch_of_kpatch out of range at packed ', kp-1)
       else if (kpatch_of_patch(p) /= kp-1) then
          call fail(logunit, nfail, subname//'patch map is not invertible at packed ', kp-1)
       end if
    end do
    do ku = 1, n_kokkos_urb
       l = lun_of_kurb(ku)
       if (l < 1 .or. l > num_landunits) then
          call fail(logunit, nfail, subname//'lun_of_kurb out of range at packed ', ku-1)
       else if (kurb_of_lun(l) /= ku-1) then
          call fail(logunit, nfail, subname//'urban map is not invertible at packed ', ku-1)
       end if
    end do

    ! ---- 2. every packed slot is claimed exactly once --------------------
    ! Catches a map that is a function but not a bijection: two Fortran
    ! entities landing on one slot silently drops one of them.
    allocate(hits(max(n_kokkos_col,1))); hits = 0
    do c = 1, num_columns
       if (kcol_of_col(c) >= 0) hits(kcol_of_col(c)+1) = hits(kcol_of_col(c)+1) + 1
    end do
    do kc = 1, n_kokkos_col
       if (hits(kc) /= 1) call fail(logunit, nfail, &
            subname//'packed column slot claimed more or less than once: ', kc-1)
    end do
    deallocate(hits)

    allocate(hits(max(n_kokkos_patch,1))); hits = 0
    do p = 1, num_patches
       if (kpatch_of_patch(p) >= 0) hits(kpatch_of_patch(p)+1) = hits(kpatch_of_patch(p)+1) + 1
    end do
    do kp = 1, n_kokkos_patch
       if (hits(kp) /= 1) call fail(logunit, nfail, &
            subname//'packed patch slot claimed more or less than once: ', kp-1)
    end do
    deallocate(hits)

    ! ---- 3. membership matches landunit type, both ways ------------------
    ! An entity is mapped IF AND ONLY IF kELM's C++ side carries its type.
    ! The "only if" direction is the one that matters: a lake column leaking
    ! into the natural-column pack would be handed to soil kernels.
    do c = 1, num_columns
       if ((lun_itype(col_landunit(c)) == istsoil) .neqv. (kcol_of_col(c) >= 0)) then
          call fail(logunit, nfail, subname//'column mapped against its type: ', c)
       end if
    end do
    do p = 1, num_patches
       if ((lun_itype(col_landunit(patch_column(p))) == istsoil) .neqv. &
           (kpatch_of_patch(p) >= 0)) then
          call fail(logunit, nfail, subname//'patch mapped against its type: ', p)
       end if
    end do
    do l = 1, num_landunits
       if (is_urban(lun_itype(l)) .neqv. (kurb_of_lun(l) >= 0)) then
          call fail(logunit, nfail, subname//'landunit mapped against its type: ', l)
       end if
    end do

    ! ---- 4. patch->column agrees with the subgrid ------------------------
    ! The packed patch_column the kernels dereference must name the packed
    ! slot of the SAME column kelmSubgridMod put the patch on.
    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp)
       kcol = kcol_of_col(patch_column(p))
       if (kcol < 0 .or. kcol >= n_kokkos_col) then
          call fail(logunit, nfail, subname//'packed patch has no packed column: ', kp-1)
       else if (col_of_kcol(kcol+1) /= patch_column(p)) then
          call fail(logunit, nfail, subname//'packed patch->column disagrees with subgrid: ', kp-1)
       end if
    end do

    if (nfail == 0) then
       write(logunit,*) subname,'rank ',iam,' PASSED: maps are bijective, ', &
                        'type-consistent, and agree with the subgrid'
    else
       write(logunit,*) subname,'rank ',iam,' FAILED: ',nfail,' violations'
    end if
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_check_map_invariants

  !-----------------------------------------------------------------------
  subroutine fail(logunit, nfail, message, idx)
    implicit none
    integer, intent(in) :: logunit, idx
    integer, intent(inout) :: nfail
    character(len=*), intent(in) :: message
    nfail = nfail + 1
    if (nfail <= 10) write(logunit,*) trim(message), idx
  end subroutine fail

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_seed_topology(elm, logunit)
    !
    ! Push the one piece of topology the Kokkos kernels dereference directly:
    ! for every packed natural patch, the packed index of the column it sits
    ! on. Every kernel that touches both levels does `const int c =
    ! patch.patch_column(p)` and indexes a column view with it, so this map
    ! being wrong is silent corruption rather than a crash.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kp, p, ierr
    integer, allocatable :: buf(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_seed_topology) '

    call require_built(subname)

    allocate(buf(n_kokkos_patch))
    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp)
       buf(kp) = kcol_of_col(patch_column(p))
       if (buf(kp) < 0) then
          call shr_sys_abort(subname//'ERROR: natural patch on an unmapped column')
       end if
    end do

    call kELMSetPatchColumn(elm, buf, n_kokkos_patch, ierr)
    call check(ierr, subname, 'PatchColumn')
    deallocate(buf)

    write(logunit,*) subname,'rank ',iam,' seeded patch->column for ', &
                     n_kokkos_patch,' packed patches'
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_seed_topology

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_seed_state(elm, logunit)
    !
    ! Seed once. The plan's "at init and at restart only" crossing: everything
    ! here is state that does not change per timestep while the kernels are
    ! off, so it is pushed once rather than every step.
    !
    ! WHAT IS SEEDED, AND FROM WHERE:
    !   Elai, Esai, Htop  Stage 2's interpolated satellite phenology. Real
    !                     data, exact against ELM's restart already.
    !   Snl, H2osno,      ELM's cold start (ColumnDataType InitCold):
    !   SnowDepth,        no snow, t_soisno = 274 K for non-lake columns and
    !   FracSno, TGrnd    t_grnd = t_soisno(snl+1), so 274 K here. Lake's
    !                     277 K does not arise: the packed natural-column view
    !                     carries no lake.
    !   TVeg              283 K (VegetationDataType InitCold). The 297.56 /
    !                     289.46 branches are use_vancouver / use_mexicocity,
    !                     both off.
    !
    ! DELIBERATELY NOT SEEDED: the soil hydraulic properties (Watsat, Watfc,
    ! Sucsat, Bsw). kELM has setters for them, but they are not surfdata
    ! fields -- ELM derives them from sand, clay and organic matter through the
    ! pedotransfer functions in iniTimeConst. Porting that is real physics
    ! work, it belongs with the kernels that read those arrays, and guessing it
    ! here would put plausible-looking wrong numbers underneath Stage 4. Stage
    ! 2 already stores the raw sand/clay/organic per column, so the inputs are
    ! ready when that port happens.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kc, kp, p, ierr
    real(r8), allocatable :: rcol(:), rpatch(:)
    integer , allocatable :: icol(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_seed_state) '
    real(r8), parameter :: t_grnd_cold = 274.0_r8   ! ELM ColumnDataType InitCold
    real(r8), parameter :: t_veg_cold  = 283.0_r8   ! ELM VegetationDataType InitCold

    call require_built(subname)
    if (.not. surface_state_built) then
       call shr_sys_abort(subname//'ERROR: surface state is not ready')
    end if

    allocate(rcol(n_kokkos_col), icol(n_kokkos_col), rpatch(n_kokkos_patch))

    ! ---- natural columns: cold start, no snow ----
    icol = 0
    call kELMSetSnl(elm, icol, n_kokkos_col, ierr);       call check(ierr, subname, 'Snl')
    rcol = 0.0_r8
    call kELMSetH2osno(elm, rcol, n_kokkos_col, ierr);    call check(ierr, subname, 'H2osno')
    call kELMSetSnowDepth(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'SnowDepth')
    call kELMSetFracSno(elm, rcol, n_kokkos_col, ierr);   call check(ierr, subname, 'FracSno')
    rcol = t_grnd_cold
    call kELMSetTGrnd(elm, rcol, n_kokkos_col, ierr);     call check(ierr, subname, 'TGrnd')

    ! ---- natural patches: cold-start canopy plus real phenology ----
    rpatch = t_veg_cold
    call kELMSetTVeg(elm, rpatch, n_kokkos_patch, ierr);  call check(ierr, subname, 'TVeg')

    ! Exposed LAI/SAI, not raw TLAI/TSAI. With no snow the burial term is the
    ! identity, but ELM's SatellitePhenologyMod also zeroes anything below
    ! 0.05 rather than carrying a sliver of canopy, and downstream kernels
    ! branch on exactly that threshold.
    do kp = 1, n_kokkos_patch
       rpatch(kp) = elai_seeded(kp)
    end do
    call kELMSetElai(elm, rpatch, n_kokkos_patch, ierr);  call check(ierr, subname, 'Elai')

    do kp = 1, n_kokkos_patch
       rpatch(kp) = esai_seeded(kp)
    end do
    call kELMSetEsai(elm, rpatch, n_kokkos_patch, ierr);  call check(ierr, subname, 'Esai')

    do kp = 1, n_kokkos_patch
       rpatch(kp) = patch_height_top(patch_of_kpatch(kp))
    end do
    call kELMSetHtop(elm, rpatch, n_kokkos_patch, ierr);  call check(ierr, subname, 'Htop')

    deallocate(rcol, icol, rpatch)

    write(logunit,*) subname,'rank ',iam,' seeded cold-start state and ', &
                     'phenology for ',n_kokkos_col,' columns ',n_kokkos_patch, &
                     ' patches'
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_seed_state

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_seed_soil_properties(elm, logunit)
    !
    ! Push the derived soil hydraulic properties, which eight kernels read.
    !
    ! THE 2-D LAYOUT TRAP, RESOLVED. SetView2D wraps the caller's pointer in
    ! the DEVICE VIEW'S OWN LAYOUT and deep-copies -- it does not transpose.
    ! So a Fortran (column, layer) array is correct only when the views are
    ! LayoutLeft, which is kELM's default (LAYOUT_RIGHT is an option, and it
    ! is OFF). Under LayoutRight the same call would silently transpose,
    ! putting layer 2's value in column 2 and reporting success -- the same
    ! class of bug as the CDL dimension-order reversal in STATUS G.
    !
    ! Queried at runtime rather than assumed, because it is a build option of
    ! a submodule and nothing else here would notice it changing.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kc, c, j, kp, ierr, sz(2)
    real(r8), allocatable :: buf(:,:), rcol1(:), rpatch1(:)
    integer , allocatable :: ipatch1(:)
    real(r8), parameter :: smpmin_const  = -1.0e8_r8   ! ELM SoilStateType
    real(r8), parameter :: t_h2osfc_cold = 274.0_r8    ! ELM ColumnDataType InitCold
    character(len=*), parameter :: subname = '(kelm_kokkos_seed_soil_properties) '

    call require_built(subname)
    if (.not. soil_prop_built) then
       call shr_sys_abort(subname//'ERROR: soil properties are not built')
    end if

    if (kELMKokkosIsLayoutRight() /= 0) then
       call shr_sys_abort(subname//'ERROR: kELM was built LayoutRight; the '// &
            '(column,layer) buffers here are Fortran-ordered and would be '// &
            'silently transposed. Transpose them here before removing this.')
    end if

    sz(1) = n_kokkos_col
    sz(2) = nlevgrnd
    allocate(buf(n_kokkos_col, nlevgrnd))

    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_watsat(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetWatsat(elm, buf, sz, ierr); call check(ierr, subname, 'Watsat')

    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_bsw(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetBsw(elm, buf, sz, ierr);    call check(ierr, subname, 'Bsw')

    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_sucsat(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetSucsat(elm, buf, sz, ierr); call check(ierr, subname, 'Sucsat')

    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_watfc(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetWatfc(elm, buf, sz, ierr);  call check(ierr, subname, 'Watfc')

    deallocate(buf)

    ! ---- cold-start column state, on the snow+ground index space ----
    ! These views are (nc, NLEVTOT = 20), not NLEVGRND: they span ELM's
    ! -nlevsno+1 .. nlevgrnd. Passing a 15-wide buffer would be rejected with
    ! KELM_ERR_SIZE_MISMATCH and leave the view at zero, silently.
    sz(2) = nlevtot
    allocate(buf(n_kokkos_col, nlevtot))

    do j = 1, nlevtot
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_dz(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetDz(elm, buf, sz, ierr);        call check(ierr, subname, 'Dz')

    do j = 1, nlevtot
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_tsoisno(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetTSoisno(elm, buf, sz, ierr);   call check(ierr, subname, 'TSoisno')

    do j = 1, nlevtot
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_liq(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetH2osoiLiq(elm, buf, sz, ierr); call check(ierr, subname, 'H2osoiLiq')

    do j = 1, nlevtot
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_ice(col_of_kcol(kc), j)
       end do
    end do
    call kELMSetH2osoiIce(elm, buf, sz, ierr); call check(ierr, subname, 'H2osoiIce')

    deallocate(buf)

    ! ---- the scalars CanopyTemperature reads but does not write ----
    ! Only four: everything else it appears to want -- zii, the three
    ! forc_hgt_*_patch, t_ssbef, t_h2osfc_bef -- it COMPUTES, exactly as ELM
    ! does. Seeding those would have been wasted work at best and a
    ! disagreement with the kernel at worst.
    allocate(rcol1(n_kokkos_col))
    call cell_set_1d(elm, 'cell:smpmin', spread(smpmin_const, 1, ncells_local()))
    call kELMGatherNaturalStatics(elm, ierr);            call check(ierr, subname, 'GatherNaturalStatics')
    rcol1 = t_h2osfc_cold
    call kELMSetTH2osfc(elm, rcol1, n_kokkos_col, ierr); call check(ierr, subname, 'TH2osfc')
    deallocate(rcol1)

    allocate(ipatch1(n_kokkos_patch), rpatch1(n_kokkos_patch))
    do kp = 1, n_kokkos_patch
       ipatch1(kp) = patch_itype(patch_of_kpatch(kp))
    end do
    call kELMSetPatchItype(elm, ipatch1, n_kokkos_patch, ierr)
    call check(ierr, subname, 'PatchItype')

    deallocate(ipatch1, rpatch1)

    ! NOTE: forc_hgt_patch is NOT seeded here. It comes from forc_z, which the
    ! coupler import fills in lnd_run_mct -- after init. Seeding it here
    ! captured the zero the array is allocated with, which made
    ! zldis = z0mg in BareGroundFluxes, so log(zldis/z0mg) = 0 and ustar
    ! divided by zero. It is crossed each step instead, with the rest of the
    ! forcing.

    ! Dust (ELM DUSTMod): the driver's emission scheme (shr_dust_nl, read by
    ! seq_flds_set on every rank), and the two clay statics of SoilStateType
    ! InitTimeConst from the top soil layer's clay -- after the 1% fix for
    ! zero sand and clay, which ELM applies to clay3d in place before it.
    ! ELM: SoilStateType :: gwc_thr_col, mss_frc_cly_vld_col
    call kELMSetDustEmisScheme(elm, dust_emis_scheme, ierr)
    call check(ierr, subname, 'DustEmisScheme')
    block
      real(r8), allocatable :: gwc(:), mss(:)
      integer :: kd
      allocate(gwc(n_kokkos_col), mss(n_kokkos_col))
      do kd = 1, n_kokkos_col
         gwc(kd) = 0.17_r8 + 0.14_r8 * col_pct_clay(col_of_kcol(kd), 1) * 0.01_r8
         mss(kd) = min(col_pct_clay(col_of_kcol(kd), 1) * 0.01_r8, 0.20_r8)
      end do
      call kELMSetDustSoilStatics(elm, gwc, mss, n_kokkos_col, ierr)
      call check(ierr, subname, 'DustSoilStatics')
      deallocate(gwc, mss)
    end block
    if (iam == 0) write(logunit,*) subname,'dust_emis_scheme = ', dust_emis_scheme

    write(logunit,*) subname,'rank ',iam,' seeded watsat/bsw/sucsat/watfc (', &
                     nlevgrnd,' layers) and dz/t_soisno/h2osoi_liq/h2osoi_ice (', &
                     nlevtot,' layers) for ',n_kokkos_col,' columns'
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_seed_soil_properties

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_seed_albedo(elm, logunit)
    !
    ! ELM's cold-start albedos (SurfaceAlbedoType InitCold).
    !
    ! WHY THIS IS ENOUGH TO START, AND WHY IT IS NOT ENOUGH TO FINISH.
    !
    ! SurfaceAlbedo runs at the END of ELM's timestep (elm_driver line ~1500,
    ! gated on doalb), so the albedos SurfaceRadiation reads at step N were
    ! computed at the end of step N-1. The dependency is TEMPORAL, not
    ! within-step -- which is why SurfaceRadiation can run before
    ! SurfaceAlbedo exists, provided something supplies step one's values.
    !
    ! ELM supplies them exactly here: lnd_run_mct wraps elm_drv in
    ! `do while (.not. dosend)` and sets doalb = .false. at nstep == 0, so the
    ! first pass runs on InitCold constants -- 0.2 for ground and canopy, 0.6
    ! for snow, ftdd and ftii unity (fully transmitting), fabd/fabi and the
    ! SNICAR flx_abs* zero.
    !
    ! THE LIMIT, STATED PLAINLY: frozen at these values, the radiation does
    ! not evolve. No solar-zenith dependence, no snow aging, no wetness
    ! effect. Kernels downstream become exercisable and gradeable against
    ! bounds, but a multi-day run is not physically right until SurfaceAlbedo
    ! is ported. Do not mistake "runs and looks sensible" for "correct".
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr, kp, szc(2), szp(2), szs(2)
    real(r8), allocatable :: bufc(:,:), bufp(:,:), bufs(:,:)
    real(r8), allocatable :: bufp1(:)
    integer , allocatable :: ibufp(:)
    integer, parameter :: numrad = 2               ! VIS, NIR
    integer, parameter :: nsnowlyr = 6             ! NLEVSNO + 1
    real(r8), parameter :: alb_ground = 0.2_r8     ! ELM InitCold
    real(r8), parameter :: alb_snow   = 0.6_r8
    character(len=*), parameter :: subname = '(kelm_kokkos_seed_albedo) '

    call require_built(subname)

    szc = (/ n_kokkos_col,   numrad /)
    szp = (/ n_kokkos_patch, numrad /)
    szs = (/ n_kokkos_col,   nsnowlyr /)
    allocate(bufc(n_kokkos_col, numrad), bufp(n_kokkos_patch, numrad), &
             bufs(n_kokkos_col, nsnowlyr))
    allocate(bufp1(n_kokkos_patch), ibufp(n_kokkos_patch))

    bufc = alb_ground
    call kELMSetAlbgrd(elm, bufc, szc, ierr); call check(ierr, subname, 'Albgrd')
    call kELMSetAlbgri(elm, bufc, szc, ierr); call check(ierr, subname, 'Albgri')
    call kELMSetAlbsod(elm, bufc, szc, ierr); call check(ierr, subname, 'Albsod')
    call kELMSetAlbsoi(elm, bufc, szc, ierr); call check(ierr, subname, 'Albsoi')
    bufc = alb_snow
    call kELMSetAlbsndHst(elm, bufc, szc, ierr); call check(ierr, subname, 'AlbsndHst')
    call kELMSetAlbsniHst(elm, bufc, szc, ierr); call check(ierr, subname, 'AlbsniHst')

    bufp = alb_ground
    call kELMSetAlbd(elm, bufp, szp, ierr); call check(ierr, subname, 'Albd')
    call kELMSetAlbi(elm, bufp, szp, ierr); call check(ierr, subname, 'Albi')
    bufp = 0.0_r8
    call kELMSetFabd(elm, bufp, szp, ierr); call check(ierr, subname, 'Fabd')
    call kELMSetFabi(elm, bufp, szp, ierr); call check(ierr, subname, 'Fabi')
    call kELMSetFtid(elm, bufp, szp, ierr); call check(ierr, subname, 'Ftid')
    bufp = 1.0_r8
    call kELMSetFtdd(elm, bufp, szp, ierr); call check(ierr, subname, 'Ftdd')
    call kELMSetFtii(elm, bufp, szp, ierr); call check(ierr, subname, 'Ftii')

    ! ---- the canopy-layer discretisation CanopySunShadeFractions reads ----
    !
    ! nlevcan = 1 in both models, and on that path ELM does NOT need the
    ! two-stream to produce nrad or tlai_z -- SurfaceAlbedoMod sets them
    ! outright:
    !     nrad(p) = 1
    !     tlai_z(p,1) = elai(p)
    ! so they are derivable here with no albedo at all.
    !
    ! fsun_z IS a genuine two-stream output, and ELM's cold start leaves it at
    ! ZERO (SurfaceAlbedoType allocates fsun_z = 0, and the restart fallback
    ! re-zeroes it). So step one has laisun = 0 and laisha = tlai_z, and that
    ! is ELM's own step-one state rather than a stand-in invented here.
    !
    ! LIMIT: with fsun_z frozen at zero the canopy is entirely shaded, so
    ! sunlit photosynthesis cannot switch on. Correct for a bootstrap, wrong
    ! for a multi-day run, and it resolves when SurfaceAlbedo lands.
    do kp = 1, n_kokkos_patch
       if (elai_seeded(kp) > 0.0_r8) then
          ibufp(kp) = 1
       else
          ibufp(kp) = 0
       end if
       bufp1(kp) = elai_seeded(kp)
    end do
    call kELMSetNrad(elm, ibufp, n_kokkos_patch, ierr);  call check(ierr, subname, 'Nrad')
    call kELMSetTlaiZ(elm, bufp1, n_kokkos_patch, ierr); call check(ierr, subname, 'TlaiZ')

    bufp1 = 0.0_r8
    call kELMSetFsunZ(elm, bufp1, n_kokkos_patch, ierr); call check(ierr, subname, 'FsunZ')

    ! Per-layer absorbed fractions: zero, matching the bulk fabd/fabi above.
    call kELMSetFabdSunZ(elm, bufp1, n_kokkos_patch, ierr); call check(ierr, subname, 'FabdSunZ')
    call kELMSetFabiSunZ(elm, bufp1, n_kokkos_patch, ierr); call check(ierr, subname, 'FabiSunZ')
    call kELMSetFabdShaZ(elm, bufp1, n_kokkos_patch, ierr); call check(ierr, subname, 'FabdShaZ')
    call kELMSetFabiShaZ(elm, bufp1, n_kokkos_patch, ierr); call check(ierr, subname, 'FabiShaZ')

    bufs = 0.0_r8
    call kELMSetFlxAbsdv(elm, bufs, szs, ierr); call check(ierr, subname, 'FlxAbsdv')
    call kELMSetFlxAbsdn(elm, bufs, szs, ierr); call check(ierr, subname, 'FlxAbsdn')
    call kELMSetFlxAbsiv(elm, bufs, szs, ierr); call check(ierr, subname, 'FlxAbsiv')
    call kELMSetFlxAbsin(elm, bufs, szs, ierr); call check(ierr, subname, 'FlxAbsin')

    deallocate(bufc, bufp, bufs)
    deallocate(bufp1, ibufp)

    write(logunit,*) subname,'rank ',iam,' seeded ELM cold-start albedos ', &
                     '(ground/canopy 0.2, snow 0.6, ftdd/ftii 1) for ', &
                     n_kokkos_col,' columns ',n_kokkos_patch,' patches'
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_seed_albedo

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_seed_canopy_hydrology(elm, logunit)
    !
    ! The extra inputs CanopyHydrology needs beyond kelm_kokkos_seed_state.
    ! Split out because they belong to one kernel: keeping them here makes it
    ! obvious what activating that kernel required, and what the next kernel
    ! will have to add.
    !
    ! TWO DERIVED PARAMETERS, from ELM's initVerticalMod:
    !   n_melt      = 200 / max(10, STD_ELEV)   -- snow-cover shape function.
    !                 ELM's istice_mec branch (a flat 10) cannot arise: the
    !                 packed natural-column view carries no glacier.
    !   micro_sigma = (SLOPE + slope0)**(-slopebeta), slopebeta = 3,
    !                 slopemax = 0.4, slope0 = slopemax**(-1/slopebeta).
    !                 Microtopography, in meters.
    ! Both come from surfdata fields kELM did not read until now.
    !
    ! THE REST ARE COLD-START ZEROS: no canopy water, no surface water, no
    ! snow. dewmx is ELM's constant 0.1.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kc, kp, g, ierr
    real(r8), allocatable :: rcol(:), rpatch(:), rcell(:)
    integer , allocatable :: icol(:), ipatch(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_seed_canopy_hydrology) '
    real(r8), parameter :: dewmx_const = 0.1_r8    ! ELM CanopyHydrologyMod
    real(r8), parameter :: slopebeta   = 3.0_r8    ! ELM initVerticalMod
    real(r8), parameter :: slopemax    = 0.4_r8
    real(r8) :: slope0

    call require_built(subname)
    slope0 = slopemax**(-1.0_r8/slopebeta)

    allocate(rcol(n_kokkos_col), icol(n_kokkos_col), &
             rpatch(n_kokkos_patch), ipatch(n_kokkos_patch))

    ! ---- derived microtopography, per cell (`cell`), then the natural copies ----
    allocate(rcell(ncells_local()))
    do g = 1, size(rcell)
       rcell(g) = 200.0_r8 / max(10.0_r8, topo_std(g))
    end do
    call cell_set_1d(elm, 'cell:n_melt', rcell)
    do g = 1, size(rcell)
       rcell(g) = (topo_slope(g) + slope0)**(-slopebeta)
    end do
    call cell_set_1d(elm, 'cell:micro_sigma', rcell)
    deallocate(rcell)
    call kELMGatherNaturalStatics(elm, ierr); call check(ierr, subname, 'GatherNaturalStatics')

    ! ---- cold start: no surface water, no snow beyond what seed_state set ----
    rcol = 0.0_r8
    call kELMSetH2osfc(elm, rcol, n_kokkos_col, ierr);     call check(ierr, subname, 'H2osfc')
    call kELMSetIntSnow(elm, rcol, n_kokkos_col, ierr);    call check(ierr, subname, 'IntSnow')
    call kELMSetFracH2osfc(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'FracH2osfc')
    call kELMSetFracSnoEff(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'FracSnoEff')
    ! Snowmelt. CanopyHydrology reads it -- snowmelt*dtime drives the
    ! snow-cover fraction update -- so it is an input to an ACTIVE kernel, not
    ! a placeholder. Zero is right here: no snow at a cold start on these
    ! twins, and no SnowHydrology kernel to produce melt if there were. Set
    ! explicitly rather than left at the allocation zero, because an unseeded
    ! view that happens to want zero is indistinguishable from one that was
    ! forgotten -- which is how z0mr, displar and dleaf each cost a session.
    call kELMSetQflxSnowMelt(elm, rcol, n_kokkos_col, ierr)
    call check(ierr, subname, 'QflxSnowMelt')

    icol = 0
    call kELMSetDoCapsnow(elm, icol, n_kokkos_col, ierr);  call check(ierr, subname, 'DoCapsnow')

    ! ---- per patch ----
    rpatch = dewmx_const
    call kELMSetDewmx(elm, rpatch, n_kokkos_patch, ierr);  call check(ierr, subname, 'Dewmx')
    rpatch = 0.0_r8
    call kELMSetH2ocan(elm, rpatch, n_kokkos_patch, ierr); call check(ierr, subname, 'H2ocan')
    call kELMSetFwet(elm, rpatch, n_kokkos_patch, ierr);   call check(ierr, subname, 'Fwet')

    ! frac_veg_nosno follows ELM's SatellitePhenologyMod rule: vegetated for
    ! radiation purposes iff exposed LAI + SAI reaches 0.05. elm_driver copies
    ! frac_veg_nosno_alb into frac_veg_nosno when dynamic vegetation is off,
    ! which is the SP-mode case here.
    do kp = 1, n_kokkos_patch
       if (elai_seeded(kp) + esai_seeded(kp) >= 0.05_r8) then
          ipatch(kp) = 1
       else
          ipatch(kp) = 0
       end if
    end do
    call kELMSetFracVegNosno(elm, ipatch, n_kokkos_patch, ierr)
    call check(ierr, subname, 'FracVegNosno')
    write(logunit,*) subname,'rank ',iam,' frac_veg_nosno = 1 on ', &
         count(ipatch == 1),' of ',n_kokkos_patch,' packed patches'

    deallocate(rcol, icol, rpatch, ipatch)

    write(logunit,*) subname,'rank ',iam,' seeded CanopyHydrology inputs for ', &
                     n_kokkos_col,' columns ',n_kokkos_patch,' patches'
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_seed_canopy_hydrology

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_top_solar_rad(elm, logunit)
    !
    ! TOP sub-grid topographic solar radiation (ELM: use_top_solar_rad):
    ! push the five per-cell terrain parameters kelm_read_surfdata read
    ! (ELM: surfrd_get_topo_for_solar_rad -> grc_pp) and switch TOP on in
    ! SurfaceAlbedo. Called only when use_top_solar_rad is set. Static, so
    ! once at init; a restart carries them too (cell:stdev_elev, ...).
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_push_top_solar_rad) '

    call require_built(subname)
    if (.not. associated(top_stdev_elev)) then
       call shr_sys_abort(subname//'ERROR: TOP fields were not read from fsurdat')
    end if
    call cell_set_1d(elm, 'cell:stdev_elev'    , top_stdev_elev)
    call cell_set_1d(elm, 'cell:sky_view'      , top_sky_view)
    call cell_set_1d(elm, 'cell:terrain_config', top_terrain_config)
    call cell_set_1d(elm, 'cell:sinsl_cosas'   , top_sinsl_cosas)
    call cell_set_1d(elm, 'cell:sinsl_sinas'   , top_sinsl_sinas)
    call kELMSetUseTopSolarRad(elm, .true., ierr)
    call check(ierr, subname, 'UseTopSolarRad')

    if (masterproc) then
       write(logunit,*) subname,'TOP on: stdev_elev ', minval(top_stdev_elev),' .. ', &
            maxval(top_stdev_elev),' m; sky_view ',minval(top_sky_view),' .. ',maxval(top_sky_view)
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_kokkos_push_top_solar_rad

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_set_modified_infil(elm, logunit)
    !
    ! Modified infiltration (ELM: use_modified_infil): switch it on in the
    ! library, which hands it to the natural and urban infiltration kernels.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_set_modified_infil) '

    call kELMSetUseModifiedInfil(elm, .true., ierr)
    call check(ierr, subname, 'UseModifiedInfil')
    if (masterproc) then
       write(logunit,*) subname,'modified infiltration on'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_kokkos_set_modified_infil

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_finetop_rad(elm, logunit)
    !
    ! fineTOP grid-scale topographic radiation (ELM: use_finetop_rad): push
    ! the cell's terrain kelm_read_surfdata read (ELM: surfrd_finetop_data ->
    ! grc_pp) and switch fineTOP on. From then on kelm_kokkos_push_forcing
    ! adjusts each step's radiation forcing before any surface gathers it.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_push_finetop_rad) '

    call require_built(subname)
    if (.not. associated(ft_slope_deg)) then
       call shr_sys_abort(subname//'ERROR: fineTOP fields were not read from fsurdat')
    end if
    call cell_set_1d(elm, 'cell:slope_deg'            , ft_slope_deg)
    call cell_set_1d(elm, 'cell:aspect_deg'           , ft_aspect_deg)
    call cell_set_1d(elm, 'cell:sky_view_factor'      , ft_sky_view_factor)
    call cell_set_1d(elm, 'cell:terrain_config_factor', ft_terrain_config_factor)
    call cell_set_2d(elm, 'cell:horizon_angle_deg'    , ft_horizon_angle_deg)
    call kELMSetUseFinetopRad(elm, .true., ierr)
    call check(ierr, subname, 'UseFinetopRad')
    finetop_on = .true.

    if (masterproc) then
       write(logunit,*) subname,'fineTOP on: slope ', minval(ft_slope_deg),' .. ', &
            maxval(ft_slope_deg),' deg; sky view ',minval(ft_sky_view_factor),' .. ', &
            maxval(ft_sky_view_factor)
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_kokkos_push_finetop_rad

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_root_statics(elm, logunit)
    !
    ! One-time push of what the C++ root water stress kernel needs and cannot
    ! derive: the root fraction profile, and the per-PFT closure and opening
    ! thresholds resolved per patch so the device needs no PFT-indexed table.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit

    real(r8), allocatable :: b2(:,:), b1(:)
    integer :: kp, jj, ierr, sz2(2), ivt
    character(len=*), parameter :: subname = '(kelm_kokkos_push_root_statics) '

    if (.not. kokkos_state_built .or. n_kokkos_patch <= 0) return
    if (.not. root_built) return

    allocate(b2(n_kokkos_patch, nlevgrnd), b1(n_kokkos_patch))

    do kp = 1, n_kokkos_patch
       do jj = 1, nlevgrnd
          b2(kp,jj) = rt_rootfr(patch_of_kpatch(kp), jj)
       end do
    end do
    sz2(1) = n_kokkos_patch; sz2(2) = nlevgrnd
    call kELMSetRootfr(elm, b2, sz2, ierr); call check(ierr, subname, 'Rootfr')

    do kp = 1, n_kokkos_patch
       ivt = patch_itype(patch_of_kpatch(kp))
       b1(kp) = pft_smpsc(ivt)
    end do
    call kELMSetSmpsc(elm, b1, n_kokkos_patch, ierr); call check(ierr, subname, 'Smpsc')

    do kp = 1, n_kokkos_patch
       ivt = patch_itype(patch_of_kpatch(kp))
       b1(kp) = pft_smpso(ivt)
    end do
    call kELMSetSmpso(elm, b1, n_kokkos_patch, ierr); call check(ierr, subname, 'Smpso')

    call kELMSetRootStressTcStress(elm, pft_tc_stress, ierr)
    call check(ierr, subname, 'TcStress')
    call kELMSetRsubTopGlobalmax(elm, pft_rsub_top_globalmax, ierr)
    call check(ierr, subname, 'RsubTopGlobalmax')

    ! SurfaceAlbedo statics: soil colour, and the leaf/stem optics resolved per
    ! patch from the PFT so the device carries no PFT-indexed table.
    block
      real(r8), allocatable :: o2(:,:), o1(:)
      integer , allocatable :: ic(:)
      integer :: kc2, ib, szo(2)
      allocate(o2(n_kokkos_patch, 2), o1(n_kokkos_patch), ic(n_kokkos_col))
      do kc2 = 1, n_kokkos_col
         ic(kc2) = col_soil_color(col_of_kcol(kc2))
      end do
      call kELMSetSoilColor(elm, ic, n_kokkos_col, ierr)
      call check(ierr, subname, 'SoilColor')
      ! use_surfdata_soil_albedo: the column's own saturated/dry albedos
      ! replace the colour-class table (ELM: albsat_col, albdry_col).
      if (associated(col_albsat)) then
         block
           real(r8), allocatable :: sat(:,:), dry(:,:)
           allocate(sat(n_kokkos_col, 2), dry(n_kokkos_col, 2))
           do kc2 = 1, n_kokkos_col
              sat(kc2,:) = col_albsat(col_of_kcol(kc2),:)
              dry(kc2,:) = col_albdry(col_of_kcol(kc2),:)
           end do
           szo(1) = n_kokkos_col; szo(2) = 2
           call kELMSetSoilAlbedo(elm, sat, dry, szo, ierr)
           call check(ierr, subname, 'SoilAlbedo')
           deallocate(sat, dry)
         end block
      end if
      szo(1) = n_kokkos_patch; szo(2) = 2
      do kp = 1, n_kokkos_patch
         ivt = patch_itype(patch_of_kpatch(kp))
         do ib = 1, 2
            o2(kp,ib) = pft_rhol(ivt,ib)
         end do
      end do
      call kELMSetRhol(elm, o2, szo, ierr); call check(ierr, subname, 'Rhol')
      do kp = 1, n_kokkos_patch
         ivt = patch_itype(patch_of_kpatch(kp))
         do ib = 1, 2
            o2(kp,ib) = pft_rhos(ivt,ib)
         end do
      end do
      call kELMSetRhos(elm, o2, szo, ierr); call check(ierr, subname, 'Rhos')
      do kp = 1, n_kokkos_patch
         ivt = patch_itype(patch_of_kpatch(kp))
         do ib = 1, 2
            o2(kp,ib) = pft_taul(ivt,ib)
         end do
      end do
      call kELMSetTaul(elm, o2, szo, ierr); call check(ierr, subname, 'Taul')
      do kp = 1, n_kokkos_patch
         ivt = patch_itype(patch_of_kpatch(kp))
         do ib = 1, 2
            o2(kp,ib) = pft_taus(ivt,ib)
         end do
      end do
      call kELMSetTaus(elm, o2, szo, ierr); call check(ierr, subname, 'Taus')
      do kp = 1, n_kokkos_patch
         o1(kp) = pft_xl(patch_itype(patch_of_kpatch(kp)))
      end do
      call kELMSetXl(elm, o1, n_kokkos_patch, ierr); call check(ierr, subname, 'Xl')
      deallocate(o2, o1, ic)
    end block

    deallocate(b2, b1)

    if (masterproc) then
       write(logunit,*) subname,'pushed rootfr/smpsc/smpso/tc_stress for ', &
                        n_kokkos_patch,' patches'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_kokkos_push_root_statics


  !-----------------------------------------------------------------------
  ! Exposed LAI/SAI as seeded, matching what kelm_kokkos_seed_state pushed.
  ! ELM's SatellitePhenology zeroes anything below 0.05 rather than carrying a
  ! sliver of canopy, and frac_veg_nosno is decided on the zeroed values.
  !-----------------------------------------------------------------------
  real(r8) function elai_seeded(kp)
    implicit none
    integer, intent(in) :: kp
    elai_seeded = patch_lai(patch_of_kpatch(kp))
    if (elai_seeded < 0.05_r8) elai_seeded = 0.0_r8
  end function elai_seeded

  real(r8) function esai_seeded(kp)
    implicit none
    integer, intent(in) :: kp
    esai_seeded = patch_sai(patch_of_kpatch(kp))
    if (esai_seeded < 0.05_r8) esai_seeded = 0.0_r8
  end function esai_seeded


  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_seed_pftpar(elm, logunit)
    !
    ! The two PFT-parameter views kELM carries: z0mr and displar.
    !
    ! THESE ARE NOT OPTIONAL TUNING KNOBS. CanopyTemperature forms
    !     z0mv = z0mr(pft) * htop      displa = displar(pft) * htop
    ! and CanopyFluxes then builds its entire resistance chain on them --
    ! ustar, ram1, uaf, rb, and every conductance in the canopy energy
    ! balance. At zero the chain does not merely become inert: ustar is zero,
    ! ram1 is Infinity, rb is NaN, and every canopy flux on every vegetated
    ! patch is NaN.
    !
    ! That is precisely what happened, and it went unseen through several
    ! runs that reported clean ranges, because MINVAL AND MAXVAL SKIP NaN.
    ! Seventeen patches with three NaN among them printed a tidy finite
    ! interval. The kernel reports now carry non-finite counts alongside every
    ! range for exactly this reason.
    !
    ! The views hold every PFT on the parameter file, 0:npft_param-1 (PFT 0
    ! is bare ground); the library sizes them to what it is given.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr
    real(r8), allocatable :: buf(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_seed_pftpar) '

    call require_built(subname)
    if (.not. pftcon_read) then
       call shr_sys_abort(subname//'ERROR: PFT parameters are not read; '// &
            'fparamfile must be set before the canopy kernels can run')
    end if

    allocate(buf(npft_param))
    buf(:) = z0mr(0:npft_param-1)
    call kELMSetZ0mrPft(elm, buf, npft_param, ierr)
    call check(ierr, subname, 'Z0mrPft')

    buf(:) = displar(0:npft_param-1)
    call kELMSetDisplarPft(elm, buf, npft_param, ierr)
    call check(ierr, subname, 'DisplarPft')

    ! dleaf is PER PATCH, not a PFT-indexed view -- kELM stores it broadcast
    ! onto the patch rather than looked up. Same parameter, different shape.
    block
      real(r8), allocatable :: bufp(:)
      integer :: kp
      allocate(bufp(n_kokkos_patch))
      do kp = 1, n_kokkos_patch
         bufp(kp) = dleaf(patch_itype(patch_of_kpatch(kp)))
      end do
      call kELMSetDleaf(elm, bufp, n_kokkos_patch, ierr)
      call check(ierr, subname, 'Dleaf')
      write(logunit,*) subname,'rank ',iam,' dleaf [m] ',minval(bufp),' .. ',maxval(bufp)

      ! Same shape, same reason: phenology's snow-burial branch is per patch.
      do kp = 1, n_kokkos_patch
         bufp(kp) = woody(patch_itype(patch_of_kpatch(kp)))
      end do
      call kELMSetWoody(elm, bufp, n_kokkos_patch, ierr)
      call check(ierr, subname, 'Woody')
      write(logunit,*) subname,'rank ',iam,' woody ',minval(bufp),' .. ',maxval(bufp)
      deallocate(bufp)
    end block

    write(logunit,*) subname,'rank ',iam,' seeded ',npft_param, &
         ' PFT roughness/displacement ratios; z0mr ',minval(z0mr(1:npft_param-1)), &
         ' .. ',maxval(z0mr(1:npft_param-1))
    deallocate(buf)
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_seed_pftpar

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_seed_stomata_closed(elm, logunit)
    !
    ! Hold stomata SHUT for every Newton iteration of CanopyFluxes.
    !
    ! A PLACEHOLDER, AND DELIBERATELY THE WRONG ANSWER IN A KNOWN DIRECTION.
    ! CanopyFluxes reads rssun_iter/rssha_iter, one value per iteration, and
    ! Photosynthesis is what writes them in ELM. It is not ported, so the
    ! views sit at zero -- and zero stomatal resistance is not "no stomatal
    ! model", it is stomata held WIDE OPEN, which leaves transpiration
    ! unbounded from above. The resulting ~2.4 mm/day looked plausible and was
    ! plausible for the wrong reason.
    !
    ! rsmax0 = 2e4 s/m is ELM's own closed-stomata limit, the value its
    ! Photosynthesis clamps to when the leaf cannot assimilate. Seeding it
    ! puts the error at the OTHER extreme -- transpiration near zero instead
    ! of unbounded -- and the point of that is not realism, it is that the two
    ! runs BRACKET the truth. With this on, SoilWater's profile is a clean
    ! infiltration-and-drainage response with no root sink to confound it,
    ! which is what makes the Richards solve gradeable at all (STATUS J.1 #6).
    !
    ! DELETE THIS SUBROUTINE when Photosynthesis lands. It has no other use.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr, sz(2)
    integer, parameter :: itmax = 41              ! CANOPY_FLUX_ITMAX
    real(r8), parameter :: rsmax0 = 2.0e4_r8      ! ELM elm_varcon, [s/m]
    real(r8), allocatable :: buf(:,:)
    character(len=*), parameter :: subname = '(kelm_kokkos_seed_stomata_closed) '

    call require_built(subname)

    allocate(buf(n_kokkos_patch, itmax))
    buf = rsmax0
    sz = (/ n_kokkos_patch, itmax /)

    call kELMSetRssunIter(elm, buf, sz, ierr)
    call check(ierr, subname, 'RssunIter')
    call kELMSetRsshaIter(elm, buf, sz, ierr)
    call check(ierr, subname, 'RsshaIter')
    deallocate(buf)

    write(logunit,*) subname,'rank ',iam,' stomatal resistance pinned at ', &
         rsmax0,' s/m for all ',itmax,' iterations (PLACEHOLDER for Photosynthesis)'
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_seed_stomata_closed

  !-----------------------------------------------------------------------
  ! Moved here from kelmSurfaceStateMod. Living there meant that module had
  ! to use kelmKokkosStateMod for n_kokkos_patch/patch_of_kpatch while this
  ! one already used it for patch_lai/patch_sai -- a Fortran module cycle.
  ! Incremental builds survived on stale .mod files; the first clean build
  ! (1x1_glc) could not compile. It also simply belongs here, alongside the
  ! other pushes.
  subroutine kelm_push_monthly_phenology(elm, logunit)
    !
    ! One-time push of the monthly LAI/SAI/height fields, resolved per patch
    ! from (gridcell, PFT). After this the surface dataset never crosses again:
    ! the device holds all twelve months and interpolates in time itself.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit

    real(r8), allocatable :: b(:,:)
    integer , allocatable :: act(:)
    integer :: kp, p, c, g, pft, mm, ierr, sz(2)
    character(len=*), parameter :: subname = '(kelm_push_monthly_phenology) '

    if (n_kokkos_patch <= 0) return
    allocate(b(n_kokkos_patch, 12), act(n_kokkos_patch))
    sz(1) = n_kokkos_patch; sz(2) = 12

    call phen_active_mask(act)
    call kELMSetPhenActive(elm, act, n_kokkos_patch, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: SetPhenActive')

    call fill(monthly_lai);  call kELMSetMonthlyLai (elm, b, sz, ierr)
    call fill(monthly_sai);  call kELMSetMonthlySai (elm, b, sz, ierr)
    call fill(monthly_height_top); call kELMSetMonthlyHtop(elm, b, sz, ierr)
    call fill(monthly_height_bot); call kELMSetMonthlyHbot(elm, b, sz, ierr)

    deallocate(b, act)

  contains
    subroutine fill(src)
      real(r8), intent(in) :: src(:,:,:)
      b = 0.0_r8
      do kp = 1, n_kokkos_patch
         ! With transient land use a patch can gain weight later in the run.
         p = patch_of_kpatch(kp); c = patch_column(p)
         if (act(kp) == 0 .and. .not. (transient_pft .and. patch_itype(p) /= 0)) cycle
         g = lun_gridcell(col_landunit(c))
         pft = patch_itype(p) + 1
         do mm = 1, 12
            b(kp,mm) = src(g,pft,mm)
         end do
      end do
    end subroutine fill

  end subroutine kelm_push_monthly_phenology

  !-----------------------------------------------------------------------
  subroutine phen_active_mask(act)
    !
    ! Which selected-surface patches carry a canopy at all (ELM's
    ! veg_pp%active for a vegetated patch): soil or crop landunit, nonzero
    ! weight, not bare ground. Evaluated once and shipped as a mask rather
    ! than re-tested every step. SatellitePhenology reads it (SP), and the
    ! BGC canopy hand-off zeroes frac_veg_nosno where it is 0.
    !
    implicit none
    integer, intent(out) :: act(:)
    integer :: kp, p, c, lt

    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp); c = patch_column(p)
       lt = lun_itype(col_landunit(c))
       act(kp) = 1
       if (lt /= istsoil .and. lt /= istcrop) act(kp) = 0
       if (patch_wtcol(p) <= 0.0_r8)          act(kp) = 0
       if (patch_itype(p) == 0)               act(kp) = 0
       ! ELM: subgridWeightsMod :: is_active_c. A crop column without area is
       ! inactive; kELM tells it apart only where areas change.
       if (transient_crop .and. lt == istcrop) then
          if (lun_wtgcell(col_landunit(c))*col_wtlunit(c) <= 0.0_r8) act(kp) = 0
       end if
    end do
  end subroutine phen_active_mask

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_phen_active(elm, logunit)
    !
    ! The phen_active mask alone, for a surface that takes no monthly
    ! phenology: crop runs only in BGC mode, where the step skips
    ! SatellitePhenology but the canopy hand-off still reads the mask.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer, allocatable :: act(:)
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_push_phen_active) '

    if (n_kokkos_patch <= 0) return
    allocate(act(n_kokkos_patch))
    call phen_active_mask(act)
    call kELMSetPhenActive(elm, act, n_kokkos_patch, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: SetPhenActive')
    if (masterproc) write(logunit,*) subname, count(act == 1), ' of ', n_kokkos_patch, ' patches active'
    deallocate(act)
  end subroutine kelm_kokkos_push_phen_active


  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_crop_irrigation(elm, lon, irrigate, logunit)
    !
    ! The crop surface's irrigation inputs (crop plan C6), with the crop
    ! surface selected: per crop patch, pftvarcon's irrigated(itype) and
    ! CanopyFluxes' local-time offset nint(londeg/degpsec) from the patch's
    ! cell longitude, and lnd_in's irrigate.
    !
    use kelmPftvarconMod, only : pftset, pftset_read
    implicit none
    type(kELMType), intent(in) :: elm
    real(r8), intent(in) :: lon(:)       ! per gridcell [degrees]
    logical , intent(in) :: irrigate
    integer , intent(in) :: logunit
    real(r8), parameter :: degpsec = 15._r8/3600.0_r8   ! ELM: elm_varcon degpsec
    integer, allocatable :: irr(:), tz(:)
    integer :: kp, ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_push_crop_irrigation) '

    if (soil_surface_selected /= 1) call shr_sys_abort(subname//'ERROR: crop surface not selected')
    if (.not. pftset_read) call shr_sys_abort(subname//'ERROR: PFT set not read')
    if (n_kokkos_patch <= 0) return
    allocate(irr(n_kokkos_patch), tz(n_kokkos_patch))
    do kp = 1, n_kokkos_patch
       irr(kp) = nint(pftset%irrigated(patch_itype(patch_of_kpatch(kp))))
       tz(kp)  = nint(lon(cell_of_kpatch(kp))/degpsec)
    end do
    call kELMSetCropIrrigation(elm, irr, tz, n_kokkos_patch, irrigate, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: SetCropIrrigation')
    if (masterproc) write(logunit,*) subname, count(irr == 1), ' of ', n_kokkos_patch, &
         ' crop patches irrigated; irrigate = ', irrigate
    deallocate(irr, tz)
  end subroutine kelm_kokkos_push_crop_irrigation


  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_crop_phenology(elm, logunit)
    !
    ! The crop surface's phenology inputs (crop plan C7), with the crop
    ! surface selected: ELM's pcropp and ppercropp filters (an active patch of
    ! a prognostic annual / perennial crop type) and the season's fertilizer, fert_cft and
    ! fert_p_cft of the patch's cell and type (ELM: CropType's
    ! fertnitro_patch / fertphosp_patch, set at init).
    !
    use kelmPftvarconMod, only : pftset, pftset_read
    use kelmCropMod     , only : fert_cft, fert_p_cft, crop_weights_set
    use kelm_mod        , only : kELMSetCropPhenologyInputs
    implicit none
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: logunit
    integer , allocatable :: act(:), pcrop(:), ppercrop(:)
    real(r8), allocatable :: fn(:), fp(:)
    integer :: kp, it, g, ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_push_crop_phenology) '

    if (soil_surface_selected /= 1) call shr_sys_abort(subname//'ERROR: crop surface not selected')
    if (.not. pftset_read) call shr_sys_abort(subname//'ERROR: PFT set not read')
    if (.not. crop_weights_set) call shr_sys_abort(subname//'ERROR: crop weights not set')
    if (n_kokkos_patch <= 0) return
    allocate(act(n_kokkos_patch), pcrop(n_kokkos_patch), ppercrop(n_kokkos_patch), &
         fn(n_kokkos_patch), fp(n_kokkos_patch))
    call phen_active_mask(act)
    do kp = 1, n_kokkos_patch
       it = patch_itype(patch_of_kpatch(kp))
       g  = cell_of_kpatch(kp)
       pcrop(kp) = 0; ppercrop(kp) = 0
       if (act(kp) == 1 .and. pftset%iscft(it) .and. pftset%percrop(it) < 1._r8) pcrop(kp) = 1
       if (act(kp) == 1 .and. pftset%iscft(it) .and. pftset%percrop(it) >= 1._r8) ppercrop(kp) = 1
       fn(kp) = 0._r8; fp(kp) = 0._r8
       if (it >= pftset%cft_lb .and. it <= pftset%cft_ub) then
          fn(kp) = fert_cft(g, it)
          fp(kp) = fert_p_cft(g, it)
       end if
    end do
    call kELMSetCropPhenologyInputs(elm, pcrop, ppercrop, fn, fp, n_kokkos_patch, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: SetCropPhenologyInputs')
    if (masterproc) write(logunit,*) subname, count(pcrop == 1), ' in pcropp and ', &
         count(ppercrop == 1), ' in ppercropp of ', n_kokkos_patch, ' crop patches'
    deallocate(act, pcrop, ppercrop, fn, fp)
  end subroutine kelm_kokkos_push_crop_phenology


  subroutine kelm_kokkos_push_latlon(elm, lat, lon, logunit)
    !
    ! Cell latitude and longitude in radians, pushed once, and the natural
    ! columns' cell index. They never change, and with them on the device the
    ! cosine of the solar zenith angle is derived there (on the cell) instead
    ! of crossing every step.
    !
    ! kelm_kokkos_push_forcing calls this every step; the module-level guard
    ! makes every call after the first a no-op.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    real(r8), intent(in) :: lat(:), lon(:)   ! per gridcell [degrees]
    integer, intent(in) :: logunit
    integer :: kc, g, ncell, ierr
    real(r8), allocatable :: rcell(:)
    integer , allocatable :: icol(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_push_latlon) '

    if (latlon_pushed(soil_surface_selected)) return
    call require_built(subname)
    if (n_kokkos_col <= 0) return

    ! The cell's position (`cell`, which every surface reads), and the
    ! natural columns' cell, which they gather it by.
    ncell = ncells_local()
    allocate(rcell(ncell), icol(n_kokkos_col))
    do g = 1, ncell
       rcell(g) = lat(g) * SHR_CONST_PI / 180.0_r8
    end do
    call kELMSetCellLatRad(elm, rcell, ncell, ierr); call check(ierr, subname, 'CellLatRad')
    do g = 1, ncell
       rcell(g) = lon(g) * SHR_CONST_PI / 180.0_r8
    end do
    call kELMSetCellLonRad(elm, rcell, ncell, ierr); call check(ierr, subname, 'CellLonRad')
    do kc = 1, n_kokkos_col
       icol(kc) = cell_of_kcol(kc) - 1
    end do
    call kELMSetColGridcell(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'ColGridcell')
    deallocate(rcell, icol)

    latlon_pushed(soil_surface_selected) = .true.
    if (masterproc) then
       write(logunit,*) subname,'cell lat/lon pushed (',ncell,' cells)'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_kokkos_push_latlon


  subroutine kelm_kokkos_push_forcing(elm, nextsw_cday, declin, lat, lon, logunit, &
                                      keep_radiation)
    !
    ! The per-timestep "atmospheric forcing in" crossing -- one of the two the
    ! plan allows. Everything here genuinely changes every coupling interval;
    ! anything that does not belongs in kelm_kokkos_seed_state.
    !
    ! Forcing arrives per gridcell and crosses ONCE, into the cell-level
    ! container (`cell`, by registry name), which every surface reads by its
    ! own gridcell index. The natural columns and patches then take their
    ! copies from it on the device (kELMGatherNaturalForcing); lake and urban
    ! gather theirs in their own steps. Air density and the next radiation
    ! step's zenith angle are derived on the cell (kELMComputeForcingDerived).
    !
    ! Band order is ELM's lnd_import_export: solad(g,1) = swvdr,
    ! solad(g,2) = swndr, solai(g,1) = swvdf, solai(g,2) = swndf. Aerosol
    ! order is the contract AerosolFluxes indexes by number. Precipitation is
    ! convective + large-scale, summed as ELM's import does.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    real(r8), intent(in) :: nextsw_cday   ! Julian cal day of next radiation step
    real(r8), intent(in) :: declin        ! solar declination [radians]
    real(r8), intent(in) :: lat(:), lon(:) ! per gridcell [degrees]
    integer, intent(in) :: logunit
    ! .true.: leave the cell's shortwave and longwave as the device has them,
    ! so fineTOP re-adjusts them in place (ELM's repeat pass on the first
    ! coupling call; see kelm_run's repeat_pass).
    logical, intent(in), optional :: keep_radiation
    logical :: keep_rad
    integer :: g, ncell, ierr
    real(r8), allocatable :: rcell(:), rsol(:,:)
    logical, save :: reported = .false.
    integer, parameter :: numrad = 2   ! 1 = visible, 2 = near-IR
    character(len=*), parameter :: subname = '(kelm_kokkos_push_forcing) '

    call require_built(subname)
    keep_rad = .false.
    ! Only fineTOP adjusts the cell's radiation in place; without it the
    ! coupler's values are pushed every pass, as before.
    if (present(keep_radiation)) keep_rad = keep_radiation .and. finetop_on
    ncell = ncells_local()
    allocate(rcell(ncell), rsol(ncell, numrad))

    call cell_set_1d(elm, 'cell:forc_t'    , forc_tbot(1:ncell))
    call cell_set_1d(elm, 'cell:forc_pbot' , forc_pbot(1:ncell))
    call cell_set_1d(elm, 'cell:forc_q'    , forc_shum(1:ncell))
    if (.not. keep_rad) call cell_set_1d(elm, 'cell:forc_lwrad', forc_lwrad(1:ncell))
    call cell_set_1d(elm, 'cell:forc_u'    , forc_u(1:ncell))
    call cell_set_1d(elm, 'cell:forc_v'    , forc_v(1:ncell))
    call cell_set_1d(elm, 'cell:forc_th'   , forc_ptem(1:ncell))
    ! The atmospheric reference height: CanopyTemperature adds roughness and
    ! displacement to it, and BareGroundFluxes takes log(zldis/z0mg), so a
    ! zero here is a division by zero, not a small error.
    call cell_set_1d(elm, 'cell:forc_hgt'  , forc_z(1:ncell))
    do g = 1, ncell
       rcell(g) = forc_rainc(g) + forc_rainl(g)
    end do
    call cell_set_1d(elm, 'cell:forc_rain', rcell)
    do g = 1, ncell
       rcell(g) = forc_snowc(g) + forc_snowl(g)
    end do
    call cell_set_1d(elm, 'cell:forc_snow', rcell)
    if (.not. keep_rad) then
       do g = 1, ncell
          rsol(g,1) = forc_swvdr(g)
          rsol(g,2) = forc_swndr(g)
       end do
       call cell_set_2d(elm, 'cell:forc_solad', rsol)
       do g = 1, ncell
          rsol(g,1) = forc_swvdf(g)
          rsol(g,2) = forc_swndf(g)
       end do
       call cell_set_2d(elm, 'cell:forc_solai', rsol)
    end if
    call cell_set_2d(elm, 'cell:forc_aer', forc_aer(1:ncell, :))
    ! CO2 from the coupler (kelm_co2_type = 'diagnostic'); else kelm_co2_ppmv.
    if (associated(forc_co2)) then
       call kELMSetCellCO2(elm, forc_co2(1:ncell), ierr)
       call check(ierr, subname, 'SetCellCO2')
    end if

    ! ---- static geometry, once ----
    call kelm_kokkos_push_latlon(elm, lat, lon, logunit)

    ! fineTOP: adjust the cell's radiation for its terrain before any surface
    ! gathers it (ELM: topographic_effects_on_radiation, in elm_drv_init).
    if (finetop_on) then
       call kELMTopographicEffectsOnRadiation(elm, nextsw_cday, declin, ierr)
       call check(ierr, subname, 'TopographicEffectsOnRadiation')
    end if

    ! ---- the natural surface's copies, then the device-side derivation ----
    call kELMGatherNaturalForcing(elm, ierr)
    call check(ierr, subname, 'GatherNaturalForcing')
    call kELMComputeForcingDerived(elm, nextsw_cday, declin, 1, ierr)
    call check(ierr, subname, 'ComputeForcingDerived')

    deallocate(rcell, rsol)

    if (.not. reported) then
       write(logunit,*) subname,'rank ',iam,' pushing forcing each step to ', &
                        ncell,' cells'
       write(logunit,*) subname,'rank ',iam,' forc_z range ', &
            minval(forc_z(1:ncell)),' .. ',maxval(forc_z(1:ncell)),' m'
       call shr_sys_flush(logunit)
       reported = .true.
    end if

  end subroutine kelm_kokkos_push_forcing


  !-----------------------------------------------------------------------
  integer function cell_of_kcol(kc)
    implicit none
    integer, intent(in) :: kc
    cell_of_kcol = lun_gridcell(col_landunit(col_of_kcol(kc)))
  end function cell_of_kcol

  !-----------------------------------------------------------------------

  !-----------------------------------------------------------------------
  integer function cell_of_kpatch(kp)
    implicit none
    integer, intent(in) :: kp
    cell_of_kpatch = lun_gridcell(col_landunit(patch_column(patch_of_kpatch(kp))))
  end function cell_of_kpatch

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_verify_maps(elm, logunit, nfail)
    !
    ! Round-trip a per-entity fingerprint through the Kokkos Views.
    !
    ! WHAT THIS PROVES, EXACTLY. Both the write and the read go through the
    ! SAME map, so this cannot prove the map is semantically right -- a
    ! consistently wrong map round-trips perfectly. What it does prove is the
    ! plumbing: that every packed slot is addressable, that the extents the
    ! setters were handed match the views kELMCreate allocated, that no setter
    ! was silently rejected and left its view at zero (STATUS.md E.1), and that
    ! the int and double paths both work.
    !
    ! The semantics are checked separately and independently, without Kokkos in
    ! the picture at all, by kelm_kokkos_check_map_invariants below. Neither
    ! check subsumes the other and Stage 3 needs both.
    !
    ! A fingerprint rather than physical state because a cold start gives every
    ! column the same t_grnd, so a zeroed or aliased view would still compare
    ! equal. Encoding identity also makes a failure message name the entity.
    !
    ! Runs with every kernel off, so nothing between the set and the get can
    ! legitimately change a value: any difference is the boundary's fault.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer, intent(out) :: nfail
    character(len=*), parameter :: subname = '(kelm_kokkos_verify_maps) '

    call require_built(subname)
    nfail = 0

    call probe_col_real(elm, logunit, nfail, 'SnowDepth', 1)
    call probe_col_real(elm, logunit, nfail, 'FracSno'  , 2)
    call probe_col_real(elm, logunit, nfail, 'H2osno'   , 3)
    call probe_col_real(elm, logunit, nfail, 'TGrnd'    , 4)
    call probe_col_int (elm, logunit, nfail)
    call probe_patch_real(elm, logunit, nfail, 'TVeg', 1)
    call probe_patch_real(elm, logunit, nfail, 'Fsun', 2)
    if (n_kokkos_urb > 0) then
       call probe_urban_real(elm, logunit, nfail, 'UrbanTaf', 1)
       call probe_urban_real(elm, logunit, nfail, 'UrbanQaf', 2)
    end if

    if (nfail == 0) then
       write(logunit,*) subname,'rank ',iam,' PASSED: packed maps round-trip ', &
                        'exactly for ',n_kokkos_col,' columns ',n_kokkos_patch, &
                        ' patches ',n_kokkos_urb,' urban landunits'
    else
       write(logunit,*) subname,'rank ',iam,' FAILED: ',nfail,' mismatches'
    end if
    call shr_sys_flush(logunit)

  end subroutine kelm_kokkos_verify_maps

  !-----------------------------------------------------------------------
  ! Fingerprints. Distinct per entity and decodable by eye in a log message.
  !-----------------------------------------------------------------------
  real(r8) function fp_col(c, salt)
    implicit none
    integer, intent(in) :: c, salt
    fp_col = real(1000000*salt + 1000*lun_itype(col_landunit(c)) + c, r8) &
             + real(col_itype(c), r8) / 1000.0_r8
  end function fp_col

  real(r8) function fp_patch(p, salt)
    implicit none
    integer, intent(in) :: p, salt
    fp_patch = real(1000000*salt + 1000*patch_itype(p) + p, r8) &
               + real(patch_column(p), r8) / 1000.0_r8
  end function fp_patch

  real(r8) function fp_lun(l, salt)
    implicit none
    integer, intent(in) :: l, salt
    fp_lun = real(1000000*salt + 1000*lun_itype(l) + l, r8) &
             + real(lun_gridcell(l), r8) / 1000.0_r8
  end function fp_lun

  !-----------------------------------------------------------------------
  subroutine probe_col_real(elm, logunit, nfail, field, salt)
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit, salt
    integer, intent(inout) :: nfail
    character(len=*), intent(in) :: field
    integer :: kc, c, ierr, bad
    real(r8), allocatable :: put(:), got(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_verify_maps) '

    allocate(put(n_kokkos_col), got(n_kokkos_col))
    do kc = 1, n_kokkos_col
       put(kc) = fp_col(col_of_kcol(kc), salt)
    end do
    got = -huge(1.0_r8)

    select case (field)
    case ('SnowDepth')
       call kELMSetSnowDepth(elm, put, n_kokkos_col, ierr); call check(ierr, subname, field)
       call kELMGetSnowDepth(elm, got, n_kokkos_col, ierr); call check(ierr, subname, field)
    case ('FracSno')
       call kELMSetFracSno(elm, put, n_kokkos_col, ierr);   call check(ierr, subname, field)
       call kELMGetFracSno(elm, got, n_kokkos_col, ierr);   call check(ierr, subname, field)
    case ('H2osno')
       call kELMSetH2osno(elm, put, n_kokkos_col, ierr);    call check(ierr, subname, field)
       call kELMGetH2osno(elm, got, n_kokkos_col, ierr);    call check(ierr, subname, field)
    case ('TGrnd')
       call kELMSetTGrnd(elm, put, n_kokkos_col, ierr);     call check(ierr, subname, field)
       call kELMGetTGrnd(elm, got, n_kokkos_col, ierr);     call check(ierr, subname, field)
    case default
       call shr_sys_abort(subname//'ERROR: unknown column probe '//trim(field))
    end select

    bad = 0
    do kc = 1, n_kokkos_col
       if (got(kc) /= put(kc)) then
          bad = bad + 1
          c = col_of_kcol(kc)
          if (bad <= 5) then
             write(logunit,*) subname,'MISMATCH ',trim(field),' packed ',kc-1, &
                  ' (column ',c,' landunit type ',lun_itype(col_landunit(c)), &
                  ') expected ',put(kc),' got ',got(kc)
          end if
       end if
    end do
    nfail = nfail + bad
    deallocate(put, got)

  end subroutine probe_col_real

  !-----------------------------------------------------------------------
  subroutine probe_col_int(elm, logunit, nfail)
    !
    ! snl is the integer column field; it exercises the int path, which has its
    ! own SetView1D overload.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer, intent(inout) :: nfail
    integer :: kc, c, ierr, bad
    integer, allocatable :: put(:), got(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_verify_maps) '

    allocate(put(n_kokkos_col), got(n_kokkos_col))
    do kc = 1, n_kokkos_col
       c = col_of_kcol(kc)
       put(kc) = 1000*lun_itype(col_landunit(c)) + c
    end do
    got = -huge(1)

    call kELMSetSnl(elm, put, n_kokkos_col, ierr); call check(ierr, subname, 'Snl')
    call kELMGetSnl(elm, got, n_kokkos_col, ierr); call check(ierr, subname, 'Snl')

    bad = 0
    do kc = 1, n_kokkos_col
       if (got(kc) /= put(kc)) then
          bad = bad + 1
          if (bad <= 5) then
             write(logunit,*) subname,'MISMATCH Snl packed ',kc-1,' (column ', &
                  col_of_kcol(kc),') expected ',put(kc),' got ',got(kc)
          end if
       end if
    end do
    nfail = nfail + bad
    deallocate(put, got)

  end subroutine probe_col_int

  !-----------------------------------------------------------------------
  subroutine probe_patch_real(elm, logunit, nfail, field, salt)
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit, salt
    integer, intent(inout) :: nfail
    character(len=*), intent(in) :: field
    integer :: kp, p, ierr, bad
    real(r8), allocatable :: put(:), got(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_verify_maps) '

    allocate(put(n_kokkos_patch), got(n_kokkos_patch))
    do kp = 1, n_kokkos_patch
       put(kp) = fp_patch(patch_of_kpatch(kp), salt)
    end do
    got = -huge(1.0_r8)

    select case (field)
    case ('TVeg')
       call kELMSetTVeg(elm, put, n_kokkos_patch, ierr); call check(ierr, subname, field)
       call kELMGetTVeg(elm, got, n_kokkos_patch, ierr); call check(ierr, subname, field)
    case ('Fsun')
       call kELMSetFsun(elm, put, n_kokkos_patch, ierr); call check(ierr, subname, field)
       call kELMGetFsun(elm, got, n_kokkos_patch, ierr); call check(ierr, subname, field)
    case default
       call shr_sys_abort(subname//'ERROR: unknown patch probe '//trim(field))
    end select

    bad = 0
    do kp = 1, n_kokkos_patch
       if (got(kp) /= put(kp)) then
          bad = bad + 1
          p = patch_of_kpatch(kp)
          if (bad <= 5) then
             write(logunit,*) subname,'MISMATCH ',trim(field),' packed ',kp-1, &
                  ' (patch ',p,' pft ',patch_itype(p),') expected ',put(kp), &
                  ' got ',got(kp)
          end if
       end if
    end do
    nfail = nfail + bad
    deallocate(put, got)

  end subroutine probe_patch_real

  !-----------------------------------------------------------------------
  subroutine probe_urban_real(elm, logunit, nfail, field, salt)
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit, salt
    integer, intent(inout) :: nfail
    character(len=*), intent(in) :: field
    integer :: ku, l, ierr, bad
    real(r8), allocatable :: put(:), got(:)
    character(len=*), parameter :: subname = '(kelm_kokkos_verify_maps) '

    allocate(put(n_kokkos_urb), got(n_kokkos_urb))
    do ku = 1, n_kokkos_urb
       put(ku) = fp_lun(lun_of_kurb(ku), salt)
    end do
    got = -huge(1.0_r8)

    select case (field)
    case ('UrbanTaf')
       call kELMSetUrbanTaf(elm, put, n_kokkos_urb, ierr); call check(ierr, subname, field)
       call kELMGetUrbanTaf(elm, got, n_kokkos_urb, ierr); call check(ierr, subname, field)
    case ('UrbanQaf')
       call kELMSetUrbanQaf(elm, put, n_kokkos_urb, ierr); call check(ierr, subname, field)
       call kELMGetUrbanQaf(elm, got, n_kokkos_urb, ierr); call check(ierr, subname, field)
    case default
       call shr_sys_abort(subname//'ERROR: unknown urban probe '//trim(field))
    end select

    bad = 0
    do ku = 1, n_kokkos_urb
       if (got(ku) /= put(ku)) then
          bad = bad + 1
          l = lun_of_kurb(ku)
          if (bad <= 5) then
             write(logunit,*) subname,'MISMATCH ',trim(field),' packed ',ku-1, &
                  ' (landunit ',l,' type ',lun_itype(l),') expected ',put(ku), &
                  ' got ',got(ku)
          end if
       end if
    end do
    nfail = nfail + bad
    deallocate(put, got)

  end subroutine probe_urban_real

  !-----------------------------------------------------------------------
  subroutine check(ierr, subname, field)
    !
    ! A rejected setter leaves the view at zero rather than failing loudly, so
    ! every status is checked at the call site. STATUS.md E.1 is what happens
    ! when one is not.
    !
    implicit none
    integer, intent(in) :: ierr
    character(len=*), intent(in) :: subname, field
    if (ierr /= KELM_SUCCESS) then
       call shr_sys_abort(subname//'ERROR: '//trim(field)//' returned a non-success status')
    end if
  end subroutine check

  !-----------------------------------------------------------------------
  subroutine require_built(subname)
    implicit none
    character(len=*), intent(in) :: subname
    if (.not. kokkos_state_built) then
       call shr_sys_abort(subname//'ERROR: packed maps are not built')
    end if
  end subroutine require_built

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_state_clean()
    implicit none
    if (associated(kcol_of_col))     deallocate(kcol_of_col)
    if (associated(col_of_kcol))     deallocate(col_of_kcol)
    if (associated(kpatch_of_patch)) deallocate(kpatch_of_patch)
    if (associated(patch_of_kpatch)) deallocate(patch_of_kpatch)
    if (associated(kurb_of_lun))     deallocate(kurb_of_lun)
    if (associated(lun_of_kurb))     deallocate(lun_of_kurb)
    if (associated(kcrop_of_col))    deallocate(kcrop_of_col)
    if (associated(col_of_kcrop))    deallocate(col_of_kcrop)
    if (associated(kcropp_of_patch)) deallocate(kcropp_of_patch)
    if (associated(patch_of_kcropp)) deallocate(patch_of_kcropp)
    kcrop_of_col => null(); col_of_kcrop => null()
    kcropp_of_patch => null(); patch_of_kcropp => null()
    n_crop_col = 0; n_crop_patch = 0
    kcol_of_col     => null(); col_of_kcol     => null()
    kpatch_of_patch => null(); patch_of_kpatch => null()
    kurb_of_lun     => null(); lun_of_kurb     => null()
    n_kokkos_col = 0; n_kokkos_patch = 0; n_kokkos_urb = 0
    kokkos_state_built = .false.
  end subroutine kelm_kokkos_state_clean


  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_snicar_tables(elm, logunit)
    !
    ! !DESCRIPTION:
    ! Push both SNICAR lookup tables to the device. Once, at init.
    !
    ! The arrays are handed over as they sit in memory. kelmSnicarMod declares
    ! them (radius, band) and (density, dTdz, T) precisely so that their memory
    ! is already the C ordering the device side expects -- (band, radius) and
    ! (T, dTdz, density). Do not "fix" those declarations without transposing
    ! here, or the tables will be read diagonally and produce albedos that look
    ! plausible and are wrong.
    !
    use kelmSnicarMod, only : snicar_tables_read, &
                               ss_alb_drc, asm_prm_drc, ext_cff_drc, &
                               ss_alb_dfs, asm_prm_dfs, ext_cff_dfs, &
                               snowage_tau, snowage_kappa, snowage_drdt0, &
                               ss_alb_aer, asm_prm_aer, ext_cff_aer, bcint_enh
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_push_snicar_tables) '

    if (.not. snicar_tables_read) then
       call shr_sys_abort(subname//'ERROR: SNICAR tables not read')
    end if

    call kELMSetSnicarOptics(elm, ss_alb_drc, asm_prm_drc, ext_cff_drc, &
                              ss_alb_dfs, asm_prm_dfs, ext_cff_dfs, ierr)
    call check(ierr, subname, 'SnicarOptics')

    ! After SnicarOptics, which allocates the table struct.
    call kELMSetSnicarAerosolOptics(elm, ss_alb_aer, asm_prm_aer, ext_cff_aer, ierr)
    call check(ierr, subname, 'SnicarAerosolOptics')

    ! Read only with kelm_modal_aer; the device table is 1 otherwise.
    if (allocated(bcint_enh)) then
       call kELMSetSnicarBcEnhancement(elm, bcint_enh, ierr)
       call check(ierr, subname, 'SnicarBcEnhancement')
    end if

    call kELMSetSnowAgeTables(elm, snowage_tau, snowage_kappa, &
                               snowage_drdt0, ierr)
    call check(ierr, subname, 'SnowAgeTables')

    if (masterproc) then
       write(logunit,*) subname,'pushed SNICAR optics and aging tables'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_kokkos_push_snicar_tables

  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_set_modal_aer(elm, modal_aer, logunit)
    !
    ! !DESCRIPTION:
    ! ELM's MODAL_AER treatment of BC and OC in snow (kelm_modal_aer).
    !
    implicit none
    type(kELMType), intent(in) :: elm
    logical, intent(in) :: modal_aer
    integer, intent(in) :: logunit
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_kokkos_set_modal_aer) '

    call kELMSetModalAer(elm, modal_aer, ierr)
    call check(ierr, subname, 'ModalAer')
    if (masterproc) write(logunit,*) subname,'BC and OC in snow: ', &
         trim(merge('MODAL_AER', 'bulk     ', modal_aer))

  end subroutine kelm_kokkos_set_modal_aer


  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_push_finidat(elm, logunit, bgc)
    !
    ! !DESCRIPTION:
    ! Push ELM restart state into kELM, overwriting the cold start.
    !
    ! THE RESTART IS ON ELM'S FULL SUBGRID, kELM'S VIEWS ARE PACKED. The file
    ! carries every column and patch of every landunit (16 and 32 here);
    ! kELM's natural arrays carry only the natural subset (1 and 17). Every
    ! field is therefore GATHERED through col_of_kcol / patch_of_kpatch rather
    ! than copied wholesale -- a straight copy would silently seed natural
    ! columns with urban and lake state.
    !
    ! ORDERING. Everything stays in the restart file's ELM snow ordering; the
    ! `_sno` setters flip to H7 internally. Do not pre-flip.
    !
    ! WHAT IS DELIBERATELY NOT PUSHED. The soil GRID comes from
    ! kelm_soil_prop_init and is identical by construction. frac_iceold and
    ! do_capsnow are absent from the restart because ELM recomputes both
    ! before first use.
    !
    use kelmFinidatMod, only : finidat_read, fi_ncol, fi_npft, &
         fi_snl, fi_t_soisno, fi_h2osoi_liq, fi_h2osoi_ice, fi_dzsno, &
         fi_snw_rds, fi_qflx_snofrz_lyr, fi_snow_depth, fi_h2osno, &
         fi_int_snow, fi_frac_sno, fi_frac_sno_eff, fi_t_grnd, fi_t_h2osfc, &
         fi_h2osfc, fi_frac_h2osfc, fi_coszen, fi_wa, fi_zwt, &
         fi_albgrd, fi_albgri, fi_flx_absdv, fi_flx_absdn, &
         fi_flx_absiv, fi_flx_absin, fi_t_veg, fi_h2ocan, fi_fwet, &
         fi_elai, fi_esai, fi_htop, fi_tlai, fi_tsai, fi_albd, fi_albi, fi_tlai_z, fi_fsun_z, fi_vcmaxcintsun, fi_vcmaxcintsha, &
         fi_canrad, fi_leafrad, fi_grndalb, fi_qflx_snow_melt, &
         fi_mss_bcphi, fi_mss_bcpho, fi_mss_ocphi, fi_mss_ocpho, &
         fi_mss_dst1, fi_mss_dst2, fi_mss_dst3, fi_mss_dst4
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    logical, intent(in), optional :: bgc   ! BGC mode: the canopy layer from the restart
    integer :: ierr, nc, np, kc, kp, c, pp, j, ireg
    integer :: sz_sno(2), sz_soi(2), sz_rad_c(2), sz_rad_p(2), sz_abs(2)
    integer , allocatable :: ib(:), ib_p(:)
    logical  :: is_bgc
    real(r8) :: lsai                       ! exposed leaf + stem area
    ! One correctly-shaped buffer per array shape. These are passed WHOLE.
    ! Passing a slice of an oversized buffer (b2(:,1:nlevsno)) makes gfortran
    ! build a temporary, and c_loc() of that temporary dangles by the time the
    ! C side reads it -- which showed up as h2osno = 1e75 and NaNs, not as a
    ! crash. Do not "simplify" these back into one array.
    real(r8), allocatable :: b1(:), bs(:,:), bg(:,:), br(:,:), ba(:,:)
    real(r8), allocatable :: p1(:), p2(:,:)
    integer , parameter :: nlevsno = 5, nlevgrnd = 15
    character(len=*), parameter :: subname = '(kelm_kokkos_push_finidat) '

    if (.not. finidat_read) then
       call shr_sys_abort(subname//'ERROR: finidat not read')
    end if

    nc = n_kokkos_col; np = n_kokkos_patch
    sz_sno   = [nc, nlevsno]
    sz_soi   = [nc, nlevgrnd]
    sz_rad_c = [nc, 2]
    sz_rad_p = [np, 2]
    sz_abs   = [nc, nlevsno+1]

    allocate(ib(nc), b1(nc), ib_p(np))
    allocate(bs(nc, nlevsno), bg(nc, nlevgrnd), br(nc, 2), ba(nc, nlevsno+1))
    allocate(p1(np), p2(np, 2))

    ! ---- column scalars ----
    do kc = 1, nc; ib(kc) = fi_snl(col_of_kcol(kc)); end do
    call kELMSetSnl(elm, ib, nc, ierr);                     call check(ierr, subname, 'Snl')

    do kc = 1, nc; b1(kc) = fi_snow_depth(col_of_kcol(kc)); end do
    call kELMSetSnowDepth(elm, b1, nc, ierr);               call check(ierr, subname, 'SnowDepth')
    do kc = 1, nc; b1(kc) = fi_h2osno(col_of_kcol(kc)); end do
    call kELMSetH2osno(elm, b1, nc, ierr);                  call check(ierr, subname, 'H2osno')
    do kc = 1, nc; b1(kc) = fi_int_snow(col_of_kcol(kc)); end do
    call kELMSetIntSnow(elm, b1, nc, ierr);                 call check(ierr, subname, 'IntSnow')
    do kc = 1, nc; b1(kc) = fi_frac_sno(col_of_kcol(kc)); end do
    call kELMSetFracSno(elm, b1, nc, ierr);                 call check(ierr, subname, 'FracSno')
    do kc = 1, nc; b1(kc) = fi_frac_sno_eff(col_of_kcol(kc)); end do
    call kELMSetFracSnoEff(elm, b1, nc, ierr);              call check(ierr, subname, 'FracSnoEff')
    ! The last step's melt: CanopyHydrology updates frac_sno from it. No setter.
    do kc = 1, nc; b1(kc) = fi_qflx_snow_melt(col_of_kcol(kc)); end do
    call kELMRestartFieldFind(elm, 'natcol:snowsoil.qflx_snow_melt', ireg, ierr)
    call check(ierr, subname, 'find qflx_snow_melt')
    call kELMRestartFieldSet(elm, ireg, b1, nc, ierr);      call check(ierr, subname, 'qflx_snow_melt')
    do kc = 1, nc; b1(kc) = fi_t_grnd(col_of_kcol(kc)); end do
    call kELMSetTGrnd(elm, b1, nc, ierr);                   call check(ierr, subname, 'TGrnd')
    do kc = 1, nc; b1(kc) = fi_t_h2osfc(col_of_kcol(kc)); end do
    call kELMSetTH2osfc(elm, b1, nc, ierr);                 call check(ierr, subname, 'TH2osfc')
    do kc = 1, nc; b1(kc) = fi_h2osfc(col_of_kcol(kc)); end do
    call kELMSetH2osfc(elm, b1, nc, ierr);                  call check(ierr, subname, 'H2osfc')
    do kc = 1, nc; b1(kc) = fi_frac_h2osfc(col_of_kcol(kc)); end do
    call kELMSetFracH2osfc(elm, b1, nc, ierr);              call check(ierr, subname, 'FracH2osfc')
    do kc = 1, nc; b1(kc) = fi_coszen(col_of_kcol(kc)); end do
    call kELMSetCoszen(elm, b1, nc, ierr);                  call check(ierr, subname, 'Coszen')
    do kc = 1, nc; b1(kc) = fi_wa(col_of_kcol(kc)); end do
    call kELMSetWa(elm, b1, nc, ierr);                      call check(ierr, subname, 'Wa')
    do kc = 1, nc; b1(kc) = fi_zwt(col_of_kcol(kc)); end do
    call kELMSetZwt(elm, b1, nc, ierr);                     call check(ierr, subname, 'Zwt')

    ! ---- snow half of the column arrays ----
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_t_soisno(j, c); end do; end do
    call kELMSetTSoisnoSno(elm, bs, sz_sno, ierr); call check(ierr, subname, 'TSoisnoSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_h2osoi_liq(j, c); end do; end do
    call kELMSetH2osoiLiqSno(elm, bs, sz_sno, ierr); call check(ierr, subname, 'H2osoiLiqSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_h2osoi_ice(j, c); end do; end do
    call kELMSetH2osoiIceSno(elm, bs, sz_sno, ierr); call check(ierr, subname, 'H2osoiIceSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_dzsno(j, c); end do; end do
    call kELMSetDzSno(elm, bs, sz_sno, ierr);       call check(ierr, subname, 'DzSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_snw_rds(j, c); end do; end do
    call kELMSetSnwRds(elm, bs, sz_sno, ierr);      call check(ierr, subname, 'SnwRds')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_bcphi(j, c); end do; end do
    call kELMSetMssBcphi(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssBcphi')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_bcpho(j, c); end do; end do
    call kELMSetMssBcpho(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssBcpho')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_ocphi(j, c); end do; end do
    call kELMSetMssOcphi(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssOcphi')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_ocpho(j, c); end do; end do
    call kELMSetMssOcpho(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssOcpho')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst1(j, c); end do; end do
    call kELMSetMssDst1(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst1')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst2(j, c); end do; end do
    call kELMSetMssDst2(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst2')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst3(j, c); end do; end do
    call kELMSetMssDst3(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst3')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst4(j, c); end do; end do
    call kELMSetMssDst4(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst4')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_qflx_snofrz_lyr(j, c); end do; end do
    call kELMSetQflxSnofrzLyr(elm, bs, sz_sno, ierr)
    call check(ierr, subname, 'QflxSnofrzLyr')

    ! ---- soil half ----
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevgrnd; bg(kc,j) = fi_t_soisno(nlevsno+j, c); end do; end do
    call kELMSetTSoisnoSoi(elm, bg, sz_soi, ierr);  call check(ierr, subname, 'TSoisnoSoi')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevgrnd; bg(kc,j) = fi_h2osoi_liq(nlevsno+j, c); end do; end do
    call kELMSetH2osoiLiqSoi(elm, bg, sz_soi, ierr); call check(ierr, subname, 'H2osoiLiqSoi')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevgrnd; bg(kc,j) = fi_h2osoi_ice(nlevsno+j, c); end do; end do
    call kELMSetH2osoiIceSoi(elm, bg, sz_soi, ierr); call check(ierr, subname, 'H2osoiIceSoi')

    ! ---- radiation ----
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, 2; br(kc,j) = fi_albgrd(j, c); end do; end do
    call kELMSetAlbgrd(elm, br, sz_rad_c, ierr);      call check(ierr, subname, 'Albgrd')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, 2; br(kc,j) = fi_albgri(j, c); end do; end do
    call kELMSetAlbgri(elm, br, sz_rad_c, ierr);      call check(ierr, subname, 'Albgri')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno+1; ba(kc,j) = fi_flx_absdv(j, c); end do; end do
    call kELMSetFlxAbsdv(elm, ba, sz_abs, ierr);  call check(ierr, subname, 'FlxAbsdv')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno+1; ba(kc,j) = fi_flx_absdn(j, c); end do; end do
    call kELMSetFlxAbsdn(elm, ba, sz_abs, ierr);  call check(ierr, subname, 'FlxAbsdn')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno+1; ba(kc,j) = fi_flx_absiv(j, c); end do; end do
    call kELMSetFlxAbsiv(elm, ba, sz_abs, ierr);  call check(ierr, subname, 'FlxAbsiv')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno+1; ba(kc,j) = fi_flx_absin(j, c); end do; end do
    call kELMSetFlxAbsin(elm, ba, sz_abs, ierr);  call check(ierr, subname, 'FlxAbsin')

    ! ---- patch state ----
    do kp = 1, np; p1(kp) = fi_t_veg(patch_of_kpatch(kp)); end do
    call kELMSetTVeg(elm, p1, np, ierr);                    call check(ierr, subname, 'TVeg')
    do kp = 1, np; p1(kp) = fi_h2ocan(patch_of_kpatch(kp)); end do
    call kELMSetH2ocan(elm, p1, np, ierr);                  call check(ierr, subname, 'H2ocan')
    do kp = 1, np; p1(kp) = fi_fwet(patch_of_kpatch(kp)); end do
    call kELMSetFwet(elm, p1, np, ierr);                    call check(ierr, subname, 'Fwet')
    do kp = 1, np; p1(kp) = fi_elai(patch_of_kpatch(kp)); end do
    call kELMSetElai(elm, p1, np, ierr);                    call check(ierr, subname, 'Elai')
    do kp = 1, np; p1(kp) = fi_esai(patch_of_kpatch(kp)); end do
    call kELMSetEsai(elm, p1, np, ierr);                    call check(ierr, subname, 'Esai')
    do kp = 1, np; p1(kp) = fi_htop(patch_of_kpatch(kp)); end do
    call kELMSetHtop(elm, p1, np, ierr);                    call check(ierr, subname, 'Htop')
    ! Total LAI and SAI: the dust vegetation fraction and h0 read them before
    ! the first doalb step's phenology sets them. No setter, so by name.
    do kp = 1, np; p1(kp) = fi_tlai(patch_of_kpatch(kp)); end do
    call kELMRestartFieldFind(elm, 'natpatch:tlai', ireg, ierr);  call check(ierr, subname, 'find tlai')
    call kELMRestartFieldSet(elm, ireg, p1, np, ierr);       call check(ierr, subname, 'tlai')
    do kp = 1, np; p1(kp) = fi_tsai(patch_of_kpatch(kp)); end do
    call kELMRestartFieldFind(elm, 'natpatch:tsai', ireg, ierr);  call check(ierr, subname, 'find tsai')
    call kELMRestartFieldSet(elm, ireg, p1, np, ierr);       call check(ierr, subname, 'tsai')

    ! frac_veg_nosno MUST be recomputed here, after elai/esai have been
    ! replaced by the restart's.
    !
    ! It is derived in kelm_kokkos_seed_canopy_hydrology from the COLD-START
    ! phenology (elai_seeded + esai_seeded >= 0.05) and never revisited. Seed
    ! the canopy from a restart and that flag still describes the phenology
    ! kELM would have had, not the one it now has -- so patches ELM treats as
    ! vegetated get BareGroundFluxes instead of CanopyFluxes, t_veg is left at
    ! the bare-ground value on every patch, and the ground heat flux entering
    ! SoilTemperature is wrong before a single line of snow physics runs.
    !
    ! SP: same rule as the init path, ELM SatellitePhenologyMod (>= 0.05).
    ! BGC: ELM VegStructUpdateMod's (> 0). Vegetation nearly buried in snow
    ! lies between the two.
    is_bgc = .false.
    if (present(bgc)) is_bgc = bgc
    do kp = 1, np
       lsai = fi_elai(patch_of_kpatch(kp)) + fi_esai(patch_of_kpatch(kp))
       if (is_bgc) then
          ib_p(kp) = merge(1, 0, lsai > 0._r8)
       else
          ib_p(kp) = merge(1, 0, lsai >= 0.05_r8)
       end if
    end do
    call kELMSetFracVegNosno(elm, ib_p, np, ierr)
    call check(ierr, subname, 'FracVegNosno')
    if (masterproc) then
       write(logunit,*) subname,'frac_veg_nosno = 1 on ',count(ib_p == 1), &
            ' of ',np,' patches (recomputed from finidat elai/esai)'
    end if
    do kp = 1, np; pp = patch_of_kpatch(kp)
       do j = 1, 2; p2(kp,j) = fi_albd(j, pp); end do; end do
    call kELMSetAlbd(elm, p2, sz_rad_p, ierr);              call check(ierr, subname, 'Albd')
    do kp = 1, np; pp = patch_of_kpatch(kp)
       do j = 1, 2; p2(kp,j) = fi_albi(j, pp); end do; end do
    call kELMSetAlbi(elm, p2, sz_rad_p, ierr);              call check(ierr, subname, 'Albi')

    ! SurfaceRadiation reads these with albd until the first albedo step. Left
    ! at the cold start's values (no canopy absorption, full transmission),
    ! a canopy absorbed no light, and at sunrise (albd = 1) the ground
    ! absorbed all the light the patch also reflected.
    call get_canrad(1); call kELMSetFabd(elm, p2, sz_rad_p, ierr); call check(ierr, subname, 'Fabd')
    call get_canrad(2); call kELMSetFabi(elm, p2, sz_rad_p, ierr); call check(ierr, subname, 'Fabi')
    call get_canrad(3); call kELMSetFtdd(elm, p2, sz_rad_p, ierr); call check(ierr, subname, 'Ftdd')
    call get_canrad(4); call kELMSetFtid(elm, p2, sz_rad_p, ierr); call check(ierr, subname, 'Ftid')
    call get_canrad(5); call kELMSetFtii(elm, p2, sz_rad_p, ierr); call check(ierr, subname, 'Ftii')
    call get_grndalb(1); call kELMSetAlbsod(elm, br, sz_rad_c, ierr);    call check(ierr, subname, 'Albsod')
    call get_grndalb(2); call kELMSetAlbsoi(elm, br, sz_rad_c, ierr);    call check(ierr, subname, 'Albsoi')
    call get_grndalb(3); call kELMSetAlbsndHst(elm, br, sz_rad_c, ierr); call check(ierr, subname, 'AlbsndHst')
    call get_grndalb(4); call kELMSetAlbsniHst(elm, br, sz_rad_c, ierr); call check(ierr, subname, 'AlbsniHst')

    ! BGC: the canopy layer from the restart (ELM restarts tlai_z, fsun_z).
    ! The cold-start seeding takes them from SP phenology, which BGC does
    ! not run, and left tlai_z = 0 and vcmaxcint = 0: laisun = laisha = 0
    ! and lmr = 0 until the first albedo step, so leaf maintenance
    ! respiration was 0.
    ! SP keeps its seeding (its finidat probes were validated with it).
    if (present(bgc)) then
       if (bgc) then
          do kp = 1, np; p1(kp) = fi_tlai_z(1, patch_of_kpatch(kp)); end do
          call kELMSetTlaiZ(elm, p1, np, ierr);           call check(ierr, subname, 'TlaiZ')
          do kp = 1, np
             if (p1(kp) > 0.0_r8) then
                ib_p(kp) = 1
             else
                ib_p(kp) = 0
             end if
          end do
          call kELMSetNrad(elm, ib_p, np, ierr);          call check(ierr, subname, 'Nrad')
          do kp = 1, np; p1(kp) = fi_fsun_z(1, patch_of_kpatch(kp)); end do
          call kELMSetFsunZ(elm, p1, np, ierr);           call check(ierr, subname, 'FsunZ')
          ! The canopy N scaling (SurfaceAlbedo's vcmaxcint): photosynthesis'
          ! nscaler, so vcmax and lmr are 0 without it.
          do kp = 1, np; p1(kp) = fi_vcmaxcintsun(patch_of_kpatch(kp)); end do
          call kELMSetVcmaxcintSun(elm, p1, np, ierr);    call check(ierr, subname, 'VcmaxcintSun')
          do kp = 1, np; p1(kp) = fi_vcmaxcintsha(patch_of_kpatch(kp)); end do
          call kELMSetVcmaxcintSha(elm, p1, np, ierr);    call check(ierr, subname, 'VcmaxcintSha')
          call get_leafrad(1); call kELMSetFabdSunZ(elm, p1, np, ierr); call check(ierr, subname, 'FabdSunZ')
          call get_leafrad(2); call kELMSetFabiSunZ(elm, p1, np, ierr); call check(ierr, subname, 'FabiSunZ')
          call get_leafrad(3); call kELMSetFabdShaZ(elm, p1, np, ierr); call check(ierr, subname, 'FabdShaZ')
          call get_leafrad(4); call kELMSetFabiShaZ(elm, p1, np, ierr); call check(ierr, subname, 'FabiShaZ')
       end if
    end if

    ! ---- read back immediately, before anything else can touch it ----
    !
    ! The seeding reports success on every call and still did not land, so
    ! "the setter returned KELM_SUCCESS" is not evidence. This reads the
    ! state straight back through the getters and compares against what was
    ! just pushed. If this passes and the step-0 snapshot still disagrees,
    ! something between here and there is overwriting; if it fails, the
    ! setters are.
    block
      real(r8), allocatable :: chk(:,:)
      real(r8) :: worst_t, worst_d
      integer  :: kc2, j2, c2i
      allocate(chk(nc, nlevsno))
      worst_t = 0.0_r8; worst_d = 0.0_r8
      call kELMGetTSoisnoSno(elm, chk, sz_sno, ierr)
      call check(ierr, subname, 'GetTSoisnoSno')
      do kc2 = 1, nc; c2i = col_of_kcol(kc2)
         do j2 = 1, nlevsno
            worst_t = max(worst_t, abs(chk(kc2,j2) - fi_t_soisno(j2, c2i)))
         end do
      end do
      call kELMGetDzSno(elm, chk, sz_sno, ierr)
      call check(ierr, subname, 'GetDzSno')
      do kc2 = 1, nc; c2i = col_of_kcol(kc2)
         do j2 = 1, nlevsno
            worst_d = max(worst_d, abs(chk(kc2,j2) - fi_dzsno(j2, c2i)))
         end do
      end do
      if (masterproc) then
         write(logunit,*) subname,'READBACK worst |diff| t_soisno_sno = ',worst_t
         write(logunit,*) subname,'READBACK worst |diff| dz_sno       = ',worst_d
      end if
      deallocate(chk)
    end block

    deallocate(ib, ib_p, b1, bs, bg, br, ba, p1, p2)

    if (masterproc) then
       write(logunit,*) subname,'seeded ',nc,' columns and ',np, &
            ' patches from finidat'
       call shr_sys_flush(logunit)
    end if

  contains

    subroutine get_canrad(n)     ! p2 = fi_canrad_name(n)
      integer, intent(in) :: n
      do kp = 1, np; p2(kp,:) = fi_canrad(:, patch_of_kpatch(kp), n); end do
    end subroutine get_canrad

    subroutine get_leafrad(n)    ! p1 = fi_leafrad_name(n)
      integer, intent(in) :: n
      do kp = 1, np; p1(kp) = fi_leafrad(1, patch_of_kpatch(kp), n); end do
    end subroutine get_leafrad

    subroutine get_grndalb(n)    ! br = fi_grndalb_name(n)
      integer, intent(in) :: n
      do kc = 1, nc; br(kc,:) = fi_grndalb(:, col_of_kcol(kc), n); end do
    end subroutine get_grndalb

  end subroutine kelm_kokkos_push_finidat


  !-----------------------------------------------------------------------
  subroutine kelm_kokkos_reseed_finidat_snow(elm, logunit, bgc)
    !
    ! !DESCRIPTION:
    ! Re-push the snow half of the finidat state, once, after the first-step
    ! soil kernel init.
    !
    ! WHY THIS IS NEEDED AND NOT REDUNDANT. kelm_soil_kernel_init runs on the
    ! FIRST STEP (it needs the coupling timestep) and pushes the _p1 arrays
    ! filling only their SOIL half -- see kelmSoilKernelMod, which writes
    ! buf(kc, nlevsno+1+j) and leaves slots 1..nlevsno empty. That is harmless
    ! in a cold start, because _p1's snow half is rebuilt from _sno by the
    ! expand at the top of every SoilTemperature call. It is not harmless
    ! here: the collapse that follows writes the empty snow half back into
    ! _sno, destroying a snowpack that was seeded correctly at init.
    !
    ! Verified: an immediate read-back inside push_finidat shows worst |diff|
    ! of exactly 0.0 for t_soisno_sno and dz_sno, and the step-0 snapshot then
    ! shows cold-start values. So the seeding lands and is subsequently
    ! overwritten; this puts it back after the overwriter has run.
    !
    use kelmFinidatMod, only : finidat_read, fi_t_soisno, fi_h2osoi_liq, &
                                fi_h2osoi_ice, fi_dzsno, fi_snw_rds, &
                                fi_mss_bcphi, fi_mss_bcpho, &
                                fi_mss_ocphi, fi_mss_ocpho, &
                                fi_mss_dst1, fi_mss_dst2, &
                                fi_mss_dst3, fi_mss_dst4, &
                                fi_wa, fi_zwt, fi_zwt_perched, fi_frost_table
    use kelm_mod, only : kELMSetZwtPerched, kELMSetFrostTable
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    logical, intent(in), optional :: bgc   ! BGC mode: the water table too
    integer :: ierr, nc, kc, j, c, sz_sno(2)
    real(r8), allocatable :: b1(:)
    logical :: do_wt
    real(r8), allocatable :: bs(:,:)
    integer, parameter :: nlevsno = 5
    character(len=*), parameter :: subname = '(kelm_kokkos_reseed_finidat_snow) '

    if (.not. finidat_read) return

    nc = n_kokkos_col
    sz_sno = [nc, nlevsno]
    allocate(bs(nc, nlevsno))

    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_t_soisno(j, c); end do; end do
    call kELMSetTSoisnoSno(elm, bs, sz_sno, ierr);   call check(ierr, subname, 'TSoisnoSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_h2osoi_liq(j, c); end do; end do
    call kELMSetH2osoiLiqSno(elm, bs, sz_sno, ierr); call check(ierr, subname, 'H2osoiLiqSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_h2osoi_ice(j, c); end do; end do
    call kELMSetH2osoiIceSno(elm, bs, sz_sno, ierr); call check(ierr, subname, 'H2osoiIceSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_dzsno(j, c); end do; end do
    call kELMSetDzSno(elm, bs, sz_sno, ierr);        call check(ierr, subname, 'DzSno')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_snw_rds(j, c); end do; end do
    call kELMSetSnwRds(elm, bs, sz_sno, ierr);       call check(ierr, subname, 'SnwRds')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_bcphi(j, c); end do; end do
    call kELMSetMssBcphi(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssBcphi')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_bcpho(j, c); end do; end do
    call kELMSetMssBcpho(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssBcpho')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_ocphi(j, c); end do; end do
    call kELMSetMssOcphi(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssOcphi')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_ocpho(j, c); end do; end do
    call kELMSetMssOcpho(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssOcpho')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst1(j, c); end do; end do
    call kELMSetMssDst1(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst1')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst2(j, c); end do; end do
    call kELMSetMssDst2(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst2')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst3(j, c); end do; end do
    call kELMSetMssDst3(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst3')
    do kc = 1, nc; c = col_of_kcol(kc)
       do j = 1, nlevsno; bs(kc,j) = fi_mss_dst4(j, c); end do; end do
    call kELMSetMssDst4(elm, bs, sz_sno, ierr); call check(ierr, subname, 'MssDst4')

    ! The water table too: the soil kernel init sets ELM's SoilHydrologyType
    ! InitCold values (wa 4000, zwt 5 + zi(nlevsoi), zwt_perched and
    ! frost_table zi(nlevsoi)) on every natural column, which undid the
    ! finidat's -- brazil r.0011: zwt 2.38 m became 8.76 m, and subsurface
    ! drainage (and BGC leaching with it) fell by six orders of magnitude.
    ! BGC only for now: SP finidat runs were validated without it.
    do_wt = .false.
    if (present(bgc)) do_wt = bgc
    if (do_wt) then
    allocate(b1(nc))
    do kc = 1, nc; b1(kc) = fi_wa(col_of_kcol(kc)); end do
    call kELMSetWa(elm, b1, nc, ierr);          call check(ierr, subname, 'Wa')
    do kc = 1, nc; b1(kc) = fi_zwt(col_of_kcol(kc)); end do
    call kELMSetZwt(elm, b1, nc, ierr);         call check(ierr, subname, 'Zwt')
    do kc = 1, nc; b1(kc) = fi_zwt_perched(col_of_kcol(kc)); end do
    call kELMSetZwtPerched(elm, b1, nc, ierr);  call check(ierr, subname, 'ZwtPerched')
    do kc = 1, nc; b1(kc) = fi_frost_table(col_of_kcol(kc)); end do
    call kELMSetFrostTable(elm, b1, nc, ierr);  call check(ierr, subname, 'FrostTable')
    deallocate(b1)
    end if

    deallocate(bs)
    if (masterproc) then
       write(logunit,*) subname,'re-seeded snow state and water table after soil kernel init'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_kokkos_reseed_finidat_snow

  !-----------------------------------------------------------------------
  integer function ncells_local()
    ! This rank's gridcell count: every cell has a natural column.
    implicit none
    integer :: kc
    ncells_local = 0
    do kc = 1, n_kokkos_col
       ncells_local = max(ncells_local, cell_of_kcol(kc))
    end do
  end function ncells_local

  !-----------------------------------------------------------------------
  ! Name-addressed pushes into the cell-level container through the
  ! registry (kelmLakeMod's pattern): a flat ROW-major buffer,
  ! buf((i-1)*n2 + j) = v(i,j).
  !-----------------------------------------------------------------------
  integer function cell_field(elm, name, n1, n2)
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    integer, intent(in) :: n1, n2
    integer :: i, m1, m2, kind, ierr
    character(len=128) :: got
    call kELMRestartFieldFind(elm, name, i, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_kokkos) ERROR: no registry field '//trim(name))
    call kELMRestartFieldInfo(elm, i, got, m1, m2, kind, ierr)
    if (m1 /= n1 .or. m2 /= n2) then
       write(*,*) '(kelm_kokkos) ',trim(name),' registry extents ',m1,m2,' given ',n1,n2
       call shr_sys_abort('(kelm_kokkos) ERROR: extent mismatch on '//trim(name))
    end if
    cell_field = i
  end function cell_field

  subroutine cell_set_1d(elm, name, v)
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: v(:)
    integer :: i, ierr
    i = cell_field(elm, name, size(v), 0)
    call kELMRestartFieldSet(elm, i, v, size(v), ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_kokkos) ERROR: set '//trim(name))
  end subroutine cell_set_1d

  subroutine cell_set_2d(elm, name, v)
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: v(:,:)
    real(r8), allocatable :: flat(:)
    integer :: i, ierr
    i = cell_field(elm, name, size(v,1), size(v,2))
    flat = reshape(transpose(v), (/ size(v) /))
    call kELMRestartFieldSet(elm, i, flat, size(flat), ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_kokkos) ERROR: set '//trim(name))
  end subroutine cell_set_2d


end module kelmKokkosStateMod

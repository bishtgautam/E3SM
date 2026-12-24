module kelmSoilKernelMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Stage 4: the integration surface for the five soil/hydrology kernels --
  ! SoilTemperature, SoilFluxes, SurfaceRunoffInfiltration, RootWaterUpdate and
  ! HydrologyDrainage.
  !
  ! THIS IS A MUCH SMALLER SURFACE THAN STATUS ONCE CLAIMED, and the reason is
  ! worth stating because it changed the plan. Each of these kernels has TWO
  ! entry points in kELM:
  !
  !   kELMComputeSoilTemperature         -- the STANDALONE path. Runs on a
  !     separate allocation made by kELMInitST, filled through 127 distinct
  !     ST_/SF_/SRI_/RWU_/HD_ setters. This is what the validation driver uses
  !     to replay ELM diagnostic snapshots kernel by kernel.
  !
  !   kELMComputeSoilTemperatureNatural  -- the INTEGRATED path. Builds its
  !     view directly from elm->naturalCol / elm->naturalPatch, the same state
  !     the canopy kernels already read and write.
  !
  ! An integrated driver wants the second. Decision #8 already said "using the
  ! ...Natural kernel variants"; what was not appreciated is that this deletes
  ! the entire per-kernel setter surface. There is no kELMInitST, no ST_
  ! setters, no separate index space to map. What is left is: seed the
  ! naturalCol views these kernels read and the canopy kernels do not, declare
  ! the shared filters, and supply the one thing kELM genuinely does not
  ! compute -- the ground surface energy balance.
  !
  ! THREE PARALLEL LAYER REPRESENTATIONS, AND THEY ARE NOT INTERCHANGEABLE.
  ! This is the trap that makes this module long:
  !
  !   name        width          layout
  !   ----------  -------------  --------------------------------------------
  !   plain       NLEVTOT   = 20 snow[1..5] soil[6..20]
  !   _p1         NLEVTOT_P1= 21 snow[1..5] SSW[6] soil[7..21]
  !   _soi        NLEVGRND  = 15 soil only
  !
  ! SoilTemperature reads the _p1 views. SurfaceRunoffInfiltration and HydrologyDrainage
  ! read the _soi views. SoilFluxes reads the plain ones. kELMSetDz writes the
  ! PLAIN view; kELMSetDzP1 and kELMSetDzSoi are separate calls. So the
  ! seeding that satisfied the canopy kernels leaves the other two
  ! representations AT ZERO -- which a kernel reads happily.
  !
  ! The _p1 layout inserts a standing-surface-water slot between the snow and
  ! the soil (SoilTemperatureImpl.h: "snow[0..4] | SSW[5] | soil[6..20]"), so
  ! soil layer j sits one slot further down than in the plain view. An
  ! off-by-one here is not a crash; it is a shifted soil column.
  !-----------------------------------------------------------------------

  use shr_kind_mod        , only : r8 => shr_kind_r8
  use shr_sys_mod         , only : shr_sys_abort, shr_sys_flush
  use shr_const_mod       , only : SHR_CONST_STEBOL, shr_const_pi
  use shr_spfn_mod        , only : shr_spfn_erf
  use kelmSpmdMod        , only : masterproc, iam
  use kelmSubgridMod     , only : num_columns, num_patches, &
                                   col_landunit, lun_gridcell, patch_column, &
                                   col_itype, lun_itype, patch_wtcol, &
                                   istsoil, istcrop
  use kelmSurfaceStateMod, only : patch_lai, patch_sai
  use kelmForcingMod     , only : forc_lwrad
  use kelmGroundHeatFluxKernelMod, only : kelm_ground_heat_flux_kernel
  use kelmSoilPropMod    , only : nlevsoi, nlevgrnd, nlevsno, nlevtot, nlevbed, &
                                   zsoi, dzsoi, zisoi, &
                                   sp_watsat  => watsat, sp_hksat => hksat, &
                                   sp_tkmg    => tkmg,   sp_tkdry => tkdry, &
                                   sp_tksatu  => tksatu, sp_csol  => csol, &
                                   sp_dz      => col_dz, &
                                   sp_tsoisno => col_t_soisno, &
                                   sp_liq     => col_h2osoi_liq, &
                                   sp_ice     => col_h2osoi_ice, &
                                   sp_vol     => col_h2osoi_vol, &
                                   soil_prop_built
  use kelmSurfdataMod    , only : topo_slope, fmax, fdrain, pc_h2osfc
  use kelmKokkosStateMod , only : n_kokkos_col, n_kokkos_patch, &
                                   col_of_kcol, kcol_of_col, &
                                   patch_of_kpatch, kpatch_of_patch, &
                                   kokkos_state_built
  use kelm_mod           , only : kELMType, KELM_SUCCESS, &
                                   kELMInitSharedMetadata, &
                                   kELMSetSharedFilterNolakec, &
                                   kELMSetSharedFilterNolakep, &
                                   kELMSetSharedFilterHydrologyc, &
                                   kELMSetSharedFover, &
                                   kELMGatherNaturalStatics, &
                                   kELMRestartFieldFind, kELMRestartFieldInfo, &
                                   kELMRestartFieldSet, &
                                   kELMSetSharedForcRain, kELMSetSharedForcSnow, &
                                   kELMSetSharedQflxFloodg, &
                                   kELMSetColItype, kELMSetColIsSoil, &
                                   kELMSetColIsCrop, kELMSetColActive, &
                                   kELMSetLunItype, &
                                   kELMSetColTopounit, kELMSetColGridcell, &
                                   kELMSetColNpfts, kELMSetColPfti, &
                                   kELMSetNlevbed, kELMSetZP1, kELMSetZiP1, &
                                   kELMSetDzP1, kELMSetTSoisnoP1, &
                                   kELMSetH2osoiLiqP1, kELMSetH2osoiIceP1, &
                                   kELMSetDzSoi, kELMSetWatsatSoi, &
                                   kELMSetZcSoi, kELMSetZiSoi, &
                                   kELMSetH2osoiLiqSoi, kELMSetH2osoiIceSoi, &
                                   kELMSetH2osoiVol, &
                                   kELMSetTkmg, kELMSetTkdry, kELMSetTksatu, &
                                   kELMSetCsol, kELMSetHksat, &
                                   kELMSetWtfact, kELMSetZwt, kELMSetZwtPerched, &
                                   kELMSetFrostTable, kELMSetH2osfcThresh, &
                                   kELMSetTopoSlope, kELMSetFracH2osfcAct, &
                                   kELMSetDzH2osfc, kELMSetEflxBot, &
                                   kELMSetHsSoil, kELMSetHsTopSnow, &
                                   kELMSetHsH2osfc, kELMSetDhsdT, &
                                   kELMSetSabgLyrCol, kELMSetTssbef, &
                                   kELMGetQflxTranVeg, kELMSetQflxTranVegCol, &
                                   kELMSetWtcol, kELMSetPatchActive, &
                                   kELMSetPatchLandunit, &
                                   kELMSetIsOnSoilCol, kELMSetIsOnCropCol, &
                                   kELMSetWa, kELMSetBegwb, &
                                   kELMSetTotalPlantStoredH2o, &
                                   kELMSetQflxIrrig, kELMSetQflxGlciceFrz, &
                                   kELMSetQflxTopSoil, kELMSetQflxFloodc, &
                                   kELMSetQflxSnowH2osfc, &
                                   kELMSetH2ocanCol, kELMSetFSurfCol, &
                                   kELMGetSabg, kELMGetSabgSoil, kELMGetSabgSnow, &
                                   kELMGetSabgLyr, kELMGetDlrad, kELMGetCgrnd, &
                                   kELMGetEflxShGrnd, kELMGetEflxShSoil, &
                                   kELMGetEflxShSnow, kELMGetEflxShH2osfc, &
                                   kELMGetQflxEvapSoi, kELMGetQflxEvSoil, &
                                   kELMGetQflxEvSnow, kELMGetQflxEvH2osfc, &
                                   kELMGetQflxRainGrnd, &
                                   kELMGetH2osoiLiqSoi, kELMGetH2osoiIceSoi, &
                                   kELMGetEmg, kELMGetHtvp, kELMGetTGrnd, &
                                   kELMGetTH2osfc, kELMGetTSoisno, kELMGetSnl

  implicit none
  save
  private

  ! nSnowLyr: patch-level sabg_lyr is (P, NLEVSNO+1) -- ELM's -nlevsno+1..1.
  integer, parameter :: nsnowlyr   = nlevsno + 1        ! 6
  integer, parameter :: nlevtot_p1 = nlevsno + 1 + nlevgrnd  ! 21

  ! Packed column -> first packed patch (0-based) and patch count. Built once
  ! and checked for contiguity, which the kernels' pfti/npfts idiom requires.
  integer, allocatable :: kcol_pfti(:)
  integer, allocatable :: kcol_npfts(:)

  logical, public :: soil_kernel_built = .false.

  public :: kelm_soil_kernel_init
  public :: kelm_soil_kernel_clean

contains

  !-----------------------------------------------------------------------
  subroutine kelm_soil_kernel_init(elm, dtime, logunit)
    !
    ! Everything the five kernels read that does not change with time.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    real(r8), intent(in) :: dtime
    integer , intent(in) :: logunit
    integer :: kc, kp, c, p, l, j, ierr, sz(2)
    integer , allocatable :: icol(:), ipatch(:), filt(:)
    real(r8), allocatable :: rcol(:), rpatch(:), buf(:,:)
    character(len=*), parameter :: subname = '(kelm_soil_kernel_init) '
    ! h2osfc_thresh (ELM SoilHydrologyType InitCold)
    real(r8) :: msig, dthr, fd, dfdd
    real(r8), parameter :: slopebeta = 3.0_r8, slopemax = 0.4_r8   ! initVerticalMod
    real(r8) :: pc_thresh                                           ! the cell's pc
    real(r8) :: slope0

    if (.not. kokkos_state_built) call shr_sys_abort(subname//'ERROR: maps not built')
    if (.not. soil_prop_built)    call shr_sys_abort(subname//'ERROR: soil properties not built')

    call build_column_patch_index(logunit)

    allocate(icol(n_kokkos_col), rcol(n_kokkos_col), filt(n_kokkos_col))
    allocate(ipatch(n_kokkos_patch), rpatch(n_kokkos_patch))

    !-----------------------------------------------------------------
    ! Shared metadata and the filters.
    !
    ! NATURAL-ONLY (decision #8), so the declaration is deliberately narrow:
    ! nolakec and hydrologyc are every packed column, nolakep is every packed
    ! patch, and urbanc is EMPTY. That is not a stub -- the packed views carry
    ! no urban column at all, so an urban filter entry would index nothing.
    ! Urban arrives as its own increment with its own kernel variants
    ! (kELMComputeSoilFluxesUrban and friends), not by widening these.
    !-----------------------------------------------------------------
    ! One topounit per gridcell, ELM's default: forc_rain/forc_snow are
    ! per topounit, and a single topounit per RANK gave every cell on the
    ! rank the first cell's precipitation (BalanceCheck's errh2o read it).
    call kELMInitSharedMetadata(elm, num_gridcells_local(), num_gridcells_local(), &
         n_kokkos_col, n_kokkos_patch, n_kokkos_col, dtime, ierr)
    call check(ierr, subname, 'InitSharedMetadata')

    ! Filters are 0-based indices into the packed spaces.
    do kc = 1, n_kokkos_col
       filt(kc) = kc - 1
    end do
    call kELMSetSharedFilterNolakec(elm, filt, n_kokkos_col, ierr)
    call check(ierr, subname, 'FilterNolakec')
    call kELMSetSharedFilterHydrologyc(elm, filt, n_kokkos_col, ierr)
    call check(ierr, subname, 'FilterHydrologyc')

    do kp = 1, n_kokkos_patch
       ipatch(kp) = kp - 1
    end do
    call kELMSetSharedFilterNolakep(elm, ipatch, n_kokkos_patch, ierr)
    call check(ierr, subname, 'FilterNolakep')

    ! The natural surface holds no urban columns, so it has no urban filter
    ! or urban flags; the urban surface has its own (kelmUrbanMod).

    ! fover: ELM's runoff decay factor, 0.5 m-1 (SurfaceRunoffMod / hydrology
    ! namelist default). One value per gridcell.
    deallocate(rcol); allocate(rcol(max(1, num_gridcells_local())))
    rcol = 0.5_r8
    call kELMSetSharedFover(elm, rcol, num_gridcells_local(), ierr)
    call check(ierr, subname, 'Fover')
    deallocate(rcol); allocate(rcol(n_kokkos_col))

    !-----------------------------------------------------------------
    ! Column metadata.
    !-----------------------------------------------------------------
    do kc = 1, n_kokkos_col
       c = col_of_kcol(kc)
       icol(kc) = col_itype(c)
    end do
    call kELMSetColItype(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'ColItype')

    ! is_soil / is_crop follow ELM's lun_itype test, not the column type.
    do kc = 1, n_kokkos_col
       l = col_landunit(col_of_kcol(kc))
       if (lun_itype(l) == istsoil) then; icol(kc) = 1; else; icol(kc) = 0; end if
    end do
    call kELMSetColIsSoil(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'ColIsSoil')

    do kc = 1, n_kokkos_col
       l = col_landunit(col_of_kcol(kc))
       if (lun_itype(l) == istcrop) then; icol(kc) = 1; else; icol(kc) = 0; end if
    end do
    call kELMSetColIsCrop(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'ColIsCrop')

    icol = 1
    call kELMSetColActive(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'ColActive')

    do kc = 1, n_kokkos_col
       icol(kc) = lun_itype(col_landunit(col_of_kcol(kc)))
    end do
    call kELMSetLunItype(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'LunItype')

    ! Gridcell index, 0-based, for the per-gridcell shared forcing; the
    ! topounit is the same index (one topounit per gridcell).
    do kc = 1, n_kokkos_col
       icol(kc) = lun_gridcell(col_landunit(col_of_kcol(kc))) - 1
    end do
    call kELMSetColGridcell(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'ColGridcell')
    call kELMSetColTopounit(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'ColTopounit')

    call kELMSetColNpfts(elm, kcol_npfts, n_kokkos_col, ierr); call check(ierr, subname, 'ColNpfts')
    call kELMSetColPfti (elm, kcol_pfti , n_kokkos_col, ierr); call check(ierr, subname, 'ColPfti')

    icol = nlevbed
    call kELMSetNlevbed(elm, icol, n_kokkos_col, ierr); call check(ierr, subname, 'Nlevbed')

    !-----------------------------------------------------------------
    ! Patch metadata.
    !-----------------------------------------------------------------
    do kp = 1, n_kokkos_patch
       rpatch(kp) = patch_wtcol(patch_of_kpatch(kp))
    end do
    call kELMSetWtcol(elm, rpatch, n_kokkos_patch, ierr); call check(ierr, subname, 'Wtcol')

    ipatch = 1
    call kELMSetPatchActive(elm, ipatch, n_kokkos_patch, ierr); call check(ierr, subname, 'PatchActive')

    do kp = 1, n_kokkos_patch
       l = col_landunit(patch_column(patch_of_kpatch(kp)))
       if (lun_itype(l) == istsoil) then; ipatch(kp) = 1; else; ipatch(kp) = 0; end if
    end do
    call kELMSetIsOnSoilCol(elm, ipatch, n_kokkos_patch, ierr); call check(ierr, subname, 'IsOnSoilCol')

    do kp = 1, n_kokkos_patch
       l = col_landunit(patch_column(patch_of_kpatch(kp)))
       if (lun_itype(l) == istcrop) then; ipatch(kp) = 1; else; ipatch(kp) = 0; end if
    end do
    call kELMSetIsOnCropCol(elm, ipatch, n_kokkos_patch, ierr); call check(ierr, subname, 'IsOnCropCol')

    ! Landunit index is used only to look up urbpoi, which is uniformly zero
    ! here; 0 keeps every patch pointing at the same non-urban entry.
    ipatch = 0
    call kELMSetPatchLandunit(elm, ipatch, n_kokkos_patch, ierr); call check(ierr, subname, 'PatchLandunit')

    !-----------------------------------------------------------------
    ! The _p1 grid: 21 slots, snow[1..5] SSW[6] soil[7..21].
    !-----------------------------------------------------------------
    sz(1) = n_kokkos_col
    sz(2) = nlevtot_p1
    allocate(buf(n_kokkos_col, nlevtot_p1))

    buf = 0.0_r8
    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc, nlevsno + 1 + j) = dzsoi(j)
       end do
    end do
    call kELMSetDzP1(elm, buf, sz, ierr); call check(ierr, subname, 'DzP1')

    buf = 0.0_r8
    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc, nlevsno + 1 + j) = zsoi(j)
       end do
    end do
    call kELMSetZP1(elm, buf, sz, ierr); call check(ierr, subname, 'ZP1')

    buf = 0.0_r8
    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc, nlevsno + 1 + j) = sp_tsoisno(col_of_kcol(kc), nlevsno + j)
       end do
    end do
    call kELMSetTSoisnoP1(elm, buf, sz, ierr); call check(ierr, subname, 'TSoisnoP1')

    buf = 0.0_r8
    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc, nlevsno + 1 + j) = sp_liq(col_of_kcol(kc), nlevsno + j)
       end do
    end do
    call kELMSetH2osoiLiqP1(elm, buf, sz, ierr); call check(ierr, subname, 'H2osoiLiqP1')

    buf = 0.0_r8
    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc, nlevsno + 1 + j) = sp_ice(col_of_kcol(kc), nlevsno + j)
       end do
    end do
    call kELMSetH2osoiIceP1(elm, buf, sz, ierr); call check(ierr, subname, 'H2osoiIceP1')
    deallocate(buf)

    ! zi_p1 has one more slot than z_p1: interfaces, not nodes.
    sz(2) = nlevtot_p1 + 1
    allocate(buf(n_kokkos_col, nlevtot_p1 + 1))
    buf = 0.0_r8
    do j = 0, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc, nlevsno + 1 + j + 1) = zisoi(j)
       end do
    end do
    call kELMSetZiP1(elm, buf, sz, ierr); call check(ierr, subname, 'ZiP1')
    deallocate(buf)

    !-----------------------------------------------------------------
    ! The _soi arrays: soil layers only, 15 wide.
    !-----------------------------------------------------------------
    sz(2) = nlevgrnd
    allocate(buf(n_kokkos_col, nlevgrnd))

    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = dzsoi(j)
       end do
    end do
    call kELMSetDzSoi(elm, buf, sz, ierr); call check(ierr, subname, 'DzSoi')

    ! Node depths on the SAME soil-only indexing. The Richards solve needs
    ! these separately from z_p1, which carries a standing-water slot between
    ! the snow and the soil and so puts layer j one slot further down.
    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = zsoi(j)
       end do
    end do
    call kELMSetZcSoi(elm, buf, sz, ierr); call check(ierr, subname, 'ZcSoi')

    call fill_soi(buf, sp_watsat); call kELMSetWatsatSoi(elm, buf, sz, ierr)
    call check(ierr, subname, 'WatsatSoi')
    call fill_soi(buf, sp_hksat);  call kELMSetHksat(elm, buf, sz, ierr)
    call check(ierr, subname, 'Hksat')
    call fill_soi(buf, sp_tkmg);   call kELMSetTkmg(elm, buf, sz, ierr)
    call check(ierr, subname, 'Tkmg')
    call fill_soi(buf, sp_tkdry);  call kELMSetTkdry(elm, buf, sz, ierr)
    call check(ierr, subname, 'Tkdry')
    call fill_soi(buf, sp_tksatu); call kELMSetTksatu(elm, buf, sz, ierr)
    call check(ierr, subname, 'Tksatu')
    call fill_soi(buf, sp_csol);   call kELMSetCsol(elm, buf, sz, ierr)
    call check(ierr, subname, 'Csol')
    call fill_soi(buf, sp_vol);    call kELMSetH2osoiVol(elm, buf, sz, ierr)
    call check(ierr, subname, 'H2osoiVol')

    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_liq(col_of_kcol(kc), nlevsno + j)
       end do
    end do
    call kELMSetH2osoiLiqSoi(elm, buf, sz, ierr); call check(ierr, subname, 'H2osoiLiqSoi')

    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = sp_ice(col_of_kcol(kc), nlevsno + j)
       end do
    end do
    call kELMSetH2osoiIceSoi(elm, buf, sz, ierr); call check(ierr, subname, 'H2osoiIceSoi')
    deallocate(buf)

    ! Soil interfaces: one more than the node count. zisoi is 0-based in
    ! kelmSoilPropMod (0 = the surface), so slot k holds zisoi(k-1).
    sz(2) = nlevgrnd + 1
    allocate(buf(n_kokkos_col, nlevgrnd + 1))
    do j = 0, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc, j+1) = zisoi(j)
       end do
    end do
    call kELMSetZiSoi(elm, buf, sz, ierr); call check(ierr, subname, 'ZiSoi')
    deallocate(buf)

    !-----------------------------------------------------------------
    ! Hydrology statics and cold-start water table.
    !
    ! ELM's cold start (SoilHydrologyType InitCold): see the block below for
    ! the water table. fmax comes from surfdata (FMAX), defaulting to 0.38
    ! where the field is absent.
    !-----------------------------------------------------------------
    ! Per cell (`cell`), then the natural columns' copies.
    call cell_statics_push(elm, 'cell:wtfact', fmax(1:num_gridcells_local()))
    call cell_statics_push(elm, 'cell:topo_slope', topo_slope(1:num_gridcells_local()))
    call cell_statics_push(elm, 'cell:fdrain', fdrain(1:num_gridcells_local()))
    call cell_statics_push(elm, 'cell:pc', pc_h2osfc(1:num_gridcells_local()))
    call kELMGatherNaturalStatics(elm, ierr); call check(ierr, subname, 'GatherNaturalStatics')
    if (masterproc .and. num_gridcells_local() > 0) write(logunit,'(a,4es12.4)') subname// &
         'fdrain min/max, pc min/max (master rank) ', minval(fdrain), maxval(fdrain), &
         minval(pc_h2osfc), maxval(pc_h2osfc)

    ! ELM, SoilHydrologyType InitCold, non-urban branch with
    ! use_var_soil_thick = .false. (the default):
    !     wa   = 4000
    !     zwt  = (25 + zi(nlevsoi)) - wa/0.2/1000  =  5 + zi(nlevsoi)
    !     zwt_perched = frost_table = zi(nlevsoi)
    !
    ! These were previously 4.8 / 4800 / zi(nlevbed), which mixes two branches
    ! ELM does not take here: wa = 4800 is the urban icol_road_perv value, and
    ! nlevbed belongs to the use_var_soil_thick branch. The zwt error is not
    ! cosmetic -- fsat = wtfact*exp(-0.5*fover*zwt), so a water table 4 m too
    ! shallow inflates the saturated fraction by e^(0.5*0.5*4) ~ 2.7 and sends
    ! that much extra water to surface runoff instead of into the soil.
    rcol = 4000.0_r8
    call kELMSetWa(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'Wa')
    rcol = (25.0_r8 + zisoi(nlevsoi)) - 4000.0_r8 / 0.2_r8 / 1000.0_r8
    call kELMSetZwt(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'Zwt')
    rcol = zisoi(nlevsoi)
    call kELMSetZwtPerched(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'ZwtPerched')
    call kELMSetFrostTable(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'FrostTable')

    ! Surface-water depth threshold ("fill & spill"): ELM SoilHydrologyType
    ! InitCold (SoilHydrologyType.F90:581-594), whose constants carry _r8.
    ! pc is ELM's gridcell pc, read from surfdata 'pc' or defaulted to 0.4
    ! (:567-569). Infiltration's frac_infclust uses the same pc, pushed
    ! above as cell:pc (SoilHydrologyMod.F90:451). This was hardcoded 0 while its
    ! comment described the relation, which made h2osfc runoff
    ! (proportional to h2osfc - h2osfc_thresh) 4% high on 1x1_glc's April
    ! ponds, where ELM's threshold is 0.1156 mm.
    slope0 = slopemax**(-1._r8/slopebeta)
    do kc = 1, n_kokkos_col
       msig = (topo_slope(lun_gridcell(col_landunit(col_of_kcol(kc)))) + slope0)**(-slopebeta)
       pc_thresh = pc_h2osfc(lun_gridcell(col_landunit(col_of_kcol(kc))))
       rcol(kc) = 0._r8
       if (msig > 1.e-6_r8) then
          dthr = 0.0
          do p = 1, 4
             fd   = 0.5_r8*(1.0_r8+shr_spfn_erf(dthr/(msig*sqrt(2.0_r8)))) - pc_thresh
             dfdd = exp(-dthr**2/(2.0*msig**2))/(msig*sqrt(2.0*shr_const_pi))
             dthr = dthr - fd/dfdd
          end do
          rcol(kc) = 0.5_r8*dthr*(1.0_r8+shr_spfn_erf(dthr/(msig*sqrt(2.0_r8)))) + &
               msig/sqrt(2.0*shr_const_pi)*exp(-dthr**2/(2.0*msig**2))
          rcol(kc) = 1.e3_r8 * rcol(kc)   ! m -> mm
       end if
    end do
    if (masterproc .and. n_kokkos_col > 0) write(logunit,'(a,2es24.16)') subname//'h2osfc_thresh [mm] min/max ', &
         minval(rcol), maxval(rcol)
    call kELMSetH2osfcThresh(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'H2osfcThresh')
    rcol = 0.0_r8
    call kELMSetFracH2osfcAct(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'FracH2osfcAct')
    call kELMSetDzH2osfc(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'DzH2osfc')

    ! Zero at a cold start, and each has a real source later: eflx_bot is the
    ! geothermal flux (zero in this configuration), the irrigation and glacier
    ! terms belong to components that are out of scope, and total_plant_stored
    ! is a hydraulic-stress term that use_hydrstress = .false. turns off.
    rcol = 0.0_r8
    call kELMSetEflxBot(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'EflxBot')
    call kELMSetQflxIrrig(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'QflxIrrig')
    call kELMSetQflxGlciceFrz(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'QflxGlciceFrz')
    call kELMSetTotalPlantStoredH2o(elm, rcol, n_kokkos_col, ierr)
    call check(ierr, subname, 'TotalPlantStoredH2o')
    call kELMSetQflxFloodc(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'QflxFloodc')
    call kELMSetFSurfCol(elm, rcol, n_kokkos_col, ierr); call check(ierr, subname, 'FSurfCol')

    deallocate(icol, rcol, ipatch, rpatch, filt)
    soil_kernel_built = .true.

    if (masterproc) then
       write(logunit,*) subname,'rank ',iam,' shared-kernel surface ready: ', &
            n_kokkos_col,' columns ',n_kokkos_patch,' patches, urbanc empty'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_soil_kernel_init




  !-----------------------------------------------------------------------
  subroutine build_column_patch_index(logunit)
    !
    ! Packed column -> (first packed patch, count), 0-based first index.
    !
    ! CONTIGUITY IS CHECKED, NOT ASSUMED. The kernels walk a column's patches
    ! as pfti .. pfti+npfts-1, which is only meaningful if the packed patches
    ! of a column are consecutive. They are, because the subgrid fills patches
    ! per column and the packing preserves order -- but that is a property of
    ! two modules agreeing, and it would break silently if either changed.
    !
    implicit none
    integer, intent(in) :: logunit
    integer :: kc, kp, c, cprev, n
    character(len=*), parameter :: subname = '(build_column_patch_index) '

    allocate(kcol_pfti(n_kokkos_col), kcol_npfts(n_kokkos_col))
    kcol_pfti  = 0
    kcol_npfts = 0

    cprev = -1
    do kp = 1, n_kokkos_patch
       c  = patch_column(patch_of_kpatch(kp))
       kc = kcol_of_col(c) + 1
       if (kc <= 0) then
          call shr_sys_abort(subname//'ERROR: packed patch on an unpacked column')
       end if
       if (kc /= cprev) then
          if (kcol_npfts(kc) /= 0) then
             call shr_sys_abort(subname//'ERROR: packed patches of a column are '// &
                  'not contiguous; pfti/npfts cannot address them')
          end if
          kcol_pfti(kc) = kp - 1
          cprev = kc
       end if
       kcol_npfts(kc) = kcol_npfts(kc) + 1
    end do

    n = sum(kcol_npfts)
    if (n /= n_kokkos_patch) then
       call shr_sys_abort(subname//'ERROR: patch counts do not sum to the packed total')
    end if
    do kc = 1, n_kokkos_col
       if (kcol_npfts(kc) == 0) then
          call shr_sys_abort(subname//'ERROR: a packed column carries no patch')
       end if
    end do

    write(logunit,*) subname,'rank ',iam,' column->patch index built and checked; ', &
         'patches per column ',minval(kcol_npfts),' .. ',maxval(kcol_npfts)
    call shr_sys_flush(logunit)

  end subroutine build_column_patch_index

  !-----------------------------------------------------------------------
  subroutine fill_soi(buf, src)
    implicit none
    real(r8), intent(out) :: buf(:,:)
    real(r8), intent(in)  :: src(:,:)
    integer :: kc, j
    do j = 1, nlevgrnd
       do kc = 1, n_kokkos_col
          buf(kc,j) = src(col_of_kcol(kc), j)
       end do
    end do
  end subroutine fill_soi

  !-----------------------------------------------------------------------
  real(r8) function elai_of(p)
    implicit none
    integer, intent(in) :: p
    elai_of = patch_lai(p)
    if (elai_of < 0.05_r8) elai_of = 0.0_r8
  end function elai_of

  real(r8) function esai_of(p)
    implicit none
    integer, intent(in) :: p
    esai_of = patch_sai(p)
    if (esai_of < 0.05_r8) esai_of = 0.0_r8
  end function esai_of

  !-----------------------------------------------------------------------
  integer function num_gridcells_local()
    implicit none
    integer :: c, g
    num_gridcells_local = 0
    do c = 1, num_columns
       g = lun_gridcell(col_landunit(c))
       if (g > num_gridcells_local) num_gridcells_local = g
    end do
  end function num_gridcells_local

  !-----------------------------------------------------------------------
  subroutine check(ierr, subname, what)
    implicit none
    integer, intent(in) :: ierr
    character(len=*), intent(in) :: subname, what
    if (ierr /= KELM_SUCCESS) then
       call shr_sys_abort(subname//'ERROR: '//trim(what)//' returned a non-success status')
    end if
  end subroutine check

  !-----------------------------------------------------------------------
  subroutine kelm_soil_kernel_clean()
    implicit none
    if (allocated(kcol_pfti))  deallocate(kcol_pfti)
    if (allocated(kcol_npfts)) deallocate(kcol_npfts)
    soil_kernel_built = .false.
  end subroutine kelm_soil_kernel_clean

  !-----------------------------------------------------------------------
  subroutine cell_statics_push(elm, name, v)
    ! One cell-level static by registry name (row-major, 1-D).
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: v(:)
    integer :: i, m1, m2, kind, ierr
    character(len=128) :: got
    call kELMRestartFieldFind(elm, name, i, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_soil_kernel) ERROR: no registry field '//trim(name))
    call kELMRestartFieldInfo(elm, i, got, m1, m2, kind, ierr)
    if (m1 /= size(v)) call shr_sys_abort('(kelm_soil_kernel) ERROR: extent mismatch on '//trim(name))
    call kELMRestartFieldSet(elm, i, v, size(v), ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_soil_kernel) ERROR: set '//trim(name))
  end subroutine cell_statics_push


end module kelmSoilKernelMod

module kelmBgcParamsMod

  !-----------------------------------------------------------------------
  ! BGC mode (B7c): read the CN/P/CH4 parameters from the files ELM reads them
  ! from -- paramfile (clm_params) and fsoilordercon (CNP_parameters) -- derive
  ! what ELM derives, and hand each to the library by ELM's in-memory name
  ! (kELMSetBgcParam; the names are external_models/kelm/src/biogeochem/
  ! BgcParamsByName.cpp's). Only the configuration kELM supports: the CN
  ! (CTC) cascade, RD nutrient competition, the default PFT table.
  !
  ! Each value is ELM's, by the reader that sets it in ELM:
  !   SharedParamsMod, DecompCascadeCNMod (readDecompCNParams, init_decompcascade_cn),
  !   AllocationMod, NitrifDenitrifMod, PhenologyMod, SoilLittVertTranspMod,
  !   GapMortalityMod, NitrogenDynamicsMod, CH4Mod (readCH4Params),
  !   MaintenanceRespMod, pftvarcon (pftconrd), soilorder_varcon.
  ! ELM's hard-wired values (CH4's unit-converted constants, som_diffus,
  ! cryoturb_diffusion_k) are copied with ELM's literals, not re-derived.
  !
  ! kelm_bgc_params_dump writes every value sent, one name per line, for
  ! tools/check_bgc_params.py to compare with instrumented ELM's bgc_init.
  !-----------------------------------------------------------------------

  use shr_kind_mod   , only : r8 => shr_kind_r8
  use shr_sys_mod    , only : shr_sys_abort, shr_sys_flush
  use pio
  use kelmIO         , only : io_type, pio_subsystem
  use kelmSpmdMod    , only : masterproc
  use kelmSoilPropMod, only : nlevgrnd, zsoi, dzsoi, zisoi
  use kelmPftvarconMod, only : pftset, pftset_read, croppar
  use kelm_mod       , only : kELMType, kELMSetBgcParam, kELMFinishBgcParams, KELM_SUCCESS, kELMSetPhotoUseCN
  use iso_c_binding  , only : c_int, c_double

  implicit none
  private

  ! The namelist settings the parameters depend on (elm_varctl, ch4par_in,
  ! VerticalProfileMod), at ELM's defaults for the supported configuration.
  ! kelm_inparm overrides them (B7d).
  type, public :: kelm_bgc_settings_t
     integer  :: spinup_state = 0                     ! elm_varctl spinup_state
     real(r8) :: nfix_timeconst = 10._r8              ! elm_varctl nfix_timeconst [days]
     real(r8) :: spinup_mortality_factor = 1._r8      ! elm_varctl spinup_mortality_factor
     logical  :: anoxia = .true.                      ! elm_varctl anoxia
     logical  :: anoxia_wtsat = .false.               ! SharedParamsMod anoxia_wtsat
     logical  :: no_frozen_nitrif_denitrif = .false.  ! elm_varctl
     logical  :: use_nofire = .false.                 ! elm_varctl
     real(r8) :: surfprof_exp = 10._r8                ! VerticalProfileMod surfprof_exp [1/m]
     real(r8) :: rootprof_exp = 3._r8                 ! VerticalProfileMod rootprof_exp [1/m]
     logical  :: exponential_rooting_profile = .true. ! VerticalProfileMod
     logical  :: pftspecific_rootingprofile = .true.  ! VerticalProfileMod
     ! ch4par_in
     logical  :: fin_use_fsat = .true.
     logical  :: use_aereoxid_prog = .true.
     logical  :: transpirationloss = .true.
     logical  :: usefrootc = .false.
     logical  :: ch4rmcnlim = .false.
     logical  :: anoxicmicrosites = .false.
     logical  :: ch4frzout = .false.
  end type kelm_bgc_settings_t

  public :: kelm_bgc_params_push

  ! ELM: DecompCascadeCNMod readDecompCNParams -- the respired fractions of
  ! the six litter/SOM transitions (rf_l1s1 .. rf_s3s4) and the CWD
  ! cellulose/lignin split. They are not kernel parameters: ELM spreads them
  ! into cnstate rf_/pathfrac_decomp_cascade_col at init
  ! (init_decompcascade_cn), which kelmBgcInitMod does from these.
  real(r8), public :: dcn_rf(6) = 0._r8
  real(r8), public :: dcn_cwd_fcel = 0._r8, dcn_cwd_flig = 0._r8

  ! What the BGC cold start (kelmBgcInitMod) reads: decomp_cascade_con's
  ! initial_cn_ratio and initial_cp_ratio for the pools 1:8, and the
  ! pftvarcon members of veg_cs/ns/ps InitCold, by PFT from 0.
  real(r8), public :: dcc_initial_cn(8) = 0._r8, dcc_initial_cp(8) = 0._r8
  real(r8), public, allocatable :: vp_evergreen(:), vp_woody(:), vp_leafcn(:), vp_leafcp(:), &
                                   vp_deadwdcn(:), vp_deadwdcp(:), vp_nstor(:)

  ! ELM's per-PFT names read straight from paramfile (pftconrd), each
  ! named as veg_vp has it.
  integer, parameter :: n_pft_direct = 51
  character(len=16), parameter :: pft_direct(n_pft_direct) = [character(len=16) :: &
       'froot_leaf', 'croot_stem', 'stem_leaf', 'flivewd', 'grperc', 'leafcn', 'frootcn', &
       'livewdcn', 'deadwdcn', 'leafcp', 'frootcp', 'livewdcp', 'deadwdcp', 'grpnow', 'fcur', &
       'nstor', 'br_xr', 'evergreen', 'season_decid', 'stress_decid', 'leaf_long', 'froot_long', &
       'lflitcn', 'lflitcp', 'lf_flab', 'lf_fcel', 'lf_flig', 'fr_flab', 'fr_fcel', 'fr_flig', &
       'crop', 'fsr_pft', 'fd_pft', 'cc_leaf', 'cc_lstem', 'cc_dstem', 'cc_other', 'fm_leaf', &
       'fm_lstem', 'fm_lroot', 'fm_root', 'fm_droot', 'fm_other', 'slatop', 'dsladlai', 'z0mr', &
       'displar', 'pconv', 'pprod10', 'pprod100', 'pprodharv10']

  integer :: dump_unit = 0
  logical :: dumping = .false.   ! newunit= units are negative, so a flag, not a unit test

contains

  !-----------------------------------------------------------------------
  subroutine kelm_bgc_params_push(elm, logunit, fparamfile, fsoilordercon, s, dump_file)
    !
    ! Read, derive and send every BGC parameter. Every rank reads (the files
    ! are small and every rank needs all of them), as kelm_read_pftcon does.
    !
    type(kELMType)           , intent(in) :: elm
    integer                  , intent(in) :: logunit
    character(len=*)         , intent(in) :: fparamfile, fsoilordercon
    type(kelm_bgc_settings_t), intent(in) :: s
    character(len=*)         , intent(in), optional :: dump_file  ! masterproc writes every value sent
    !
    type(file_desc_t) :: ncid
    integer :: status, npft, nord, i, k
    real(r8) :: kl(8), sv(8), cn(4), np(4)
    real(r8), allocatable :: v(:), woody(:), needle(:), gram(:), cz(:), taper(:)
    integer :: ndllf_evr_tmp_tree, ndllf_evr_brl_tree, ndllf_dcd_brl_tree, nbrdlf_evr_trp_tree, &
               nbrdlf_evr_tmp_tree, nbrdlf_dcd_trp_tree, nbrdlf_dcd_tmp_tree, nbrdlf_dcd_brl_tree, &
               nbrdlf_evr_shrub, nbrdlf_dcd_tmp_shrub, nbrdlf_dcd_brl_shrub, nc3_arctic_grass, nc4_grass
    real(r8), parameter :: secspday = 86400._r8   ! ELM: elm_varcon secspday
    character(len=*), parameter :: subname = '(kelm_bgc_params_push) '

    dumping = .false.
    if (present(dump_file)) then
       if (masterproc .and. len_trim(dump_file) > 0) then
          open(newunit=dump_unit, file=trim(dump_file), status='replace', action='write')
          dumping = .true.
       end if
    end if

    ! ---------------- paramfile: scalars ----------------
    ncid = open_file(fparamfile, subname)
    ! ELM: MaintenanceRespMod readMaintenanceRespParams, SharedParamsMod
    call put1(elm, 'br_mr_Inst', getr(ncid, fparamfile, 'br_mr'))
    call put1(elm, 'share%Q10_mr', getr(ncid, fparamfile, 'q10_mr'))
    ! ELM: PhotosynthesisMod :: Photosynthesis under use_cn -- no fnitr on
    ! vcmax25top, lmr25top from leaf N with Q10_mr.
    call kELMSetPhotoUseCN(elm, 1, getr(ncid, fparamfile, 'q10_mr'), status)
    if (status /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMSetPhotoUseCN')
    call put1(elm, 'share%Q10_hr', getr(ncid, fparamfile, 'q10_hr'))
    call put1(elm, 'share%froz_q10', getr(ncid, fparamfile, 'froz_q10'))
    call put1(elm, 'share%decomp_depth_efolding', getr(ncid, fparamfile, 'decomp_depth_efolding'))
    call put1(elm, 'share%mino2lim', getr(ncid, fparamfile, 'mino2lim'))
    call put1(elm, 'share%organic_max', getr(ncid, fparamfile, 'organic_max'))
    ! ELM: DecompCascadeCNMod readDecompCNParams
    kl(1) = getr(ncid, fparamfile, 'k_l1')
    kl(2) = getr(ncid, fparamfile, 'k_l2')
    kl(3) = getr(ncid, fparamfile, 'k_l3')
    kl(4) = getr(ncid, fparamfile, 'k_s1')
    kl(5) = getr(ncid, fparamfile, 'k_s2')
    kl(6) = getr(ncid, fparamfile, 'k_s3')
    kl(7) = getr(ncid, fparamfile, 'k_s4')
    kl(8) = getr(ncid, fparamfile, 'k_frag')
    dcn_rf(1) = getr(ncid, fparamfile, 'rf_l1s1')
    dcn_rf(2) = getr(ncid, fparamfile, 'rf_l2s2')
    dcn_rf(3) = getr(ncid, fparamfile, 'rf_l3s3')
    dcn_rf(4) = getr(ncid, fparamfile, 'rf_s1s2')
    dcn_rf(5) = getr(ncid, fparamfile, 'rf_s2s3')
    dcn_rf(6) = getr(ncid, fparamfile, 'rf_s3s4')
    dcn_cwd_fcel = getr(ncid, fparamfile, 'cwd_fcel')
    dcn_cwd_flig = getr(ncid, fparamfile, 'cwd_flig')
    call put1(elm, 'dcn%k_l1_cn', kl(1))
    call put1(elm, 'dcn%k_l2_cn', kl(2))
    call put1(elm, 'dcn%k_l3_cn', kl(3))
    call put1(elm, 'dcn%k_s1_cn', kl(4))
    call put1(elm, 'dcn%k_s2_cn', kl(5))
    call put1(elm, 'dcn%k_s3_cn', kl(6))
    call put1(elm, 'dcn%k_s4_cn', kl(7))
    call put1(elm, 'dcn%k_frag_cn', kl(8))
    call put1(elm, 'dcn%minpsi_cn', getr(ncid, fparamfile, 'minpsi_hr'))
    ! spinup_vector: l1 l2 l3 s1 s2 s3 s4, then cwd at half its turnover
    do k = 1, 7
       sv(k) = max(1.0_r8, 1.0_r8 / (kl(k) * 365.0_r8))
    end do
    sv(8) = max(1.0_r8, 0.5_r8 * 1.0_r8 / (kl(8) * 365.0_r8))
    call putn(elm, 'dcn%spinup_vector', sv)
    ! ELM: init_decompcascade_cn. Pools 0:8 = atm, litr1..3, cwd, soil1..4;
    ! spinup_factor(i_atm) is never set (index 0 is skipped).
    call putn(elm, 'dcc%spinup_factor', [0._r8, sv(1), sv(2), sv(3), sv(8), sv(4), sv(5), sv(6), sv(7)])
    do k = 1, 4
       cn(k) = getr(ncid, fparamfile, 'cn_s'//char(48+k))
       np(k) = getr(ncid, fparamfile, 'np_s'//char(48+k)//'_new')
    end do
    dcc_initial_cn = [90._r8, 90._r8, 90._r8, 500._r8, cn(1), cn(2), cn(3), cn(4)]
    dcc_initial_cp = [900._r8, 900._r8, 900._r8, 5000._r8, cn(1)*np(1), cn(2)*np(2), cn(3)*np(3), cn(4)*np(4)]
    call putn(elm, 'dcc%initial_cn_ratio', [0._r8, dcc_initial_cn])
    call putn(elm, 'dcc%initial_cp_ratio', [0._r8, dcc_initial_cp])
    ! transitions L1S1 L2S2 L3S3 S1S2 S2S3 S3S4 S4(atm) CWDL2 CWDL3
    call putn(elm, 'dcc%cascade_donor_pool', [1._r8, 2._r8, 3._r8, 5._r8, 6._r8, 7._r8, 8._r8, 4._r8, 4._r8])
    call putn(elm, 'dcc%cascade_receiver_pool', [5._r8, 6._r8, 7._r8, 6._r8, 7._r8, 8._r8, 0._r8, 2._r8, 3._r8])
    ! ELM: AllocationMod readCNAllocParams
    call put1(elm, 'alloc%dayscrecover', getr(ncid, fparamfile, 'dayscrecover'))
    call put1(elm, 'alloc%compet_plant_nh4', getr(ncid, fparamfile, 'compet_plant_nh4'))
    call put1(elm, 'alloc%compet_decomp_nh4', getr(ncid, fparamfile, 'compet_decomp_nh4'))
    call put1(elm, 'alloc%compet_plant_no3', getr(ncid, fparamfile, 'compet_plant_no3'))
    call put1(elm, 'alloc%compet_decomp_no3', getr(ncid, fparamfile, 'compet_decomp_no3'))
    call put1(elm, 'alloc%compet_nit', getr(ncid, fparamfile, 'compet_nit'))
    call put1(elm, 'alloc%compet_denit', getr(ncid, fparamfile, 'compet_denit'))
    ! ELM: NitrifDenitrifMod readNitrifDenitrifParams
    call put1(elm, 'nitr%surface_tension_water', getr(ncid, fparamfile, 'surface_tension_water'))
    call put1(elm, 'nitr%rij_kro_a', getr(ncid, fparamfile, 'rij_kro_a'))
    call put1(elm, 'nitr%rij_kro_alpha', getr(ncid, fparamfile, 'rij_kro_alpha'))
    call put1(elm, 'nitr%rij_kro_beta', getr(ncid, fparamfile, 'rij_kro_beta'))
    call put1(elm, 'nitr%rij_kro_gamma', getr(ncid, fparamfile, 'rij_kro_gamma'))
    call put1(elm, 'nitr%rij_kro_delta', getr(ncid, fparamfile, 'rij_kro_delta'))
    ! ELM: PhenologyMod readPhenolParams
    call put1(elm, 'phen%crit_dayl', getr(ncid, fparamfile, 'crit_dayl'))
    call put1(elm, 'phen%crit_dayl_stress', getr(ncid, fparamfile, 'crit_dayl_stress'))
    call put1(elm, 'phen%cumprec_onset', getr(ncid, fparamfile, 'cumprec_onset'))
    call put1(elm, 'phen%ndays_on', getr(ncid, fparamfile, 'ndays_on'))
    call put1(elm, 'phen%ndays_off', getr(ncid, fparamfile, 'ndays_off'))
    call put1(elm, 'phen%fstor2tran', getr(ncid, fparamfile, 'fstor2tran'))
    call put1(elm, 'phen%crit_onset_fdd', getr(ncid, fparamfile, 'crit_onset_fdd'))
    call put1(elm, 'phen%crit_onset_swi', getr(ncid, fparamfile, 'crit_onset_swi'))
    call put1(elm, 'phen%soilpsi_on', getr(ncid, fparamfile, 'soilpsi_on'))
    call put1(elm, 'phen%crit_offset_fdd', getr(ncid, fparamfile, 'crit_offset_fdd'))
    call put1(elm, 'phen%crit_offset_swi', getr(ncid, fparamfile, 'crit_offset_swi'))
    call put1(elm, 'phen%soilpsi_off', getr(ncid, fparamfile, 'soilpsi_off'))
    call put1(elm, 'phen%lwtop', getr(ncid, fparamfile, 'lwtop_ann'))
    ! ELM: SoilLittVertTranspMod readSoilLittVertTranspParams (two hard-wired)
    call put1(elm, 'svt%som_diffus', 1e-4_r8 / (secspday * 365._r8))
    call put1(elm, 'svt%cryoturb_diffusion_k', 5e-4_r8 / (secspday * 365._r8))
    call put1(elm, 'svt%max_altdepth_cryoturbation', getr(ncid, fparamfile, 'max_altdepth_cryoturbation'))
    ! ELM: GapMortalityMod readCNGapMortParams, NitrogenDynamicsMod
    call put1(elm, 'gapm%am', getr(ncid, fparamfile, 'r_mort'))
    call put1(elm, 'ndyn%sf_no3', getr(ncid, fparamfile, 'sf_no3'))
    ! ELM: CH4Mod readCH4Params (six hard-wired, with ELM's literals)
    call put1(elm, 'ch4p%q10ch4', getr(ncid, fparamfile, 'q10ch4'))
    call put1(elm, 'ch4p%q10ch4base', getr(ncid, fparamfile, 'q10ch4base'))
    call put1(elm, 'ch4p%f_ch4', getr(ncid, fparamfile, 'f_ch4'))
    call put1(elm, 'ch4p%rootlitfrac', getr(ncid, fparamfile, 'rootlitfrac'))
    call put1(elm, 'ch4p%cnscalefactor', getr(ncid, fparamfile, 'cnscalefactor'))
    call put1(elm, 'ch4p%redoxlag', getr(ncid, fparamfile, 'redoxlag'))
    call put1(elm, 'ch4p%redoxlag_vertical', getr(ncid, fparamfile, 'redoxlag_vertical'))
    call put1(elm, 'ch4p%oxinhib', getr(ncid, fparamfile, 'oxinhib'))
    call put1(elm, 'ch4p%vmax_ch4_oxid', 45.e-6_r8 * 1000._r8 / 3600._r8)
    call put1(elm, 'ch4p%k_m', 5.e-6_r8 * 1000._r8)
    call put1(elm, 'ch4p%q10_ch4oxid', getr(ncid, fparamfile, 'q10_ch4oxid'))
    call put1(elm, 'ch4p%smp_crit', getr(ncid, fparamfile, 'smp_crit'))
    call put1(elm, 'ch4p%k_m_o2', 20.e-6_r8 * 1000._r8)
    call put1(elm, 'ch4p%k_m_unsat', 5.e-6_r8 * 1000._r8 / 10._r8)
    call put1(elm, 'ch4p%vmax_oxid_unsat', 45.e-6_r8 * 1000._r8 / 3600._r8 / 10._r8)
    ! aereoxid: ELM reads it only without the prognostic aerenchyma oxidation
    if (.not. s%use_aereoxid_prog) call put1(elm, 'ch4p%aereoxid', getr(ncid, fparamfile, 'aereoxid'))
    call put1(elm, 'ch4p%scale_factor_aere', getr(ncid, fparamfile, 'scale_factor_aere'))
    call put1(elm, 'ch4p%nongrassporosratio', getr(ncid, fparamfile, 'nongrassporosratio'))
    call put1(elm, 'ch4p%unsat_aere_ratio', 0.05_r8 / 0.3_r8)
    call put1(elm, 'ch4p%porosmin', getr(ncid, fparamfile, 'porosmin'))
    call put1(elm, 'ch4p%rob', getr(ncid, fparamfile, 'rob'))
    call put1(elm, 'ch4p%vgc_max', getr(ncid, fparamfile, 'vgc_max'))
    call put1(elm, 'ch4p%satpow', getr(ncid, fparamfile, 'satpow'))
    call put1(elm, 'ch4p%scale_factor_gasdiff', getr(ncid, fparamfile, 'scale_factor_gasdiff'))
    call put1(elm, 'ch4p%scale_factor_liqdiff', getr(ncid, fparamfile, 'scale_factor_liqdiff'))
    call put1(elm, 'ch4p%capthick', getr(ncid, fparamfile, 'capthick'))
    call put1(elm, 'ch4p%f_sat', getr(ncid, fparamfile, 'f_sat'))
    call put1(elm, 'ch4p%qflxlagd', getr(ncid, fparamfile, 'qflxlagd'))
    call put1(elm, 'ch4p%highlatfact', getr(ncid, fparamfile, 'highlatfact'))
    call put1(elm, 'ch4p%atmch4', getr(ncid, fparamfile, 'atmch4'))

    ! ---------------- paramfile: the PFT table (pftconrd) ----------------
    npft = dimlen(ncid, fparamfile, 'pft')
    allocate(v(0:npft-1), woody(0:npft-1), needle(0:npft-1), gram(0:npft-1), cz(0:npft-1), &
             taper(0:npft-1))
    ! The PFT set (kelmPftvarconMod) names the PFTs. kELM BGC runs ELM's
    ! default table only: its woody, needleleaf, graminoid and climatezone
    ! come from ELM's named indices below.
    if (.not. pftset_read) call shr_sys_abort(subname//'ERROR: the PFT set is not read')
    if (npft /= pftset%npft) call shr_sys_abort(subname//'ERROR: '//trim(fparamfile)// &
         ' is not the file the PFT set was read from')
    if (.not. pftset%pft_default) then
       call shr_sys_abort(subname//'ERROR: '//trim(fparamfile)//' is not the default PFT table; '// &
            'kELM BGC supports only ELM''s PFT_DEFAULT branch')
    end if
    ndllf_evr_tmp_tree = pftset%ndllf_evr_tmp_tree;   ndllf_evr_brl_tree = pftset%ndllf_evr_brl_tree
    ndllf_dcd_brl_tree = pftset%ndllf_dcd_brl_tree;   nbrdlf_evr_trp_tree = pftset%nbrdlf_evr_trp_tree
    nbrdlf_evr_tmp_tree = pftset%nbrdlf_evr_tmp_tree; nbrdlf_dcd_trp_tree = pftset%nbrdlf_dcd_trp_tree
    nbrdlf_dcd_tmp_tree = pftset%nbrdlf_dcd_tmp_tree; nbrdlf_dcd_brl_tree = pftset%nbrdlf_dcd_brl_tree
    nbrdlf_evr_shrub = pftset%nbrdlf_evr_shrub;       nbrdlf_dcd_tmp_shrub = pftset%nbrdlf_dcd_tmp_shrub
    nbrdlf_dcd_brl_shrub = pftset%nbrdlf_dcd_brl_shrub
    nc3_arctic_grass = pftset%nc3_arctic_grass;       nc4_grass = pftset%nc4_grass
    do k = 1, n_pft_direct
       call getv(ncid, fparamfile, trim(pft_direct(k)), v)
       call putn(elm, 'vp%'//trim(pft_direct(k)), v)
       select case (trim(pft_direct(k)))
       case ('evergreen'); call keep(vp_evergreen, v)
       case ('leafcn')   ; call keep(vp_leafcn, v)
       case ('leafcp')   ; call keep(vp_leafcp, v)
       case ('deadwdcn') ; call keep(vp_deadwdcn, v)
       case ('deadwdcp') ; call keep(vp_deadwdcp, v)
       case ('nstor')    ; call keep(vp_nstor, v)
       end select
    end do
    ! woody: read, then the PFT_DEFAULT branch's trees 1 and shrubs 2
    call getv(ncid, fparamfile, 'woody', woody)
    woody(ndllf_evr_tmp_tree:nbrdlf_dcd_brl_tree) = 1._r8
    woody(nbrdlf_evr_shrub:nbrdlf_dcd_brl_shrub)  = 2._r8
    call putn(elm, 'vp%woody', woody)
    call keep(vp_woody, woody)
    ! needleleaf, graminoid, climatezone: from the file if there, else
    ! PFT_DEFAULT's (zero, then the named PFTs)
    if (has_var(ncid, 'needleleaf')) then
       call getv(ncid, fparamfile, 'needleleaf', needle)
    else
       needle = 0._r8
       needle(1:ndllf_dcd_brl_tree) = 1._r8
    end if
    if (has_var(ncid, 'graminoid')) then
       call getv(ncid, fparamfile, 'graminoid', gram)
    else
       gram = 0._r8
       gram(nc3_arctic_grass:nc4_grass) = 1._r8
    end if
    if (has_var(ncid, 'climatezone')) then
       call getv(ncid, fparamfile, 'climatezone', cz)
    else
       cz = 0._r8
       cz(ndllf_evr_tmp_tree) = 2._r8;  cz(ndllf_evr_brl_tree) = 3._r8;  cz(ndllf_dcd_brl_tree) = 3._r8
       cz(nbrdlf_evr_trp_tree) = 1._r8; cz(nbrdlf_evr_tmp_tree) = 2._r8; cz(nbrdlf_dcd_trp_tree) = 1._r8
       cz(nbrdlf_dcd_tmp_tree) = 2._r8; cz(nbrdlf_dcd_brl_tree) = 3._r8
       cz(nbrdlf_dcd_tmp_shrub) = 2._r8; cz(nbrdlf_dcd_brl_shrub) = 3._r8; cz(nc3_arctic_grass) = 4._r8
    end if
    call putn(elm, 'vp%needleleaf', needle)
    call putn(elm, 'vp%graminoid', gram)
    call putn(elm, 'vp%climatezone', cz)
    ! ELM: pftvarcon parameter dwood; the NGEE-Arctic defaults
    v = 2.5e5_r8
    call putn(elm, 'vp%dwood', v)
    call get_or(ncid, fparamfile, 'bendresist', 1._r8, v)
    call putn(elm, 'vp%bendresist', v)
    call get_or(ncid, fparamfile, 'vegshape', 1._r8, v)
    call putn(elm, 'vp%vegshape', v)
    if (has_var(ncid, 'stocking')) then
       call getv(ncid, fparamfile, 'stocking', v)
       v = v / 10000._r8   ! stems/ha -> stems/m2, as pftconrd
    else
       v = 0.1_r8
    end if
    call putn(elm, 'vp%stocking', v)
    if (has_var(ncid, 'taper')) then
       call getv(ncid, fparamfile, 'taper', taper)
    else
       taper = 200._r8
       where (woody == 2._r8) taper = 10._r8
    end if
    call putn(elm, 'vp%taper', taper)
    ! The prognostic-crop branch of VegStructUpdate: iscft, laimx, ztopmx
    ! and ELM's tsai/tlai (0.1 for corn, miscanthus and switchgrass, 0.2
    ! for the other CFTs). Unused where iscft is 0.
    do k = 0, npft-1
       v(k) = merge(1._r8, 0._r8, pftset%iscft(k))
    end do
    call putn(elm, 'vp%iscft', v)
    call get_or(ncid, fparamfile, 'laimx', 0._r8, v)
    call putn(elm, 'vp%laimx', v)
    call get_or(ncid, fparamfile, 'ztopmx', 0._r8, v)
    call putn(elm, 'vp%ztopmx', v)
    v = 0.2_r8
    do k = 0, npft-1
       if (any(k == [pftset%ncorn, pftset%ncornirrig, pftset%nmiscanthus, pftset%nmiscanthusirrig, &
            pftset%nswitchgrass, pftset%nswitchgrassirrig])) v(k) = 0.1_r8
    end do
    call putn(elm, 'vp%sai_lai', v)
    ! Crop phenology (crop plan C7): ELM's pftvarcon crop members, read by
    ! kelm_pftvarcon_init (read_crop_params) when use_crop, and
    ! PhenologyMod's planting days, int(get_calday(MMDD, 0)) on the no-leap
    ! calendar. Sent only in crop mode: elsewhere the defaults (0) stand.
    if (allocated(croppar%hybgdd)) call push_crop_params(elm, npft)
    call getv(ncid, fparamfile, 'rootprof_beta', v)
    call putn(elm, 'pft%rootprof_beta', v)
    call pio_closefile(ncid)

    ! ---------------- fsoilordercon (soilorder_varcon) ----------------
    ncid = open_file(fsoilordercon, subname)
    nord = dimlen(ncid, fsoilordercon, 'soilorder')
    deallocate(v)
    allocate(v(0:nord-1))
    call getv(ncid, fsoilordercon, 'r_mort_soilorder', v)
    call putn(elm, 'r_mort_soilorder', v)
    call getv(ncid, fsoilordercon, 'r_weather', v);    call putn(elm, 'soc%r_weather', v)
    call getv(ncid, fsoilordercon, 'r_adsorp', v);     call putn(elm, 'soc%r_adsorp', v)
    call getv(ncid, fsoilordercon, 'r_desorp', v);     call putn(elm, 'soc%r_desorp', v)
    call getv(ncid, fsoilordercon, 'r_occlude', v);    call putn(elm, 'soc%r_occlude', v)
    call getv(ncid, fsoilordercon, 'k_s1_biochem', v); call putn(elm, 'soc%k_s1_biochem', v)
    call getv(ncid, fsoilordercon, 'smax', v);         call putn(elm, 'soc%smax', v)
    call getv(ncid, fsoilordercon, 'ks_sorption', v);  call putn(elm, 'soc%ks_sorption', v)
    call pio_closefile(ncid)

    ! ---------------- levels (elm_varcon; nlevdecomp_full = nlevgrnd) ----------------
    call putn(elm, 'zsoi', zsoi(1:nlevgrnd))
    call putn(elm, 'zisoi', zisoi(0:nlevgrnd))
    call putn(elm, 'dzsoi_decomp', dzsoi(1:nlevgrnd))

    ! ---------------- namelist ----------------
    call put1(elm, 'spinup_state', real(s%spinup_state, r8))
    call put1(elm, 'nfix_timeconst', s%nfix_timeconst)
    call put1(elm, 'spinup_mortality_factor', s%spinup_mortality_factor)
    call putl(elm, 'anoxia', s%anoxia)
    call putl(elm, 'anoxia_wtsat', s%anoxia_wtsat)
    call putl(elm, 'no_frozen_nitrif_denitrif', s%no_frozen_nitrif_denitrif)
    call putl(elm, 'use_nofire', s%use_nofire)
    call put1(elm, 'surfprof_exp', s%surfprof_exp)
    call put1(elm, 'rootprof_exp', s%rootprof_exp)
    call putl(elm, 'exponential_rooting_profile', s%exponential_rooting_profile)
    call putl(elm, 'pftspecific_rootingprofile', s%pftspecific_rootingprofile)
    call putl(elm, 'fin_use_fsat', s%fin_use_fsat)
    call putl(elm, 'use_aereoxid_prog', s%use_aereoxid_prog)
    call putl(elm, 'transpirationloss', s%transpirationloss)
    call putl(elm, 'usefrootc', s%usefrootc)
    call putl(elm, 'ch4rmcnlim', s%ch4rmcnlim)
    call putl(elm, 'anoxicmicrosites', s%anoxicmicrosites)
    call putl(elm, 'ch4frzout', s%ch4frzout)

    call kELMFinishBgcParams(elm, status)
    if (status /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMFinishBgcParams')

    if (dumping) then
       close(dump_unit)
       dumping = .false.
    end if
    if (masterproc) then
       write(logunit,*) subname,'BGC parameters from ',trim(fparamfile),' (',npft,' PFTs) and ', &
            trim(fsoilordercon),' (',nord,' soil orders); spinup_state = ',s%spinup_state
       call shr_sys_flush(logunit)
    end if
    deallocate(v, woody, needle, gram, cz, taper)

  end subroutine kelm_bgc_params_push

  !-----------------------------------------------------------------------
  ! Keep a PFT table for the cold start, indexed from 0 as patch_itype is.
  subroutine keep(dst, src)
    real(r8), allocatable, intent(inout) :: dst(:)
    real(r8)             , intent(in)    :: src(0:)
    if (allocated(dst)) deallocate(dst)
    allocate(dst(0:size(src)-1))
    dst(:) = src(:)
  end subroutine keep

  !-----------------------------------------------------------------------
  ! Send one name (and write it to the dump).
  subroutine putn(elm, name, vals)
    type(kELMType)  , intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8)        , intent(in) :: vals(:)
    integer(c_int) :: status
    integer :: k
    call kELMSetBgcParam(elm, name, real(vals, c_double), status)
    if (status /= KELM_SUCCESS) then
       call shr_sys_abort('(kelm_bgc_params_push) ERROR: kELMSetBgcParam refused '//trim(name))
    end if
    if (dumping) then
       write(dump_unit,'(a,1x,i0)', advance='no') trim(name), size(vals)
       do k = 1, size(vals)
          write(dump_unit,'(1x,es24.16e3)', advance='no') vals(k)
       end do
       write(dump_unit,*)
    end if
  end subroutine putn

  subroutine put1(elm, name, val)
    type(kELMType)  , intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8)        , intent(in) :: val
    call putn(elm, name, [val])
  end subroutine put1

  subroutine putl(elm, name, val)
    type(kELMType)  , intent(in) :: elm
    character(len=*), intent(in) :: name
    logical         , intent(in) :: val
    call putn(elm, name, [merge(1._r8, 0._r8, val)])
  end subroutine putl

  !-----------------------------------------------------------------------
  function open_file(fname, subname) result(ncid)
    character(len=*), intent(in) :: fname, subname
    type(file_desc_t) :: ncid
    integer :: status
    if (len_trim(fname) == 0) call shr_sys_abort(subname//'ERROR: no file name given')
    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot open '//trim(fname))
  end function open_file

  integer function dimlen(ncid, fname, dname)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, dname
    integer :: status, dimid
    status = pio_inq_dimid(ncid, dname, dimid)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_params_push) ERROR: no '// &
         trim(dname)//' dimension on '//trim(fname))
    status = pio_inq_dimlen(ncid, dimid, dimlen)
  end function dimlen

  logical function has_var(ncid, vname)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: vname
    integer :: status, varid
    call pio_seterrorhandling(ncid, PIO_BCAST_ERROR)
    status = pio_inq_varid(ncid, trim(vname), varid)
    call pio_seterrorhandling(ncid, PIO_INTERNAL_ERROR)
    has_var = (status == PIO_NOERR)
  end function has_var

  ! A scalar parameter: dimensionless or (allpfts = 1), as ncd_io reads both.
  real(r8) function getr(ncid, fname, vname)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, vname
    integer :: status, varid, ndims
    real(r8) :: a(1), x
    status = pio_inq_varid(ncid, trim(vname), varid)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_params_push) ERROR: no '// &
         trim(vname)//' on '//trim(fname))
    status = pio_inq_varndims(ncid, varid, ndims)
    if (ndims == 0) then
       status = pio_get_var(ncid, varid, x)
       getr = x
    else
       status = pio_get_var(ncid, varid, a)   ! (allpfts), length 1
       getr = a(1)
    end if
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_params_push) ERROR: cannot read '// &
         trim(vname)//' from '//trim(fname))
  end function getr

  ! A whole 1-D (pft or soilorder) parameter.
  subroutine getv(ncid, fname, vname, out)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, vname
    real(r8)         , intent(inout) :: out(:)
    integer :: status, varid
    status = pio_inq_varid(ncid, trim(vname), varid)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_params_push) ERROR: no '// &
         trim(vname)//' on '//trim(fname))
    status = pio_get_var(ncid, varid, out)
    if (status /= PIO_NOERR) call shr_sys_abort('(kelm_bgc_params_push) ERROR: cannot read '// &
         trim(vname)//' from '//trim(fname))
  end subroutine getv

  ! A 1-D parameter ELM reads with posNOTonfile and a default.
  subroutine get_or(ncid, fname, vname, dflt, out)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, vname
    real(r8)         , intent(in)    :: dflt
    real(r8)         , intent(inout) :: out(:)
    if (has_var(ncid, vname)) then
       call getv(ncid, fname, vname, out)
    else
       out = dflt
    end if
  end subroutine get_or

  !-----------------------------------------------------------------------
  subroutine push_crop_params(elm, npft)
    ! ELM: pftvarcon crop members, PhenologyMod :: CropPhenologyInit (the
    ! planting julian days) and the named crop indices.
    type(kELMType), intent(in) :: elm
    integer       , intent(in) :: npft
    real(r8) :: v(0:npft-1)
    integer :: k

    v = 0._r8
    do k = 0, npft-1
       v(k) = merge(1._r8, 0._r8, pftset%iscft(k))
    end do
    call putn(elm, 'pft%iscft', v)
    v = pftset%percrop(0:npft-1);           call putn(elm, 'pft%percrop', v)
    call putn(elm, 'pft%planttemp', croppar%planttemp(0:npft-1))
    call putn(elm, 'pft%minplanttemp', croppar%minplanttemp(0:npft-1))
    call putn(elm, 'pft%gddmin', croppar%gddmin(0:npft-1))
    call putn(elm, 'pft%hybgdd', croppar%hybgdd(0:npft-1))
    call putn(elm, 'pft%lfemerg', croppar%lfemerg(0:npft-1))
    call putn(elm, 'pft%grnfill', croppar%grnfill(0:npft-1))
    call putn(elm, 'pft%mxmat', croppar%mxmat(0:npft-1))
    call putn(elm, 'pft%baset', croppar%baset(0:npft-1))
    call putn(elm, 'pft%mxtmp', croppar%mxtmp(0:npft-1))
    call putn(elm, 'pft%manunitro', croppar%manunitro(0:npft-1))
    call putn(elm, 'pft%presharv', croppar%presharv(0:npft-1))
    call putn(elm, 'pft%fyield', croppar%fyield(0:npft-1))
    call putn(elm, 'pft%convfact', croppar%convfact(0:npft-1))
    ! Crop allocation (crop plan C8).
    call putn(elm, 'pft%arooti', croppar%arooti(0:npft-1))
    call putn(elm, 'pft%arootf', croppar%arootf(0:npft-1))
    call putn(elm, 'pft%aleaff', croppar%aleaff(0:npft-1))
    call putn(elm, 'pft%astemf', croppar%astemf(0:npft-1))
    call putn(elm, 'pft%fleafi', croppar%fleafi(0:npft-1))
    call putn(elm, 'pft%bfact', croppar%bfact(0:npft-1))
    call putn(elm, 'pft%declfact', croppar%declfact(0:npft-1))
    call putn(elm, 'pft%allconsl', croppar%allconsl(0:npft-1))
    call putn(elm, 'pft%allconss', croppar%allconss(0:npft-1))
    call putn(elm, 'pft%fleafcn', croppar%fleafcn(0:npft-1))
    call putn(elm, 'pft%ffrootcn', croppar%ffrootcn(0:npft-1))
    call putn(elm, 'pft%fstemcn', croppar%fstemcn(0:npft-1))
    call putn(elm, 'pft%graincn', croppar%graincn(0:npft-1))
    call putn(elm, 'pft%graincp', croppar%graincp(0:npft-1))
    call plantjday(croppar%mnNHplantdate, 'pft%minplantjday_nh')
    call plantjday(croppar%mxNHplantdate, 'pft%maxplantjday_nh')
    call plantjday(croppar%mnSHplantdate, 'pft%minplantjday_sh')
    call plantjday(croppar%mxSHplantdate, 'pft%maxplantjday_sh')
    call flag([pftset%nwcereal, pftset%nwcerealirrig], 'pft%crop_wcereal')
    call flag([pftset%ncorn, pftset%ncornirrig], 'pft%crop_corn')
    call flag([pftset%nscereal, pftset%nscerealirrig], 'pft%crop_scereal')
    call flag([pftset%nsoybean, pftset%nsoybeanirrig], 'pft%crop_soybean')
    call flag([pftset%nsoybean], 'pft%crop_nsoybean')
    ! Perennial crops.
    call putn(elm, 'pft%senestemp', croppar%senestemp(0:npft-1))
    call putn(elm, 'pft%min_days_senes', croppar%min_days_senes(0:npft-1))
    call flag([pftset%nsugarcane, pftset%nsugarcaneirrig], 'pft%crop_sugarcane')

  contains

    subroutine plantjday(mmdd, name)
      ! ELM: int(get_calday(ymd, 0)) for a MMDD date, no-leap; huge(1) off the CFTs
      real(r8)        , intent(in) :: mmdd(0:)
      character(len=*), intent(in) :: name
      integer, parameter :: cum(12) = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]
      integer :: m, d, n
      do n = 0, npft-1
         if (pftset%iscft(n)) then
            m = int(mmdd(n)) / 100
            d = int(mmdd(n)) - 100*m
            if (m < 1 .or. m > 12) call shr_sys_abort('(push_crop_params) ERROR: bad planting date')
            v(n) = real(cum(m) + d, r8)
         else
            v(n) = real(huge(1), r8)
         end if
      end do
      call putn(elm, name, v)
    end subroutine plantjday

    subroutine flag(idx, name)
      integer         , intent(in) :: idx(:)
      character(len=*), intent(in) :: name
      integer :: n
      v = 0._r8
      do n = 0, npft-1
         if (any(idx == n)) v(n) = 1._r8
      end do
      call putn(elm, name, v)
    end subroutine flag

  end subroutine push_crop_params

end module kelmBgcParamsMod

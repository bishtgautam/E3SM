module kelmMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! kELM driver-facing state and entry points.
  !
  ! Structured after components/rdycore/src/main/rdycoreMod.F90: this module owns
  ! the decomposition (num_cells_owned / num_cells_global / natural_id_cells_owned)
  ! and the init/run/final entry points, and the MCT coupling layer in
  ! src/cpl/lnd_comp_mct.F90 reads that state to build the gsMap and domain.
  !
  ! Unlike RDycore, there is no PETSc here, and the decomposition is not handed
  ! to us by a library -- for now kELM simply partitions the global land grid
  ! round-robin across ranks. Time stepping is a no-op until the Kokkos port is
  ! wired in.
  !-----------------------------------------------------------------------

  use shr_kind_mod , only : r8 => shr_kind_r8
  use shr_const_mod          , only : SHR_CONST_STEBOL
  use shr_sys_mod  , only : shr_sys_abort, shr_sys_flush
  use shr_file_mod , only : shr_file_getunit, shr_file_freeunit
  use shr_nl_mod   , only : shr_nl_find_group_name
  use kelmSpmdMod , only : masterproc, iam, npes, mpicom_lnd
  use kelmIO      , only : kelm_pio_init, kelm_read_domain
  use kelmTimerMod, only : kelm_t_start, kelm_t_stop
  use kelmSurfdataMod, only : kelm_read_surfdata, kelm_read_surfdata_bgc, kelm_surfdata_clean, &
                               kelm_read_surfdata_crop, pct_cft, nfert_cft, pfert_cft, &
                               surfdata_read, numurbl, natpft, nlevsoi, &
                               pct_natveg, pct_crop, pct_lake, pct_wetland, &
                               pct_glacier, pct_urban
  use kelmSubgridMod , only : kelm_build_subgrid, kelm_subgrid_clean, &
                               subgrid_built, num_landunits, num_columns, &
                               num_patches, lun_itype, col_landunit, &
                               istsoil, isturb_tbd, isturb_hd, isturb_md, &
                               num_landunits_global, num_columns_global, &
                               num_patches_global, run_zero_weight_urban, use_single_pft, transient_pft, transient_crop, &
                               create_crop_landunit, crop_skip_zero_weight, &
                               sg_cft_lb => cft_lb, sg_cft_ub => cft_ub
  use kelmCropMod        , only : kelm_crop_weights_init, kelm_crop_clean
  use kelmDynPftMod      , only : kelm_dynpft_init, kelm_dynpft_push, kelm_dynpft_advance, &
                                  kelm_dynpft_clean
  use kelmDynCropMod     , only : kelm_dyncrop_init, kelm_dyncrop_push, kelm_dyncrop_advance, &
                                  kelm_dyncrop_restart, kelm_dyncrop_clean
  use kelmSurfaceStateMod, only : kelm_surface_state_init, &
                                   kelm_surface_state_clean
  use kelmFilterMod      , only : kelm_build_filters, kelm_filters_clean
  use kelmInitCheckMod   , only : kelm_write_init_snapshot
  use kelmForcingMod , only : kelm_forcing_init, kelm_forcing_clean

  use kelmBgcParamsMod      , only : kelm_bgc_settings_t, kelm_bgc_params_push
  use kelmBgcStreamsMod     , only : kelm_bgc_streams_advance
  use kelmBgcInitMod        , only : kelm_bgc_push_surface, kelm_bgc_apply_finidat, kelm_bgc_cold_start, &
                                      kelm_bgc_spinup_transition, kelm_crop_apply_finidat, kelm_crop_cold_start, &
                                      kelm_bgc_dump_registry, &
                                      bgc_nlevdecomp, bgc_nlevdecomp_full, bgc_npools, bgc_ntrans
  use kelm_mod              , only : kELMType, kELMCreate, kELMDestroy, KELM_SUCCESS, &
                                      kELMStepInputs, kELMRestartFieldFind, kELMRestartFieldInfo, kELMRestartFieldGet, kELMRunStep, kELMRunStepFailedKernel, &
                                      kELMSetGroundHeatFluxSb, &
                                      kELMComputeSurfaceAlbedoNatural, &
                                      kELMComputeSurfaceAlbedoLake, &
                                      kELMComputeSurfaceAlbedoUrban, &
                                      kELMComputeForcingDerived, kELMAllocateCells, kELMAllocateBgc, kELMSetNumPft, kELMAllocateCrop, kELMSetCropStepActive, &
                                      kELMHistoryRegisterCropFields, &
                                      kELMGetBgcStepErrors, kELMGetBalanceError, KELM_ERR_BALANCE, KELM_NBALANCE
  use kelmSoilPropMod       , only : kelm_soil_prop_init, kelm_soil_prop_clean, &
                                      nlevtot, nlevgrnd
  use kelmPftconMod         , only : kelm_read_pftcon, kelm_pftcon_clean, pftcon_read
  use kelmPftvarconMod      , only : kelm_pftvarcon_init, kelm_pftvarcon_clean, pftset
  use kelmSnicarMod         , only : kelm_snicar_read, kelm_snicar_clean
  use kelmFinidatMod        , only : kelm_finidat_read, kelm_finidat_clean, &
                                      kelm_finidat_apply_soilprop
  use kelmRootMod           , only : kelm_root_init, &
                                      kelm_root_clean, root_built
  use kelmPhotosynMod     , only : kelm_photosyn_init, kelm_photosyn_seed, &
                                    kelm_hydrstress_init, kelm_hydrstress_apply_finidat, &
                                    photosyn_built, &
                                    kelm_push_photosyn_statics, t10_period
  use kelmSurfaceAlbedoMod, only : &
                                      kelm_surface_albedo_report
  use kelmSoilKernelMod   , only : kelm_soil_kernel_init, &
                                      kelm_soil_kernel_clean, soil_kernel_built
  use kelmDiagnosticsMod , only : kelm_diag_init, kelm_diag_finalize,   &
                                   kelm_diag_new_timestep,                &
                                   kelm_diag_snapshot_state,              &
                                   kelm_diag_snapshot_fluxes,             &
                                   kelm_diag_write_maps, kelm_diag_flush
  use kelmRestMod           , only : kelm_rest_read
  use kelmHistMod           , only : kelm_hist_init, kelm_hist_step, &
                                      kelm_hist_write_if_due, &
                                      kelm_hist_final
  use kelmLakeMod           , only : kelm_lake_init, kelm_lake_apply_finidat, kelm_lake_push_forcing, &
                                      kelm_lake_clean, lake_built
  use kelmGlacierMod        , only : kelm_glacier_init, kelm_glacier_clean, &
                                      kelm_glacier_apply_finidat, glacier_built
  use kelmUrbanMod          , only : kelm_urban_init, kelm_urban_diag_dump, &
                                      kelm_urban_clean, urban_built, kelm_urban_diag_step, &
                                      kelm_urban_apply_finidat
  use kelmKernelMod         , only : kelm_kernels_activate_all, kelm_kernels_push, &
                                      kelm_wbal_report, &
                                      kelm_kernels_report, kelm_report_cantemp, &
                                      kelm_report_fluxes, kelm_report_surfrad, &
                                      K_SOILTEMP, K_SOILFLUX, K_SURFRUNOFF, &
                                      K_ROOTWATER, K_HYDRODRAIN, kernel_active, &
                                      any_kernel_active, NKERNEL, kernel_name
  use kelmKokkosStateMod    , only : kelm_kokkos_state_init, n_crop_col, n_crop_patch, &
                                      kelm_kokkos_select_soil_surface, &
                                      kelm_kokkos_push_crop_hist_weights, &
                                      kelm_kokkos_check_map_invariants, &
                                      kelm_kokkos_seed_topology, &
                                      kelm_kokkos_seed_state, &
                                      kelm_kokkos_seed_canopy_hydrology, &
                                      kelm_kokkos_push_top_solar_rad, &
                                      kelm_kokkos_push_finetop_rad, &
                                      kelm_kokkos_set_modified_infil, &
                                      kelm_kokkos_seed_albedo, &
                                      kelm_kokkos_seed_pftpar, &
                                      kelm_kokkos_seed_stomata_closed, &
                                      kelm_kokkos_seed_soil_properties, &
                                      kelm_kokkos_push_forcing, &
                                      kelm_kokkos_push_latlon, &
                                      kelm_push_monthly_phenology, &
                                      kelm_kokkos_push_phen_active, kelm_kokkos_push_crop_irrigation, &
                                      kelm_kokkos_push_crop_phenology, &
                                      kelm_kokkos_push_root_statics, &
                                      kelm_kokkos_push_snicar_tables, &
                                      kelm_kokkos_set_modal_aer, &
                                      kelm_kokkos_push_finidat, &
                                      kelm_kokkos_reseed_finidat_snow, &
                                      kelm_kokkos_verify_maps, &
                                      kelm_kokkos_state_clean, &
                                      kokkos_state_built, n_kokkos_col, &
                                      n_kokkos_patch, n_kokkos_urb
  use kelm_kokkos_interface , only : kELMKokkosInitialize, kELMKokkosFinalize, &
                                      kELMKokkosPrintConfiguration, kELMTimersFinalize

  implicit none
  save
  private

#include <mpif.h>

  !--------------------------------------------------------------------------
  ! Decomposition -- read by src/cpl/lnd_comp_mct.F90
  !--------------------------------------------------------------------------
  integer , public          :: num_cells_owned           ! active land cells owned by this rank
  integer , public          :: num_cells_global          ! total active land cells (mask==1)
  integer , public, pointer :: natural_id_cells_owned(:) ! 1-based global grid IDs owned by this rank

  !--------------------------------------------------------------------------
  ! Perf mode (plan Stage 6.8). Set by the standalone perf driver
  ! (src/perf/kelm_perf.F90) before kelm_init; never by the coupled model,
  ! where it stays 0 and nothing below changes.
  !
  ! With kelm_perf_ncells = N > 0, the domain's active cells are SOURCE
  ! cells (nsrc of them) and the decomposition deals N virtual cells
  ! round-robin, exactly as it deals real ones. Virtual cell g copies source
  ! cell mod(g-1, nsrc) + 1: natural_id_cells_owned holds that source's grid
  ! ID, so it repeats, and every reader that indexes its file through it
  ! (domain, surfdata) replicates the cell with no change of its own.
  ! What assumes unique IDs is switched off: history, the per-step
  ! init snapshot, the step reports, and finidat (its counts are per file).
  !--------------------------------------------------------------------------
  integer , public          :: kelm_perf_ncells = 0
  integer , public          :: kelm_perf_nsrc   = 0
  integer , public, pointer :: kelm_perf_src_owned(:) => null() ! source ordinal of each owned cell

  !--------------------------------------------------------------------------
  ! Global grid, read from the land domain file on every rank
  !--------------------------------------------------------------------------
  integer , public          :: nlon_g                    ! ni
  integer , public          :: nlat_g                    ! nj
  real(r8), public, pointer :: lonc_g(:)                 ! cell center longitude (deg)
  real(r8), public, pointer :: latc_g(:)                 ! cell center latitude  (deg)
  real(r8), public, pointer :: areac_g(:)                ! cell area (radians^2)
  real(r8), public, pointer :: maskc_g(:)                ! domain mask (0 or 1)
  real(r8), public, pointer :: fracc_g(:)                ! land fraction

  ! Per-owned-cell centres, in DEGREES, gathered from the global arrays.
  ! SurfaceAlbedo needs them for the solar zenith angle, and it indexes by
  ! local cell like the forcing does.
  real(r8), public, pointer :: cell_lat(:) => null()
  real(r8), public, pointer :: cell_lon(:) => null()

  !--------------------------------------------------------------------------
  ! Namelist (&kelm_inparm in lnd_in)
  !--------------------------------------------------------------------------
  logical           , public :: do_kelm   = .true.
  character(len=256), public :: fatmlndfrc = ' '

  ! Run the ported SurfaceAlbedo at the end of each step. Off by default, so
  ! that turning it on is a deliberate act and a run without it keeps the
  ! frozen cold-start albedos it has been graded against.
  logical, public :: kelm_do_albedo = .false.
  ! ELM: SurfaceAlbedoType albice -- the glacier's bare-ice albedo (VIS, NIR).
  real(r8), public :: albice(2) = (/ 0.60_r8, 0.40_r8 /)

  ! Hold stomata closed instead of leaving them wide open. Photosynthesis is
  ! not ported, so rssun/rssha are zero and transpiration is unbounded from
  ! above; this pins them at ELM's closed limit instead. Off by default: it is
  ! a placeholder, and the two settings bracket the truth rather than either
  ! being right. See kelm_kokkos_seed_stomata_closed.
  logical, public :: kelm_stomata_closed = .false.

  ! Run the ported Photosynthesis inside the CanopyFluxes Newton iteration.
  ! On by default, like kelm_do_albedo. Requires kelm_do_albedo (vcmaxcint
  ! is SurfaceAlbedo's output) and fparamfile, both checked at init.
  logical, public :: kelm_do_photosynthesis = .true.
  ! Plant hydraulics (ELM use_hydrstress): stomata and plant water potential
  ! solved together. SP and BGC, not with kelm_use_crop. Needs kelm_do_photosynthesis and a
  ! parameter file with krmax, kmax, psi50 and ck.
  logical, public :: kelm_use_hydrstress = .false.
  ! Atmospheric CO2 [ppmv]. ELM takes this from its own namelist with
  ! co2_type = 'constant'; the I1850 twin uses 284.7.
  real(r8), public :: kelm_co2_ppmv = 284.7_r8
  ! ELM's co2_type: 'constant' (kelm_co2_ppmv everywhere) or 'diagnostic'
  ! (each cell's Sa_co2diag from the coupler; the 20TR compsets). ELM's
  ! 'prognostic' is not supported.
  character(len=16), public :: kelm_co2_type = 'constant'
  character(len=256), public :: fsurdat    = ' '
  ! Transient land use: ELM's yearly PCT_NAT_PFT file; blank keeps fsurdat's.
  character(len=256), public :: flanduse_timeseries = ' '
  ! SNICAR lookup tables. Both must be set for SNICAR to run; leave either
  ! blank and snow albedo stays at the cold-start 0.6 constant, which is
  ! exactly how kELM behaved before SNICAR was ported.
  character(len=256), public :: fsnowoptics = ' '
  character(len=256), public :: fsnowaging  = ' '
  ! ELM restart file read as an initial condition. READ-ONLY: kELM never
  ! writes restarts. This exists so both models can be started from
  ! bit-identical state and stepped once, which is the only way to separate a
  ! coupling error from an arithmetic one -- the replay tests bypass the
  ! coupling by construction and so cannot see it.
  character(len=256), public :: finidat = ' '
  ! Stage 6 restart. kelm_nrevsn is ELM's nrevsn: the kELM restart a BRANCH
  ! run starts from. A CONTINUE run reads rpointer.lnd instead. The read
  ! itself is deferred to the top of the first kelm_run (see there).
  character(len=256), public :: kelm_nrevsn = ' '
  character(len=256), private :: rest_read_file = ' '
  logical, private :: rest_read_pending = .false.
  ! A continue or branch run: ELM's nstep carries on from the restart there,
  ! so this run has no nstep-0 pass even though kELM's own count restarts.
  logical, private :: rest_run = .false.
  logical, private :: rest_read_branch  = .false.   ! branch: history starts fresh
  ! Stage 3 boundary check. OFF by default since Stage 4: the probe overwrites
  ! state fields with fingerprints and restores them from the Fortran-side
  ! seed, which silently discards a step of physics. That was harmless while
  ! every kernel was a no-op; it is not harmless now. Set it in the namelist
  ! only for a run whose results you intend to throw away.
  logical           , public :: kelm_check_boundary  = .false.
  logical           , public :: kelm_stage2_snapshot = .false.
  logical           , public :: kelm_check_soft_fail = .false.
  ! C++ timers inside the Fortran-timed steps (src/utils/Timers.h in the
  ! library): 0 off, 1 the launches and phases of each step, 2 finer.
  integer           , public :: kelm_timer_level     = 0
  ! Per-kernel diagnostic tables ("(kelm_kernels_report) rank ..." and the
  ! SurfaceAlbedo report), written on step 1 and twice a model day. Off by
  ! default: they were for bringing kernels up against ELM one at a time.
  logical           , public :: kelm_kernel_reports  = .false.
  ! TOP sub-grid topographic solar radiation, ELM's switch of the same name
  ! (Hao et al. 2021): fsurdat must carry STDEV_ELEV (or STD_ELEV), SKY_VIEW,
  ! TERRAIN_CONFIG, SINSL_COSAS and SINSL_SINAS. ELM's fineTOP
  ! (use_finetop_rad) is below.
  logical           , public :: use_top_solar_rad    = .false.
  ! fineTOP grid-scale topographic radiation, ELM's switch of the same name
  ! (Hao et al. 2022): fsurdat must carry SLOPE_DEG, ASPECT_DEG,
  ! SKY_VIEW_FACTOR, TERRAIN_CONFIG_FACTOR and HORIZON_ANGLE_DEG
  ! (ndir_horizon_angle = 8). Exclusive with use_top_solar_rad, as in ELM.
  logical           , public :: use_finetop_rad      = .false.
  ! ELM's MODAL_AER treatment of BC and OC in snow, a compile-time flag there:
  ! defined for its BGC compsets, not for SP.
  logical           , public :: kelm_modal_aer       = .false.
  ! Modified infiltration, ELM's switch of the same name (SoilHydrologyMod).
  logical           , public :: use_modified_infil   = .false.
  ! Soil albedos from fsurdat (ALBSAT_VIS/NIR, ALBDRY_VIS/NIR) instead of the
  ! SOIL_COLOR classes, ELM's switch of the same name (SurfaceAlbedoType).
  logical           , public :: use_surfdata_soil_albedo = .false.
  ! No history at all: no accumulation (hbuf) and no files. For timing runs.
  logical           , public :: kelm_hist_off        = .false.
  ! run_zero_weight_urban (ELM's switch of the same name) lives in
  ! kelmSubgridMod, which applies it; it is read with this namelist.
  ! PFT parameter file (ELM's clm_params). Required: the kernels, all of which
  ! always run, read their PFT parameters from it.
  character(len=256), public :: fparamfile = ' '
  ! BGC mode (B7): ELM's use_cn with the supported configuration (CTC
  ! cascade, RD competition, CH4, no crop, no FATES). The parameters ELM
  ! reads into elm_varctl that kELM's BGC needs (kelmBgcParamsMod holds
  ! the rest at ELM's defaults).
  logical, public :: kelm_use_bgc = .false.
  character(len=256), public :: fsoilordercon = ' '      ! ELM: elm_varctl fsoilordercon
  integer, public :: spinup_state = 0                     ! ELM: elm_varctl spinup_state (1: AD)
  integer, public :: nyears_ad_carbon_only = 0            ! ELM: elm_varctl (only 0 supported)
  real(r8), public :: spinup_mortality_factor = 1._r8     ! ELM: elm_varctl
  character(len=256), public :: kelm_bgc_params_dump = ' ' ! every BGC parameter sent, for tools/check_bgc_params.py
  ! Prognostic crop (crop plan 2026-12-20): ELM's use_crop (with
  ! create_crop_landunit) and irrigate; kELM's switch to leave zero-weight
  ! crop functional types unallocated (CP-3, CP-10).
  logical, public :: kelm_use_crop = .false.              ! ELM: elm_varctl use_crop
  logical, public :: irrigate = .false.                   ! ELM: elm_varctl irrigate
  logical, public :: kelm_crop_skip_zero_weight = .false.
  ! History output. Additions/overrides BEYOND the C++-side default field
  ! list (RegisterHistoryField's default_active) -- empty means just the
  ! defaults. See kelmHistMod.
  character(len=1024), public :: kelm_hist_fincl = ' '
  ! The subgrid tape h1's fields, per patch or column; blank: no h1.
  character(len=1024), public :: kelm_hist_fincl2 = ' '
  ! Only kelm_hist_fincl's fields, and the output frequency and records per
  ! file (ELM's hist_empty_htapes, hist_nhtfrq, hist_mfilt for tape 1).
  logical           , public :: kelm_hist_empty_htapes = .false.
  integer           , public :: kelm_hist_nhtfrq       = 0
  integer           , public :: kelm_hist_mfilt        = 1
  ! Case name, read from infodata in lnd_init_mct (not read anywhere in
  ! kELM before history needed it for the output filename).
  character(len=256), public :: kelm_caseid = ' '

  !--------------------------------------------------------------------------
  ! Instance information
  !--------------------------------------------------------------------------
  character(len=16), public :: inst_name
  character(len=16), public :: inst_suffix   ! e.g. "_0001" or ""
  integer          , public :: inst_index

  integer, public :: iulog = 6

  ! Starts at -1 so the first driver pass is nstep 0, matching ELM: its
  ! lnd_run_mct loops until the clock syncs and so runs nstep 0 AND 1 on
  ! the first coupling call.
  integer, private :: nstep = -1

  ! Each balance error's largest value on this rank since the run started,
  ! from nstep 3 on, where ELM's stop limits hold.
  real(r8), private :: balance_max(KELM_NBALANCE) = 0.0_r8
  logical, private :: root_statics_pushed = .false.
  logical, private :: ghf_sb_pushed = .false.
  logical, private :: photosyn_statics_pushed = .false.
  logical, private :: monthly_phen_pushed = .false.
  logical, private :: crop_first_step_done = .false.   ! crop_first_step, once
  logical, private :: kernels_pushed = .false.   ! kelm_kernels_push, once
  ! ELM's DaylengthMod first_step: UpdateDaylength skips the first call after
  ! initialization (InitDaylength set dayl and prev_dayl). True until the
  ! first kELMRunStep of this run, startup or continue.
  logical, private :: bgc_daylength_first = .true.
  ! ELM's InitDaylength declinations, at the clock as elm_initialize reads it
  ! and one step before (kelm_set_init_declin, from the MCT layer).
  real(r8), private :: bgc_declin_init = 0._r8, bgc_declinm1_init = 0._r8
  integer, private :: bgc_steps_dumped = 0   ! <kelm_bgc_params_dump>.step1, .step2
  ! History's activation is deferred to kelm_run (see the comment at its
  ! call site there): it needs col_npfts/col_pfti/wtcol, which
  ! kelm_soil_kernel_init pushes on the first step, not kelm_init.
  logical, private :: hist_state_init_done = .false.
  integer, private :: kelm_hist_start_year = 0
  integer, private :: kelm_hist_start_month = 0
  integer, private :: kelm_hist_start_day = 0

  !--------------------------------------------------------------------------
  ! kELM Kokkos/C++ model object
  !
  ! Stage 2 materializes the host-side subgrid and surface state before this
  ! handle is created. No state crosses the C API and no kernel is called yet;
  ! that one-time persistent-state transfer belongs to Stage 3. Without a
  ! surface dataset the component still retains the Stage 1 fallback counts so
  ! a domain-only coupling smoke test remains possible.
  !--------------------------------------------------------------------------
  type(kELMType), public :: kelm_state
  logical, private        :: kelm_state_created = .false.

  public :: kelm_read_namelist
  public :: kelm_init
  public :: kelm_run
  public :: kelm_set_init_declin
  public :: kelm_final
  public :: kelm_restart_set_start
  public :: kelm_restart_write
  public :: kelm_restart_load_export

contains

  !-----------------------------------------------------------------------
  subroutine kelm_read_namelist(logunit)
    !
    ! !DESCRIPTION:
    ! Read &kelm_inparm from lnd_in on the master task and broadcast it.
    !
    implicit none
    !
    integer, intent(in) :: logunit
    !
    character(len=256) :: nlfilename
    integer            :: ier, unitn
    logical            :: lexist
    character(len=*), parameter :: subname = '(kelm_read_namelist) '

    namelist /kelm_inparm/ do_kelm, fatmlndfrc, fsurdat, flanduse_timeseries, &
                            kelm_check_boundary, kelm_check_soft_fail, &
                            kelm_stage2_snapshot, fparamfile, kelm_do_albedo, &
                            kelm_stomata_closed, kelm_do_photosynthesis, kelm_use_hydrstress, &
                            kelm_co2_ppmv, kelm_co2_type, fsnowoptics, fsnowaging, finidat, &
                            kelm_hist_fincl, kelm_hist_fincl2, kelm_nrevsn, kelm_timer_level, &
                            kelm_kernel_reports, use_top_solar_rad, use_finetop_rad, &
                            albice, use_modified_infil, run_zero_weight_urban, kelm_hist_off, &
                            use_surfdata_soil_albedo, use_single_pft, &
                            kelm_hist_empty_htapes, kelm_hist_nhtfrq, kelm_hist_mfilt, &
                            kelm_use_bgc, fsoilordercon, spinup_state, nyears_ad_carbon_only, &
                            spinup_mortality_factor, kelm_bgc_params_dump, &
                            kelm_modal_aer, kelm_use_crop, irrigate, kelm_crop_skip_zero_weight

    ! defaults
    do_kelm   = .true.
    fatmlndfrc = ' '
    fsurdat    = ' '
    flanduse_timeseries = ' '
    fsnowoptics = ' '
    fsnowaging  = ' '
    finidat     = ' '
    kelm_nrevsn = ' '
    kelm_check_boundary  = .false.
    kelm_stage2_snapshot = .false.
    kelm_check_soft_fail = .false.
    kelm_kernel_reports  = .false.
    use_top_solar_rad    = .false.
    use_finetop_rad      = .false.
    kelm_modal_aer       = .false.
    use_modified_infil   = .false.
    use_surfdata_soil_albedo = .false.
    kelm_hist_off        = .false.
    run_zero_weight_urban = .true.
    use_single_pft        = .false.
    fparamfile            = ' '
    kelm_do_albedo       = .true.
    albice               = (/ 0.60_r8, 0.40_r8 /)
    kelm_stomata_closed  = .false.
    kelm_do_photosynthesis = .true.
    kelm_use_hydrstress  = .false.
    kelm_co2_ppmv        = 284.7_r8
    kelm_co2_type        = 'constant'
    kelm_hist_fincl      = ' '
    kelm_hist_fincl2     = ' '
    kelm_hist_empty_htapes = .false.
    kelm_hist_nhtfrq     = 0
    kelm_hist_mfilt      = 1
    kelm_timer_level     = 0
    kelm_use_bgc         = .false.
    fsoilordercon        = ' '
    spinup_state         = 0
    nyears_ad_carbon_only = 0
    spinup_mortality_factor = 1._r8
    kelm_bgc_params_dump = ' '
    kelm_use_crop        = .false.
    irrigate             = .false.
    kelm_crop_skip_zero_weight = .false.

    nlfilename = "lnd_in" // trim(inst_suffix)

    inquire (file = trim(nlfilename), exist = lexist)
    if ( .not. lexist ) then
       write(logunit,*) subname//' ERROR: namelist file does NOT exist: '//trim(nlfilename)
       call shr_sys_abort(subname//' ERROR: '//trim(nlfilename)//' does not exist')
    end if

    if (masterproc) then
       unitn = shr_file_getunit()
       write(logunit,*) 'Read in kelm_inparm namelist from: ', trim(nlfilename)
       open( unitn, file=trim(nlfilename), status='old', iostat=ier )
       if (ier /= 0) call shr_sys_abort(subname//' ERROR opening '//trim(nlfilename))

       call shr_nl_find_group_name(unitn, 'kelm_inparm', status=ier)
       if (ier /= 0) then
          call shr_sys_abort(subname//' ERROR: kelm_inparm group not found in '//trim(nlfilename))
       end if

       read(unitn, kelm_inparm, iostat=ier)
       if (ier /= 0) then
          call shr_sys_abort(subname//' ERROR reading kelm_inparm from '//trim(nlfilename))
       end if

       close(unitn)
       call shr_file_freeunit(unitn)
    end if

    call mpi_bcast (do_kelm  , 1                , MPI_LOGICAL  , 0, mpicom_lnd, ier)
    call mpi_bcast (fatmlndfrc, len(fatmlndfrc)  , MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (fsurdat   , len(fsurdat)     , MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (flanduse_timeseries, len(flanduse_timeseries), MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (fsnowoptics, len(fsnowoptics) , MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (fsnowaging , len(fsnowaging)  , MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (finidat    , len(finidat)     , MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_nrevsn, len(kelm_nrevsn), MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_check_boundary , 1      , MPI_LOGICAL  , 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_stage2_snapshot, 1      , MPI_LOGICAL  , 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_check_soft_fail, 1      , MPI_LOGICAL  , 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_kernel_reports , 1      , MPI_LOGICAL  , 0, mpicom_lnd, ier)
    call mpi_bcast (fparamfile   , len(fparamfile)   , MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_hist_fincl, len(kelm_hist_fincl), MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_hist_fincl2, len(kelm_hist_fincl2), MPI_CHARACTER, 0, mpicom_lnd, ier)
    ! These four went unbroadcast until 2026-10-04: every rank but 0 ran with
    ! albedo and photosynthesis OFF. Every namelist member needs a line here.
    call mpi_bcast (kelm_do_albedo        , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (albice                , 2, MPI_REAL8  , 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_stomata_closed   , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_do_photosynthesis, 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_use_hydrstress   , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_co2_ppmv         , 1, MPI_REAL8  , 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_co2_type, len(kelm_co2_type), MPI_CHARACTER, 0, mpicom_lnd, ier)
    if (trim(kelm_co2_type) /= 'constant' .and. trim(kelm_co2_type) /= 'diagnostic') then
       call shr_sys_abort(subname//"ERROR: kelm_co2_type must be 'constant' or 'diagnostic', not '"// &
            trim(kelm_co2_type)//"'")
    end if
    call mpi_bcast (kelm_timer_level      , 1, MPI_INTEGER, 0, mpicom_lnd, ier)
    call mpi_bcast (use_top_solar_rad     , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (use_finetop_rad       , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_modal_aer        , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (use_modified_infil    , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (use_surfdata_soil_albedo, 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (run_zero_weight_urban , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (use_single_pft        , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    ! An ELM finidat carries every natpft patch; kELM's finidat mapping has
    ! not been checked against a one-patch subgrid, so allow only cold starts.
    if (use_single_pft .and. len_trim(finidat) > 0) then
       call shr_sys_abort(subname//' ERROR: use_single_pft needs a cold start (finidat = '''')')
    end if
    call mpi_bcast (kelm_hist_off         , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_hist_empty_htapes, 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_hist_nhtfrq      , 1, MPI_INTEGER, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_hist_mfilt       , 1, MPI_INTEGER, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_use_bgc          , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (fsoilordercon, len(fsoilordercon), MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (spinup_state          , 1, MPI_INTEGER, 0, mpicom_lnd, ier)
    call mpi_bcast (nyears_ad_carbon_only , 1, MPI_INTEGER, 0, mpicom_lnd, ier)
    call mpi_bcast (spinup_mortality_factor, 1, MPI_REAL8 , 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_bgc_params_dump, len(kelm_bgc_params_dump), MPI_CHARACTER, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_use_crop         , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (irrigate              , 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    call mpi_bcast (kelm_crop_skip_zero_weight, 1, MPI_LOGICAL, 0, mpicom_lnd, ier)
    if (kelm_use_hydrstress .and. .not. kelm_do_photosynthesis) &
       call shr_sys_abort(subname//' ERROR: kelm_use_hydrstress needs kelm_do_photosynthesis')
    ! Not tested with prognostic crops: ELM has no such compset.
    if (kelm_use_hydrstress .and. kelm_use_crop) &
       call shr_sys_abort(subname//' ERROR: kelm_use_hydrstress is not supported with kelm_use_crop')
    if (kelm_use_crop .and. .not. kelm_use_bgc) &
       call shr_sys_abort(subname//' ERROR: kelm_use_crop needs kelm_use_bgc (as ELM use_crop needs use_cn)')
    if (irrigate .and. .not. kelm_use_crop) &
       call shr_sys_abort(subname//' ERROR: irrigate needs kelm_use_crop (as in ELM)')
    if (kelm_use_bgc) then
       ! The supported BGC configuration only (BGC plan §1.1a): abort otherwise.
       if (spinup_state /= 0 .and. spinup_state /= 1) &
          call shr_sys_abort(subname//' ERROR: spinup_state must be 0 or 1 (ELM spinup_state 2 is not supported)')
       if (nyears_ad_carbon_only /= 0) &
          call shr_sys_abort(subname//' ERROR: nyears_ad_carbon_only must be 0 in kELM BGC mode')
       if (len_trim(fsoilordercon) == 0 .or. len_trim(fparamfile) == 0 .or. len_trim(fsurdat) == 0) &
          call shr_sys_abort(subname//' ERROR: kelm_use_bgc needs fparamfile, fsoilordercon and fsurdat')
       if (use_single_pft) &
          call shr_sys_abort(subname//' ERROR: kelm_use_bgc does not support use_single_pft')
    end if
    if (len_trim(flanduse_timeseries) > 0) then
       if (len_trim(fsurdat) == 0) &
          call shr_sys_abort(subname//' ERROR: flanduse_timeseries needs fsurdat')
       if (use_single_pft) &
          call shr_sys_abort(subname//' ERROR: flanduse_timeseries is not supported with use_single_pft')
       ! A crop absent at init may gain area later, so every column must exist.
       if (kelm_use_crop .and. kelm_crop_skip_zero_weight) &
          call shr_sys_abort(subname//' ERROR: flanduse_timeseries is not supported with '// &
               'kelm_crop_skip_zero_weight')
    end if
    if (use_top_solar_rad .and. use_finetop_rad) then
       call shr_sys_abort(subname//' ERROR: use_finetop_rad and use_top_solar_rad '// &
            'cannot both be true (as in ELM)')
    end if

    if (masterproc) then
       write(logunit,*) ' '
       write(logunit,*) 'read from namelist:'
       write(logunit,*) '   do_kelm   = ', do_kelm
       write(logunit,*) '   fatmlndfrc = ', trim(fatmlndfrc)
       write(logunit,*) '   fsurdat    = ', trim(fsurdat)
       write(logunit,*) '   flanduse_timeseries = ', trim(flanduse_timeseries)
       write(logunit,*) '   kelm_check_boundary  = ', kelm_check_boundary
       write(logunit,*) '   kelm_stage2_snapshot = ', kelm_stage2_snapshot
       write(logunit,*) '   kelm_check_soft_fail = ', kelm_check_soft_fail
       write(logunit,*) '   kelm_kernel_reports  = ', kelm_kernel_reports
       write(logunit,*) '   kelm_do_albedo       = ', kelm_do_albedo
       write(logunit,*) '   albice               = ', albice
       write(logunit,*) '   kelm_do_photosynthesis = ', kelm_do_photosynthesis
       write(logunit,*) '   kelm_use_hydrstress    = ', kelm_use_hydrstress
       write(logunit,*) '   kelm_co2_type          = ', trim(kelm_co2_type)
       write(logunit,*) '   use_top_solar_rad      = ', use_top_solar_rad
       write(logunit,*) '   use_finetop_rad        = ', use_finetop_rad
       write(logunit,*) '   kelm_modal_aer         = ', kelm_modal_aer
       write(logunit,*) '   use_modified_infil     = ', use_modified_infil
       write(logunit,*) '   use_surfdata_soil_albedo = ', use_surfdata_soil_albedo
       write(logunit,*) '   run_zero_weight_urban  = ', run_zero_weight_urban
       write(logunit,*) '   use_single_pft         = ', use_single_pft
       write(logunit,*) '   kelm_hist_off          = ', kelm_hist_off
       write(logunit,*) '   fparamfile            = ', trim(fparamfile)
       write(logunit,*) '   fsnowoptics           = ', trim(fsnowoptics)
       write(logunit,*) '   fsnowaging            = ', trim(fsnowaging)
       write(logunit,*) '   kelm_hist_fincl      = ', trim(kelm_hist_fincl)
       write(logunit,*) '   kelm_hist_fincl2     = ', trim(kelm_hist_fincl2)
       write(logunit,*) '   kelm_hist_empty_htapes = ', kelm_hist_empty_htapes
       write(logunit,*) '   kelm_hist_nhtfrq     = ', kelm_hist_nhtfrq
       write(logunit,*) '   kelm_hist_mfilt      = ', kelm_hist_mfilt
       write(logunit,*) '   kelm_timer_level     = ', kelm_timer_level
       write(logunit,*) '   kelm_use_bgc         = ', kelm_use_bgc
       if (kelm_use_bgc) then
          write(logunit,*) '   fsoilordercon        = ', trim(fsoilordercon)
          write(logunit,*) '   spinup_state         = ', spinup_state
          write(logunit,*) '   nyears_ad_carbon_only = ', nyears_ad_carbon_only
          write(logunit,*) '   spinup_mortality_factor = ', spinup_mortality_factor
          write(logunit,*) '   kelm_bgc_params_dump = ', trim(kelm_bgc_params_dump)
          write(logunit,*) '   kelm_use_crop        = ', kelm_use_crop
          write(logunit,*) '   irrigate             = ', irrigate
          write(logunit,*) '   kelm_crop_skip_zero_weight = ', kelm_crop_skip_zero_weight
       end if
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_read_namelist

  !-----------------------------------------------------------------------
  subroutine kelm_init(logunit, hist_year, month, day, tod)
    !
    ! !DESCRIPTION:
    ! Initialize kELM: read the land domain and build the round-robin
    ! decomposition of the global grid.
    !
    implicit none
    !
    integer, intent(in) :: logunit, hist_year, month, day
    integer, intent(in), optional :: tod       ! seconds of the day; transient land use needs it
    !
    integer :: i, n, k
    integer :: num_cells_grid                  ! ni*nj, including non-land cells
    integer :: ierr_kelm                      ! kELM C API status
    integer :: n_nat_col, n_nat_patch, n_urb_lun
    integer :: n_crop_c = 0, n_crop_p = 0
    integer :: nfail_maps
    integer, allocatable :: land_ids(:)        ! global grid IDs of the active land cells
    character(len=*), parameter :: subname = '(kelm_init) '

    if (masterproc) then
       ! ELM's opening line (elm_initializeMod.F90); kELM's closing pair,
       ! "Successfully initialized the land model", is in lnd_init_mct.
       write(logunit,*)
       write(logunit,*) 'Attempting to initialize the land model .....'
       write(logunit,*)
       call shr_sys_flush(logunit)
    end if

    if (len_trim(fatmlndfrc) == 0) then
       call shr_sys_abort(subname//' ERROR: fatmlndfrc is not set in lnd_in')
    end if

    ! ---- global grid, read on every rank ----
    call kelm_pio_init(inst_name)
    call kelm_read_domain(logunit, fatmlndfrc, nlon_g, nlat_g, &
                           lonc_g, latc_g, areac_g, maskc_g, fracc_g)

    num_cells_grid = nlon_g * nlat_g

    ! ---- count total land gridcells ----
    ! Only cells with mask == 1 are active land, exactly as ELM counts numg in
    ! components/elm/src/main/decompInitMod.F90. Ocean cells carry mask == 0 and
    ! frac == 0 and take no part in the land decomposition.
    num_cells_global = 0
    do n = 1, num_cells_grid
       if (nint(maskc_g(n)) == 1) num_cells_global = num_cells_global + 1
    end do

    if (num_cells_global == 0) then
       call shr_sys_abort(subname//' ERROR: no active land cells (mask==1) in '//trim(fatmlndfrc))
    end if

    ! global grid IDs of the active land cells, in ascending order
    allocate(land_ids(num_cells_global))
    k = 0
    do n = 1, num_cells_grid
       if (nint(maskc_g(n)) == 1) then
          k = k + 1
          land_ids(k) = n
       end if
    end do

    ! Perf mode: the active cells just counted are the sources; the
    ! decomposition below deals kelm_perf_ncells virtual cells instead.
    if (kelm_perf_ncells > 0) then
       if (len_trim(finidat) > 0) then
          call shr_sys_abort(subname//' ERROR: perf mode is a cold start; '// &
               'finidat must be blank (its column/pft counts are per file)')
       end if
       kelm_perf_nsrc  = num_cells_global
       num_cells_global = kelm_perf_ncells
       if (masterproc) then
          write(logunit,*) subname,'PERF MODE: ',num_cells_global, &
                           ' virtual cells replicating ',kelm_perf_nsrc,' source cells'
       end if
    end if

    if (npes > num_cells_global) then
       write(logunit,*) subname,'ERROR: number of processes exceeds number of ', &
                        'land grid cells ',npes,num_cells_global
       call shr_sys_abort(subname//' ERROR: more MPI ranks than active land cells')
    end if

    ! ---- round-robin decomposition over the active land cells ----
    ! Rank iam owns the iam+1, iam+1+npes, iam+1+2*npes, ... land cells. Note the
    ! IDs stored are global *grid* IDs (indices into the ni*nj arrays), which is
    ! what the gsMap and the domain both need: the gsMap global size stays ni*nj
    ! so it matches the atm grid, which the coupler requires when the atm and lnd
    ! grids are the same (see seq_domain_mct.F90).
    num_cells_owned = num_cells_global / npes
    if (iam < mod(num_cells_global, npes)) num_cells_owned = num_cells_owned + 1

    allocate(natural_id_cells_owned(num_cells_owned))
    if (kelm_perf_ncells > 0) then
       allocate(kelm_perf_src_owned(num_cells_owned))
       do i = 1, num_cells_owned
          kelm_perf_src_owned(i) = mod(iam + (i-1)*npes, kelm_perf_nsrc) + 1
          natural_id_cells_owned(i) = land_ids(kelm_perf_src_owned(i))
       end do
    else
       do i = 1, num_cells_owned
          natural_id_cells_owned(i) = land_ids(iam + 1 + (i-1)*npes)
       end do
    end if

    deallocate(land_ids)

    if (masterproc) then
       write(logunit,*) subname,'grid cells = ',num_cells_grid, &
                        ' active land cells = ',num_cells_global
    end if
    write(logunit,*) subname,'rank ',iam,' owns ',num_cells_owned, &
                     ' of ',num_cells_global,' active land cells'
    call shr_sys_flush(logunit)

    nstep = -1

    ! Per-timestep atmospheric forcing lives at gridcell level, so it is sized
    ! from the decomposition and does not depend on the surface dataset.
    ! Per-cell centres for the solar zenith angle. Gathered here rather than
    ! looked up per step: the decomposition does not change.
    allocate(cell_lat(num_cells_owned), cell_lon(num_cells_owned))
    do i = 1, num_cells_owned
       cell_lat(i) = latc_g(natural_id_cells_owned(i))
       cell_lon(i) = lonc_g(natural_id_cells_owned(i))
    end do

    call kelm_forcing_init(num_cells_owned, co2_from_cpl=(trim(kelm_co2_type) == 'diagnostic'))

    !-----------------------------------------------------------------------
    ! Surface dataset.
    !
    ! Optional for now: without it kELM still has a decomposition and a domain,
    ! which is all Stage 1 needed, so a case with no fsurdat stays runnable
    ! rather than aborting. It becomes mandatory once subgrid construction
    ! depends on it.
    !-----------------------------------------------------------------------
    ! The PFT set (crop plan C2): which PFTs exist and which are crops, from
    ! the paramfile, before the surface data and subgrid that depend on it.
    if (len_trim(fparamfile) > 0) then
       call kelm_pftvarcon_init(logunit, fparamfile, kelm_use_crop)
       ! ELM: create_crop_landunit = use_crop (namelist default), with
       ! elm_varpar's CFT bounds.
       create_crop_landunit  = kelm_use_crop
       crop_skip_zero_weight = kelm_crop_skip_zero_weight
       sg_cft_lb = pftset%cft_lb
       sg_cft_ub = pftset%cft_ub
       if (.not. kelm_use_crop) sg_cft_ub = sg_cft_lb - 1
    else if (kelm_use_bgc) then
       call shr_sys_abort(subname//' ERROR: BGC mode needs fparamfile')
    end if

    if (len_trim(fsurdat) > 0) then
       call kelm_t_start('kelm_read_surfdata')
       call kelm_read_surfdata(logunit, fsurdat, num_cells_grid, &
                                natural_id_cells_owned, kelm_perf_ncells == 0, &
                                read_top=use_top_solar_rad, &
                                read_finetop=use_finetop_rad, &
                                read_soil_albedo=use_surfdata_soil_albedo, &
                                read_pft_type=use_single_pft)
       if (kelm_use_bgc) call kelm_read_surfdata_bgc(logunit, fsurdat, natural_id_cells_owned)
       if (kelm_use_crop) then
          call kelm_read_surfdata_crop(logunit, fsurdat, natural_id_cells_owned)
          call kelm_crop_weights_init(logunit, irrigate, num_cells_owned, pct_cft, nfert_cft, pfert_cft)
       end if
       call kelm_t_stop('kelm_read_surfdata')
       call kelm_report_composition(logunit)
       call kelm_build_subgrid(logunit, num_cells_owned)
       if (kelm_use_crop) then
          call kelm_report_crop_subgrid(logunit)
       end if
       if (len_trim(flanduse_timeseries) > 0) then
          if (.not. present(tod)) call shr_sys_abort(subname//' ERROR: transient land use needs tod')
          call kelm_dynpft_init(logunit, flanduse_timeseries, num_cells_grid, &
                                natural_id_cells_owned, hist_year, month, day, tod, kelm_use_bgc)
          if (kelm_use_crop) &
               call kelm_dyncrop_init(logunit, flanduse_timeseries, num_cells_grid, &
                                      natural_id_cells_owned, hist_year, month, day, tod)
       end if
       ! ELM's subgrid summary (decompInitMod.F90), for the lines kELM has:
       ! no topounits, cohorts, clumps or per-level gsMaps.
       if (masterproc) then
          write(logunit,*)
          write(logunit,*)' Surface Grid Characteristics'
          write(logunit,*)'   longitude points          = ',nlon_g
          write(logunit,*)'   latitude points           = ',nlat_g
          write(logunit,*)'   total number of gridcells = ',num_cells_global
          write(logunit,*)'   total number of landunits = ',num_landunits_global
          write(logunit,*)'   total number of columns   = ',num_columns_global
          write(logunit,*)'   total number of pfts      = ',num_patches_global
          write(logunit,*)
          call shr_sys_flush(logunit)
       end if
       call kelm_surface_state_init(logunit, month, day)
       call kelm_build_filters(logunit, num_cells_owned)
       if (kelm_stage2_snapshot .and. kelm_perf_ncells == 0) then
          call kelm_write_init_snapshot(logunit, month, day, natural_id_cells_owned)
       end if
    else
       if (masterproc) then
          write(logunit,*) subname,'no fsurdat in lnd_in; no surface dataset read'
          call shr_sys_flush(logunit)
       end if
    end if

    !-----------------------------------------------------------------------
    ! Bring up the Kokkos runtime and create the kELM model object.
    !-----------------------------------------------------------------------
    call kELMKokkosInitialize()

    if (masterproc) then
       write(logunit,*) subname,'Kokkos configuration:'
       call shr_sys_flush(logunit)
       call kELMKokkosPrintConfiguration()
       call shr_sys_flush(logunit)
    end if

    ! Counts come from the subgrid once there is one. Without a surface dataset
    ! there is no subgrid, so fall back to the Stage 1 placeholder rather than
    ! failing -- a domain-only case stays runnable.
    if (subgrid_built) then
       call kelm_count_for_create(n_nat_col, n_nat_patch, n_urb_lun)
    else
       n_nat_col   = num_cells_owned
       n_nat_patch = num_cells_owned
       n_urb_lun   = 0
    end if

    call kELMCreate(n_nat_col, n_nat_patch, n_urb_lun, kelm_state, ierr_kelm)
    if (ierr_kelm /= KELM_SUCCESS) then
       write(logunit,*) subname,'kELMCreate failed with status ',ierr_kelm
       call shr_sys_abort(subname//' ERROR: kELMCreate failed')
    end if
    kelm_state_created = .true.
    ! The cell-level container (forcing, derived quantities, statics) that
    ! every surface reads, before any surface is seeded.
    call kELMAllocateCells(kelm_state, num_cells_owned, ierr_kelm)
    if (ierr_kelm /= KELM_SUCCESS) call shr_sys_abort(subname//' ERROR: kELMAllocateCells failed')
    ! BGC mode: the BGC containers over the natural columns and patches, with
    ! ELM's extents for the supported configuration (use_vertsoilc:
    ! nlevdecomp = nlevsoi = 10, nlevdecomp_full = nlevgrnd = 15; the CN
    ! cascade's 8 pools and 9 transitions). Before history registers fields.
    if (kelm_use_bgc) then
       ! The BGC parameter tables hold every paramfile PFT.
       call kELMSetNumPft(kelm_state, pftset%npft, ierr_kelm)
       if (ierr_kelm /= KELM_SUCCESS) call shr_sys_abort(subname//' ERROR: kELMSetNumPft failed')
       call kELMAllocateBgc(kelm_state, bgc_nlevdecomp, bgc_nlevdecomp_full, bgc_npools, bgc_ntrans, ierr_kelm)
       if (ierr_kelm /= KELM_SUCCESS) call shr_sys_abort(subname//' ERROR: kELMAllocateBgc failed')
    end if
    ! The crop surface (crop plan C4): one column and patch per CFT per crop
    ! landunit, after BGC (ELM's use_crop needs use_cn).
    if (kelm_use_crop) then
       call kelm_count_crop(n_crop_c, n_crop_p)
       call kELMAllocateCrop(kelm_state, n_crop_c, n_crop_p, ierr_kelm)
       if (ierr_kelm /= KELM_SUCCESS) call shr_sys_abort(subname//' ERROR: kELMAllocateCrop failed')
       write(logunit,*) subname,'rank ',iam,' crop surface: ',n_crop_c,' columns ',n_crop_p,' patches'
    end if

    write(logunit,*) subname,'rank ',iam,' created kELM object: natural ', &
                     n_nat_col,' columns ',n_nat_patch,' patches, urban ', &
                     n_urb_lun,' landunits'
    call shr_sys_flush(logunit)

    !-----------------------------------------------------------------------
    ! Stage 3: build the packed Fortran<->Kokkos maps and push the one piece
    ! of topology the kernels dereference.
    !
    ! The maps are built by their own pass over the subgrid, so their extents
    ! are an INDEPENDENT count from the one kELMCreate was given. Requiring
    ! the two to agree is the check that matters: a setter whose length
    ! disagrees with the allocated view is rejected and leaves that view at
    ! zero (STATUS.md E.1), which is silent, so it must be impossible by
    ! construction rather than caught downstream.
    !-----------------------------------------------------------------------
    if (subgrid_built) then
       call kelm_kokkos_state_init(logunit)

       if (n_kokkos_col /= n_nat_col .or. n_kokkos_patch /= n_nat_patch .or. &
           n_kokkos_urb /= n_urb_lun) then
          write(logunit,*) subname,'ERROR: packed map extents ',n_kokkos_col, &
               n_kokkos_patch, n_kokkos_urb,' disagree with kELMCreate ', &
               n_nat_col, n_nat_patch, n_urb_lun
          call shr_sys_abort(subname//' ERROR: packed map extents disagree with kELMCreate')
       end if

       ! Semantics before plumbing: the invariant check needs no Kokkos, so
       ! run it before anything is pushed across the boundary. A map that is
       ! wrong about which entity is which should fail here, not survive to be
       ! round-tripped consistently by kelm_kokkos_verify_maps at step 1.
       call kelm_kokkos_check_map_invariants(logunit, nfail_maps)
       if (nfail_maps /= 0) then
          call shr_sys_abort(subname//' ERROR: packed map invariants violated')
       end if
       if (transient_pft) call kelm_dynpft_push(kelm_state)

       if (kelm_use_crop) then
          ! The crop surface's packed maps against what kELMAllocateCrop was
          ! given (two independent counts, as for natural above).
          if (n_crop_col /= n_crop_c .or. n_crop_patch /= n_crop_p) then
             write(logunit,*) subname,'ERROR: crop map extents ',n_crop_col,n_crop_patch, &
                  ' disagree with kELMAllocateCrop ',n_crop_c,n_crop_p
             call shr_sys_abort(subname//' ERROR: crop map extents disagree with kELMAllocateCrop')
          end if
       end if

       ! History's activation (kelm_hist_init) needs col_npfts/col_pfti/wtcol
       ! for its PATCH_TO_COL sum(wtcol)==1 check -- those are NOT seeded here
       ! (checked directly: kelmSoilKernelMod.F90 is the only place
       ! kELMSetColNpfts/ColPfti/Wtcol are ever called, from
       ! kelm_soil_kernel_init, which kelm_run's first step calls). So
       ! kelm_hist_init itself is deferred to there -- see kelm_run, right
       ! after the soil-kernel bring-up block. Interval start is recorded now.
       kelm_hist_start_year  = hist_year
       kelm_hist_start_month = month
       kelm_hist_start_day   = day

       call kelm_kokkos_seed_topology(kelm_state, logunit)
       ! The natural columns' cell index (and cell lat/lon) must be on the
       ! device before lnd_comp_mct's init lnd2atm pull: Lnd2AtmFinetop
       ! scatters each column's FIRE and albedo to its cell through it. Left
       ! to the first kelm_run, the map was all zeros at that pull, every
       ! column wrote cell 0 at once (last writer wins, so GPU runs were not
       ! repeatable), and every other cell's l2a_lwup started at 0.
       call kelm_kokkos_push_latlon(kelm_state, cell_lat, cell_lon, logunit)
       call kelm_kokkos_seed_state(kelm_state, logunit)
       call kelm_kokkos_seed_canopy_hydrology(kelm_state, logunit)
       if (use_top_solar_rad) call kelm_kokkos_push_top_solar_rad(kelm_state, logunit)
       if (use_finetop_rad)   call kelm_kokkos_push_finetop_rad(kelm_state, logunit)
       if (use_modified_infil) call kelm_kokkos_set_modified_infil(kelm_state, logunit)
       call kelm_kokkos_seed_albedo(kelm_state, logunit)

       ! Constant for the whole run, so seeded once here rather than per step.
       if (kelm_stomata_closed) then
          call kelm_kokkos_seed_stomata_closed(kelm_state, logunit)
       end if

       ! Soil hydraulic properties: derived from surfdata texture here, then
       ! pushed. Eight kernels read these, and none of them can run until
       ! they are real rather than zero.
       call kelm_soil_prop_init(logunit, kelm_use_hydrstress)
       call kelm_kokkos_seed_soil_properties(kelm_state, logunit)
       ! The lake surface (plan Stage 6.5): after the soil grid, which it
       ! shares, and the packed natural maps, through which it reads forcing.
       call kelm_lake_init(kelm_state, logunit)
       ! The urban surface's time-constant parameters (plan Stage 6.7, U1).
       call kelm_urban_init(kelm_state, logunit)
       ! The glacier surface (glacier plan, G4): after lake and urban, which
       ! push the natural landunit weights history starts from when they
       ! exist. albice is kelm_inparm's (default: ELM's lnd_in default).
       call kelm_glacier_init(kelm_state, logunit, lake_built, urban_built, albice)

       call kelm_kokkos_set_modal_aer(kelm_state, kelm_modal_aer, logunit)

       ! SNICAR lookup tables. Pushed once; nothing crosses per step. Both
       ! files must be given -- with either blank, snow albedo stays at the
       ! cold-start constant and SnowAge_grain is a no-op, which is how kELM
       ! behaved before SNICAR was ported.
       if (len_trim(fsnowoptics) > 0 .and. len_trim(fsnowaging) > 0) then
          call kelm_snicar_read(fsnowoptics, fsnowaging, logunit, kelm_modal_aer)
          call kelm_kokkos_push_snicar_tables(kelm_state, logunit)
       else if (masterproc) then
          write(logunit,*) '(kelm_init) SNICAR tables not given; snow albedo '// &
               'held at the cold-start constant and grain aging disabled'
       end if

       ! Root profile. Needs the PFT parameters and the soil grid, so it comes
       ! after both. btran itself is per-step and is computed in kelm_run.
       if (len_trim(fparamfile) > 0) then
          call kelm_read_pftcon(logunit, fparamfile, kelm_use_hydrstress)
          call kelm_kokkos_seed_pftpar(kelm_state, logunit)
          call kelm_root_init(logunit)
       end if

       ! BGC parameters (B7c): after the soil grid (zsoi) and the PFT table.
       if (kelm_use_bgc) then
          block
            type(kelm_bgc_settings_t) :: bgc_set
            bgc_set%spinup_state = spinup_state
            bgc_set%spinup_mortality_factor = spinup_mortality_factor
            call kelm_bgc_params_push(kelm_state, logunit, fparamfile, fsoilordercon, bgc_set, &
                                      kelm_bgc_params_dump)
          end block
          call kelm_bgc_push_surface(kelm_state, logunit)
       end if

       ! Photosynthesis. Needs the PFT parameters, and needs SurfaceAlbedo to
       ! be running because vcmaxcint is its output -- both checked here so a
       ! misconfiguration names itself instead of surfacing as a zero
       ! stomatal resistance, which is a legal number and looks like an
       ! answer.
       if (kelm_do_photosynthesis) then
          if (len_trim(fparamfile) == 0) then
             call shr_sys_abort(subname//' ERROR: kelm_do_photosynthesis '// &
                  'requires fparamfile')
          end if
          if (.not. kelm_do_albedo) then
             call shr_sys_abort(subname//' ERROR: kelm_do_photosynthesis '// &
                  'requires kelm_do_albedo -- vcmaxcintsun/sha are '// &
                  'SurfaceAlbedo outputs and nothing else computes them')
          end if
          ! Before the finidat and restart reads and the history activation,
          ! all of which see plant hydraulics' state.
          if (kelm_use_hydrstress) call kelm_hydrstress_init(kelm_state, logunit)
          ! The rest waits for the first step: kelm_photosyn_init needs
          ! dtime to size the 10-day running mean, and dtime is an argument to
          ! kelm_run, not to init. Same reason the soil kernel surface is
          ! built on step one.
       end if

       ! finidat LAST among the seeding, so it overwrites every cold-start
       ! value rather than racing them. The soil GRID is deliberately left to
       ! kelm_soil_prop_init above -- it is identical by construction and
       ! pushing it again would only add a way to get it wrong.
       if (len_trim(finidat) > 0) then
          call kelm_finidat_read(finidat, num_cells_global, cell_lat, cell_lon, logunit, &
                                 kelm_use_hydrstress)
          ! Soil-prop arrays FIRST: the first-step soil kernel init re-pushes
          ! from them, so seeding only the device would be undone one step in.
          call kelm_finidat_apply_soilprop(logunit)
          call kelm_kokkos_push_finidat(kelm_state, logunit, bgc=kelm_use_bgc)
          if (kelm_use_hydrstress) call kelm_hydrstress_apply_finidat(kelm_state, logunit)
          ! Lake, then urban state (U8 probe).
          call kelm_lake_apply_finidat(kelm_state, logunit)
          call kelm_urban_apply_finidat(kelm_state, logunit)
          ! Glacier state (glacier plan, identical-IC probes).
          call kelm_glacier_apply_finidat(kelm_state, logunit)
          ! BGC state (B7e), by name from the same file. The validation dump
          ! rides on kelm_bgc_params_dump (<it>.finidat).
          if (kelm_use_bgc) then
             if (len_trim(kelm_bgc_params_dump) > 0) then
                call kelm_bgc_apply_finidat(kelm_state, finidat, spinup_state, logunit, &
                                            trim(kelm_bgc_params_dump)//'.finidat')
             else
                call kelm_bgc_apply_finidat(kelm_state, finidat, spinup_state, logunit, ' ')
             end if
          end if
       else if (kelm_use_bgc) then
          ! No finidat: ELM's InitCold state. A continue or branch run
          ! overwrites it from the kELM restart on the first step.
          if (len_trim(kelm_bgc_params_dump) > 0) then
             call kelm_bgc_cold_start(kelm_state, spinup_state, logunit, trim(kelm_bgc_params_dump)//'.cold')
          else
             call kelm_bgc_cold_start(kelm_state, spinup_state, logunit, ' ')
          end if
       end if

       ! The crop surface (crop plan C5, option (a)): the natural seeding
       ! above, rerun with the crop surface selected. Selection swaps the
       ! library's natural containers with crop's and this host's packed
       ! natural maps with the crop maps, so every routine below writes crop
       ! columns and patches unchanged. Global settings they also push (PFT
       ! tables, flags, cell lat/lon) are the same values again.
       if (kelm_use_crop .and. n_crop_col > 0) then
          call kelm_kokkos_select_soil_surface(kelm_state, 1)
          call kelm_kokkos_seed_topology(kelm_state, logunit)
          call kelm_kokkos_push_latlon(kelm_state, cell_lat, cell_lon, logunit)
          call kelm_kokkos_seed_state(kelm_state, logunit)
          call kelm_kokkos_seed_canopy_hydrology(kelm_state, logunit)
          call kelm_kokkos_seed_albedo(kelm_state, logunit)
          if (kelm_stomata_closed) call kelm_kokkos_seed_stomata_closed(kelm_state, logunit)
          call kelm_kokkos_seed_soil_properties(kelm_state, logunit)
          if (len_trim(fparamfile) > 0) call kelm_kokkos_seed_pftpar(kelm_state, logunit)
          if (kelm_use_bgc) call kelm_bgc_push_surface(kelm_state, logunit)
          ! The canopy hand-off zeroes frac_veg_nosno on inactive patches;
          ! natural gets the mask with its monthly phenology, crop has none.
          call kelm_kokkos_push_phen_active(kelm_state, logunit)
          call kelm_kokkos_push_crop_irrigation(kelm_state, cell_lon, irrigate, logunit)
          if (kelm_use_bgc) call kelm_kokkos_push_crop_phenology(kelm_state, logunit)
          if (len_trim(finidat) > 0) then
             call kelm_kokkos_push_finidat(kelm_state, logunit, bgc=kelm_use_bgc)
             if (kelm_use_bgc) then
                call kelm_bgc_apply_finidat(kelm_state, finidat, spinup_state, logunit, ' ')
                call kelm_crop_apply_finidat(kelm_state, finidat, logunit)
             end if
          else if (kelm_use_bgc) then
             call kelm_bgc_cold_start(kelm_state, spinup_state, logunit, ' ')
             call kelm_crop_cold_start(kelm_state, logunit)
          end if
          call kelm_kokkos_select_soil_surface(kelm_state, 0)
          ! From here the library's step (and its forcing gather) runs every
          ! soil stage on crop after natural. The first-step builds that
          ! need dtime get their crop pass in kelm_run (crop_first_step).
          call kELMSetCropStepActive(kelm_state, .true., ierr_kelm)
          if (ierr_kelm /= KELM_SUCCESS) call shr_sys_abort(subname//' ERROR: kELMSetCropStepActive')
          ! Crop in the history and lnd2atm cell means. The natural
          ! landunit weights they start from are pushed by lake, urban or
          ! glacier init; push them here when none of those ran.
          if (.not. (lake_built .or. urban_built .or. glacier_built)) call push_natural_hist_weights()
          call kelm_kokkos_push_crop_hist_weights(kelm_state, logunit)
          if (transient_crop) call kelm_dyncrop_push(kelm_state, logunit)
       end if
       if (kelm_use_crop) then   ! every rank: the history file is collective
          call kELMHistoryRegisterCropFields(kelm_state, ierr_kelm)
          if (ierr_kelm /= KELM_SUCCESS) call shr_sys_abort(subname//' ERROR: kELMHistoryRegisterCropFields')
       end if

       ! Every kernel runs; there is no namelist switch. The library can
       ! still run a chosen subset -- kelm_kernels_parse takes a list of
       ! names -- for kernel-by-kernel checks against ELM. Activated after
       ! seeding, so a blocked kernel's abort names a prerequisite that
       ! genuinely could not be met rather than one not yet met at this point.
       !
       ! fparamfile is required: without it the per-patch PFT parameters are
       ! never seeded, and zero is a legal value that turns into NaN several
       ! kernels later (dleaf = 0 makes CanopyFluxes' rb zero).
       if (len_trim(fparamfile) == 0) then
          call shr_sys_abort(subname//' ERROR: fparamfile is not set; the '// &
               'kELM kernels need the PFT parameters')
       end if
       call kelm_kernels_activate_all(logunit)

       ! The five soil/hydrology kernels' surface is NOT built here. It needs
       ! the coupling timestep, and kelm_init does not have it -- dt is an
       ! argument to kelm_run. Built on the first step instead; see there.
    end if



    !-----------------------------------------------------------------------
    ! Diagnostic trace. Writes ELM's own ELMDIAG1 format so a free-running
    ! kELM run can be diffed against elm_diagnostics.bin with the existing
    ! tooling. Off unless KELM_DIAG is set in the environment.
    !-----------------------------------------------------------------------
    block
      character(len=256) :: diag_path
      integer :: dlen
      call get_environment_variable('KELM_DIAG', diag_path, dlen)
      if (dlen > 0) then
         call kelm_diag_init(trim(diag_path), .true.)
         call kelm_diag_write_maps()
         call kelm_urban_diag_dump()
         call kelm_diag_flush()
         if (masterproc) write(logunit,*) 'kELM: diagnostics -> ',trim(diag_path)
      end if
    end block

  end subroutine kelm_init

  !-----------------------------------------------------------------------
  subroutine kelm_count_for_create(n_nat_col, n_nat_patch, n_urb_lun)
    use kelmSubgridMod, only : num_patches, patch_column
    !
    ! !DESCRIPTION:
    ! Translate the subgrid into the three counts kELMCreate wants.
    !
    ! kELM's C++ side is organised per surface type, not as one flat begc:endc
    ! span, so it needs the natural-vegetation columns and patches and the urban
    ! landunit count -- not the totals. Lake and glacier are carried by the
    ! subgrid but are not part of this call: lake state is allocated separately
    ! (kELMAllocateLakeState) and glacier has no kernels at all.
    !
    implicit none
    !
    integer, intent(out) :: n_nat_col, n_nat_patch, n_urb_lun
    !
    integer :: l, p

    n_nat_col = 0; n_nat_patch = 0; n_urb_lun = 0

    do l = 1, num_landunits
       select case (lun_itype(l))
       case (istsoil)
          n_nat_col = n_nat_col + 1
       case (isturb_tbd, isturb_hd, isturb_md)
          n_urb_lun = n_urb_lun + 1
       end select
    end do

    ! Patches on natural-vegetation columns. Counted from the column side so it
    ! stays correct if a landunit ever gets more than one column.
    do p = 1, num_patches
       if (lun_itype(col_landunit(patch_column(p))) == istsoil) then
          n_nat_patch = n_nat_patch + 1
       end if
    end do

    ! kELMCreate rejects zero natural columns or patches. Every gridcell gets a
    ! natural-vegetation landunit, so this can only happen with no cells at all,
    ! which kelm_init already rules out.
    if (n_nat_col <= 0 .or. n_nat_patch <= 0) then
       call shr_sys_abort('(kelm_count_for_create) ERROR: no natural columns or patches')
    end if

  end subroutine kelm_count_for_create

  !-----------------------------------------------------------------------
  subroutine kelm_count_crop(n_crop_col_out, n_crop_patch_out)
    !
    ! The crop surface's extents for kELMAllocateCrop: columns and patches
    ! on crop landunits. Counted from the subgrid independently of
    ! kelm_kokkos_state_init's maps, and checked against them after.
    !
    use kelmSubgridMod, only : istcrop, patch_column
    implicit none
    integer, intent(out) :: n_crop_col_out, n_crop_patch_out
    integer :: c, p

    n_crop_col_out = 0; n_crop_patch_out = 0
    do c = 1, num_columns
       if (lun_itype(col_landunit(c)) == istcrop) n_crop_col_out = n_crop_col_out + 1
    end do
    do p = 1, num_patches
       if (lun_itype(col_landunit(patch_column(p))) == istcrop) n_crop_patch_out = n_crop_patch_out + 1
    end do
  end subroutine kelm_count_crop

  !-----------------------------------------------------------------------
  subroutine kelm_report_composition(logunit)
    !
    ! !DESCRIPTION:
    ! Summarize the subgrid composition just read, and check it is self
    ! consistent.
    !
    ! This is the first piece of the Stage 2 initialization comparison: what a
    ! cell is made of has to be right before anything is built on top of it. It
    ! is a summary only -- the per-cell dump that gets compared against ELM
    ! lands with subgrid construction itself.
    !
    implicit none
    !
    integer, intent(in) :: logunit
    !
    integer  :: i, n_nat, n_urb, n_lake, n_gla, n_wet, n_crop
    real(r8) :: total, worst
    real(r8), parameter :: pct_tol = 1.0e-6_r8   ! percentage points
    character(len=*), parameter :: subname = '(kelm_report_composition) '

    n_nat = 0; n_urb = 0; n_lake = 0; n_gla = 0; n_wet = 0; n_crop = 0
    worst = 0.0_r8

    do i = 1, num_cells_owned
       if (pct_natveg(i)  > 0.0_r8) n_nat  = n_nat  + 1
       if (pct_lake(i)    > 0.0_r8) n_lake = n_lake + 1
       if (pct_glacier(i) > 0.0_r8) n_gla  = n_gla  + 1
       if (pct_wetland(i) > 0.0_r8) n_wet  = n_wet  + 1
       if (pct_crop(i)    > 0.0_r8) n_crop = n_crop + 1
       if (sum(pct_urban(i,:)) > 0.0_r8) n_urb = n_urb + 1

       ! The landunit percentages partition the gridcell, so they must sum to
       ! 100. A cell that does not is a reading or indexing error -- most likely
       ! the wrong gridcell row -- and would otherwise surface much later as
       ! nonsensical subgrid weights.
       total = pct_natveg(i) + pct_crop(i) + pct_lake(i) + pct_wetland(i) &
             + pct_glacier(i) + sum(pct_urban(i,:))
       worst = max(worst, abs(total - 100.0_r8))
    end do

    write(logunit,*) subname,'rank ',iam,' cells with: natveg ',n_nat, &
                     ' urban ',n_urb,' lake ',n_lake,' glacier ',n_gla, &
                     ' wetland ',n_wet,' crop ',n_crop
    write(logunit,*) subname,'rank ',iam,' worst |sum(pct)-100| = ',worst
    call shr_sys_flush(logunit)

    if (worst > pct_tol) then
       write(logunit,*) subname,'ERROR: landunit percentages do not sum to 100'
       call shr_sys_abort(subname//' ERROR: inconsistent subgrid composition')
    end if

    ! Glacier: ELM's plain istice landunit, modelled by the glacier surface
    ! (kelmGlacierMod). Wetland and crop are not, and init aborts on them
    ! (kelm_hist_check_natveg_weight).
    if (n_gla > 0 .and. masterproc) then
       write(logunit,*) subname,n_gla,' cells have glacier area (istice, no MEC)'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_report_composition

  !-----------------------------------------------------------------------
  subroutine push_natural_hist_weights()
    !
    ! The natural landunit's weight on each cell, for the cell means, when no
    ! lake, urban or glacier init pushed it (crop plan C5: a natural+crop
    ! cell). No lake column.
    !
    use kelmSubgridMod    , only : num_landunits, lun_itype, lun_wtgcell, lun_gridcell, &
                                   col_landunit, istsoil
    use kelmKokkosStateMod, only : col_of_kcol
    use kelm_mod          , only : kELMHistorySetLandunitWeights
    implicit none
    integer :: kc, l, ierr
    integer , allocatable :: lake_of(:)
    real(r8), allocatable :: wn(:), wl(:), wn_cell(:)
    allocate(lake_of(n_kokkos_col), wn(n_kokkos_col), wl(n_kokkos_col), &
             wn_cell(maxval(lun_gridcell(1:num_landunits))))
    wn_cell = 0._r8
    do l = 1, num_landunits
       if (lun_itype(l) == istsoil) wn_cell(lun_gridcell(l)) = lun_wtgcell(l)
    end do
    do kc = 1, n_kokkos_col
       wn(kc) = wn_cell(lun_gridcell(col_landunit(col_of_kcol(kc))))
    end do
    lake_of = -1; wl = 0._r8
    call kELMHistorySetLandunitWeights(kelm_state, lake_of, wn, wl, n_kokkos_col, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(push_natural_hist_weights) ERROR: kELMHistorySetLandunitWeights')
    deallocate(lake_of, wn, wl, wn_cell)
  end subroutine push_natural_hist_weights

  !-----------------------------------------------------------------------
  subroutine crop_first_step(dtime, logunit)
    !
    ! The crop pass of the first step's lazy builds (crop plan C5, option
    ! (a)): root statics, the soil-kernel surface and photosynthesis, rerun
    ! with the crop surface selected, once each has been built for natural.
    ! Called where natural's are -- before a restart read, so the read
    ! overwrites crop's too, and before the first step.
    !
    implicit none
    real(r8), intent(in) :: dtime
    integer , intent(in) :: logunit
    character(len=*), parameter :: subname = '(crop_first_step) '

    if (crop_first_step_done) return
    if (.not. (kelm_use_crop .and. kokkos_state_built)) return
    if (n_crop_col <= 0) return
    call kelm_kokkos_select_soil_surface(kelm_state, 1)
    if (root_statics_pushed) call kelm_kokkos_push_root_statics(kelm_state, logunit)
    if (soil_kernel_built) then
       call kelm_soil_kernel_init(kelm_state, dtime, logunit)
       if (len_trim(finidat) > 0) then
          call kelm_kokkos_reseed_finidat_snow(kelm_state, logunit, bgc=kelm_use_bgc)
       end if
    end if
    if (photosyn_built) then
       call kelm_photosyn_init(cell_lat, dtime, logunit)
       call kelm_photosyn_seed(kelm_state, logunit)
       call kelm_push_photosyn_statics(kelm_state, logunit)
    end if
    ! Monthly phenology is not pushed: it is SP's, and crop runs only in
    ! BGC mode, where the step skips SatellitePhenology.
    call kelm_kokkos_select_soil_surface(kelm_state, 0)
    crop_first_step_done = .true.
    if (masterproc) then
       write(logunit,*) subname,'crop surface first-step builds done (',n_crop_col,' columns)'
       call shr_sys_flush(logunit)
    end if
  end subroutine crop_first_step

  !-----------------------------------------------------------------------
  subroutine kelm_run(logunit, coupling_dt_in_sec, month, day, &
                       nextsw_cday, declinp1, declin, doalb, &
                       hist_year, hist_month, hist_day, hist_tod, &
                       repeat_pass)
    !
    ! !DESCRIPTION:
    ! Advance kELM one coupling interval.
    !
    ! This is intentionally a no-op: the Kokkos port is not wired in yet, so
    ! kELM consumes nothing from the coupler and returns zeroed fields.
    !
    implicit none
    !
    integer, intent(in) :: logunit
    integer, intent(in) :: coupling_dt_in_sec
    real(r8), intent(in) :: nextsw_cday   ! calendar day of the next radiation step
    real(r8), intent(in) :: declinp1      ! solar declination for it, radians
    real(r8), intent(in) :: declin        ! solar declination of this step (ELM's declin), radians
    integer, intent(in) :: month, day
    logical, intent(in), optional :: doalb  ! .false. on ELM's nstep-0 pass
    ! History month-end trigger needs the per-substep END time, which is a
    ! different clock read from month,day above (that pair drives phenology
    ! and must not change meaning as a side effect of adding history --
    ! see the plan's "Two small changes outside the new module").
    integer, intent(in), optional :: hist_year, hist_month, hist_day, hist_tod
    ! .true. on a second or later pass within one coupling interval (the
    ! first call's nstep-1 pass). ELM imports once per interval and adjusts
    ! its gridcell radiation for terrain in place on every pass, so the
    ! repeat pass re-adjusts the already-adjusted forcing; kELM keeps the
    ! device's radiation instead of re-pushing the coupler's to match.
    logical, intent(in), optional :: repeat_pass

    logical :: do_albedo_this_step
    logical :: doalb_in            ! the driver's doalb, independent of config
    logical :: repeat_in           ! repeat_pass, defaulted
    integer :: ierr_rs
    integer :: kfail
    integer :: rest_spinup_state   ! spinup_state of the run that wrote the restart
    type(kELMStepInputs) :: step_in

    doalb_in = .true.
    if (present(doalb)) doalb_in = doalb
    repeat_in = .false.
    if (present(repeat_pass)) repeat_in = repeat_pass
    do_albedo_this_step = kelm_do_albedo .and. doalb_in

    ! RESTART READ, on the first step of a continue/branch run. It has to be
    ! HERE: before the forcing push (forcing views are restart fields, and
    ! this step's forcing must win) and before root stress (btran must come
    ! from the restored soil, not the cold start). The pieces a startup
    ! builds lazily later in its first step are built now so the read can
    ! overwrite them; their own lazy checks below then see them built.
    if (rest_read_pending) then
       if (root_built .and. .not. root_statics_pushed) then
          call kelm_kokkos_push_root_statics(kelm_state, logunit)
          root_statics_pushed = .true.
       end if
       if (kokkos_state_built .and. .not. soil_kernel_built) then
          if (kernel_active(K_SOILTEMP)   .or. kernel_active(K_SOILFLUX)  .or. &
              kernel_active(K_SURFRUNOFF) .or. kernel_active(K_ROOTWATER) .or. &
              kernel_active(K_HYDRODRAIN)) then
             call kelm_soil_kernel_init(kelm_state, &
                  real(coupling_dt_in_sec, r8), logunit)
          end if
       end if
       if (kokkos_state_built .and. soil_kernel_built .and. .not. hist_state_init_done &
           .and. .not. kelm_hist_off) then
          call kelm_hist_init(kelm_state, logunit, kelm_caseid, kelm_hist_fincl, &
                               kelm_hist_start_year, kelm_hist_start_month, &
                               kelm_hist_start_day, n_kokkos_col, num_cells_global, &
                               natural_id_cells_owned, lonc_g, latc_g, areac_g, &
                               kelm_hist_nhtfrq, kelm_hist_mfilt, kelm_hist_empty_htapes, &
                               kelm_hist_fincl2, nlon_g)
          hist_state_init_done = .true.
       end if
       if (kokkos_state_built .and. any_kernel_active .and. kelm_do_photosynthesis) then
          if (.not. photosyn_built) then
             call kelm_photosyn_init(cell_lat, real(coupling_dt_in_sec, r8), logunit)
             call kelm_photosyn_seed(kelm_state, logunit)
          end if
          if (.not. photosyn_statics_pushed) then
             call kelm_push_photosyn_statics(kelm_state, logunit)
             photosyn_statics_pushed = .true.
          end if
       end if
       call crop_first_step(real(coupling_dt_in_sec, r8), logunit)
       call kelm_rest_read(kelm_state, rest_read_file, rest_read_branch, &
                            num_cells_owned, num_cells_global, nstep, logunit, &
                            kelm_use_bgc, rest_spinup_state)
       if (transient_crop) call kelm_dyncrop_restart(kelm_state, logunit)
       ! ELM converts the pools only on a run's first step (nstep 1) and
       ! aborts otherwise: a continue run must keep its mode. kELM cannot
       ! start from its own restart except by branching, so a branch is where
       ! a kELM spinup changes mode (kELM-only: ELM branches would abort).
       if (kelm_use_bgc) then
          if (.not. rest_read_branch .and. rest_spinup_state /= spinup_state) then
             write(logunit,*) '(kelm_run) ', trim(rest_read_file), ' was written with spinup_state =', &
                  rest_spinup_state, ', this run has', spinup_state
             write(logunit,*) '(kelm_run) ERROR: a continue run cannot enter or leave AD spinup;', &
                  ' branch from the restart instead (RUN_TYPE=branch)'
             call shr_sys_flush(logunit)   ! the abort would lose it
             call shr_sys_abort('(kelm_run) ERROR: a continue run cannot enter or leave AD spinup')
          end if
          call kelm_bgc_spinup_transition(kelm_state, rest_spinup_state, spinup_state, logunit)
          if (kelm_use_crop .and. n_crop_col > 0) then
             call kelm_kokkos_select_soil_surface(kelm_state, 1)
             call kelm_bgc_spinup_transition(kelm_state, rest_spinup_state, spinup_state, logunit)
             call kelm_kokkos_select_soil_surface(kelm_state, 0)
          end if
       end if
       rest_read_pending = .false.
    end if

    nstep = nstep + 1
    call kelm_diag_new_timestep(nstep)

    ! ELM gates SatellitePhenology on doalb (elm_driver.F90, the non-CN,
    ! non-FATES branch), and does NOT call it during initialisation for this
    ! configuration -- the initialize2 call is behind use_fates .and.
    ! use_fates_sp. So ELM carries elai = esai = frac_veg_nosno = 0 until the
    ! first doalb step, which is nstep 2 here, and treats every patch as bare
    ! ground until then. kELM updated phenology unconditionally and so entered
    ! step 0 with a full canopy, routing patches through CanopyFluxes where ELM
    ! was still running BareGroundFluxes.
    !
    ! The Stage 2 snapshot is for checking a run against its ELM twin, so it is
    ! off unless kelm_stage2_snapshot asks for it. It is replaced every step so
    ! a run of any length can be checked at its last date, which costs about
    ! 17 KB of text per cell per step and is far too much for production.
    if (kelm_stage2_snapshot .and. subgrid_built .and. kelm_perf_ncells == 0) then
       call kelm_write_init_snapshot(logunit, month, day, natural_id_cells_owned)
    end if

    !-----------------------------------------------------------------------
    ! Stage 3 closing check, once, at the end of step 1: round-trip a
    ! per-entity fingerprint through the Kokkos views and prove the packed
    ! maps put it back where it came from.
    !
    ! Deliberately at the end of step 1 rather than inside init: the plan wants
    ! the boundary proven after a full coupling interval has been driven, with
    ! every kernel still off, so nothing between the set and the get could
    ! legitimately have changed a value.
    !-----------------------------------------------------------------------
    !-----------------------------------------------------------------------
    ! Crossing one of two: atmospheric forcing in. The forcing arrays were
    ! filled from x2l_l before this call, so this is where they reach the
    ! device. Nothing else crosses per step -- the seeded state does not
    ! change while the kernels are off.
    !-----------------------------------------------------------------------
    if (kokkos_state_built) then
       call kelm_t_start('kelm_push_forcing')
       call kelm_kokkos_push_forcing(kelm_state, nextsw_cday, declinp1, &
            cell_lat, cell_lon, logunit, keep_radiation=repeat_in)
       call kelm_lake_push_forcing(kelm_state)
       call kelm_t_stop('kelm_push_forcing')
    end if

    ! Root water stress's statics, pushed once; the stress itself is the
    ! first thing kELMRunStep does.
    if (root_built .and. .not. root_statics_pushed) then
       call kelm_kokkos_push_root_statics(kelm_state, logunit)
       root_statics_pushed = .true.
    end if

    !-----------------------------------------------------------------------
    ! Stage 4: run the active kernels, in driver order.
    !-----------------------------------------------------------------------
    ! The five soil/hydrology kernels' surface, built on the first step
    ! because it needs dtime.
    !
    ! kELMInitSharedMetadata IS NOT OPTIONAL AND IS NOT ONLY ABOUT FILTERS.
    ! It is the only thing in the whole C API that assigns elm->dtime, and
    ! BuildSoilTemperatureNaturalView reads exactly that -- so skipping it
    ! would leave the soil column integrating on whatever dtime the object was
    ! constructed with. The canopy kernels do not expose this, since
    ! kELMComputeCanopyHydrology takes dtime as an explicit argument.
    if (kokkos_state_built .and. .not. soil_kernel_built) then
       if (kernel_active(K_SOILTEMP)   .or. kernel_active(K_SOILFLUX)  .or. &
           kernel_active(K_SURFRUNOFF) .or. kernel_active(K_ROOTWATER) .or. &
           kernel_active(K_HYDRODRAIN)) then
          call kelm_soil_kernel_init(kelm_state, &
               real(coupling_dt_in_sec, r8), logunit)
          ! soil_kernel_init pushes _p1 with an empty snow half; the collapse
          ! that follows would write that back over the seeded snowpack.
          if (len_trim(finidat) > 0) then
             call kelm_kokkos_reseed_finidat_snow(kelm_state, logunit, bgc=kelm_use_bgc)
          end if
       end if
    end if

    ! History's PATCH_TO_COL activation needs col_npfts/col_pfti/wtcol, which
    ! the block just above is what actually pushes (kelm_soil_kernel_init ->
    ! kELMSetColNpfts/ColPfti/Wtcol in kelmSoilKernelMod.F90) -- checked
    ! directly after this call failed with the invariant check seeing an
    ! all-zero wtcol when history was still being activated from kelm_init.
    ! If no soil/hydrology kernel is ever active, soil_kernel_built never
    ! becomes true and history is never activated either -- no crash, just no
    ! output, which is the same prerequisite the soil kernels themselves have.
    if (kokkos_state_built .and. soil_kernel_built .and. .not. hist_state_init_done &
        .and. kelm_perf_ncells == 0 .and. .not. kelm_hist_off) then
       call kelm_hist_init(kelm_state, logunit, kelm_caseid, kelm_hist_fincl, &
                            kelm_hist_start_year, kelm_hist_start_month, &
                            kelm_hist_start_day, n_kokkos_col, num_cells_global, &
                            natural_id_cells_owned, lonc_g, latc_g, areac_g, &
                            kelm_hist_nhtfrq, kelm_hist_mfilt, kelm_hist_empty_htapes, &
                            kelm_hist_fincl2, nlon_g)
       hist_state_init_done = .true.
    end if

    ! The one-time pushes the step reads, then the step itself: since plan
    ! Stage 6.9 R2 one library call, kELMRunStep (kELMDriver.cpp), runs root
    ! stress, photosynthesis forcing, the kernels in ELM's driver order with
    ! the ground heat flux between the canopy and soil blocks, then
    ! satellite phenology and SurfaceAlbedo at the end of the step, where ELM
    ! runs them (both gated on doalb). The KELM_DIAG snapshots, KELM_WBAL
    ! marks and ELM-named timers between kernels come back through the step
    ! hook (kelm_kernels_push).
    !
    ! PHOTOSYNTHESIS: vcmaxcint is SurfaceAlbedo's output at the END of the
    ! step, and ELM runs no SurfaceAlbedo at initialization (only elm_drv
    ! calls it, on doalb steps), so neither model has one before the first
    ! albedo step; the albedos until then are InitCold's (0.2).
    if (kokkos_state_built .and. any_kernel_active) then
       if (kelm_do_photosynthesis) then
          if (.not. photosyn_built) then
             call kelm_photosyn_init(cell_lat, real(coupling_dt_in_sec, r8), logunit)
             call kelm_photosyn_seed(kelm_state, logunit)
          end if
          if (.not. photosyn_statics_pushed) then
             call kelm_push_photosyn_statics(kelm_state, logunit)
             photosyn_statics_pushed = .true.
          end if
       end if
       if (soil_kernel_built .and. .not. ghf_sb_pushed) then
          call kELMSetGroundHeatFluxSb(kelm_state, SHR_CONST_STEBOL, ierr_rs)
          ghf_sb_pushed = .true.
       end if
       ! The twelve monthly LAI/SAI fields, from the surface dataset; per step
       ! only the date crosses (the library forms the weights).
       if (subgrid_built .and. doalb_in .and. .not. monthly_phen_pushed) then
          call kelm_push_monthly_phenology(kelm_state, logunit)
          monthly_phen_pushed = .true.
       end if
    end if

    call crop_first_step(real(coupling_dt_in_sec, r8), logunit)

    if (kokkos_state_built) then
       if (.not. kernels_pushed) then
          call kelm_kernels_push(kelm_state, logunit)
          kernels_pushed = .true.
       end if
       step_in%dtime             = real(coupling_dt_in_sec, r8)
       step_in%declinp1          = declinp1
       ! Day length (photosynthesis dayl_factor) is ELM's grc_pp%dayl, from
       ! UpdateDaylength(declin): this step's declination, not declinp1.
       step_in%declin            = declin
       step_in%co2_ppmv          = kelm_co2_ppmv
       step_in%nstep             = nstep
       step_in%month             = month
       step_in%day               = day
       step_in%t10_period        = t10_period
       step_in%doalb             = merge(1, 0, doalb_in)
       step_in%do_albedo         = merge(1, 0, do_albedo_this_step)
       step_in%do_photosynthesis = merge(1, 0, kelm_do_photosynthesis)
       step_in%root_stress       = merge(1, 0, root_built)
       step_in%soil_built        = merge(1, 0, soil_kernel_built)
       step_in%subgrid_built     = merge(1, 0, subgrid_built)
       step_in%lake_built        = merge(1, 0, lake_built)
       step_in%urban_built       = merge(1, 0, urban_built)
       ! BGC clock: ELM's get_curr_date during the step, i.e. its END (the
       ! date history stamps it with). The calendar is NO_LEAP (checked at
       ! init in BGC mode), so get_days_per_year is 365.
       step_in%dayspyr           = 365.0_r8
       if (present(hist_year) .and. present(hist_month) .and. &
           present(hist_day) .and. present(hist_tod)) then
          step_in%cal_year       = hist_year
          step_in%cal_month      = hist_month
          step_in%cal_day        = hist_day
          step_in%cal_tod        = hist_tod
       end if
       step_in%bgc_first_step    = merge(1, 0, bgc_daylength_first)
       step_in%declin_init       = bgc_declin_init
       step_in%declinm1_init     = bgc_declinm1_init
       bgc_daylength_first       = .false.
       ! BGC mode: the four forcing streams at the step's END date (ELM's
       ! ndep_interp, FireInterp, pdep_interp at the top of elm_drv).
       if (kelm_use_bgc) then
          if (.not. (present(hist_year) .and. present(hist_month) .and. &
                     present(hist_day) .and. present(hist_tod))) then
             call shr_sys_abort('(kelm_run) ERROR: BGC mode needs the step date')
          end if
          call kelm_bgc_streams_advance(kelm_state, hist_year, hist_month, hist_day, hist_tod, &
                                        step_in%dayspyr, num_cells_owned, logunit)
       end if
       if (transient_pft) then
          if (.not. (present(hist_year) .and. present(hist_month) .and. &
                     present(hist_day) .and. present(hist_tod))) then
             call shr_sys_abort('(kelm_run) ERROR: transient land use needs the step date')
          end if
          call kelm_dynpft_advance(kelm_state, logunit, hist_year)
          if (transient_crop) call kelm_dyncrop_advance(kelm_state, logunit, hist_year, hist_month, &
                                                        hist_day, hist_tod, nstep == 0)
       end if
       call kELMRunStep(kelm_state, step_in, ierr_rs)
       if (ierr_rs == KELM_SUCCESS .or. ierr_rs == KELM_ERR_BALANCE) &
            call report_balance_errors(logunit, nstep)
       if (ierr_rs /= KELM_SUCCESS) then
          kfail = kELMRunStepFailedKernel(kelm_state)
          if (kfail >= 1 .and. kfail <= NKERNEL) then
             call shr_sys_abort('(kelm_run) ERROR: kELMRunStep failed in kernel "'// &
                  trim(kernel_name(kfail))//'"')
          else
             call shr_sys_abort('(kelm_run) ERROR: kELMRunStep failed (root stress, '// &
                  'photosynthesis forcing, ground heat flux, phenology or albedo)')
          end if
       end if
       ! BGC mode: ELM's endrun conditions in the step's BGC stages
       ! (ColCBalanceCheck/ColNBalanceCheck/ColPBalanceCheck, CH4's
       ! transport and conservation checks), counted by the library.
       if (kelm_use_bgc) then
          block
            integer :: bgc_err(5), st
            character(len=8) :: step_tag
            ! Validation: the whole BGC state after the run's first two steps
            ! (tools/check_bgc_finidat.py --tag bgc_s13 [--ts 1] against ELM).
            bgc_steps_dumped = bgc_steps_dumped + 1
            if (bgc_steps_dumped <= 2 .and. len_trim(kelm_bgc_params_dump) > 0) then
               write(step_tag,'(a,i0)') '.step', bgc_steps_dumped
               call kelm_bgc_dump_registry(kelm_state, trim(kelm_bgc_params_dump)//trim(step_tag))
            end if
            call kELMGetBgcStepErrors(kelm_state, bgc_err, st)
            if (st /= KELM_SUCCESS) call shr_sys_abort('(kelm_run) ERROR: kELMGetBgcStepErrors failed')
            if (any(bgc_err /= 0)) then
               write(logunit,*) '(kelm_run) BGC step errors: C, N, P balance columns ', bgc_err(1:3), &
                    '; CH4 transport ', bgc_err(4), ', CH4 balance ', bgc_err(5)
               ! ELM's endrun messages print the balance terms: so do we.
               call log_bgc_balance_terms(logunit)
               if (len_trim(kelm_bgc_params_dump) > 0) &
                    call kelm_bgc_dump_registry(kelm_state, trim(kelm_bgc_params_dump)//'.failstep')
               call shr_sys_flush(logunit)
               call shr_sys_abort('(kelm_run) ERROR: BGC balance check failed (as ELM endrun)')
            end if
          end block
       end if
    end if

    if (kokkos_state_built .and. any_kernel_active) then
       if (do_albedo_this_step .and. kelm_kernel_reports .and. &
           (nstep == 1 .or. mod(nstep, 24) == 0) .and. kelm_perf_ncells == 0) then
          call kelm_surface_albedo_report(logunit)
       end if
       ! Report on the first step, then TWICE daily: step 48k lands at model
       ! midnight, where every SurfaceRadiation output is trivially zero.
       if (kelm_kernel_reports .and. (nstep == 1 .or. mod(nstep, 24) == 0) &
           .and. kelm_perf_ncells == 0) then
          call kelm_report_surfrad(kelm_state, n_kokkos_patch, logunit)
          call kelm_kernels_report(kelm_state, n_kokkos_patch, logunit)
          call kelm_report_cantemp(kelm_state, n_kokkos_col, logunit)
          call kelm_report_fluxes(kelm_state, n_kokkos_patch, logunit)
       end if
    end if

    ! Gated on the FIRST pass, not nstep == 1. The probe overwrites state with
    ! fingerprints and restores from the Fortran-side seed, so it is only
    ! harmless while the state still IS that seed. Once kELM started running
    ! ELM's extra nstep-0 pass, nstep == 1 became the second pass and this
    ! silently threw away a step of physics.
    if (kokkos_state_built .and. nstep == 0 .and. kelm_check_boundary) then
       call kelm_verify_kokkos_boundary(logunit)
    end if

    !-----------------------------------------------------------------------
    ! History: accumulate every step, write at month-end. AFTER the
    ! phenology/SurfaceAlbedo block above (not at kelm_diag_snapshot_fluxes,
    ! which runs before it) -- see the plan's "Corrections from review" for
    ! why placing this earlier would accumulate the previous step's
    ! ELAI/ESAI/LAISUN/LAISHA. Not gated on any_kernel_active: history should
    ! track whatever state exists, cold-start or not.
    !-----------------------------------------------------------------------
    if (kokkos_state_built .and. subgrid_built .and. kelm_perf_ncells == 0) then
       call kelm_t_start('elm_drv_io')
       call kelm_t_start('hbuf')
       call kelm_hist_step(kelm_state, logunit)
       call kelm_t_stop('hbuf')
       ! The nstep-0 pass is accumulated. On a monthly tape it joins January
       ! (ELM's January mean includes it -- measured, H2OCAN to 1.3e-7); on a
       ! sub-monthly tape ELM closes it as a one-sample record dated at the
       ! run start (histFileMod.F90:3418-3428). kelm_hist_write_if_due does
       ! both, told by first_step.
       if (present(hist_year) .and. present(hist_month) .and. &
           present(hist_day) .and. present(hist_tod)) then
          call kelm_t_start('elm_drv_io_htapes')
          call kelm_hist_write_if_due(kelm_state, hist_year, hist_month, &
                                             hist_day, hist_tod, logunit, &
                                             first_step=(nstep == 0 .and. .not. rest_run), &
                                             step_sec=coupling_dt_in_sec)
          call kelm_t_stop('elm_drv_io_htapes')
       end if
       call kelm_t_stop('elm_drv_io')
    end if

    ! The per-step log lines are lnd_run_mct's, in ELM's format.

  end subroutine kelm_run



  !-----------------------------------------------------------------------
  subroutine kelm_verify_kokkos_boundary(logunit)
    !
    ! Run the packed-map round-trip and make a failure fatal.
    !
    ! Fatal is the right default while the boundary is being brought up: a
    ! wrong index map is silent corruption, and every kernel added later builds
    ! on it. Once kernels run, this becomes the URBANxx-style `_check` mode the
    ! plan describes, with a namelist soft-fail so a long run need not abort.
    !
    implicit none
    integer, intent(in) :: logunit
    integer :: nfail
    character(len=*), parameter :: subname = '(kelm_verify_kokkos_boundary) '

    call kelm_kokkos_verify_maps(kelm_state, logunit, nfail)

    if (nfail /= 0) then
       if (kelm_check_soft_fail) then
          write(logunit,*) subname,'WARNING: ',nfail,' boundary mismatches; ', &
               'continuing because kelm_check_soft_fail is set. Every kernel ', &
               'reading this state is now suspect.'
          call shr_sys_flush(logunit)
       else
          call shr_sys_abort(subname//' ERROR: packed Fortran<->Kokkos maps do not round-trip')
       end if
    end if

    ! The probe writes fingerprints into real state fields -- t_grnd, t_veg,
    ! h2osno and friends -- so the seeded values have to be put back. Harmless
    ! today, since no kernel reads them yet, but leaving garbage in persistent
    ! state to be discovered at Stage 4 is exactly the kind of thing that gets
    ! blamed on the kernel. Re-seeding is exact here because the state is
    ! static while the kernels are off.
    call kelm_kokkos_seed_state(kelm_state, logunit)

  end subroutine kelm_verify_kokkos_boundary

  !-----------------------------------------------------------------------
  subroutine kelm_final(hist_year, hist_month, hist_day, hist_tod)
    !
    ! !DESCRIPTION:
    ! Finalize kELM.
    !
    implicit none
    integer, intent(in) :: hist_year, hist_month, hist_day, hist_tod

    integer :: ierr_kelm

    ! Stop the C++ timers before the Kokkos teardown below: they fence.
    call kELMTimersFinalize()

    ! Per-kernel water budget, if KELM_WBAL was set in the environment.
    ! Before teardown: it reads state the destroy below releases.
    call kelm_wbal_report(iulog)
    call report_largest_balance_errors(iulog)

    !-----------------------------------------------------------------------
    ! Tear down in reverse order of kelm_init: object first, then Kokkos.
    ! kELMKokkosFinalize must come after kELMDestroy -- the object owns
    ! Kokkos views, and destroying them after the runtime is gone is undefined.
    !-----------------------------------------------------------------------
    if (kelm_state_created) then
       ! History's partial-month flush needs kelm_state, so it must run
       ! BEFORE kELMDestroy, not after.
       if (subgrid_built .and. kelm_perf_ncells == 0) then
          call kelm_hist_final(kelm_state, hist_year, hist_month, hist_day, &
                                hist_tod, iulog)
       end if
       call kELMDestroy(kelm_state, ierr_kelm)
       if (ierr_kelm /= KELM_SUCCESS) then
          write(iulog,*) 'kelm_final: kELMDestroy failed with status ',ierr_kelm
       end if
       kelm_state_created = .false.
       call kelm_soil_kernel_clean()
       call kelm_kokkos_state_clean()
       call kelm_lake_clean()
       call kelm_glacier_clean()
       call kelm_urban_clean()
       call kelm_soil_prop_clean()
       call kelm_root_clean()
       call kelm_pftcon_clean()
       call kELMKokkosFinalize()
    end if

    call kelm_forcing_clean()
    call kelm_surface_state_clean()
    call kelm_filters_clean()
    call kelm_subgrid_clean()
    call kelm_crop_clean()
    call kelm_dyncrop_clean()
    call kelm_dynpft_clean()
    call kelm_pftvarcon_clean()
    call kelm_surfdata_clean()

    if (associated(natural_id_cells_owned)) deallocate(natural_id_cells_owned)
    if (associated(kelm_perf_src_owned))   deallocate(kelm_perf_src_owned)
    if (associated(lonc_g))  deallocate(lonc_g)
    if (associated(latc_g))  deallocate(latc_g)
    if (associated(areac_g)) deallocate(areac_g)
    if (associated(maskc_g)) deallocate(maskc_g)
    if (associated(fracc_g)) deallocate(fracc_g)

    call kelm_diag_finalize()

  end subroutine kelm_final

  !-----------------------------------------------------------------------
  subroutine kelm_restart_set_start(start_type, inst_suffix, logunit, nstep_restart)
    !
    ! Decide, from the coupler's start type, whether this run starts from an
    ! kELM restart (ELM's nsrest): 'continue' reads rpointer.lnd, 'branch'
    ! reads kelm_nrevsn, 'startup' reads nothing (finidat, if set, is the
    ! separate ELM-restart path). Returns the restart's step counter, or -1,
    ! so the driver can carry its own count on; the read itself happens at
    ! the top of the first kelm_run.
    !
    use kelmRestMod, only : kelm_rest_rpointer_read, kelm_rest_peek_nstep
    character(len=*), intent(in)  :: start_type, inst_suffix
    integer         , intent(in)  :: logunit
    integer         , intent(out) :: nstep_restart
    character(len=*), parameter :: subname = '(kelm_restart_set_start) '

    nstep_restart = -1
    select case (trim(start_type))
    case ('continue')
       rest_read_file = kelm_rest_rpointer_read(inst_suffix)
    case ('branch')
       if (len_trim(kelm_nrevsn) == 0) call shr_sys_abort(subname// &
            'ERROR: a branch run needs kelm_nrevsn (the kELM restart to branch from)')
       rest_read_file = kelm_nrevsn
       rest_read_branch = .true.
    case default
       return
    end select
    rest_read_pending = .true.
    rest_run = .true.
    nstep_restart = kelm_rest_peek_nstep(rest_read_file)
    if (masterproc) then
       write(logunit,*) subname, trim(start_type), ' run from ', trim(rest_read_file), &
            ' (nstep ', nstep_restart, ')'
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_restart_set_start

  !-----------------------------------------------------------------------
  subroutine kelm_restart_write(inst_suffix, yr, mon, day, tod, logunit)
    !
    ! Write a restart dated (yr, mon, day, tod) -- the END of the step just
    ! taken, which is the time the next run starts from.
    !
    use kelmRestMod, only : kelm_rest_write
    character(len=*), intent(in) :: inst_suffix
    integer         , intent(in) :: yr, mon, day, tod, logunit
    if (.not. kokkos_state_built) return
    call kelm_rest_write(kelm_state, kelm_caseid, inst_suffix, yr, mon, day, tod, &
                          nstep, num_cells_owned, num_cells_global, logunit, &
                          merge(spinup_state, -1, kelm_use_bgc))
  end subroutine kelm_restart_write

  !-----------------------------------------------------------------------
  logical function kelm_restart_load_export(logunit)
    !
    ! On a continue or branch run, give the export the table the restart
    ! carries, so the coupler's first l2x is the writing run's next one (ELM
    ! exports its restart state at init). False on a startup, and for a
    ! restart written before the table existed: the init export then comes
    ! from the cold start, and lnd.log says so. Collective.
    !
    use kelmRestMod     , only : kelm_rest_read_lnd2atm
    use kelmLndExportMod, only : kelm_lnd2atm_load_cell_table, NL2A => NFIELD
    integer, intent(in) :: logunit
    real(r8), allocatable :: tab(:,:)
    logical :: found

    kelm_restart_load_export = .false.
    if (.not. rest_read_pending) return
    allocate(tab(num_cells_owned, NL2A))
    call kelm_rest_read_lnd2atm(kelm_state, rest_read_file, num_cells_owned, &
                                num_cells_global, tab, found)
    if (found) then
       call kelm_lnd2atm_load_cell_table(tab)
       kelm_restart_load_export = .true.
       if (masterproc) then
          write(logunit,*) '(kelm_restart_load_export) export at init taken from ', &
               trim(rest_read_file)
          call shr_sys_flush(logunit)
       end if
    else if (masterproc) then
       write(logunit,*) '(kelm_restart_load_export) WARNING: ',trim(rest_read_file), &
            ' carries no rst:lnd2atm; the export at init is the cold start''s'
       call shr_sys_flush(logunit)
    end if
    deallocate(tab)
  end function kelm_restart_load_export

  !-----------------------------------------------------------------------
  subroutine kelm_set_init_declin(declin, declinm1)
    ! ELM: elm_initializeMod :: initialize2 (init_orbd) -> DaylengthMod ::
    ! InitDaylength: the declination at the clock as initialization reads it,
    ! and one step before. Used on the first step of a run only.
    real(r8), intent(in) :: declin, declinm1
    bgc_declin_init = declin
    bgc_declinm1_init = declinm1
  end subroutine kelm_set_init_declin

  !-----------------------------------------------------------------------
  subroutine log_bgc_balance_terms(logunit)
    ! The C/N/P column balance terms (ColCBalanceCheck's errcb, begcb, endcb,
    ! inputs, outputs), read from the registry, every natural column.
    integer, intent(in) :: logunit
    character(len=*), parameter :: el(3) = ['cs', 'ns', 'ps'], term(5) = &
         ['errb   ', 'begb   ', 'endb   ', 'inputs ', 'outputs']
    character(len=64) :: name
    character(len=128) :: got
    integer :: e, t, i, m1, m2, kind, ierr
    real(r8), allocatable :: v(:)
    do e = 1, 3
       do t = 1, 5
          if (t <= 3) then
             name = 'bgccol:'//el(e)//'.base.'//trim(term(t))
          else
             name = 'bgccol:'//el(e)(1:1)//'f.base.'//trim(term(t))
          end if
          call kELMRestartFieldFind(kelm_state, trim(name), i, ierr)
          if (ierr /= KELM_SUCCESS) cycle
          call kELMRestartFieldInfo(kelm_state, i, got, m1, m2, kind, ierr)
          allocate(v(m1*max(m2,1)))
          call kELMRestartFieldGet(kelm_state, i, v, size(v), ierr)
          write(logunit,'(a,a,4es24.15)') '(kelm_run)   ', trim(name), v(1:min(4,size(v)))
          deallocate(v)
       end do
    end do
  end subroutine log_bgc_balance_terms

  !-----------------------------------------------------------------------
  subroutine report_balance_errors(logunit, nstep)
    !
    ! ELM: BalanceCheckMod :: ColWaterBalanceCheck, its warnings and, on an
    ! error over the stop limit, its endrun with the terms.
    !
    implicit none
    integer, intent(in) :: logunit, nstep
    character(len=*), parameter :: what(KELM_NBALANCE) = [character(len=44) :: &
         'water balance error', 'snow balance error', 'solar radiation balance error', &
         'longwave energy balance error', 'surface flux energy balance error', 'soil balance error']
    character(len=2400) :: text
    character(len=300)  :: msg
    real(r8) :: largest
    integer  :: k, n, cell, ierr
    logical  :: over

    do k = 1, KELM_NBALANCE
       call kELMGetBalanceError(kelm_state, k, largest, n, over, cell, text, ierr)
       if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_run) ERROR: kELMGetBalanceError failed')
       if (nstep > 2) balance_max(k) = max(balance_max(k), largest)
       if (n == 0) cycle
       ! ELM's solar, longwave and surface flux warnings start after nstep 2
       if (k >= 3 .and. k <= 5 .and. nstep <= 2) cycle
       if (.not. over) then
          write(logunit,'(3a,i0,a,i0,a)') ' WARNING: ', trim(what(k)), ' nstep= ', nstep, ' (', n, &
               ' columns or patches), the largest: '//text(1:index(text, new_line('a'))-1)
          cycle
       end if
       write(msg,'(3a,es13.5,a,i0,a,i0,a,f8.3,a,f8.3)') '(kelm_run) ERROR: ', trim(what(k)), ' ', &
            largest, ' over the stop limit, nstep ', nstep, ', cell ', &
            natural_id_cells_owned(cell), ', lat ', cell_lat(cell), ', lon ', cell_lon(cell)
       write(logunit,*) trim(msg)
       write(logunit,'(a)') trim(text)
       write(logunit,*) 'kelm model is stopping'
       call shr_sys_flush(logunit)
       call shr_sys_abort(trim(msg)//new_line('a')//trim(text))
    end do
  end subroutine report_balance_errors

  !-----------------------------------------------------------------------
  subroutine report_largest_balance_errors(logunit)
    ! One log line per check at the end of the run, over all ranks.
    implicit none
    integer, intent(in) :: logunit
    character(len=*), parameter :: name(KELM_NBALANCE) = [character(len=16) :: &
         'errh2o mm', 'errh2osno mm', 'errsol W/m2', 'errlon W/m2', 'errseb W/m2', 'errsoi_col W/m2']
    real(r8) :: top(KELM_NBALANCE)
    integer  :: k, ier

    call mpi_reduce(balance_max, top, KELM_NBALANCE, MPI_REAL8, MPI_MAX, 0, mpicom_lnd, ier)
    if (.not. masterproc) return
    do k = 1, KELM_NBALANCE
       write(logunit,'(3a,es11.3)') ' (kelm_final) largest balance error of the run, ', name(k), ': ', top(k)
    end do
  end subroutine report_largest_balance_errors

  !-----------------------------------------------------------------------
  subroutine kelm_report_crop_subgrid(logunit)
    !
    ! Crop mode (crop plan C4): every crop column and patch on this rank, in
    ! subgrid order, as ELM's restart lists them (cols1d_ityp, cols1d_wtlunit,
    ! pfts1d_itypveg, pfts1d_active), for the comparison with ELM.
    !
    use kelmSubgridMod, only : istcrop, col_itype, col_wtlunit, lun_gridcell, lun_wtgcell, &
                               patch_column, patch_itype, patch_wtcol
    implicit none
    integer, intent(in) :: logunit
    integer :: c, p, l, ncrop
    logical :: act

    ncrop = 0
    do p = 1, num_patches
       c = patch_column(p)
       l = col_landunit(c)
       if (lun_itype(l) /= istcrop) cycle
       ncrop = ncrop + 1
       ! ELM: is_active_l (wtgcell > 0) and is_active_c (wtlunit > 0); is_active_p (wtcol > 0)
       act = lun_wtgcell(l) > 0.0_r8 .and. col_wtlunit(c) > 0.0_r8 .and. patch_wtcol(p) > 0.0_r8
       write(logunit,'(a,i4,a,i6,a,i6,a,i4,a,i5,a,i3,a,es24.16,a,es24.16,a,l2)') &
            ' (kelm_crop_subgrid) rank ',iam,' patch ',p,' column ',c,' cell ',lun_gridcell(l), &
            ' ctype ',col_itype(c),' pft ',patch_itype(p),' wtgcell ',lun_wtgcell(l), &
            ' wtlunit ',col_wtlunit(c),' active ',act
    end do
    write(logunit,*) '(kelm_crop_subgrid) rank ',iam,' crop patches ',ncrop
    call shr_sys_flush(logunit)
  end subroutine kelm_report_crop_subgrid

end module kelmMod

module kelmSurfdataMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Reads the ELM surface dataset for the cells this rank owns.
  !
  ! Scope is SP mode: the subgrid composition, soil properties, and the
  ! satellite-phenology streams used by kelmSurfaceStateMod. CN/BGC, crop and
  ! transient land-use fields are out of scope entirely.
  !
  ! Reading strategy: each rank reads only the cells it owns, with
  ! pio_read_darray and a decomposition built from natural_id_cells_owned, so
  ! memory and I/O per rank follow the owned cells, not the global grid.
  !
  ! kelm_perf is the exception. It deals many virtual cells from a few source
  ! cells, so a rank owns the same grid ID many times, which a PIO decomposition
  ! cannot express. There the file is tiny, so the whole global field is read on
  ! every rank and the owned cells are picked out of it.
  !
  ! Indexing: natural_id_cells_owned holds 1-based *global grid* IDs, i.e.
  ! indices into the ni*nj arrays. The surface dataset spans the same full grid,
  ! ocean included, so a cell's surfdata is a direct lookup with no land-only
  ! compaction involved.
  !
  ! TWO GRID CONVENTIONS. Surface datasets come either way and both are in use
  ! here, so the reader detects which:
  !   unstructured  a single `gridcell` dimension; e.g. PCT_NATVEG(gridcell).
  !                 Used by 2x1_brazil and ne30.
  !   structured    `lsmlon` x `lsmlat`; e.g. PCT_NATVEG(lsmlat, lsmlon).
  !                 Used by f19.
  ! Both flatten to the same cell ordering as the domain file's ni x nj arrays
  ! -- longitude fastest -- so once flattened, cell_ids addresses either.
  !
  ! Note the domain file always uses ni/nj even for an unstructured grid (where
  ! nj == 1); it is only the *surface dataset* that switches convention. Do not
  ! infer one from the other.
  !-----------------------------------------------------------------------

  use shr_kind_mod  , only : r8 => shr_kind_r8
  use shr_sys_mod   , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod  , only : masterproc
  use kelmIO       , only : io_type, pio_subsystem
  use pio

  implicit none
  save
  private

  !--------------------------------------------------------------------------
  ! Dimensions read from the surface dataset
  !--------------------------------------------------------------------------
  integer, public :: numurbl = 0   ! urban density types (3)
  integer, public :: natpft  = 0   ! natural PFTs (17)
  integer, public :: nlevsoi = 0   ! hydrologically active soil layers (10)
  integer, public :: lsmpft  = 0   ! PFTs on the monthly phenology streams (17)
  integer, public :: nmonths = 0   ! months on the phenology streams (12)

  ! Grid convention of the surface dataset currently being read
  logical :: structured = .false.
  integer :: nlon_s = 0, nlat_s = 0

  ! Read owned cells in parallel, or read globally and pick them out.
  logical :: decomposed = .false.

  ! PIO decompositions, one for each shape of field, kept for one file read.
  integer, parameter :: max_iod = 16, max_extra = 2
  type(io_desc_t) :: iod(max_iod)
  integer :: n_iod = 0
  integer :: iod_xtype(max_iod)
  integer :: iod_nextra(max_iod)
  integer :: iod_extra(max_extra, max_iod)

  !--------------------------------------------------------------------------
  ! Subgrid composition, per owned cell. Percentages as stored on the file.
  !
  ! PCT_NATVEG/CROP/LAKE/WETLAND/GLACIER are percentages of the gridcell.
  ! PCT_URBAN is a percentage of the gridcell, per density type.
  ! PCT_NAT_PFT is a percentage of the *natural vegetated* landunit, not of the
  ! gridcell -- it sums to 100 within that landunit.
  !--------------------------------------------------------------------------
  real(r8), public, pointer :: pct_natveg(:)    => null()  ! (ncells)
  real(r8), public, pointer :: pct_crop(:)      => null()  ! (ncells)
  real(r8), public, pointer :: pct_lake(:)      => null()  ! (ncells)
  real(r8), public, pointer :: pct_wetland(:)   => null()  ! (ncells)
  real(r8), public, pointer :: pct_glacier(:)   => null()  ! (ncells)
  real(r8), public, pointer :: pct_urban(:,:)   => null()  ! (ncells, numurbl)
  real(r8), public, pointer :: pct_nat_pft(:,:) => null()  ! (ncells, natpft)
  ! Crop mode (crop plan C4): the crop landunit's composition, as on the file.
  ! PCT_CFT is a percentage of the crop landunit; NFERT/PFERT are g/m2/yr.
  integer , public          :: ncft = 0                    ! the file's cft dimension
  real(r8), public, pointer :: pct_cft(:,:)     => null()  ! (ncells, ncft)
  real(r8), public, pointer :: nfert_cft(:,:)   => null()  ! (ncells, ncft) ELM: NFERT
  real(r8), public, pointer :: pfert_cft(:,:)   => null()  ! (ncells, ncft) ELM: PFERT

  !--------------------------------------------------------------------------
  ! Lake parameters (plan Stage 6.5, L1), with ELM's fallbacks where the file
  ! lacks them: LAKEDEPTH -> spval (initVerticalMod then uses its default
  ! depth), ETALAKE and LAKEFETCH -> -1 (LakeStateType InitCold; the lake
  ! kernels then use their depth-based defaults).
  !--------------------------------------------------------------------------
  real(r8), public, parameter :: lake_spval = 1.0e36_r8
  real(r8), public, pointer :: lakedepth_in(:)  => null()  ! (ncells) LAKEDEPTH, m
  real(r8), public, pointer :: etalake_in(:)    => null()  ! (ncells) ETALAKE, 1/m
  real(r8), public, pointer :: lakefetch_in(:)  => null()  ! (ncells) LAKEFETCH, m

  !--------------------------------------------------------------------------
  ! Topography. Not landunit weights -- these feed the microtopography
  ! parameters ELM derives in initVerticalMod (n_melt from STD_ELEV,
  ! micro_sigma from SLOPE), which CanopyHydrology and the snow-cover
  ! fraction need.
  !--------------------------------------------------------------------------
  real(r8), public, pointer :: topo_std(:)      => null()  ! (ncells) STD_ELEV, m
  real(r8), public, pointer :: topo_slope(:)    => null()  ! (ncells) max(SLOPE, 0.2), degrees

  !--------------------------------------------------------------------------
  ! TOP sub-grid topographic solar radiation (ELM: use_top_solar_rad), per
  ! owned cell. Read only when the caller asks (read_top); ELM:
  ! surfrdMod :: surfrd_get_topo_for_solar_rad.
  !--------------------------------------------------------------------------
  real(r8), public, pointer :: top_stdev_elev(:)     => null()  ! STDEV_ELEV (or STD_ELEV), m
  real(r8), public, pointer :: top_sky_view(:)       => null()  ! SKY_VIEW, -
  real(r8), public, pointer :: top_terrain_config(:) => null()  ! TERRAIN_CONFIG, -
  real(r8), public, pointer :: top_sinsl_cosas(:)    => null()  ! SINSL_COSAS, -
  real(r8), public, pointer :: top_sinsl_sinas(:)    => null()  ! SINSL_SINAS, -

  !--------------------------------------------------------------------------
  ! fineTOP grid-scale topographic radiation (ELM: use_finetop_rad), per
  ! owned cell. Read only when the caller asks (read_finetop); ELM:
  ! surfrdMod :: surfrd_finetop_data.
  !--------------------------------------------------------------------------
  integer , public, parameter :: ndir_horizon_angle = 8   ! ELM: elm_varpar
  real(r8), public, pointer :: ft_slope_deg(:)            => null()  ! SLOPE_DEG, degrees
  real(r8), public, pointer :: ft_aspect_deg(:)           => null()  ! ASPECT_DEG, degrees
  real(r8), public, pointer :: ft_sky_view_factor(:)      => null()  ! SKY_VIEW_FACTOR, -
  real(r8), public, pointer :: ft_terrain_config_factor(:)=> null()  ! TERRAIN_CONFIG_FACTOR, -
  real(r8), public, pointer :: ft_horizon_angle_deg(:,:)  => null()  ! HORIZON_ANGLE_DEG (ncells, ndir), degrees

  !--------------------------------------------------------------------------
  ! Soil properties, per owned cell
  !--------------------------------------------------------------------------
  ! BGC mode (B7d): ELM's CNStateType surface reads, per owned cell.
  real(r8), public, pointer :: bgc_gdp(:)       => null()  ! gdp, k 1995US$/capita
  real(r8), public, pointer :: bgc_peatf(:)     => null()  ! peatf, -
  real(r8), public, pointer :: bgc_abm(:)       => null()  ! abm, peak crop fire month
  real(r8), public, pointer :: bgc_soilorder(:) => null()  ! SOIL_ORDER (12 when absent, as ELM)
  real(r8), public, pointer :: bgc_labp(:)      => null()  ! LABILE_P, gP/m2
  real(r8), public, pointer :: bgc_secp(:)      => null()  ! SECONDARY_P, gP/m2
  real(r8), public, pointer :: bgc_occp(:)      => null()  ! OCCLUDED_P, gP/m2
  real(r8), public, pointer :: bgc_prip(:)      => null()  ! APATITE_P, gP/m2
  real(r8), public, pointer :: pct_sand(:,:)    => null()  ! (ncells, nlevsoi)
  real(r8), public, pointer :: pct_clay(:,:)    => null()  ! (ncells, nlevsoi)
  real(r8), public, pointer :: organic(:,:)     => null()  ! (ncells, nlevsoi)
  real(r8), public, pointer :: fmax(:)          => null()  ! (ncells)
  integer , public, pointer :: soil_color(:)    => null()  ! (ncells)
  ! Per-cell saturated and dry soil albedos (ELM: use_surfdata_soil_albedo),
  ! (ncells, 2) for VIS and NIR. Read only when the caller asks.
  real(r8), public, pointer :: soil_albsat(:,:) => null()  ! ALBSAT_VIS, ALBSAT_NIR
  real(r8), public, pointer :: soil_albdry(:,:) => null()  ! ALBDRY_VIS, ALBDRY_NIR
  ! The one PFT of each cell (PFT_TYPE, 0-based, bare ground = 0), for
  ! use_single_pft. Read only when the caller asks.
  integer , public, pointer :: pft_type_cell(:) => null()   ! (ncells)

  !--------------------------------------------------------------------------
  ! Urban region ID. Not a physics parameter: it decides whether a gridcell gets
  ! urban landunits at all, independently of PCT_URBAN. Zero means invalid.
  !--------------------------------------------------------------------------
  integer , public, pointer :: urban_region_id(:) => null()  ! (ncells)

  !--------------------------------------------------------------------------
  ! Urban column geometry, per density type. These set the column weights
  ! within an urban landunit, so they are subgrid structure rather than physics.
  !--------------------------------------------------------------------------
  real(r8), public, pointer :: wtlunit_roof(:,:) => null()  ! (ncells, numurbl)
  real(r8), public, pointer :: wtroad_perv(:,:)  => null()  ! (ncells, numurbl)

  !--------------------------------------------------------------------------
  ! Urban physics parameters, per density type (plan Stage 6.7, U1): ELM's
  ! UrbanParamsType :: UrbanInput set. Read only when the file carries them
  ! (urban_params_read); kelmUrbanMod aborts if an urban landunit exists
  ! without them. Leading dim the cell, then density type, then band/layer.
  !--------------------------------------------------------------------------
  integer , public :: nlevurb = 0   ! urban roof/wall layers (5)
  integer , public :: numrad_urb = 0 ! radiation bands on the file (2)
  logical , public :: urban_params_read = .false.
  real(r8), public, pointer :: canyon_hwr_in(:,:)      => null()  ! CANYON_HWR
  real(r8), public, pointer :: ht_roof_in(:,:)         => null()  ! HT_ROOF, m
  real(r8), public, pointer :: wind_hgt_canyon_in(:,:) => null()  ! WIND_HGT_CANYON, m
  real(r8), public, pointer :: em_roof_in(:,:)         => null()  ! EM_ROOF
  real(r8), public, pointer :: em_wall_in(:,:)         => null()  ! EM_WALL
  real(r8), public, pointer :: em_improad_in(:,:)      => null()  ! EM_IMPROAD
  real(r8), public, pointer :: em_perroad_in(:,:)      => null()  ! EM_PERROAD
  real(r8), public, pointer :: thick_roof_in(:,:)      => null()  ! THICK_ROOF, m
  real(r8), public, pointer :: thick_wall_in(:,:)      => null()  ! THICK_WALL, m
  real(r8), public, pointer :: t_building_min_in(:,:)  => null()  ! T_BUILDING_MIN, K
  real(r8), public, pointer :: t_building_max_in(:,:)  => null()  ! T_BUILDING_MAX, K
  real(r8), public, pointer :: nlev_improad_in(:,:)    => null()  ! NLEV_IMPROAD (integer on file)
  ! (ncells, numurbl, numrad)
  real(r8), public, pointer :: alb_roof_dir_in(:,:,:)    => null()
  real(r8), public, pointer :: alb_roof_dif_in(:,:,:)    => null()
  real(r8), public, pointer :: alb_wall_dir_in(:,:,:)    => null()
  real(r8), public, pointer :: alb_wall_dif_in(:,:,:)    => null()
  real(r8), public, pointer :: alb_improad_dir_in(:,:,:) => null()
  real(r8), public, pointer :: alb_improad_dif_in(:,:,:) => null()
  real(r8), public, pointer :: alb_perroad_dir_in(:,:,:) => null()
  real(r8), public, pointer :: alb_perroad_dif_in(:,:,:) => null()
  ! (ncells, numurbl, nlevurb)
  real(r8), public, pointer :: tk_roof_in(:,:,:)    => null()  ! W/m/K
  real(r8), public, pointer :: tk_wall_in(:,:,:)    => null()
  real(r8), public, pointer :: tk_improad_in(:,:,:) => null()
  real(r8), public, pointer :: cv_roof_in(:,:,:)    => null()  ! J/m3/K
  real(r8), public, pointer :: cv_wall_in(:,:,:)    => null()
  real(r8), public, pointer :: cv_improad_in(:,:,:) => null()

  !--------------------------------------------------------------------------
  ! Satellite-phenology streams, per owned cell: (ncells, lsmpft, nmonths)
  !--------------------------------------------------------------------------
  real(r8), public, pointer :: monthly_lai(:,:,:)        => null()
  real(r8), public, pointer :: monthly_sai(:,:,:)        => null()
  real(r8), public, pointer :: monthly_height_top(:,:,:) => null()
  real(r8), public, pointer :: monthly_height_bot(:,:,:) => null()

  logical, public :: surfdata_read = .false.

  public :: kelm_read_surfdata
  public :: kelm_read_surfdata_bgc
  public :: kelm_surfdata_clean
  public :: kelm_read_surfdata_crop
  public :: kelm_read_landuse_years
  public :: kelm_read_landuse_pft
  public :: kelm_read_landuse_crop     ! crop landunit, CFT and fertilizer at one time of it
  public :: kelm_read_landuse_harvest  ! the summed wood harvest rate at one time of it

contains

  !-----------------------------------------------------------------------
  subroutine kelm_read_surfdata(iulog, fname, gsize, cell_ids, read_decomposed, read_top, &
                                read_finetop, read_soil_albedo, read_pft_type)
    !
    ! !DESCRIPTION:
    ! Read the surface dataset and keep the rows for the cells this rank owns.
    !
    implicit none
    !
    integer         , intent(in) :: iulog        ! log unit
    character(len=*), intent(in) :: fname        ! surface dataset
    integer         , intent(in) :: gsize        ! ni*nj, for cross-checking
    integer         , intent(in) :: cell_ids(:)  ! 1-based global grid IDs owned here
    logical         , intent(in) :: read_decomposed ! false if cell_ids repeat
    logical, optional, intent(in) :: read_top     ! also read the TOP fields
    logical, optional, intent(in) :: read_finetop ! also read the fineTOP fields
    logical, optional, intent(in) :: read_soil_albedo ! also read ALBSAT_*, ALBDRY_*
    logical, optional, intent(in) :: read_pft_type    ! also read PFT_TYPE
    !
    type(file_desc_t) :: ncid
    integer           :: dimid, status
    integer           :: ngrid                    ! gridcell dimension on the file
    integer           :: ncells                   ! cells owned by this rank
    character(len=*), parameter :: subname = 'kelm_read_surfdata'

    ncells = size(cell_ids)
    decomposed = read_decomposed

    if (masterproc) then
       write(iulog,*) trim(subname),': reading surface dataset ',trim(fname)
       call shr_sys_flush(iulog)
    end if

    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot open surface dataset '//trim(fname))
    end if

    ! ---- grid convention and size ----
    if (has_dim(ncid, 'gridcell')) then
       structured = .false.
       ngrid      = get_dimlen(ncid, fname, 'gridcell')
       nlon_s     = 0
       nlat_s     = 0
    else if (has_dim(ncid, 'lsmlon') .and. has_dim(ncid, 'lsmlat')) then
       structured = .true.
       nlon_s     = get_dimlen(ncid, fname, 'lsmlon')
       nlat_s     = get_dimlen(ncid, fname, 'lsmlat')
       ngrid      = nlon_s * nlat_s
    else
       call shr_sys_abort(subname//' ERROR: '//trim(fname)// &
            ' has neither a gridcell dimension nor lsmlon/lsmlat')
    end if

    ! ---- remaining dimensions ----
    numurbl = get_dimlen(ncid, fname, 'numurbl')
    natpft  = get_dimlen(ncid, fname, 'natpft')
    nlevsoi = get_dimlen(ncid, fname, 'nlevsoi')
    lsmpft  = get_dimlen(ncid, fname, 'lsmpft')
    nmonths = get_dimlen(ncid, fname, 'time')

    ! The surface dataset spans the whole grid, ocean cells included, so its
    ! gridcell dimension must equal ni*nj from the domain file. If it does not,
    ! cell_ids -- which are indices into that grid -- do not address this file
    ! and every lookup below would be silently wrong.
    if (ngrid /= gsize) then
       write(iulog,*) trim(subname),': gridcell = ',ngrid,' but ni*nj = ',gsize
       call shr_sys_abort(subname//' ERROR: surface dataset grid does not match the domain')
    end if

    allocate(topo_std(ncells), topo_slope(ncells))
    allocate(pct_natveg(ncells), pct_crop(ncells), pct_lake(ncells), &
             pct_wetland(ncells), pct_glacier(ncells), fmax(ncells), &
             soil_color(ncells))
    allocate(pct_urban(ncells, numurbl))
    allocate(pct_nat_pft(ncells, natpft))
    allocate(pct_sand(ncells, nlevsoi), pct_clay(ncells, nlevsoi), &
             organic(ncells, nlevsoi))
    allocate(urban_region_id(ncells))
    allocate(wtlunit_roof(ncells, numurbl), wtroad_perv(ncells, numurbl))
    allocate(monthly_lai(ncells, lsmpft, nmonths), &
             monthly_sai(ncells, lsmpft, nmonths), &
             monthly_height_top(ncells, lsmpft, nmonths), &
             monthly_height_bot(ncells, lsmpft, nmonths))

    ! ---- subgrid composition ----
    call read_gc_real1d(ncid, fname, 'PCT_NATVEG' , ngrid, cell_ids, pct_natveg)
    call read_gc_real1d(ncid, fname, 'PCT_CROP'   , ngrid, cell_ids, pct_crop)
    call read_gc_real1d(ncid, fname, 'PCT_LAKE'   , ngrid, cell_ids, pct_lake)
    call read_gc_real1d(ncid, fname, 'PCT_WETLAND', ngrid, cell_ids, pct_wetland)
    call read_gc_real1d(ncid, fname, 'PCT_GLACIER', ngrid, cell_ids, pct_glacier)
    call read_gc_real2d(ncid, fname, 'PCT_URBAN'  , ngrid, numurbl, cell_ids, pct_urban)
    call read_gc_real2d(ncid, fname, 'PCT_NAT_PFT', ngrid, natpft , cell_ids, pct_nat_pft)

    ! ---- lake parameters (optional on the file, ELM's fallbacks) ----
    allocate(lakedepth_in(ncells), etalake_in(ncells), lakefetch_in(ncells))
    call read_gc_real1d_opt(iulog, ncid, fname, 'LAKEDEPTH', ngrid, cell_ids, lakedepth_in, lake_spval)
    call read_gc_real1d_opt(iulog, ncid, fname, 'ETALAKE'  , ngrid, cell_ids, etalake_in  , -1.0_r8)
    call read_gc_real1d_opt(iulog, ncid, fname, 'LAKEFETCH', ngrid, cell_ids, lakefetch_in, -1.0_r8)

    ! ---- topography ----
    call read_gc_real1d(ncid, fname, 'STD_ELEV'   , ngrid, cell_ids, topo_std)
    call read_gc_real1d(ncid, fname, 'SLOPE'      , ngrid, cell_ids, topo_slope)
    ! ELM sets a minimum slope (initVerticalMod: col_pp%topo_slope =
    ! max(SLOPE, 0.2)), and every ELM use of the slope (drainage, perched
    ! drainage, h2osfc threshold, micro_sigma) sees the clamped value.
    topo_slope(:) = max(topo_slope(:), 0.2_r8)

    ! ---- TOP solar radiation (ELM: surfrd_get_topo_for_solar_rad) ----
    ! STDEV_ELEV, falling back to STD_ELEV as ELM does; the other four are
    ! required (read_gc_real1d aborts naming a missing one).
    if (present(read_top)) then
       if (read_top) then
          allocate(top_stdev_elev(ncells), top_sky_view(ncells), &
                   top_terrain_config(ncells), top_sinsl_cosas(ncells), &
                   top_sinsl_sinas(ncells))
          if (has_var(ncid, 'STDEV_ELEV')) then
             call read_gc_real1d(ncid, fname, 'STDEV_ELEV', ngrid, cell_ids, top_stdev_elev)
          else
             if (masterproc) write(iulog,*) trim(subname), &
                  ': WARNING: STDEV_ELEV not on fsurdat; using STD_ELEV for TOP'
             call read_gc_real1d(ncid, fname, 'STD_ELEV', ngrid, cell_ids, top_stdev_elev)
          end if
          call read_gc_real1d(ncid, fname, 'SKY_VIEW'      , ngrid, cell_ids, top_sky_view)
          call read_gc_real1d(ncid, fname, 'TERRAIN_CONFIG', ngrid, cell_ids, top_terrain_config)
          call read_gc_real1d(ncid, fname, 'SINSL_COSAS'   , ngrid, cell_ids, top_sinsl_cosas)
          call read_gc_real1d(ncid, fname, 'SINSL_SINAS'   , ngrid, cell_ids, top_sinsl_sinas)
       end if
    end if

    ! ---- fineTOP radiation (ELM: surfrd_finetop_data) ----
    if (present(read_finetop)) then
       if (read_finetop) then
          if (get_dimlen(ncid, fname, 'ndir_horizon_angle') /= ndir_horizon_angle) then
             call shr_sys_abort(subname//' ERROR: ndir_horizon_angle on '//trim(fname)// &
                  ' does not match ELM''s 8')
          end if
          allocate(ft_slope_deg(ncells), ft_aspect_deg(ncells), ft_sky_view_factor(ncells), &
                   ft_terrain_config_factor(ncells), ft_horizon_angle_deg(ncells, ndir_horizon_angle))
          call read_gc_real1d(ncid, fname, 'SLOPE_DEG'            , ngrid, cell_ids, ft_slope_deg)
          call read_gc_real1d(ncid, fname, 'ASPECT_DEG'           , ngrid, cell_ids, ft_aspect_deg)
          call read_gc_real1d(ncid, fname, 'SKY_VIEW_FACTOR'      , ngrid, cell_ids, ft_sky_view_factor)
          call read_gc_real1d(ncid, fname, 'TERRAIN_CONFIG_FACTOR', ngrid, cell_ids, ft_terrain_config_factor)
          call read_gc_real2d(ncid, fname, 'HORIZON_ANGLE_DEG', ngrid, ndir_horizon_angle, &
                              cell_ids, ft_horizon_angle_deg)
       end if
    end if

    ! ---- soil properties ----
    call read_gc_real2d(ncid, fname, 'PCT_SAND', ngrid, nlevsoi, cell_ids, pct_sand)
    call read_gc_real2d(ncid, fname, 'PCT_CLAY', ngrid, nlevsoi, cell_ids, pct_clay)
    call read_gc_real2d(ncid, fname, 'ORGANIC' , ngrid, nlevsoi, cell_ids, organic)
    call read_gc_real1d(ncid, fname, 'FMAX'    , ngrid, cell_ids, fmax)
    call read_gc_int1d (ncid, fname, 'SOIL_COLOR', ngrid, cell_ids, soil_color)

    ! ---- the cell's one PFT (use_single_pft) ----
    if (present(read_pft_type)) then
       if (read_pft_type) then
          allocate(pft_type_cell(ncells))
          call read_gc_int1d(ncid, fname, 'PFT_TYPE', ngrid, cell_ids, pft_type_cell)
          if (any(pft_type_cell < 0) .or. any(pft_type_cell > natpft-1)) then
             call shr_sys_abort(subname//' ERROR: PFT_TYPE outside 0..natpft-1 on '//trim(fname))
          end if
       end if
    end if

    ! ---- soil albedos (ELM: SurfaceAlbedoType :: ReadSoilAlbedo) ----
    if (present(read_soil_albedo)) then
       if (read_soil_albedo) then
          allocate(soil_albsat(ncells, 2), soil_albdry(ncells, 2))
          call read_gc_real1d(ncid, fname, 'ALBSAT_VIS', ngrid, cell_ids, soil_albsat(:,1))
          call read_gc_real1d(ncid, fname, 'ALBSAT_NIR', ngrid, cell_ids, soil_albsat(:,2))
          call read_gc_real1d(ncid, fname, 'ALBDRY_VIS', ngrid, cell_ids, soil_albdry(:,1))
          call read_gc_real1d(ncid, fname, 'ALBDRY_NIR', ngrid, cell_ids, soil_albdry(:,2))
          ! ELM stops on a value outside [0, 1].
          if (any(soil_albsat < 0.0_r8) .or. any(soil_albsat > 1.0_r8) .or. &
              any(soil_albdry < 0.0_r8) .or. any(soil_albdry > 1.0_r8)) then
             call shr_sys_abort(subname//' ERROR: soil albedo outside [0, 1] on '//trim(fname))
          end if
       end if
    end if

    ! ---- urban validity ----
    call read_gc_int1d(ncid, fname, 'URBAN_REGION_ID', ngrid, cell_ids, urban_region_id)
    call read_gc_real2d(ncid, fname, 'WTLUNIT_ROOF', ngrid, numurbl, cell_ids, wtlunit_roof)
    call read_gc_real2d(ncid, fname, 'WTROAD_PERV' , ngrid, numurbl, cell_ids, wtroad_perv)

    ! ---- urban physics parameters (Stage 6.7, U1) ----
    if (has_var(ncid, 'CANYON_HWR') .and. has_dim(ncid, 'nlevurb') .and. &
        has_dim(ncid, 'numrad')) then
       nlevurb    = get_dimlen(ncid, fname, 'nlevurb')
       numrad_urb = get_dimlen(ncid, fname, 'numrad')
       allocate(canyon_hwr_in(ncells,numurbl), ht_roof_in(ncells,numurbl), &
                wind_hgt_canyon_in(ncells,numurbl), em_roof_in(ncells,numurbl), &
                em_wall_in(ncells,numurbl), em_improad_in(ncells,numurbl), &
                em_perroad_in(ncells,numurbl), thick_roof_in(ncells,numurbl), &
                thick_wall_in(ncells,numurbl), t_building_min_in(ncells,numurbl), &
                t_building_max_in(ncells,numurbl), nlev_improad_in(ncells,numurbl))
       allocate(alb_roof_dir_in(ncells,numurbl,numrad_urb), alb_roof_dif_in(ncells,numurbl,numrad_urb), &
                alb_wall_dir_in(ncells,numurbl,numrad_urb), alb_wall_dif_in(ncells,numurbl,numrad_urb), &
                alb_improad_dir_in(ncells,numurbl,numrad_urb), alb_improad_dif_in(ncells,numurbl,numrad_urb), &
                alb_perroad_dir_in(ncells,numurbl,numrad_urb), alb_perroad_dif_in(ncells,numurbl,numrad_urb))
       allocate(tk_roof_in(ncells,numurbl,nlevurb), tk_wall_in(ncells,numurbl,nlevurb), &
                tk_improad_in(ncells,numurbl,nlevurb), cv_roof_in(ncells,numurbl,nlevurb), &
                cv_wall_in(ncells,numurbl,nlevurb), cv_improad_in(ncells,numurbl,nlevurb))
       call read_gc_real2d(ncid, fname, 'CANYON_HWR'     , ngrid, numurbl, cell_ids, canyon_hwr_in)
       call read_gc_real2d(ncid, fname, 'HT_ROOF'        , ngrid, numurbl, cell_ids, ht_roof_in)
       call read_gc_real2d(ncid, fname, 'WIND_HGT_CANYON', ngrid, numurbl, cell_ids, wind_hgt_canyon_in)
       call read_gc_real2d(ncid, fname, 'EM_ROOF'        , ngrid, numurbl, cell_ids, em_roof_in)
       call read_gc_real2d(ncid, fname, 'EM_WALL'        , ngrid, numurbl, cell_ids, em_wall_in)
       call read_gc_real2d(ncid, fname, 'EM_IMPROAD'     , ngrid, numurbl, cell_ids, em_improad_in)
       call read_gc_real2d(ncid, fname, 'EM_PERROAD'     , ngrid, numurbl, cell_ids, em_perroad_in)
       call read_gc_real2d(ncid, fname, 'THICK_ROOF'     , ngrid, numurbl, cell_ids, thick_roof_in)
       call read_gc_real2d(ncid, fname, 'THICK_WALL'     , ngrid, numurbl, cell_ids, thick_wall_in)
       call read_gc_real2d(ncid, fname, 'T_BUILDING_MIN' , ngrid, numurbl, cell_ids, t_building_min_in)
       call read_gc_real2d(ncid, fname, 'T_BUILDING_MAX' , ngrid, numurbl, cell_ids, t_building_max_in)
       ! Integer on the file; netCDF converts on the read.
       call read_gc_real2d(ncid, fname, 'NLEV_IMPROAD'   , ngrid, numurbl, cell_ids, nlev_improad_in)
       call read_gc_real3d(ncid, fname, 'ALB_ROOF_DIR'   , ngrid, numurbl, numrad_urb, cell_ids, alb_roof_dir_in)
       call read_gc_real3d(ncid, fname, 'ALB_ROOF_DIF'   , ngrid, numurbl, numrad_urb, cell_ids, alb_roof_dif_in)
       call read_gc_real3d(ncid, fname, 'ALB_WALL_DIR'   , ngrid, numurbl, numrad_urb, cell_ids, alb_wall_dir_in)
       call read_gc_real3d(ncid, fname, 'ALB_WALL_DIF'   , ngrid, numurbl, numrad_urb, cell_ids, alb_wall_dif_in)
       call read_gc_real3d(ncid, fname, 'ALB_IMPROAD_DIR', ngrid, numurbl, numrad_urb, cell_ids, alb_improad_dir_in)
       call read_gc_real3d(ncid, fname, 'ALB_IMPROAD_DIF', ngrid, numurbl, numrad_urb, cell_ids, alb_improad_dif_in)
       call read_gc_real3d(ncid, fname, 'ALB_PERROAD_DIR', ngrid, numurbl, numrad_urb, cell_ids, alb_perroad_dir_in)
       call read_gc_real3d(ncid, fname, 'ALB_PERROAD_DIF', ngrid, numurbl, numrad_urb, cell_ids, alb_perroad_dif_in)
       call read_gc_real3d(ncid, fname, 'TK_ROOF'        , ngrid, numurbl, nlevurb, cell_ids, tk_roof_in)
       call read_gc_real3d(ncid, fname, 'TK_WALL'        , ngrid, numurbl, nlevurb, cell_ids, tk_wall_in)
       call read_gc_real3d(ncid, fname, 'TK_IMPROAD'     , ngrid, numurbl, nlevurb, cell_ids, tk_improad_in)
       call read_gc_real3d(ncid, fname, 'CV_ROOF'        , ngrid, numurbl, nlevurb, cell_ids, cv_roof_in)
       call read_gc_real3d(ncid, fname, 'CV_WALL'        , ngrid, numurbl, nlevurb, cell_ids, cv_wall_in)
       call read_gc_real3d(ncid, fname, 'CV_IMPROAD'     , ngrid, numurbl, nlevurb, cell_ids, cv_improad_in)
       urban_params_read = .true.
    end if

    ! ---- satellite phenology ----
    ! MONTHLY_* are either (time, lsmpft, gridcell), or, on reduced-dimension
    ! datasets with a single PFT per gridcell, (time, gridcell) with
    ! PFT_TYPE(gridcell) naming that PFT. ELM (SatellitePhenologyMod) gives a
    ! vegetated patch the gridcell's value when its PFT equals PFT_TYPE and zero
    ! otherwise. Expanding the reduced fields here to (cell, lsmpft, month), with
    ! zeros for every other PFT, gives each patch the same values downstream.
    if (var_ndims(ncid, fname, 'MONTHLY_LAI') == 2) then
       call read_monthly_reduced(iulog, ncid, fname, ngrid, cell_ids)
    else
       call read_gc_real3d(ncid, fname, 'MONTHLY_LAI', ngrid, lsmpft, nmonths, &
                           cell_ids, monthly_lai)
       call read_gc_real3d(ncid, fname, 'MONTHLY_SAI', ngrid, lsmpft, nmonths, &
                           cell_ids, monthly_sai)
       call read_gc_real3d(ncid, fname, 'MONTHLY_HEIGHT_TOP', ngrid, lsmpft, nmonths, &
                           cell_ids, monthly_height_top)
       call read_gc_real3d(ncid, fname, 'MONTHLY_HEIGHT_BOT', ngrid, lsmpft, nmonths, &
                           cell_ids, monthly_height_bot)
    end if

    call free_iodescs()
    call pio_closefile(ncid)

    surfdata_read = .true.

    if (masterproc) then
       write(iulog,*) trim(subname),': gridcell = ',ngrid,' numurbl = ',numurbl, &
                      ' natpft = ',natpft,' nlevsoi = ',nlevsoi, &
                      ' lsmpft = ',lsmpft,' months = ',nmonths
       call shr_sys_flush(iulog)
    end if

  end subroutine kelm_read_surfdata

  !-----------------------------------------------------------------------
  subroutine get_iodesc(ngrid, extra, xtype, cell_ids, idx)
    !
    ! !DESCRIPTION:
    ! Return the slot of the PIO decomposition for fields with these non-grid
    ! dimensions, building it the first time. `extra` is in Fortran order, so
    ! fastest first, and follows the grid dimensions. Each level repeats the
    ! cells this rank owns, offset by a level of the global grid, so a rank's
    ! buffer comes back as (cell, extra...).
    !
    implicit none
    integer, intent(in)  :: ngrid
    integer, intent(in)  :: extra(:)
    integer, intent(in)  :: xtype
    integer, intent(in)  :: cell_ids(:)
    integer, intent(out) :: idx
    !
    integer, allocatable :: dims(:)
    integer(kind=PIO_OFFSET_KIND), allocatable :: compdof(:)
    integer :: i, n, nlev, ncells, ngriddims
    character(len=*), parameter :: subname = 'kelm_read_surfdata::get_iodesc'

    do idx = 1, n_iod
       if (iod_xtype(idx) == xtype .and. iod_nextra(idx) == size(extra)) then
          if (all(iod_extra(1:size(extra), idx) == extra)) return
       end if
    end do

    if (n_iod == max_iod) call shr_sys_abort(subname//' ERROR: too many decompositions')
    n_iod = n_iod + 1
    idx   = n_iod
    iod_xtype(idx)  = xtype
    iod_nextra(idx) = size(extra)
    iod_extra(1:size(extra), idx) = extra

    ngriddims = merge(2, 1, structured)
    allocate(dims(ngriddims + size(extra)))
    if (structured) then
       dims(1:2) = (/nlon_s, nlat_s/)
    else
       dims(1) = ngrid
    end if
    dims(ngriddims+1:) = extra

    ncells = size(cell_ids)
    nlev   = product(extra)
    allocate(compdof(ncells*nlev))
    do n = 1, nlev
       do i = 1, ncells
          compdof((n-1)*ncells + i) = int(n-1, PIO_OFFSET_KIND)*int(ngrid, PIO_OFFSET_KIND) + &
                                      int(cell_ids(i), PIO_OFFSET_KIND)
       end do
    end do
    call pio_initdecomp(pio_subsystem, xtype, dims, compdof, iod(idx))
    deallocate(dims, compdof)

  end subroutine get_iodesc

  !-----------------------------------------------------------------------
  subroutine free_iodescs()
    implicit none
    integer :: idx

    do idx = 1, n_iod
       call pio_freedecomp(pio_subsystem, iod(idx))
    end do
    n_iod = 0

  end subroutine free_iodescs

  !-----------------------------------------------------------------------
  subroutine read_darray_real(ncid, fname, varname, ngrid, extra, cell_ids, buf, frame)
    !
    ! !DESCRIPTION:
    ! Read the owned cells of a real field, in parallel. With `frame`, read that
    ! record of a field whose slowest dimension is time.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid
    integer          , intent(in)    :: extra(:)
    integer          , intent(in)    :: cell_ids(:)
    real(r8)         , intent(inout) :: buf(:)
    integer, optional, intent(in)    :: frame
    !
    type(var_desc_t) :: vardesc
    integer :: idx, status
    character(len=*), parameter :: subname = 'kelm_read_surfdata::read_darray_real'

    status = pio_inq_varid(ncid, trim(varname), vardesc)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    call get_iodesc(ngrid, extra, PIO_DOUBLE, cell_ids, idx)
    if (present(frame)) call pio_setframe(ncid, vardesc, int(frame, PIO_OFFSET_KIND))
    call pio_read_darray(ncid, vardesc, iod(idx), buf, status)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot read '//trim(varname)//' from '//trim(fname))
    end if

  end subroutine read_darray_real

  !-----------------------------------------------------------------------
  subroutine read_darray_int(ncid, fname, varname, ngrid, cell_ids, buf)
    !
    ! !DESCRIPTION:
    ! Read the owned cells of a (gridcell) integer field, in parallel.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid
    integer          , intent(in)    :: cell_ids(:)
    integer          , intent(inout) :: buf(:)
    !
    type(var_desc_t) :: vardesc
    integer :: idx, status
    integer :: no_extra(0)
    character(len=*), parameter :: subname = 'kelm_read_surfdata::read_darray_int'

    status = pio_inq_varid(ncid, trim(varname), vardesc)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    call get_iodesc(ngrid, no_extra, PIO_INT, cell_ids, idx)
    call pio_read_darray(ncid, vardesc, iod(idx), buf, status)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot read '//trim(varname)//' from '//trim(fname))
    end if

  end subroutine read_darray_int

  !-----------------------------------------------------------------------
  logical function slowest_dim_is_time(ncid, fname, varname)
    !
    ! !DESCRIPTION:
    ! True if the field's slowest dimension is time, as ncd_io checks in ELM.
    ! PIO decompositions do not include that dimension: it is read by frame.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    !
    type(var_desc_t) :: vardesc
    integer :: dids(8), ndims, status
    character(len=32) :: dimname
    character(len=*), parameter :: subname = 'kelm_read_surfdata::slowest_dim_is_time'

    status = pio_inq_varid(ncid, trim(varname), vardesc)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    status = pio_inq_varndims(ncid, vardesc, ndims)
    status = pio_inq_vardimid(ncid, vardesc, dids(1:ndims))
    status = pio_inq_dimname(ncid, dids(ndims), dimname)
    slowest_dim_is_time = (trim(dimname) == 'time')

  end function slowest_dim_is_time

  !-----------------------------------------------------------------------
  integer function var_ndims(ncid, fname, varname)
    !
    ! !DESCRIPTION:
    ! Number of dimensions of a variable on the file.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    !
    type(var_desc_t) :: vardesc
    integer :: status
    character(len=*), parameter :: subname = 'kelm_read_surfdata::var_ndims'

    status = pio_inq_varid(ncid, trim(varname), vardesc)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    status = pio_inq_varndims(ncid, vardesc, var_ndims)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot inquire '//trim(varname)//' on '//trim(fname))
    end if

  end function var_ndims

  !-----------------------------------------------------------------------
  subroutine read_monthly_2d(ncid, fname, varname, ngrid, cell_ids, buf)
    !
    ! !DESCRIPTION:
    ! Read a VAR(time, gridcell) field for the owned cells as (cell, month).
    ! Decomposed reads go one time frame at a time, as read_gc_real3d does for
    ! the full MONTHLY_* fields, since PIO decompositions leave time out.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid
    integer          , intent(in)    :: cell_ids(:)
    real(r8)         , intent(inout) :: buf(:,:)
    !
    integer :: m
    integer :: no_extra(0)

    if (decomposed .and. slowest_dim_is_time(ncid, fname, varname)) then
       do m = 1, nmonths
          call read_darray_real(ncid, fname, varname, ngrid, no_extra, cell_ids, &
                                buf(:,m), frame=m)
       end do
    else
       call read_gc_real2d(ncid, fname, varname, ngrid, nmonths, cell_ids, buf)
    end if

  end subroutine read_monthly_2d

  !-----------------------------------------------------------------------
  subroutine read_monthly_reduced(iulog, ncid, fname, ngrid, cell_ids)
    !
    ! !DESCRIPTION:
    ! Read reduced-dimension phenology, MONTHLY_*(time, gridcell) plus
    ! PFT_TYPE(gridcell), into the full monthly_*(cell, lsmpft, month) arrays.
    ! Each cell's values go to its PFT_TYPE slot; every other PFT gets zero, as
    ! does bare ground (PFT 0), matching ELM's readMonthlyVegetation and
    ! readAnnualVegetation for these datasets.
    !
    implicit none
    integer          , intent(in)    :: iulog
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname
    integer          , intent(in)    :: ngrid
    integer          , intent(in)    :: cell_ids(:)
    !
    integer , allocatable :: pft_type(:)
    real(r8), allocatable :: buf(:,:)   ! (cell, month)
    integer :: ncells, i, ip
    character(len=*), parameter :: subname = 'kelm_read_surfdata::read_monthly_reduced'

    ncells = size(cell_ids)
    allocate(pft_type(ncells), buf(ncells, nmonths))

    call read_gc_int1d(ncid, fname, 'PFT_TYPE', ngrid, cell_ids, pft_type)
    if (ncells > 0) then
       if (minval(pft_type) < 0 .or. maxval(pft_type) > lsmpft-1) then
          call shr_sys_abort(subname//' ERROR: PFT_TYPE out of range on '//trim(fname))
       end if
    end if

    monthly_lai(:,:,:)        = 0.0_r8
    monthly_sai(:,:,:)        = 0.0_r8
    monthly_height_top(:,:,:) = 0.0_r8
    monthly_height_bot(:,:,:) = 0.0_r8

    call read_monthly_2d(ncid, fname, 'MONTHLY_LAI', ngrid, cell_ids, buf)
    do i = 1, ncells
       ip = pft_type(i) + 1                 ! 1-based slot, bare ground = 1
       if (ip > 1) monthly_lai(i, ip, :) = buf(i, :)
    end do
    call read_monthly_2d(ncid, fname, 'MONTHLY_SAI', ngrid, cell_ids, buf)
    do i = 1, ncells
       ip = pft_type(i) + 1
       if (ip > 1) monthly_sai(i, ip, :) = buf(i, :)
    end do
    call read_monthly_2d(ncid, fname, 'MONTHLY_HEIGHT_TOP', ngrid, cell_ids, buf)
    do i = 1, ncells
       ip = pft_type(i) + 1
       if (ip > 1) monthly_height_top(i, ip, :) = buf(i, :)
    end do
    call read_monthly_2d(ncid, fname, 'MONTHLY_HEIGHT_BOT', ngrid, cell_ids, buf)
    do i = 1, ncells
       ip = pft_type(i) + 1
       if (ip > 1) monthly_height_bot(i, ip, :) = buf(i, :)
    end do

    if (masterproc) then
       write(iulog,*) trim(subname),': reduced-dimension MONTHLY_* expanded by PFT_TYPE'
       call shr_sys_flush(iulog)
    end if

    deallocate(pft_type, buf)

  end subroutine read_monthly_reduced

  !-----------------------------------------------------------------------
  logical function has_dim(ncid, dimname)
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: dimname
    integer :: dimid, status

    status  = pio_inq_dimid(ncid, trim(dimname), dimid)
    has_dim = (status == PIO_NOERR)

  end function has_dim

  !-----------------------------------------------------------------------
  logical function has_var(ncid, varname)
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: varname
    integer :: varid, status

    call pio_seterrorhandling(ncid, PIO_BCAST_ERROR)
    status  = pio_inq_varid(ncid, trim(varname), varid)
    call pio_seterrorhandling(ncid, PIO_INTERNAL_ERROR)
    has_var = (status == PIO_NOERR)

  end function has_var

  !-----------------------------------------------------------------------
  integer function get_dimlen(ncid, fname, dimname)
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, dimname
    integer :: dimid, status
    character(len=*), parameter :: subname = 'kelm_read_surfdata::get_dimlen'

    status = pio_inq_dimid(ncid, trim(dimname), dimid)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(dimname)//' dimension on '//trim(fname))
    end if
    status = pio_inq_dimlen(ncid, dimid, get_dimlen)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot read '//trim(dimname)//' from '//trim(fname))
    end if

  end function get_dimlen

  !-----------------------------------------------------------------------
  subroutine kelm_read_surfdata_bgc(iulog, fname, cell_ids)
    !
    ! !DESCRIPTION:
    ! BGC mode (B7d): the surface fields ELM's CNStateType reads at init
    ! (InitCold): gdp, peatf and abm (required, as ELM's endrun), SOIL_ORDER
    ! (12 where absent, as ELM), and the four P pools LABILE_P, SECONDARY_P,
    ! OCCLUDED_P, APATITE_P. ELM runs with pdatasets_present = .false. when a
    ! P pool is absent; kELM supports only the _cnp files that carry them
    ! (B-8), so a missing pool is an error. After kelm_read_surfdata, whose
    ! grid convention this reuses.
    !
    implicit none
    integer         , intent(in) :: iulog
    character(len=*), intent(in) :: fname
    integer         , intent(in) :: cell_ids(:)
    !
    type(file_desc_t) :: ncid
    integer :: status, ncells, ngrid, varid
    character(len=*), parameter :: subname = 'kelm_read_surfdata_bgc'

    ncells = size(cell_ids)
    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: cannot open '//trim(fname))
    if (structured) then
       ngrid = nlon_s * nlat_s
    else
       ngrid = get_dimlen(ncid, fname, 'gridcell')
    end if
    allocate(bgc_gdp(ncells), bgc_peatf(ncells), bgc_abm(ncells), bgc_soilorder(ncells), &
             bgc_labp(ncells), bgc_secp(ncells), bgc_occp(ncells), bgc_prip(ncells))
    call read_gc_real1d(ncid, fname, 'gdp'  , ngrid, cell_ids, bgc_gdp)
    call read_gc_real1d(ncid, fname, 'peatf', ngrid, cell_ids, bgc_peatf)
    call read_gc_real1d(ncid, fname, 'abm'  , ngrid, cell_ids, bgc_abm)
    call read_gc_real1d_opt(iulog, ncid, fname, 'SOIL_ORDER', ngrid, cell_ids, bgc_soilorder, 12._r8)
    call pio_seterrorhandling(ncid, PIO_BCAST_ERROR)
    status = pio_inq_varid(ncid, 'LABILE_P', varid)
    call pio_seterrorhandling(ncid, PIO_INTERNAL_ERROR)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: '//trim(fname)//' has no P pools (LABILE_P ...); '// &
            'kELM BGC needs a _cnp surface dataset')
    end if
    call read_gc_real1d(ncid, fname, 'LABILE_P'   , ngrid, cell_ids, bgc_labp)
    call read_gc_real1d(ncid, fname, 'SECONDARY_P', ngrid, cell_ids, bgc_secp)
    call read_gc_real1d(ncid, fname, 'OCCLUDED_P' , ngrid, cell_ids, bgc_occp)
    call read_gc_real1d(ncid, fname, 'APATITE_P'  , ngrid, cell_ids, bgc_prip)
    call pio_closefile(ncid)
    if (masterproc .and. ncells > 0) then
       write(iulog,*) subname,': cell 1 gdp ',bgc_gdp(1),' peatf ',bgc_peatf(1),' abm ',bgc_abm(1), &
            ' soil order ',bgc_soilorder(1)
       write(iulog,*) subname,': cell 1 P pools labile ',bgc_labp(1),' secondary ',bgc_secp(1), &
            ' occluded ',bgc_occp(1),' apatite ',bgc_prip(1)
    end if

  end subroutine kelm_read_surfdata_bgc

  !-----------------------------------------------------------------------
  subroutine kelm_read_surfdata_crop(iulog, fname, cell_ids)
    !
    ! !DESCRIPTION:
    ! Crop mode (crop plan C4): PCT_CFT (required) and NFERT / PFERT (zero
    ! where absent, with ELM's warning). ELM: surfrdMod :: surfrd_cftformat.
    ! After kelm_read_surfdata, whose grid convention this reuses.
    !
    implicit none
    integer         , intent(in) :: iulog
    character(len=*), intent(in) :: fname
    integer         , intent(in) :: cell_ids(:)
    !
    type(file_desc_t) :: ncid
    integer :: status, ncells, ngrid
    character(len=*), parameter :: subname = 'kelm_read_surfdata_crop'

    ncells = size(cell_ids)
    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: cannot open '//trim(fname))
    if (structured) then
       ngrid = nlon_s * nlat_s
    else
       ngrid = get_dimlen(ncid, fname, 'gridcell')
    end if
    if (.not. has_dim(ncid, 'cft')) then
       call shr_sys_abort(subname//' ERROR: '//trim(fname)//' has no cft dimension; '// &
            'the crop model needs a surface dataset with PCT_CFT')
    end if
    ncft = get_dimlen(ncid, fname, 'cft')
    allocate(pct_cft(ncells, ncft), nfert_cft(ncells, ncft), pfert_cft(ncells, ncft))
    call read_gc_real2d(ncid, fname, 'PCT_CFT', ngrid, ncft, cell_ids, pct_cft)
    call read_gc_real2d_opt(iulog, ncid, fname, 'NFERT', ngrid, ncft, cell_ids, nfert_cft)
    call read_gc_real2d_opt(iulog, ncid, fname, 'PFERT', ngrid, ncft, cell_ids, pfert_cft)
    call pio_closefile(ncid)
    if (masterproc .and. ncells > 0) then
       write(iulog,*) subname,': cft = ',ncft,'; cell 1 PCT_CROP ',pct_crop(1), &
            ' sum(PCT_CFT) ',sum(pct_cft(1,:))
    end if

  end subroutine kelm_read_surfdata_crop

  !-----------------------------------------------------------------------
  subroutine kelm_read_landuse_years(iulog, fname, gsize, years)
    !
    ! !DESCRIPTION:
    ! Transient land use: the YEAR of every time on flanduse_timeseries, after
    ! checking the file's grid and PFTs against the surface dataset's.
    ! After kelm_read_surfdata, whose grid convention this reuses.
    ! ELM: dynFileMod :: constructor, dynpft_init
    !
    implicit none
    integer             , intent(in)  :: iulog
    character(len=*)    , intent(in)  :: fname
    integer             , intent(in)  :: gsize
    integer, allocatable, intent(out) :: years(:)
    !
    type(file_desc_t) :: ncid
    integer :: status, ngrid, varid, ntime
    character(len=*), parameter :: subname = 'kelm_read_landuse_years'

    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: cannot open '//trim(fname))
    if (structured) then
       ngrid = get_dimlen(ncid, fname, 'lsmlon') * get_dimlen(ncid, fname, 'lsmlat')
    else
       ngrid = get_dimlen(ncid, fname, 'gridcell')
    end if
    if (ngrid /= gsize) call shr_sys_abort(subname//' ERROR: the grid of '//trim(fname)// &
         ' does not match the domain')
    if (get_dimlen(ncid, fname, 'natpft') /= natpft) &
         call shr_sys_abort(subname//' ERROR: natpft of '//trim(fname)//' does not match fsurdat')
    ntime = get_dimlen(ncid, fname, 'time')
    allocate(years(ntime))
    status = pio_inq_varid(ncid, 'YEAR', varid)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: no YEAR on '//trim(fname))
    status = pio_get_var(ncid, varid, years)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: cannot read YEAR from '//trim(fname))
    call pio_closefile(ncid)
    if (masterproc) then
       write(iulog,*) subname,': ',trim(fname),' holds ',ntime,' years, ',years(1),' to ',years(ntime)
    end if

  end subroutine kelm_read_landuse_years

  !-----------------------------------------------------------------------
  subroutine kelm_read_landuse_pft(fname, gsize, cell_ids, nt, pct)
    !
    ! !DESCRIPTION:
    ! PCT_NAT_PFT (cell, pft) at time nt of flanduse_timeseries, as stored.
    !
    implicit none
    character(len=*), intent(in)  :: fname
    integer         , intent(in)  :: gsize, nt
    integer         , intent(in)  :: cell_ids(:)
    real(r8)        , intent(out) :: pct(:,:)
    !
    type(file_desc_t) :: ncid
    integer :: status
    real(r8), allocatable :: buf(:)
    character(len=*), parameter :: subname = 'kelm_read_landuse_pft'

    ! Perf mode repeats cells, which a decomposed read cannot do.
    if (.not. decomposed) call shr_sys_abort(subname//' ERROR: transient land use is not '// &
         'supported in perf mode')
    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: cannot open '//trim(fname))
    if (.not. slowest_dim_is_time(ncid, fname, 'PCT_NAT_PFT')) &
         call shr_sys_abort(subname//' ERROR: PCT_NAT_PFT has no time dimension on '//trim(fname))
    allocate(buf(size(cell_ids)*natpft))
    call read_darray_real(ncid, fname, 'PCT_NAT_PFT', gsize, (/natpft/), cell_ids, buf, frame=nt)
    pct = reshape(buf, (/size(cell_ids), natpft/))
    deallocate(buf)
    call free_iodescs()
    call pio_closefile(ncid)

  end subroutine kelm_read_landuse_pft

  !-----------------------------------------------------------------------
  subroutine kelm_read_landuse_crop(iulog, fname, gsize, cell_ids, nt, crop, cft, nfert, pfert)
    !
    ! !DESCRIPTION:
    ! PCT_CROP (cell) and PCT_CFT, FERTNITRO_CFT, FERTPHOSP_CFT (cell, cft) at
    ! time nt of flanduse_timeseries, as stored. The file need not hold the
    ! fertilizer: absent, it is zero, as in ELM.
    ! ELM: dyncropFileMod :: dyncrop_init, dyncrop_interp
    !
    implicit none
    integer         , intent(in)  :: iulog
    character(len=*), intent(in)  :: fname
    integer         , intent(in)  :: gsize, nt
    integer         , intent(in)  :: cell_ids(:)
    real(r8)        , intent(out) :: crop(:), cft(:,:), nfert(:,:), pfert(:,:)
    !
    type(file_desc_t) :: ncid
    integer :: status
    integer :: no_extra(0)
    character(len=*), parameter :: subname = 'kelm_read_landuse_crop'

    if (.not. decomposed) call shr_sys_abort(subname//' ERROR: transient land use is not '// &
         'supported in perf mode')
    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: cannot open '//trim(fname))
    if (get_dimlen(ncid, fname, 'cft') /= ncft) &
         call shr_sys_abort(subname//' ERROR: cft of '//trim(fname)//' does not match fsurdat')
    if (.not. slowest_dim_is_time(ncid, fname, 'PCT_CROP')) &
         call shr_sys_abort(subname//' ERROR: PCT_CROP has no time dimension on '//trim(fname))
    call read_darray_real(ncid, fname, 'PCT_CROP', gsize, no_extra, cell_ids, crop, frame=nt)
    call read_cft('PCT_CFT', cft, .true.)
    call read_cft('FERTNITRO_CFT', nfert, .false.)
    call read_cft('FERTPHOSP_CFT', pfert, .false.)
    call free_iodescs()
    call pio_closefile(ncid)

  contains

    subroutine read_cft(name, out, required)
      character(len=*), intent(in)  :: name
      real(r8)        , intent(out) :: out(:,:)
      logical         , intent(in)  :: required
      real(r8), allocatable :: buf(:)

      if (.not. required) then
         if (.not. has_var(ncid, name)) then
            out = 0._r8
            if (masterproc) write(iulog,*) subname,' WARNING: ',name,' NOT on ',trim(fname),', zero out'
            return
         end if
      end if
      if (.not. slowest_dim_is_time(ncid, fname, name)) &
           call shr_sys_abort(subname//' ERROR: '//name//' has no time dimension on '//trim(fname))
      allocate(buf(size(cell_ids)*ncft))
      call read_darray_real(ncid, fname, name, gsize, (/ncft/), cell_ids, buf, frame=nt)
      out = reshape(buf, (/size(cell_ids), ncft/))
      deallocate(buf)
    end subroutine read_cft

  end subroutine kelm_read_landuse_crop

  !-----------------------------------------------------------------------
  subroutine kelm_read_landuse_harvest(fname, gsize, cell_ids, nt, harvest)
    !
    ! !DESCRIPTION:
    ! The wood harvest rate [1/yr] at time nt of flanduse_timeseries: the sum
    ! of the five harvest types, in ELM's order.
    ! ELM: dynHarvestMod :: harvest_varnames, summed as CNHarvest does
    !
    implicit none
    character(len=*), intent(in)  :: fname
    integer         , intent(in)  :: gsize, nt
    integer         , intent(in)  :: cell_ids(:)
    real(r8)        , intent(out) :: harvest(:)
    !
    type(file_desc_t) :: ncid
    integer :: status, i
    integer :: no_extra(0)
    real(r8), allocatable :: buf(:)
    character(len=11), parameter :: names(5) = [character(len=11) :: &
         'HARVEST_VH1', 'HARVEST_VH2', 'HARVEST_SH1', 'HARVEST_SH2', 'HARVEST_SH3']
    character(len=*), parameter :: subname = 'kelm_read_landuse_harvest'

    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//' ERROR: cannot open '//trim(fname))
    allocate(buf(size(cell_ids)))
    harvest = 0._r8
    do i = 1, size(names)
       if (.not. slowest_dim_is_time(ncid, fname, trim(names(i)))) &
            call shr_sys_abort(subname//' ERROR: '//trim(names(i))//' has no time dimension on '//trim(fname))
       call read_darray_real(ncid, fname, trim(names(i)), gsize, no_extra, cell_ids, buf, frame=nt)
       harvest = harvest + buf
    end do
    deallocate(buf)
    call free_iodescs()
    call pio_closefile(ncid)

  end subroutine kelm_read_landuse_harvest

  !-----------------------------------------------------------------------
  subroutine read_gc_real2d_opt(iulog, ncid, fname, varname, ngrid, nsecond, cell_ids, out)
    !
    ! As read_gc_real2d; an absent variable gives zeros and ELM's warning
    ! (surfrd_cftformat: "NFERT NOT on surfdata file zero out").
    !
    implicit none
    integer          , intent(in)    :: iulog
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid, nsecond
    integer          , intent(in)    :: cell_ids(:)
    real(r8)         , intent(inout) :: out(:,:)
    integer :: varid, status

    call pio_seterrorhandling(ncid, PIO_BCAST_ERROR)
    status = pio_inq_varid(ncid, trim(varname), varid)
    call pio_seterrorhandling(ncid, PIO_INTERNAL_ERROR)
    if (status == PIO_NOERR) then
       call read_gc_real2d(ncid, fname, varname, ngrid, nsecond, cell_ids, out)
    else
       out(:,:) = 0.0_r8
       if (masterproc) write(iulog,*) ' WARNING: ',trim(varname),' NOT on surfdata file zero out'
    end if
  end subroutine read_gc_real2d_opt

  !-----------------------------------------------------------------------
  subroutine read_gc_real1d(ncid, fname, varname, ngrid, cell_ids, out)
    !
    ! !DESCRIPTION:
    ! Read a (gridcell) real field globally and keep the owned cells.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid
    integer          , intent(in)    :: cell_ids(:)
    real(r8)         , intent(inout) :: out(:)
    !
    real(r8), allocatable :: glob(:), buf2d(:,:)
    integer :: varid, status, i
    integer :: no_extra(0)
    character(len=*), parameter :: subname = 'kelm_read_surfdata::read_gc_real1d'

    if (decomposed) then
       call read_darray_real(ncid, fname, varname, ngrid, no_extra, cell_ids, out)
       return
    end if

    allocate(glob(ngrid))
    status = pio_inq_varid(ncid, trim(varname), varid)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    if (structured) then
       allocate(buf2d(nlon_s, nlat_s))
       status = pio_get_var(ncid, varid, buf2d)
       glob = reshape(buf2d, (/ngrid/))
       deallocate(buf2d)
    else
       status = pio_get_var(ncid, varid, glob)
    end if
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot read '//trim(varname)//' from '//trim(fname))
    end if

    do i = 1, size(cell_ids)
       out(i) = glob(cell_ids(i))
    end do

    deallocate(glob)

  end subroutine read_gc_real1d

  !-----------------------------------------------------------------------
  subroutine read_gc_real1d_opt(iulog, ncid, fname, varname, ngrid, cell_ids, out, fill)
    !
    ! !DESCRIPTION:
    ! As read_gc_real1d, but a variable absent from the file is not an error:
    ! every cell gets `fill` and the master says so, as ELM's reader does.
    !
    implicit none
    integer          , intent(in)    :: iulog
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid
    integer          , intent(in)    :: cell_ids(:)
    real(r8)         , intent(inout) :: out(:)
    real(r8)         , intent(in)    :: fill
    integer :: varid, status

    call pio_seterrorhandling(ncid, PIO_BCAST_ERROR)
    status = pio_inq_varid(ncid, trim(varname), varid)
    call pio_seterrorhandling(ncid, PIO_INTERNAL_ERROR)
    if (status == PIO_NOERR) then
       call read_gc_real1d(ncid, fname, varname, ngrid, cell_ids, out)
    else
       out(:) = fill
       if (masterproc) write(iulog,*) 'kelm_read_surfdata: WARNING: ', &
            trim(varname),' not on ',trim(fname),'; using ',fill
    end if

  end subroutine read_gc_real1d_opt

  !-----------------------------------------------------------------------
  subroutine read_gc_int1d(ncid, fname, varname, ngrid, cell_ids, out)
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid
    integer          , intent(in)    :: cell_ids(:)
    integer          , intent(inout) :: out(:)
    !
    integer, allocatable :: glob(:), ibuf2d(:,:)
    integer :: varid, status, i
    character(len=*), parameter :: subname = 'kelm_read_surfdata::read_gc_int1d'

    if (decomposed) then
       call read_darray_int(ncid, fname, varname, ngrid, cell_ids, out)
       return
    end if

    allocate(glob(ngrid))
    status = pio_inq_varid(ncid, trim(varname), varid)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    if (structured) then
       allocate(ibuf2d(nlon_s, nlat_s))
       status = pio_get_var(ncid, varid, ibuf2d)
       glob = reshape(ibuf2d, (/ngrid/))
       deallocate(ibuf2d)
    else
       status = pio_get_var(ncid, varid, glob)
    end if
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot read '//trim(varname)//' from '//trim(fname))
    end if

    do i = 1, size(cell_ids)
       out(i) = glob(cell_ids(i))
    end do

    deallocate(glob)

  end subroutine read_gc_int1d

  !-----------------------------------------------------------------------
  subroutine read_gc_real2d(ncid, fname, varname, ngrid, nsecond, cell_ids, out)
    !
    ! !DESCRIPTION:
    ! Read a real field declared VAR(nsecond, gridcell) on the file and keep the
    ! owned cells, as (cell, nsecond).
    !
    ! Dimension order reverses between CDL and Fortran. In CDL the LAST
    ! dimension varies fastest, so VAR(nsecond, gridcell) has gridcell varying
    ! fastest and the matching Fortran array is glob(ngrid, nsecond) -- gridcell
    ! FIRST. Getting this backwards does not fail, it silently transposes: with
    ! 2 cells x 3 urban types it handed each cell a mix of the other's values
    ! and the landunit percentages summed to 125 and 75 instead of 100.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid, nsecond
    integer          , intent(in)    :: cell_ids(:)
    real(r8)         , intent(inout) :: out(:,:)
    !
    real(r8), allocatable :: glob(:,:), buf3d(:,:,:), buf(:)
    integer :: varid, status, i, k
    character(len=*), parameter :: subname = 'kelm_read_surfdata::read_gc_real2d'

    if (decomposed) then
       allocate(buf(size(cell_ids)*nsecond))
       call read_darray_real(ncid, fname, varname, ngrid, (/nsecond/), cell_ids, buf)
       out = reshape(buf, (/size(cell_ids), nsecond/))
       deallocate(buf)
       return
    end if

    allocate(glob(ngrid, nsecond))
    status = pio_inq_varid(ncid, trim(varname), varid)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    if (structured) then
       allocate(buf3d(nlon_s, nlat_s, nsecond))
       status = pio_get_var(ncid, varid, buf3d)
       glob = reshape(buf3d, (/ngrid, nsecond/))
       deallocate(buf3d)
    else
       status = pio_get_var(ncid, varid, glob)
    end if
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot read '//trim(varname)//' from '//trim(fname))
    end if

    do i = 1, size(cell_ids)
       do k = 1, nsecond
          out(i,k) = glob(cell_ids(i), k)
       end do
    end do

    deallocate(glob)

  end subroutine read_gc_real2d

  !-----------------------------------------------------------------------
  subroutine read_gc_real3d(ncid, fname, varname, ngrid, nsecond, nthird, cell_ids, out)
    !
    ! !DESCRIPTION:
    ! Read a real field declared VAR(nthird, nsecond, gridcell) on the file and
    ! keep the owned cells, as (cell, nsecond, nthird).
    !
    ! Same CDL/Fortran reversal as read_gc_real2d: the LAST CDL dimension varies
    ! fastest, so MONTHLY_LAI(time, lsmpft, gridcell) is glob(ngrid, lsmpft,
    ! time) in Fortran -- gridcell first, time last.
    !
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(in)    :: ngrid, nsecond, nthird
    integer          , intent(in)    :: cell_ids(:)
    real(r8)         , intent(inout) :: out(:,:,:)
    !
    real(r8), allocatable :: glob(:,:,:), buf4d(:,:,:,:), buf(:)
    integer :: varid, status, i, k, m
    character(len=*), parameter :: subname = 'kelm_read_surfdata::read_gc_real3d'

    if (decomposed) then
       if (slowest_dim_is_time(ncid, fname, varname)) then
          allocate(buf(size(cell_ids)*nsecond))
          do m = 1, nthird
             call read_darray_real(ncid, fname, varname, ngrid, (/nsecond/), cell_ids, buf, frame=m)
             out(:,:,m) = reshape(buf, (/size(cell_ids), nsecond/))
          end do
       else
          allocate(buf(size(cell_ids)*nsecond*nthird))
          call read_darray_real(ncid, fname, varname, ngrid, (/nsecond, nthird/), cell_ids, buf)
          out = reshape(buf, (/size(cell_ids), nsecond, nthird/))
       end if
       deallocate(buf)
       return
    end if

    allocate(glob(ngrid, nsecond, nthird))
    status = pio_inq_varid(ncid, trim(varname), varid)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: no '//trim(varname)//' on '//trim(fname))
    end if
    if (structured) then
       allocate(buf4d(nlon_s, nlat_s, nsecond, nthird))
       status = pio_get_var(ncid, varid, buf4d)
       glob = reshape(buf4d, (/ngrid, nsecond, nthird/))
       deallocate(buf4d)
    else
       status = pio_get_var(ncid, varid, glob)
    end if
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//' ERROR: cannot read '//trim(varname)//' from '//trim(fname))
    end if

    do m = 1, nthird
       do k = 1, nsecond
          do i = 1, size(cell_ids)
             out(i,k,m) = glob(cell_ids(i), k, m)
          end do
       end do
    end do

    deallocate(glob)

  end subroutine read_gc_real3d

  !-----------------------------------------------------------------------
  subroutine kelm_surfdata_clean()
    !
    implicit none

    if (associated(pct_natveg))  deallocate(pct_natveg)
    if (associated(bgc_gdp)) deallocate(bgc_gdp, bgc_peatf, bgc_abm, bgc_soilorder, &
                                        bgc_labp, bgc_secp, bgc_occp, bgc_prip)
    if (associated(pct_crop))    deallocate(pct_crop)
    if (associated(pct_cft))     deallocate(pct_cft, nfert_cft, pfert_cft)
    ncft = 0
    if (associated(pct_lake))    deallocate(pct_lake)
    if (associated(lakedepth_in)) deallocate(lakedepth_in)
    if (associated(etalake_in))   deallocate(etalake_in)
    if (associated(lakefetch_in)) deallocate(lakefetch_in)
    if (associated(pct_wetland)) deallocate(pct_wetland)
    if (associated(pct_glacier)) deallocate(pct_glacier)
    if (associated(pct_urban))   deallocate(pct_urban)
    if (associated(pct_nat_pft)) deallocate(pct_nat_pft)
    if (associated(topo_std))    deallocate(topo_std)
    if (associated(topo_slope))  deallocate(topo_slope)
    if (associated(top_stdev_elev)) deallocate(top_stdev_elev, top_sky_view, &
         top_terrain_config, top_sinsl_cosas, top_sinsl_sinas)
    if (associated(ft_slope_deg)) deallocate(ft_slope_deg, ft_aspect_deg, ft_sky_view_factor, &
         ft_terrain_config_factor, ft_horizon_angle_deg)
    if (associated(pct_sand))    deallocate(pct_sand)
    if (associated(pct_clay))    deallocate(pct_clay)
    if (associated(organic))     deallocate(organic)
    if (associated(fmax))        deallocate(fmax)
    if (associated(soil_color))  deallocate(soil_color)
    if (associated(soil_albsat)) deallocate(soil_albsat, soil_albdry)
    if (associated(pft_type_cell)) deallocate(pft_type_cell)
    if (associated(urban_region_id))    deallocate(urban_region_id)
    if (associated(wtlunit_roof))       deallocate(wtlunit_roof)
    if (associated(wtroad_perv))        deallocate(wtroad_perv)
    if (associated(monthly_lai))        deallocate(monthly_lai)
    if (associated(monthly_sai))        deallocate(monthly_sai)
    if (associated(monthly_height_top)) deallocate(monthly_height_top)
    if (associated(monthly_height_bot)) deallocate(monthly_height_bot)
    if (associated(canyon_hwr_in))      deallocate(canyon_hwr_in, ht_roof_in, wind_hgt_canyon_in, &
         em_roof_in, em_wall_in, em_improad_in, em_perroad_in, thick_roof_in, thick_wall_in, &
         t_building_min_in, t_building_max_in, nlev_improad_in, &
         alb_roof_dir_in, alb_roof_dif_in, alb_wall_dir_in, alb_wall_dif_in, &
         alb_improad_dir_in, alb_improad_dif_in, alb_perroad_dir_in, alb_perroad_dif_in, &
         tk_roof_in, tk_wall_in, tk_improad_in, cv_roof_in, cv_wall_in, cv_improad_in)
    urban_params_read = .false.

    surfdata_read = .false.

  end subroutine kelm_surfdata_clean

end module kelmSurfdataMod

module kelmLakeMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! The lake landunit on the coupled path (plan Stage 6.5, L1 and L4): the
  ! Fortran side of kELM's lake surface (lakeCol in the C++).
  !
  ! WHAT THIS OWNS
  !   maps        packed lake column/patch <-> subgrid column/patch, the cell
  !               of each, and the natural column of that cell (the lake reads
  !               its forcing from there, on the device).
  !   init        ELM's lake geometry (initVerticalMod), the soil properties
  !               under the lake (SoilStateType, lake block), and ELM's lake
  !               cold start (ColumnDataType, LakeStateType, FrictionVelocity
  !               InitCold) -- computed here, seeded once by NAME through the
  !               restart registry ("lakecol:<field>"), no per-field setters.
  !   per step    the reference height and shortwave per lake patch, pushed
  !               the way the natural ones are.
  !   history     each cell's natural and lake landunit weights, so h0 is
  !               ELM's landunit-weighted cell mean.
  ! ELM is the reference for behaviour only; nothing is copied.
  !
  ! ONE PATCH PER LAKE COLUMN, of weight 1, so ELM's lake patch fields are
  ! lakeCol fields, indexed by packed lake column k (registry "lakecol:").
  !-----------------------------------------------------------------------

  use shr_kind_mod    , only : r8 => shr_kind_r8
  use shr_sys_mod     , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod    , only : masterproc, iam
  use kelmSubgridMod , only : num_landunits, num_columns, num_patches, &
                               lun_gridcell, lun_itype, lun_wtgcell, &
                               col_landunit, patch_column, istsoil, istdlak, &
                               isturb_tbd, isturb_md, istice, istcrop
  use kelmSurfdataMod, only : lakedepth_in, etalake_in, lakefetch_in, lake_spval
  use kelmSurfaceStateMod, only : col_pct_sand, col_pct_clay, col_organic
  use kelmSoilPropMod, only : nlevsoi, nlevgrnd, nlevsno, nlevtot, &
                               zsoi, dzsoi, zisoi
  use kelmKokkosStateMod, only : kcol_of_col, col_of_kcol, n_kokkos_col
  use kelmForcingMod , only : forc_z, forc_swvdr, forc_swndr, forc_swvdf, forc_swndf
  use kelm_mod       , only : kELMType, KELM_SUCCESS, &
                               kELMAllocateLakeSurface, kELMRestartFieldFind, &
                               kELMRestartFieldSet, kELMRestartFieldGet, &
                               kELMRestartFieldInfo, &
                               kELMHistorySetLandunitWeights

  implicit none
  save
  private

  integer, parameter, public :: nlevlak = 10   ! use_extralakelayers off

  integer, public :: n_lake = 0                 ! packed lake columns = patches
  logical, public :: lake_built = .false.
  integer, public, pointer :: col_of_klake(:)   => null()  ! (n_lake) -> subgrid column
  integer, public, pointer :: patch_of_klake(:) => null()  ! (n_lake) -> subgrid patch
  integer, public, pointer :: cell_of_klake(:)  => null()  ! (n_lake) -> 1-based local cell

  public :: kelm_lake_init
  public :: kelm_lake_apply_finidat
  public :: kelm_lake_push_forcing
  public :: kelm_lake_get
  public :: kelm_lake_clean

  interface lake_set
     module procedure lake_set_1d, lake_set_2d, lake_set_1i
  end interface lake_set

contains

  !-----------------------------------------------------------------------
  subroutine kelm_lake_init(elm, logunit)
    !
    ! Build the lake maps, compute the lake's static fields and cold start,
    ! allocate the lake surface and seed it, and give history the landunit
    ! weights. A no-op on a domain without lake.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: ierr
    character(len=*), parameter :: subname = '(kelm_lake_init) '

    call kelm_lake_clean()
    call build_maps(logunit)
    if (n_lake == 0) return

    call kELMAllocateLakeSurface(elm, n_lake, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMAllocateLakeSurface failed')

    call seed_topology(elm)
    call seed_geometry(elm, logunit)
    call seed_soil_properties(elm, logunit)
    call seed_cold_start(elm, logunit)
    call push_history_weights(elm, logunit)

    lake_built = .true.

  end subroutine kelm_lake_init

  !-----------------------------------------------------------------------
  subroutine build_maps(logunit)
    implicit none
    integer, intent(in) :: logunit
    integer :: c, p, k
    integer, allocatable :: np_of_col(:), patch_of_col(:)
    character(len=*), parameter :: subname = '(kelm_lake_init) '

    n_lake = 0
    do c = 1, num_columns
       if (lun_itype(col_landunit(c)) == istdlak) n_lake = n_lake + 1
    end do
    if (masterproc) write(logunit,*) subname,'rank ',iam,' lake columns ',n_lake
    if (n_lake == 0) return

    allocate(col_of_klake(n_lake), patch_of_klake(n_lake), cell_of_klake(n_lake))
    ! Patches per column in one pass; a scan per lake column is quadratic in
    ! the cells on this rank.
    allocate(np_of_col(num_columns), patch_of_col(num_columns))
    np_of_col = 0
    do p = 1, num_patches
       np_of_col(patch_column(p)) = np_of_col(patch_column(p)) + 1
       patch_of_col(patch_column(p)) = p
    end do
    k = 0
    do c = 1, num_columns
       if (lun_itype(col_landunit(c)) /= istdlak) cycle
       k = k + 1
       col_of_klake(k)  = c
       cell_of_klake(k) = lun_gridcell(col_landunit(c))
       if (np_of_col(c) /= 1) call shr_sys_abort(subname//'ERROR: a lake column must carry exactly one patch')
       patch_of_klake(k) = patch_of_col(c)
    end do
    deallocate(np_of_col, patch_of_col)
    ! Ascending patches on ascending columns: packed patch k is on packed
    ! column k, which is what LakeHydrology's p = c assumes.
    do k = 2, n_lake
       if (patch_of_klake(k) <= patch_of_klake(k-1)) &
            call shr_sys_abort(subname//'ERROR: lake patches are not packed like lake columns')
    end do

  end subroutine build_maps


  !-----------------------------------------------------------------------
  subroutine seed_topology(elm)
    implicit none
    type(kELMType), intent(in) :: elm
    integer :: k
    integer, allocatable :: ibuf(:)

    allocate(ibuf(n_lake))
    do k = 1, n_lake
       ibuf(k) = cell_of_klake(k) - 1
    end do
    call lake_set(elm, 'lakecol:col_gridcell', ibuf)
    deallocate(ibuf)

  end subroutine seed_topology

  !-----------------------------------------------------------------------
  subroutine seed_geometry(elm, logunit)
    !
    ! ELM initVerticalMod. Lake layers from LAKEDEPTH by its three branches,
    ! the standard 10 layers rescaled; the ground column under the lake is the
    ! same exponential grid as every other column; no snow at a cold start.
    ! Layout is the lake surface's (LakeColumnData.h): NLEVTOT slot m <-> ELM
    ! layer m - nlevsno (1-based here), zi slot i <-> ELM zi(i - 1 - nlevsno).
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer  :: k, g, j
    real(r8) :: depth, ratio
    real(r8), allocatable :: depth_k(:), dz_lake(:,:), z_lake(:,:)
    real(r8), allocatable :: dz(:,:), z(:,:), zi(:,:), etal(:), fetch(:)
    real(r8), parameter :: dzlak(nlevlak) = (/ 0.1_r8, 1._r8, 2._r8, 3._r8, &
         4._r8, 5._r8, 7._r8, 7._r8, 10.45_r8, 10.45_r8 /)
    real(r8), parameter :: zlak(nlevlak) = (/ 0.05_r8, 0.6_r8, 2.1_r8, 4.6_r8, &
         8.1_r8, 12.6_r8, 18.6_r8, 25.6_r8, 34.325_r8, 44.775_r8 /)
    character(len=*), parameter :: subname = '(kelm_lake_init) '

    allocate(depth_k(n_lake), dz_lake(n_lake,nlevlak), z_lake(n_lake,nlevlak), &
             dz(n_lake,nlevtot), z(n_lake,nlevtot), zi(n_lake,nlevtot+1), &
             etal(n_lake), fetch(n_lake))

    do k = 1, n_lake
       g = cell_of_klake(k)
       depth = lakedepth_in(g)
       if (depth == lake_spval) then
          ! No LAKEDEPTH on the file: ELM's standard 50 m lake.
          depth = zlak(nlevlak) + 0.5_r8*dzlak(nlevlak)
          z_lake(k,:)  = zlak
          dz_lake(k,:) = dzlak
       else if (depth > 1._r8 .and. depth < 5000._r8) then
          ratio = depth / (zlak(nlevlak) + 0.5_r8*dzlak(nlevlak))
          z_lake(k,1)  = zlak(1)
          dz_lake(k,1) = dzlak(1)
          dz_lake(k,2:nlevlak-1) = dzlak(2:nlevlak-1)*ratio
          dz_lake(k,nlevlak) = dzlak(nlevlak)*ratio - (dz_lake(k,1) - dzlak(1)*ratio)
          do j = 2, nlevlak
             z_lake(k,j) = z_lake(k,j-1) + (dz_lake(k,j-1) + dz_lake(k,j))/2._r8
          end do
       else if (depth > 0._r8 .and. depth <= 1._r8) then
          dz_lake(k,:) = depth / nlevlak
          z_lake(k,1)  = dz_lake(k,1) / 2._r8
          do j = 2, nlevlak
             z_lake(k,j) = z_lake(k,j-1) + (dz_lake(k,j-1) + dz_lake(k,j))/2._r8
          end do
       else
          write(logunit,*) subname,'ERROR: bad lake depth ',depth,' in local cell ',g
          call shr_sys_abort(subname//'ERROR: bad lake depth')
       end if
       depth_k(k) = depth
       etal(k)  = etalake_in(g)
       fetch(k) = lakefetch_in(g)
    end do

    dz = 0._r8; z = 0._r8; zi = 0._r8
    do j = 1, nlevgrnd
       dz(:, nlevsno + j) = dzsoi(j)
       z (:, nlevsno + j) = zsoi(j)
    end do
    do j = 0, nlevgrnd
       zi(:, nlevsno + 1 + j) = zisoi(j)
    end do

    call lake_set(elm, 'lakecol:lakedepth', depth_k)
    call lake_set(elm, 'lakecol:etal', etal)
    call lake_set(elm, 'lakecol:lakefetch', fetch)
    call lake_set(elm, 'lakecol:dz_lake', dz_lake)
    call lake_set(elm, 'lakecol:z_lake', z_lake)
    call lake_set(elm, 'lakecol:dz', dz)
    call lake_set(elm, 'lakecol:z', z)
    call lake_set(elm, 'lakecol:zi', zi)

    if (masterproc) then
       write(logunit,*) subname,'lake depth [m] ',depth_k(1),' etal ',etal(1),' fetch ',fetch(1)
       write(logunit,*) subname,'dz_lake ',dz_lake(1,:)
       write(logunit,*) subname,'z_lake  ',z_lake(1,:)
       call shr_sys_flush(logunit)
    end if
    deallocate(depth_k, dz_lake, z_lake, dz, z, zi, etal, fetch)

  end subroutine seed_geometry

  !-----------------------------------------------------------------------
  subroutine seed_soil_properties(elm, logunit)
    !
    ! ELM SoilStateType, "Set soil hydraulic and thermal properties: lake".
    ! Not the natural block: the organic end members are constants
    ! (om_watsat_lake 0.9), bulk density is from the mineral porosity, and
    ! om_frac is ((organic/organic_max)**2 / organic_max * organic_max)**2 --
    ! ELM squares it once storing cellorg_col and again reading it back, so
    ! the lake's organic fraction is the fourth power. ELM's, kept.
    ! Below nlevsoi the deepest layer's texture, no organic, and bedrock csol.
    ! Only what the lake kernels read is computed: watsat, tkmg, tksatu,
    ! tkdry, csol.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer  :: k, c, lev, jsrc
    real(r8) :: sand, clay, om_frac, cellorg, wsat, bd, tkm
    real(r8), allocatable :: watsat(:,:), tkmg(:,:), tksatu(:,:), tkdry(:,:), csol(:,:)
    real(r8), parameter :: organic_max    = 130.0_r8  ! clm_params, kg/m3
    real(r8), parameter :: om_watsat_lake = 0.9_r8
    real(r8), parameter :: om_tkm         = 0.25_r8
    real(r8), parameter :: om_tkd         = 0.05_r8
    real(r8), parameter :: om_csol        = 2.5_r8
    real(r8), parameter :: csol_bedrock   = 2.0e6_r8
    character(len=*), parameter :: subname = '(kelm_lake_init) '

    allocate(watsat(n_lake,nlevgrnd), tkmg(n_lake,nlevgrnd), tksatu(n_lake,nlevgrnd), &
             tkdry(n_lake,nlevgrnd), csol(n_lake,nlevgrnd))

    do k = 1, n_lake
       c = col_of_klake(k)
       do lev = 1, nlevgrnd
          jsrc = min(lev, nlevsoi)
          sand = col_pct_sand(c, jsrc)
          clay = col_pct_clay(c, jsrc)
          if (lev <= nlevsoi) then
             cellorg = (col_organic(c, lev)/organic_max)**2._r8 * organic_max
             om_frac = (cellorg/organic_max)**2._r8
          else
             om_frac = 0.0_r8
          end if
          if (sand + clay <= 0.0_r8) call shr_sys_abort(subname//'ERROR: lake soil has neither sand nor clay')

          wsat = 0.489_r8 - 0.00126_r8*sand
          bd   = (1._r8 - wsat)*2.7e3_r8
          watsat(k,lev) = (1._r8 - om_frac)*wsat + om_watsat_lake*om_frac
          tkm  = (1._r8 - om_frac)*(8.80_r8*sand + 2.92_r8*clay)/(sand + clay) + om_tkm*om_frac
          tkmg(k,lev)   = tkm ** (1._r8 - watsat(k,lev))
          tksatu(k,lev) = tkmg(k,lev)*0.57_r8**watsat(k,lev)
          tkdry(k,lev)  = ((0.135_r8*bd + 64.7_r8) / (2.7e3_r8 - 0.947_r8*bd))*(1._r8 - om_frac) &
                        + om_tkd*om_frac
          csol(k,lev)   = ((1._r8 - om_frac)*(2.128_r8*sand + 2.385_r8*clay)/(sand + clay) &
                        + om_csol*om_frac)*1.e6_r8
          if (lev > nlevsoi) csol(k,lev) = csol_bedrock
       end do
    end do

    call lake_set(elm, 'lakecol:watsat', watsat)
    call lake_set(elm, 'lakecol:tkmg', tkmg)
    call lake_set(elm, 'lakecol:tksatu', tksatu)
    call lake_set(elm, 'lakecol:tkdry', tkdry)
    call lake_set(elm, 'lakecol:csol', csol)

    if (masterproc) then
       write(logunit,*) subname,'lake soil watsat ',watsat(1,:)
       write(logunit,*) subname,'lake soil tkdry  ',tkdry(1,:)
       call shr_sys_flush(logunit)
    end if
    deallocate(watsat, tkmg, tksatu, tkdry, csol)

  end subroutine seed_soil_properties

  !-----------------------------------------------------------------------
  subroutine seed_cold_start(elm, logunit)
    !
    ! ELM's lake cold start:
    !   ColumnDataType InitCold   t_soisno, t_lake, t_grnd = 277 K; soil
    !                             h2osoi_vol = watsat above bedrock, 0 below,
    !                             liquid at 277 K; no snow
    !   LakeStateType InitCold    lake_icefrac 0, savedtke1 = tkwat 0.57,
    !                             ust_lake 0.1
    !   FrictionVelocity InitCold z0mg 0.0004 m on lake columns
    ! The soil properties are recomputed here rather than read back, from the
    ! same formula, so this does not depend on seeding order.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer  :: k, j, m
    real(r8), allocatable :: t(:,:), liq(:,:), ice(:,:), vol(:,:), watsat(:)
    real(r8), parameter :: t_lake_cold = 277.0_r8
    real(r8), parameter :: denh2o = 1000.0_r8
    character(len=*), parameter :: subname = '(kelm_lake_init) '

    allocate(t(n_lake,nlevtot), liq(n_lake,nlevtot), ice(n_lake,nlevtot), &
             vol(n_lake,nlevgrnd), watsat(nlevgrnd))
    t = 0._r8; liq = 0._r8; ice = 0._r8; vol = 0._r8

    call kelm_lake_get(elm, 'lakecol:watsat', vol)   ! (n_lake, nlevgrnd)
    do k = 1, n_lake
       watsat = vol(k,:)
       do j = 1, nlevgrnd
          m = nlevsno + j
          t(k,m) = t_lake_cold
          if (j <= nlevsoi) then
             vol(k,j) = watsat(j)
          else
             vol(k,j) = 0._r8                  ! bedrock
          end if
          liq(k,m) = dzsoi(j)*denh2o*vol(k,j)  ! 277 K: all liquid
       end do
    end do

    call lake_set(elm, 'lakecol:t_soisno', t)
    call lake_set(elm, 'lakecol:h2osoi_liq', liq)
    call lake_set(elm, 'lakecol:h2osoi_ice', ice)
    call lake_set(elm, 'lakecol:h2osoi_vol', vol)
    call lake_set(elm, 'lakecol:t_lake', spread(spread(t_lake_cold, 1, n_lake), 2, nlevlak))
    call lake_set(elm, 'lakecol:lake_icefrac', spread(spread(0._r8, 1, n_lake), 2, nlevlak))
    call lake_set(elm, 'lakecol:t_grnd', spread(t_lake_cold, 1, n_lake))
    call lake_set(elm, 'lakecol:savedtke1', spread(0.57_r8, 1, n_lake))
    call lake_set(elm, 'lakecol:ust_lake', spread(0.1_r8, 1, n_lake))
    call lake_set(elm, 'lakecol:z0mg', spread(0.0004_r8, 1, n_lake))
    ! ELM SurfaceAlbedoType InitCold: the albedos and transmissions the first
    ! step's radiation uses before any SurfaceAlbedo has run. Left at zero, a
    ! cold start whose first step is sunlit absorbs and reflects nothing
    ! (ERRSOL = -solar for that step; open item T-1, found by glacier).
    call lake_set(elm, 'lakecol:albgrd', spread(spread(0.2_r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:albgri', spread(spread(0.2_r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:albsod', spread(spread(0.2_r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:albsoi', spread(spread(0.2_r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:albd', spread(spread(0.2_r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:albi', spread(spread(0.2_r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:ftdd', spread(spread(1._r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:ftid', spread(spread(0._r8, 1, n_lake), 2, 2))
    call lake_set(elm, 'lakecol:ftii', spread(spread(1._r8, 1, n_lake), 2, 2))

    if (masterproc) then
       write(logunit,*) subname,'lake cold start: 277 K, soil saturated, ', &
            'h2osoi_liq(top) ',liq(1,nlevsno+1),' kg/m2'
       call shr_sys_flush(logunit)
    end if
    deallocate(t, liq, ice, vol, watsat)

  end subroutine seed_cold_start

  !-----------------------------------------------------------------------
  subroutine kelm_lake_apply_finidat(elm, logunit)
    !
    ! Overwrite the lake cold start with an ELM restart's lake state
    ! (kelmFinidatMod). Each packed column is gathered from its subgrid
    ! column, from arrays kelm_finidat_read has put in this rank's order.
    !
    !   lake     layer temperature and ice fraction, savedtke1, ust_lake, z0mg
    !   snow     layer count and geometry, temperature, water, grain radius,
    !            aerosol, freezing; mass, depth, effective cover
    !   soil     temperature and water under the lake
    !   surface  t_grnd; albedos, transmissions and the SNICAR absorption
    !            factors the first step's radiation reads
    ! The lake keeps ELM's layer order (LakeColumnData.h), so nothing is
    ! flipped. ELM leaves its missing value in the snow slots above the
    ! pack; they are zeroed, as at a cold start.
    !
    use kelmFinidatMod, only : finidat_read, fi_ncol, fi_npft, FI_NLEVLAK, &
         fi_t_lake, fi_lake_icefrac, fi_savedtke1, fi_ust_lake, fi_z0mg, &
         fi_snl, fi_t_soisno, fi_h2osoi_liq, fi_h2osoi_ice, fi_dzsno, fi_zsno, &
         fi_zisno, fi_snw_rds, fi_qflx_snofrz_lyr, fi_snow_depth, fi_h2osno, &
         fi_frac_sno_eff, fi_t_grnd, fi_albgrd, fi_albgri, fi_albd, fi_albi, &
         fi_grndalb, fi_canrad, fi_flx_absdv, fi_flx_absdn, fi_flx_absiv, fi_flx_absin, &
         fi_mss_bcphi, fi_mss_bcpho, fi_mss_ocphi, fi_mss_ocpho, &
         fi_mss_dst1, fi_mss_dst2, fi_mss_dst3, fi_mss_dst4
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: k, c, j, nsno
    real(r8), allocatable :: t(:,:), liq(:,:), ice(:,:), dz(:,:), z(:,:), zi(:,:)
    real(r8), parameter :: missing = 1.0e30_r8     ! ELM's spval is 1e36
    character(len=*), parameter :: subname = '(kelm_lake_apply_finidat) '

    if (.not. lake_built) return
    if (.not. finidat_read) call shr_sys_abort(subname//'ERROR: finidat not read')
    if (fi_ncol /= num_columns .or. fi_npft /= num_patches) &
         call shr_sys_abort(subname//'ERROR: finidat subgrid is not this rank''s')
    if (FI_NLEVLAK /= nlevlak) call shr_sys_abort(subname//'ERROR: lake layer count')

    call by_col_2d('lakecol:t_lake'      , fi_t_lake)
    call by_col_2d('lakecol:lake_icefrac', fi_lake_icefrac)
    call by_col_1d('lakecol:savedtke1'   , fi_savedtke1)
    call by_col_1d('lakecol:ust_lake'    , fi_ust_lake)
    call by_col_1d('lakecol:z0mg'        , fi_z0mg)
    call by_col_1d('lakecol:t_grnd'      , fi_t_grnd)

    call by_col_1d('lakecol:snl'         , real(fi_snl, r8))
    call by_col_1d('lakecol:h2osno'      , fi_h2osno)
    call by_col_1d('lakecol:snow_depth'  , fi_snow_depth)
    call by_col_1d('lakecol:frac_sno_eff', fi_frac_sno_eff)
    call by_col_2d('lakecol:snw_rds'        , fi_snw_rds)
    call by_col_2d('lakecol:qflx_snofrz_lyr', fi_qflx_snofrz_lyr)
    call by_col_2d('lakecol:mss_bcphi', fi_mss_bcphi)
    call by_col_2d('lakecol:mss_bcpho', fi_mss_bcpho)
    call by_col_2d('lakecol:mss_ocphi', fi_mss_ocphi)
    call by_col_2d('lakecol:mss_ocpho', fi_mss_ocpho)
    call by_col_2d('lakecol:mss_dst1' , fi_mss_dst1)
    call by_col_2d('lakecol:mss_dst2' , fi_mss_dst2)
    call by_col_2d('lakecol:mss_dst3' , fi_mss_dst3)
    call by_col_2d('lakecol:mss_dst4' , fi_mss_dst4)

    ! Combined snow and ground columns. The ground geometry is static.
    allocate(t(n_lake,nlevtot), liq(n_lake,nlevtot), ice(n_lake,nlevtot), &
             dz(n_lake,nlevtot), z(n_lake,nlevtot), zi(n_lake,nlevtot+1))
    call kelm_lake_get(elm, 'lakecol:dz', dz)
    call kelm_lake_get(elm, 'lakecol:z' , z)
    call kelm_lake_get(elm, 'lakecol:zi', zi)
    do k = 1, n_lake
       c = col_of_klake(k)
       nsno = -fi_snl(c)
       t(k,:)   = fi_t_soisno(:,c)
       liq(k,:) = fi_h2osoi_liq(:,c)
       ice(k,:) = fi_h2osoi_ice(:,c)
       t(k,1:nlevsno-nsno) = 0._r8; liq(k,1:nlevsno-nsno) = 0._r8; ice(k,1:nlevsno-nsno) = 0._r8
       dz(k,1:nlevsno) = fi_dzsno(:,c)
       z (k,1:nlevsno) = fi_zsno(:,c)
       do j = 1, nlevsno           ! slot j <-> ELM zi(j - 1 - nlevsno)
          zi(k,j) = fi_zisno(j,c)
       end do
    end do
    if (any(t > missing) .or. any(liq > missing) .or. any(ice > missing)) &
         call shr_sys_abort(subname//'ERROR: missing value in a live lake snow or soil layer')
    call lake_set(elm, 'lakecol:t_soisno'  , t)
    call lake_set(elm, 'lakecol:h2osoi_liq', liq)
    call lake_set(elm, 'lakecol:h2osoi_ice', ice)
    call lake_set(elm, 'lakecol:dz', dz)
    call lake_set(elm, 'lakecol:z' , z)
    call lake_set(elm, 'lakecol:zi', zi)

    ! Radiation: ground (column), surface (the one patch), SNICAR factors.
    ! Orders are kelmFinidatMod's fi_grndalb_name and fi_canrad_name.
    call by_col_2d('lakecol:albgrd', fi_albgrd)
    call by_col_2d('lakecol:albgri', fi_albgri)
    call by_col_2d('lakecol:albsod', fi_grndalb(:,:,1))
    call by_col_2d('lakecol:albsoi', fi_grndalb(:,:,2))
    call by_col_2d('lakecol:albsnd', fi_grndalb(:,:,3))
    call by_col_2d('lakecol:albsni', fi_grndalb(:,:,4))
    call by_col_2d('lakecol:flx_absdv', fi_flx_absdv)
    call by_col_2d('lakecol:flx_absdn', fi_flx_absdn)
    call by_col_2d('lakecol:flx_absiv', fi_flx_absiv)
    call by_col_2d('lakecol:flx_absin', fi_flx_absin)
    call by_patch_2d('lakecol:albd', fi_albd)
    call by_patch_2d('lakecol:albi', fi_albi)
    call by_patch_2d('lakecol:ftdd', fi_canrad(:,:,3))
    call by_patch_2d('lakecol:ftid', fi_canrad(:,:,4))
    call by_patch_2d('lakecol:ftii', fi_canrad(:,:,5))

    if (masterproc) then
       c = col_of_klake(1)
       write(logunit,*) subname,'seeded ',n_lake,' lake columns from finidat; first: snl ', &
            fi_snl(c),' t_lake(1) ',fi_t_lake(1,c),' icefrac(1) ',fi_lake_icefrac(1,c)
       call shr_sys_flush(logunit)
    end if
    deallocate(t, liq, ice, dz, z, zi)

  contains

    subroutine by_col_1d(name, src)
      character(len=*), intent(in) :: name
      real(r8), intent(in) :: src(:)
      call lake_set(elm, name, src(col_of_klake))
    end subroutine by_col_1d

    subroutine by_col_2d(name, src)          ! src (level, column)
      character(len=*), intent(in) :: name
      real(r8), intent(in) :: src(:,:)
      call lake_set(elm, name, transpose(src(:, col_of_klake)))
    end subroutine by_col_2d

    subroutine by_patch_2d(name, src)        ! src (band, patch)
      character(len=*), intent(in) :: name
      real(r8), intent(in) :: src(:,:)
      call lake_set(elm, name, transpose(src(:, patch_of_klake)))
    end subroutine by_patch_2d

  end subroutine kelm_lake_apply_finidat

  !-----------------------------------------------------------------------
  subroutine push_history_weights(elm, logunit)
    !
    ! Per packed natural column (one per cell): the cell's lake column and the
    ! natural and lake landunit weights. The cell mean history forms is over
    ! natural, lake and urban (kelmUrbanMod pushes urban's), so any other
    ! landunit with weight -- wetland, glacier, crop, none of which kELM
    ! models -- would make it wrong; refuse that rather than write a
    ! mislabelled h0.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kc, k, l, g, ncell, ierr
    integer , allocatable :: lake_of(:), lake_of_cell(:)
    real(r8), allocatable :: wn(:), wl(:), wother(:)
    real(r8), allocatable :: wn_cell(:), wl_cell(:), wother_cell(:)
    real(r8), parameter :: tol = 1.0e-6_r8
    character(len=*), parameter :: subname = '(kelm_lake_init) '

    allocate(lake_of(n_kokkos_col), wn(n_kokkos_col), wl(n_kokkos_col), &
             wother(n_kokkos_col))
    ! Per cell first, in one pass over the landunits and the lake columns: a
    ! search per natural column is quadratic in the cells on this rank.
    ncell = maxval(lun_gridcell(1:num_landunits))
    allocate(lake_of_cell(ncell), wn_cell(ncell), wl_cell(ncell), wother_cell(ncell))
    lake_of_cell = -1; wn_cell = 0._r8; wl_cell = 0._r8; wother_cell = 0._r8
    do l = 1, num_landunits
       g = lun_gridcell(l)
       select case (lun_itype(l))
       case (istsoil)
          wn_cell(g) = lun_wtgcell(l)
       case (istdlak)
          wl_cell(g) = lun_wtgcell(l)
       case (isturb_tbd:isturb_md)
          ! Urban joins the mean through kELMHistorySetUrbanWeights
          ! (kelmUrbanMod, Stage 6.7).
       case (istice)
          ! Glacier joins the mean through kELMHistorySetGlacierWeights
          ! (kelmGlacierMod, glacier plan).
       case (istcrop)
          ! Crop joins the mean through kELMHistorySetCropWeights
          ! (kelmCropMod, crop plan C5).
       case default
          wother_cell(g) = wother_cell(g) + lun_wtgcell(l)
       end select
    end do
    do k = 1, n_lake
       lake_of_cell(cell_of_klake(k)) = k - 1
    end do
    do kc = 1, n_kokkos_col
       g = lun_gridcell(col_landunit(col_of_kcol(kc)))
       lake_of(kc) = lake_of_cell(g)
       wn(kc)      = wn_cell(g)
       wl(kc)      = wl_cell(g)
       wother(kc)  = wother_cell(g)
    end do
    deallocate(lake_of_cell, wn_cell, wl_cell, wother_cell)
    if (any(wother > tol)) then
       call shr_sys_abort(subname//'ERROR: a lake cell has weight on a landunit '// &
            'other than natural, crop, lake, urban and glacier, which kELM history cannot represent')
    end if

    call kELMHistorySetLandunitWeights(elm, lake_of, wn, wl, n_kokkos_col, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: kELMHistorySetLandunitWeights failed')
    if (masterproc) then
       write(logunit,*) subname,'history weights, natural/lake, first cell ',wn(1),wl(1)
       call shr_sys_flush(logunit)
    end if
    deallocate(lake_of, wn, wl, wother)

  end subroutine push_history_weights

  !-----------------------------------------------------------------------
  subroutine kelm_lake_push_forcing(elm)
    !
    ! Per step: the reference height and the incident shortwave, per lake
    ! column, with ELM's band assignment (1 visible, 2 near-IR). Everything else
    ! the lake reads, kELMLakeGatherForcing takes on the device from the
    ! lake column's cell (`cell`).
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer :: k, g
    real(r8), allocatable :: hgt(:), sold(:,:), soli(:,:)

    if (.not. lake_built) return
    allocate(hgt(n_lake), sold(n_lake,2), soli(n_lake,2))
    do k = 1, n_lake
       g = cell_of_klake(k)
       hgt(k)    = forc_z(g)
       sold(k,1) = forc_swvdr(g); sold(k,2) = forc_swndr(g)
       soli(k,1) = forc_swvdf(g); soli(k,2) = forc_swndf(g)
    end do
    call lake_set(elm, 'lakecol:forc_hgt', hgt)
    call lake_set(elm, 'lakecol:forc_solad', sold)
    call lake_set(elm, 'lakecol:forc_solai', soli)
    deallocate(hgt, sold, soli)

  end subroutine kelm_lake_push_forcing

  !-----------------------------------------------------------------------
  ! Name-addressed seeding through the restart registry. The registry crosses
  ! a flat ROW-major buffer, buf((i-1)*n2 + j) = v(i,j); a Fortran (n1,n2)
  ! array is column-major, hence the transpose.
  !-----------------------------------------------------------------------
  integer function field_index(elm, name, n1, n2)
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    integer, intent(in) :: n1, n2
    integer :: i, m1, m2, kind, ierr
    character(len=128) :: got
    call kELMRestartFieldFind(elm, name, i, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_lake) ERROR: no registry field '//trim(name))
    call kELMRestartFieldInfo(elm, i, got, m1, m2, kind, ierr)
    if (m1 /= n1 .or. m2 /= n2) then
       write(*,*) '(kelm_lake) ',trim(name),' registry extents ',m1,m2,' given ',n1,n2
       call shr_sys_abort('(kelm_lake) ERROR: extent mismatch on '//trim(name))
    end if
    field_index = i
  end function field_index

  subroutine lake_set_1d(elm, name, v)
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: v(:)
    integer :: i, ierr
    i = field_index(elm, name, size(v), 0)
    call kELMRestartFieldSet(elm, i, v, size(v), ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_lake) ERROR: set '//trim(name))
  end subroutine lake_set_1d

  subroutine lake_set_1i(elm, name, v)
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    integer, intent(in) :: v(:)
    call lake_set_1d(elm, name, real(v, r8))
  end subroutine lake_set_1i

  subroutine lake_set_2d(elm, name, v)
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8), intent(in) :: v(:,:)
    real(r8), allocatable :: flat(:)
    integer :: i, ierr
    i = field_index(elm, name, size(v,1), size(v,2))
    flat = reshape(transpose(v), (/ size(v) /))
    call kELMRestartFieldSet(elm, i, flat, size(flat), ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_lake) ERROR: set '//trim(name))
  end subroutine lake_set_2d

  !-----------------------------------------------------------------------
  subroutine kelm_lake_get(elm, name, v)
    ! Read a 2-D lake field into a Fortran (n1,n2) array.
    implicit none
    type(kELMType), intent(in) :: elm
    character(len=*), intent(in) :: name
    real(r8), intent(inout) :: v(:,:)
    real(r8), allocatable :: flat(:)
    integer :: i, ierr
    i = field_index(elm, name, size(v,1), size(v,2))
    allocate(flat(size(v)))
    call kELMRestartFieldGet(elm, i, flat, size(flat), ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort('(kelm_lake) ERROR: get '//trim(name))
    v = transpose(reshape(flat, (/ size(v,2), size(v,1) /)))
  end subroutine kelm_lake_get

  !-----------------------------------------------------------------------
  subroutine kelm_lake_clean()
    implicit none
    if (associated(col_of_klake))   deallocate(col_of_klake)
    if (associated(patch_of_klake)) deallocate(patch_of_klake)
    if (associated(cell_of_klake))  deallocate(cell_of_klake)
    n_lake = 0
    lake_built = .false.
  end subroutine kelm_lake_clean

end module kelmLakeMod

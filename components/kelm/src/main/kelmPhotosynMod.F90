module kelmPhotosynMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! The inputs the ported Photosynthesis kernel needs that no other kELM
  ! kernel produced, and the push that hands them to the Kokkos side.
  !
  ! The leaf model itself is C++ (PhotosynthesisImpl.h) and runs inside the
  ! CanopyFluxes Newton iteration, because rssun must be recomputed at every
  ! iterate. What is left for the Fortran side is four small ports that kELM
  ! simply did not have:
  !
  !   dayl_factor   daylength scaling, ELM CanopyFluxesMod:549 over
  !                 DaylengthMod's daylength() and elm_initializeMod's
  !                 max_dayl
  !   t10           10-day running mean of 2 m temperature. ELM accumulates it
  !                 with accumulMod's 'runmean'; the recurrence is reproduced
  !                 exactly here -- see the note on it below
  !   oair / cair   O2 and CO2 partial pressures,
  !                 lnd_import_export.F90:1283 and :1360
  !   the PFT parameter push, once at init
  !
  ! vcmaxcintsun/sha come from kelmSurfaceAlbedoMod, which already computes
  ! and validates them.
  !-----------------------------------------------------------------------

  use shr_kind_mod        , only : r8 => shr_kind_r8
  use shr_sys_mod         , only : shr_sys_abort, shr_sys_flush
  use shr_const_mod       , only : SHR_CONST_PI, SHR_CONST_CDAY, SHR_CONST_TKFRZ
  use kelmSpmdMod        , only : masterproc, iam
  use kelmSubgridMod     , only : col_landunit, lun_gridcell, patch_column, &
                                   patch_itype
  use kelmForcingMod     , only : forc_pbot
  use kelmPftconMod      , only : pftcon_read, npft_param, &
                                   c3psn, leafcn, flnr, fnitr, slatop, &
                                   qe_ps, theta_cj, bbbopt, mbbopt, &
                                   photo_uniform, n_photo_uniform, &
                                   nvegwcs, kmax, psi50, ck, krmax, froot_leaf
  use kelmSurfaceAlbedoMod, only : patch_vcmaxcintsun, patch_vcmaxcintsha, &
                                    surface_albedo_built
  use kelmKokkosStateMod , only : n_kokkos_patch, patch_of_kpatch, &
                                   n_kokkos_col, col_of_kcol, &
                                   kokkos_state_built
  use kelmFinidatMod     , only : fi_t10, fi_vegwp, fi_smp_l, fi_hk_l
  use kelm_mod           , only : kELMType, KELM_SUCCESS, &
                                   kELMSetLatRad, kELMSetMaxDayl, &
                                   kELMSetPhotoUniform, kELMSetPhotoPftParams, &
                                   kELMSetUsePhotosynthesis, &
                                   kELMSetUseHydrStress, kELMSetHydrStressPftParams, &
                                   kELMRestartFieldFind, kELMRestartFieldSet, &
                                   kELMSetDaylFactor, kELMSetT10, &
                                   kELMSetOair, kELMSetCair, &
                                   kELMSetVcmaxcintSun, kELMSetVcmaxcintSha, &
                                   kELMGetTRef2m

  implicit none
  save
  private

  ! ELM DaylengthMod: seconds per radian of Earth rotation.
  real(r8), parameter :: secs_per_radian = 13750.9871_r8
  ! ELM elm_initializeMod:674 -- maximum declination for present-day orbital
  ! parameters, +/- 23.4667 degrees, negative in the southern hemisphere.
  real(r8), parameter :: max_decl_mag = 0.409571_r8
  ! ELM elm_varcon: constant atmospheric O2 molar ratio.
  real(r8), parameter :: o2_molar_const = 0.209_r8

  ! Latitude in RADIANS, saved at init. Deliberately not fetched from
  ! kelmMod at use time: kelmMod uses this module, so reaching back into it
  ! is a circular dependency that will not compile.
  real(r8), allocatable :: lat_rad(:)    ! per gridcell [radians]
  real(r8), allocatable :: max_dayl(:)   ! per gridcell [s]
  real(r8), allocatable :: t10(:)        ! per packed patch [K]
  integer, public       :: t10_period = 0 ! running-mean period [steps]

  logical, public :: photosyn_built = .false.

  public :: kelm_push_photosyn_statics
  public :: kelm_photosyn_init
  public :: kelm_photosyn_seed
  public :: kelm_hydrstress_init
  public :: kelm_hydrstress_apply_finidat

contains

  !-----------------------------------------------------------------------
  subroutine kelm_push_photosyn_statics(elm, logunit)
    !
    ! One-time push of the gridcell statics the device kernel needs: latitude
    ! in radians and the maximum daylength, resolved per patch.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    real(r8), allocatable :: b(:)
    integer :: kp, p, c, g, ierr
    character(len=*), parameter :: subname = '(kelm_push_photosyn_statics) '

    if (.not. photosyn_built) return
    if (n_kokkos_patch <= 0) return
    allocate(b(n_kokkos_patch))
    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp); c = patch_column(p)
       g = lun_gridcell(col_landunit(c))
       b(kp) = lat_rad(g)
    end do
    call kELMSetLatRad(elm, b, n_kokkos_patch, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: SetLatRad')
    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp); c = patch_column(p)
       g = lun_gridcell(col_landunit(c))
       b(kp) = max_dayl(g)
    end do
    call kELMSetMaxDayl(elm, b, n_kokkos_patch, ierr)
    if (ierr /= KELM_SUCCESS) call shr_sys_abort(subname//'ERROR: SetMaxDayl')
    deallocate(b)

  end subroutine kelm_push_photosyn_statics


  !-----------------------------------------------------------------------
  pure function daylength(lat, decl) result(dayl)
    !
    ! ELM DaylengthMod's daylength(), radians in, seconds out.
    !
    ! The latitude clamp is not cosmetic: without it cos(lat) can go negative
    ! at the pole and the acos argument leaves [-1,1].
    !
    implicit none
    real(r8), intent(in) :: lat, decl
    real(r8) :: dayl
    real(r8) :: my_lat, temp
    real(r8), parameter :: lat_epsilon = 10.0_r8 * epsilon(1.0_r8)
    real(r8), parameter :: pole        = SHR_CONST_PI / 2.0_r8
    real(r8), parameter :: offset_pole = pole - lat_epsilon

    my_lat = min(offset_pole, max(-1.0_r8 * offset_pole, lat))
    temp   = -(sin(my_lat)*sin(decl)) / (cos(my_lat)*cos(decl))
    temp   = min(1.0_r8, max(-1.0_r8, temp))
    dayl   = 2.0_r8 * secs_per_radian * acos(temp)
  end function daylength

  !-----------------------------------------------------------------------
  subroutine kelm_photosyn_init(lat, dtime, logunit)
    !
    ! Maximum daylength per gridcell, and the running-mean state.
    !
    implicit none
    real(r8), intent(in) :: lat(:)          ! gridcell latitudes, DEGREES
    real(r8), intent(in) :: dtime           ! model timestep [s]
    integer , intent(in) :: logunit
    integer  :: g, ng, kp
    real(r8) :: latr, max_decl
    character(len=*), parameter :: subname = '(kelm_photosyn_init) '

    if (.not. kokkos_state_built) call shr_sys_abort(subname//'ERROR: maps not built')

    ng = size(lat)
    if (allocated(max_dayl)) deallocate(max_dayl)
    if (allocated(lat_rad))  deallocate(lat_rad)
    allocate(max_dayl(ng), lat_rad(ng))
    do g = 1, ng
       lat_rad(g) = lat(g) * SHR_CONST_PI / 180.0_r8
       max_decl = max_decl_mag
       if (lat(g) < 0.0_r8) max_decl = -max_decl
       max_dayl(g) = daylength(lat_rad(g), max_decl)
    end do

    ! ELM's accumulator: period is given as -10 (days) and converted with
    ! accumulMod:149, period = -accum_period * seconds_per_day / dtime.
    t10_period = nint(10.0_r8 * SHR_CONST_CDAY / dtime)
    if (allocated(t10)) deallocate(t10)
    allocate(t10(n_kokkos_patch))
    ! VegetationDataType:1425 init_value = TKFRZ + 20, or an ELM finidat's
    ! value (InitAccVars). Steps 0 and 1 use it; step 1 restarts the mean.
    t10 = SHR_CONST_TKFRZ + 20.0_r8
    if (allocated(fi_t10)) then
       do kp = 1, n_kokkos_patch
          t10(kp) = fi_t10(patch_of_kpatch(kp))
       end do
    end if

    photosyn_built = .true.
    if (masterproc) then
       write(logunit,*) subname,'max_dayl [s] ',minval(max_dayl),' .. ',maxval(max_dayl)
       write(logunit,*) subname,'t10 running-mean period ',t10_period,' steps'
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_photosyn_init

  !-----------------------------------------------------------------------
  subroutine kelm_photosyn_seed(elm, logunit)
    !
    ! The PFT parameters, pushed once. Nine vary by PFT and go per patch; the
    ! other fourteen are uniform and go as scalars -- kelmPftconMod aborts if
    ! the parameter file ever breaks that, so this is a checked simplification.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kp, p, ierr, sz(2)
    real(r8), allocatable :: packed(:,:)
    character(len=*), parameter :: subname = '(kelm_photosyn_seed) '

    if (.not. pftcon_read) then
       call shr_sys_abort(subname//'ERROR: PFT parameters are not read; '// &
            'fparamfile must be set before photosynthesis can run')
    end if

    allocate(packed(n_kokkos_patch, 9))
    do kp = 1, n_kokkos_patch
       p = patch_of_kpatch(kp)
       packed(kp,1) = c3psn(patch_itype(p))
       packed(kp,2) = leafcn(patch_itype(p))
       packed(kp,3) = flnr(patch_itype(p))
       packed(kp,4) = fnitr(patch_itype(p))
       packed(kp,5) = slatop(patch_itype(p))
       packed(kp,6) = qe_ps(patch_itype(p))
       packed(kp,7) = theta_cj(patch_itype(p))
       packed(kp,8) = bbbopt(patch_itype(p))
       packed(kp,9) = mbbopt(patch_itype(p))
    end do
    sz = (/ n_kokkos_patch, 9 /)
    call kELMSetPhotoPftParams(elm, packed, sz, ierr)
    call check(ierr, subname, 'PhotoPftParams')
    deallocate(packed)

    call kELMSetPhotoUniform(elm, photo_uniform, n_photo_uniform, ierr)
    call check(ierr, subname, 'PhotoUniform')

    ! The t10 mean's initial value, which steps 0 and 1 use as it is. A
    ! restart read, which comes later, replaces it.
    call kELMSetT10(elm, t10, n_kokkos_patch, ierr)
    call check(ierr, subname, 'T10')

    call kELMSetUsePhotosynthesis(elm, 1, ierr)
    call check(ierr, subname, 'UsePhotosynthesis')

    if (masterproc) then
       write(logunit,*) subname,'rank ',iam,' photosynthesis ENABLED; ', &
            'CanopyFluxes now computes rssun/rssha each Newton iteration'
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_photosyn_seed


  !-----------------------------------------------------------------------
  subroutine kelm_hydrstress_init(elm, logunit)
    !
    ! Turn plant hydraulics on in the library, at the cold start, and push its
    ! PFT parameters per patch of the selected soil surface. The first call, on
    ! the natural surface, allocates the crop surface's state too.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: kp, it, ierr, sz(2)
    real(r8), allocatable :: packed(:,:)
    character(len=*), parameter :: subname = '(kelm_hydrstress_init) '

    if (.not. pftcon_read) call shr_sys_abort(subname//'ERROR: PFT parameters are not read')
    call kELMSetUseHydrStress(elm, ierr)
    call check(ierr, subname, 'UseHydrStress')

    if (n_kokkos_patch > 0) then
       sz = (/ n_kokkos_patch, 3*nvegwcs + 2 /)
       allocate(packed(sz(1), sz(2)))
       do kp = 1, n_kokkos_patch
          it = patch_itype(patch_of_kpatch(kp))
          packed(kp,             1:  nvegwcs) = kmax (it,:)
          packed(kp,   nvegwcs + 1:2*nvegwcs) = psi50(it,:)
          packed(kp, 2*nvegwcs + 1:3*nvegwcs) = ck   (it,:)
          packed(kp, 3*nvegwcs + 1) = krmax(it)
          packed(kp, 3*nvegwcs + 2) = froot_leaf(it)
       end do
       call kELMSetHydrStressPftParams(elm, packed, sz, ierr)
       call check(ierr, subname, 'HydrStressPftParams')
       deallocate(packed)
    end if
    if (masterproc) then
       write(logunit,*) subname,'plant hydraulics ENABLED'
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_hydrstress_init

  !-----------------------------------------------------------------------
  subroutine kelm_hydrstress_apply_finidat(elm, logunit)
    !
    ! Plant and soil water potential and soil conductivity from an ELM finidat.
    ! What the file lacks keeps the library's start: vegwp -2.5e4 mm (ELM's
    ! cold start), and SMP -1000 mm and HK 0 (CLM's fallback; ELM has none).
    ! ELM holds spval on a column its soil water solve never ran on.
    !
    implicit none
    type(kELMType), intent(in) :: elm
    integer, intent(in) :: logunit
    integer :: k
    real(r8), allocatable :: b(:,:)
    character(len=*), parameter :: subname = '(kelm_hydrstress_apply_finidat) '

    if (allocated(fi_vegwp) .and. n_kokkos_patch > 0) then
       allocate(b(size(fi_vegwp,1), n_kokkos_patch))
       do k = 1, n_kokkos_patch
          b(:,k) = fi_vegwp(:, patch_of_kpatch(k))
       end do
       call set('natpatch:phs.vegwp')
    end if
    if (allocated(fi_smp_l) .and. n_kokkos_col > 0) then
       allocate(b(size(fi_smp_l,1), n_kokkos_col))
       do k = 1, n_kokkos_col
          b(:,k) = fi_smp_l(:, col_of_kcol(k))
       end do
       where (b > 1.e30_r8) b = -1000._r8
       call set('natcol:phs.smp_l')
       allocate(b(size(fi_hk_l,1), n_kokkos_col))
       do k = 1, n_kokkos_col
          b(:,k) = fi_hk_l(:, col_of_kcol(k))
       end do
       where (b > 1.e30_r8) b = 0._r8
       call set('natcol:phs.hk_l')
    end if
    if (masterproc) then
       write(logunit,*) subname,'vegwp on finidat: ',allocated(fi_vegwp), &
            '  SMP and HK: ',allocated(fi_smp_l)
       call shr_sys_flush(logunit)
    end if

  contains
    subroutine set(name)     ! b, one entity per column, into a state field
      character(len=*), intent(in) :: name
      integer :: ireg, ierr
      call kELMRestartFieldFind(elm, name, ireg, ierr)
      call check(ierr, subname, 'find '//name)
      call kELMRestartFieldSet(elm, ireg, reshape(b, (/ size(b) /)), size(b), ierr)
      call check(ierr, subname, name)
      deallocate(b)
    end subroutine set
  end subroutine kelm_hydrstress_apply_finidat

  !-----------------------------------------------------------------------
  subroutine check(ierr, subname, what)
    implicit none
    integer, intent(in) :: ierr
    character(len=*), intent(in) :: subname, what
    if (ierr /= KELM_SUCCESS) then
       call shr_sys_abort(subname//'ERROR: '//trim(what)//' returned a non-success status')
    end if
  end subroutine check

end module kelmPhotosynMod

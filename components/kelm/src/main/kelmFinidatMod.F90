module kelmFinidatMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Read an ELM restart file as an initial condition (finidat).
  !
  ! WHY THIS EXISTS. Every kELM kernel matches ELM to ~1e-14 when replayed
  ! against ELM's recorded inputs, and the coupled model is still ~0.9 K off.
  ! The replay harness cannot close that gap: it seeds each kernel from ELM
  ! and so bypasses the coupling, which is exactly where the divergence is.
  ! Starting both models from bit-identical state and stepping ONCE removes
  ! accumulation from the picture -- whatever differs was caused in that step.
  !
  ! WHICH STEP "ONCE" IS (F1). A startup does not begin stepping from the file.
  ! lnd_run_mct takes a physics pass at nstep 0 and again at nstep 1 on the
  ! first coupling call, both on the SAME imported forcing -- and ELM's own
  ! lnd_run_mct/elm_drv do exactly the same, so this is E3SM startup
  ! semantics, not an kELM quirk. Measured on elm.r.0001-03-01: the file
  ! equals ELM's continuous-run diag at ts 2833, kELM's step-1 forcing is
  ! ts 2833's, but its step-1 STATE is ts 2834's -- 0.56 K warm on t_grnd.
  ! So:
  !   - kELM probe vs ELM probe (both startups from this file, e.g.
  !     elm_dec1_diag): aligned step for step. This is the clean comparison.
  !   - either probe vs ELM's CONTINUOUS run: align on FORCING (offset 2832
  !     for this file), never on state, or every field reads ~10% off for free.
  !
  ! READ-ONLY, DELIBERATELY. kELM does not write restarts. This is a
  ! debugging instrument, not restart capability; do not mistake it for one.
  !
  ! NETCDF DIMENSION ORDER. A CDL declaration H2OSOI_LIQ(column, levtot) means
  ! levtot varies FASTEST in memory, so the matching Fortran array is
  ! (levtot, column) -- reversed. Declaring it (column, levtot) reads the file
  ! transposed, which is silent: the shapes are both 2D and PIO does not
  ! complain. It surfaced as spval appearing mid-array in the soil profile.
  !
  ! ORDERING. The restart stores snow layers ELM-ordered: index NLEVSNO-1 is
  ! the soil-adjacent layer, and for snl = -n only the last n slots are live.
  ! kELM's `_sno` arrays are H7 (slot 0 soil-adjacent). The setters flip on
  ! the way in, so everything here stays in the file's own ordering.
  !
  ! WHAT IS NOT SEEDED, AND WHY IT IS SAFE. frac_iceold and do_capsnow are not
  ! in the restart; ELM recomputes both before first use each step. Anything
  ! else absent is a hole in the premise. There is NO automated guard for
  ! that -- an earlier version of this header cited an kelm_finidat_verify
  ! routine that was never written. Check by tracing the step-1 state
  ! (KELM_DIAG) against the file.
  !-----------------------------------------------------------------------

  use shr_kind_mod  , only : r8 => shr_kind_r8
  use shr_sys_mod   , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod  , only : masterproc
  use kelmIO       , only : io_type, pio_subsystem
  use pio

  implicit none
  save
  private

  integer, parameter :: nlevsno_r = 5
  integer, parameter :: nlevgrnd_r = 15
  integer, parameter :: nlevtot_r  = nlevsno_r + nlevgrnd_r   ! 20

  logical, public :: finidat_read = .false.

  ! ---- column state, ELM ordering ----
  integer , allocatable, public :: fi_snl(:)               ! (ncol)
  real(r8), allocatable, public :: fi_t_soisno(:,:)        ! (nlevtot, ncol) -- see the ordering note
  real(r8), allocatable, public :: fi_h2osoi_liq(:,:)      ! (nlevtot, ncol) -- see the ordering note
  real(r8), allocatable, public :: fi_h2osoi_ice(:,:)      ! (nlevtot, ncol) -- see the ordering note
  real(r8), allocatable, public :: fi_dzsno(:,:)           ! (nlevsno, ncol) -- see the ordering note
  real(r8), allocatable, public :: fi_zsno(:,:)            ! (nlevsno, ncol) -- see the ordering note
  real(r8), allocatable, public :: fi_zisno(:,:)           ! (nlevsno, ncol) -- see the ordering note
  real(r8), allocatable, public :: fi_snw_rds(:,:)         ! (nlevsno, ncol) -- see the ordering note
  real(r8), allocatable, public :: fi_qflx_snofrz_lyr(:,:) ! (nlevsno, ncol) -- see the ordering note
  ! Snow aerosol mass, (nlevsno, ncol). Seeded because it is ACCUMULATED
  ! state: a restart that leaves it zero hands kELM a clean snowpack against
  ! ELM's loaded one, which reads as a large albedo error on day 1 and decays
  ! over weeks as deposition rebuilds it. That makes the instrument useless
  ! for grading anything aerosol touches -- including G26.
  real(r8), allocatable, public :: fi_mss_bcphi(:,:), fi_mss_bcpho(:,:), &
                                   fi_mss_ocphi(:,:), fi_mss_ocpho(:,:), &
                                   fi_mss_dst1(:,:),  fi_mss_dst2(:,:),  &
                                   fi_mss_dst3(:,:),  fi_mss_dst4(:,:)
  real(r8), allocatable, public :: fi_snow_depth(:), fi_h2osno(:), fi_int_snow(:)
  real(r8), allocatable, public :: fi_frac_sno(:), fi_frac_sno_eff(:)
  real(r8), allocatable, public :: fi_t_grnd(:), fi_t_h2osfc(:), fi_h2osfc(:)
  real(r8), allocatable, public :: fi_frac_h2osfc(:)
  real(r8), allocatable, public :: fi_coszen(:), fi_wa(:), fi_zwt(:)
  real(r8), allocatable, public :: fi_albgrd(:,:), fi_albgri(:,:)
  real(r8), allocatable, public :: fi_flx_absdv(:,:), fi_flx_absdn(:,:)
  real(r8), allocatable, public :: fi_flx_absiv(:,:), fi_flx_absin(:,:)
  ! Urban road soil and snow (kelmUrbanMod :: kelm_urban_apply_finidat).
  real(r8), allocatable, public :: fi_qflx_snow_melt(:), fi_zwt_perched(:), fi_frost_table(:)

  ! ---- landunit state (urban canyon air, absorbed solar per surface) ----
  real(r8), allocatable, public :: fi_taf(:), fi_qaf(:)    ! (nlun)
  ! (numrad, nlun, s): s = roof, sunlit wall, shaded wall, impervious road,
  ! pervious road -- ELM's urban column order.
  real(r8), allocatable, public :: fi_sabs_dir(:,:,:), fi_sabs_dif(:,:,:)

  ! ---- patch state ----
  real(r8), allocatable, public :: fi_t_veg(:), fi_h2ocan(:), fi_fwet(:)
  real(r8), allocatable, public :: fi_elai(:), fi_esai(:), fi_htop(:)
  real(r8), allocatable, public :: fi_albd(:,:), fi_albi(:,:)
  ! nlevcan = 1: the canopy layer's LAI and sunlit fraction (SurfaceAlbedo
  ! outputs ELM restarts), read by CanopySunShadeFractions before the first
  ! albedo step. Used by BGC starts (kelm_kokkos_push_finidat).
  real(r8), allocatable, public :: fi_tlai_z(:,:), fi_fsun_z(:,:)
  real(r8), allocatable, public :: fi_vcmaxcintsun(:), fi_vcmaxcintsha(:)

  integer, public :: fi_ncol = 0, fi_npft = 0, fi_nlun = 0

  public :: kelm_finidat_read
  public :: kelm_finidat_apply_soilprop
  public :: kelm_finidat_clean

contains

  !-----------------------------------------------------------------------
  subroutine kelm_finidat_read(fname, ncol_expect, npft_expect, logunit)
    !
    implicit none
    character(len=*), intent(in) :: fname
    integer         , intent(in) :: ncol_expect, npft_expect, logunit
    type(file_desc_t) :: ncid
    integer :: status, s
    character(len=*), parameter :: sabs_name(5) = (/ 'roof     ', 'sunwall  ', &
         'shadewall', 'improad  ', 'perroad  ' /)
    character(len=*), parameter :: subname = '(kelm_finidat_read) '

    call kelm_finidat_clean()

    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) then
       call shr_sys_abort(subname//'ERROR: cannot open finidat '//trim(fname))
    end if

    fi_ncol = get_dimlen(ncid, fname, 'column')
    fi_npft = get_dimlen(ncid, fname, 'pft')
    fi_nlun = get_dimlen(ncid, fname, 'landunit')

    ! A restart from a different grid would read cleanly and seed nonsense, so
    ! the shapes are checked rather than assumed.
    if (fi_ncol /= ncol_expect .or. fi_npft /= npft_expect) then
       write(logunit,*) subname,'finidat has column=',fi_ncol,' pft=',fi_npft, &
            ' but kELM has ',ncol_expect,' and ',npft_expect
       call shr_sys_abort(subname//'ERROR: finidat does not match this configuration')
    end if
    call check_dim(ncid, fname, 'levsno',  nlevsno_r)
    call check_dim(ncid, fname, 'levtot',  nlevtot_r)

    allocate(fi_snl(fi_ncol))
    allocate(fi_t_soisno  (nlevtot_r, fi_ncol), &
             fi_h2osoi_liq(nlevtot_r, fi_ncol), &
             fi_h2osoi_ice(nlevtot_r, fi_ncol))
    allocate(fi_dzsno(nlevsno_r, fi_ncol), fi_zsno(nlevsno_r, fi_ncol), &
             fi_zisno(nlevsno_r, fi_ncol), fi_snw_rds(nlevsno_r, fi_ncol), &
             fi_mss_bcphi(nlevsno_r, fi_ncol), &
             fi_mss_bcpho(nlevsno_r, fi_ncol), &
             fi_mss_ocphi(nlevsno_r, fi_ncol), &
             fi_mss_ocpho(nlevsno_r, fi_ncol), &
             fi_mss_dst1(nlevsno_r, fi_ncol), &
             fi_mss_dst2(nlevsno_r, fi_ncol), &
             fi_mss_dst3(nlevsno_r, fi_ncol), &
             fi_mss_dst4(nlevsno_r, fi_ncol), &
             fi_qflx_snofrz_lyr(nlevsno_r, fi_ncol))
    allocate(fi_snow_depth(fi_ncol), fi_h2osno(fi_ncol), fi_int_snow(fi_ncol), &
             fi_frac_sno(fi_ncol), fi_frac_sno_eff(fi_ncol), &
             fi_t_grnd(fi_ncol), fi_t_h2osfc(fi_ncol), fi_h2osfc(fi_ncol), &
             fi_frac_h2osfc(fi_ncol), fi_coszen(fi_ncol), &
             fi_wa(fi_ncol), fi_zwt(fi_ncol))
    allocate(fi_albgrd(2, fi_ncol), fi_albgri(2, fi_ncol))
    allocate(fi_flx_absdv(nlevsno_r+1, fi_ncol), fi_flx_absdn(nlevsno_r+1, fi_ncol), &
             fi_flx_absiv(nlevsno_r+1, fi_ncol), fi_flx_absin(nlevsno_r+1, fi_ncol))
    allocate(fi_qflx_snow_melt(fi_ncol), fi_zwt_perched(fi_ncol), fi_frost_table(fi_ncol))
    allocate(fi_taf(fi_nlun), fi_qaf(fi_nlun))
    allocate(fi_sabs_dir(2, fi_nlun, 5), fi_sabs_dif(2, fi_nlun, 5))
    allocate(fi_t_veg(fi_npft), fi_h2ocan(fi_npft), fi_fwet(fi_npft), &
             fi_elai(fi_npft), fi_esai(fi_npft), fi_htop(fi_npft))
    allocate(fi_albd(2, fi_npft), fi_albi(2, fi_npft))
    allocate(fi_tlai_z(1, fi_npft), fi_fsun_z(1, fi_npft))
    allocate(fi_vcmaxcintsun(fi_npft), fi_vcmaxcintsha(fi_npft))

    call read_int1d (ncid, fname, 'SNLSNO'      , fi_snl)
    call read_real2d(ncid, fname, 'T_SOISNO'    , fi_t_soisno)
    call read_real2d(ncid, fname, 'H2OSOI_LIQ'  , fi_h2osoi_liq)
    call read_real2d(ncid, fname, 'H2OSOI_ICE'  , fi_h2osoi_ice)
    call read_real2d(ncid, fname, 'DZSNO'       , fi_dzsno)
    call read_real2d(ncid, fname, 'ZSNO'        , fi_zsno)
    call read_real2d(ncid, fname, 'ZISNO'       , fi_zisno)
    call read_real2d(ncid, fname, 'snw_rds'     , fi_snw_rds)
    call read_real2d(ncid, fname, 'mss_bcphi'   , fi_mss_bcphi)
    call read_real2d(ncid, fname, 'mss_bcpho'   , fi_mss_bcpho)
    call read_real2d(ncid, fname, 'mss_ocphi'   , fi_mss_ocphi)
    call read_real2d(ncid, fname, 'mss_ocpho'   , fi_mss_ocpho)
    call read_real2d(ncid, fname, 'mss_dst1'    , fi_mss_dst1)
    call read_real2d(ncid, fname, 'mss_dst2'    , fi_mss_dst2)
    call read_real2d(ncid, fname, 'mss_dst3'    , fi_mss_dst3)
    call read_real2d(ncid, fname, 'mss_dst4'    , fi_mss_dst4)
    call read_real2d(ncid, fname, 'qflx_snofrz_lyr', fi_qflx_snofrz_lyr)
    call read_real1d(ncid, fname, 'SNOW_DEPTH'  , fi_snow_depth)
    call read_real1d(ncid, fname, 'H2OSNO'      , fi_h2osno)
    call read_real1d(ncid, fname, 'INT_SNOW'    , fi_int_snow)
    call read_real1d(ncid, fname, 'frac_sno'    , fi_frac_sno)
    call read_real1d(ncid, fname, 'frac_sno_eff', fi_frac_sno_eff)
    call read_real1d(ncid, fname, 'T_GRND'      , fi_t_grnd)
    call read_real1d(ncid, fname, 'TH2OSFC'     , fi_t_h2osfc)
    call read_real1d(ncid, fname, 'H2OSFC'      , fi_h2osfc)
    call read_real1d(ncid, fname, 'FH2OSFC'     , fi_frac_h2osfc)
    call read_real1d(ncid, fname, 'coszen'      , fi_coszen)
    call read_real1d(ncid, fname, 'WA'          , fi_wa)
    call read_real1d(ncid, fname, 'ZWT'         , fi_zwt)
    call read_real2d(ncid, fname, 'albgrd'      , fi_albgrd)
    call read_real2d(ncid, fname, 'albgri'      , fi_albgri)
    call read_real2d(ncid, fname, 'flx_absdv'   , fi_flx_absdv)
    call read_real2d(ncid, fname, 'flx_absdn'   , fi_flx_absdn)
    call read_real2d(ncid, fname, 'flx_absiv'   , fi_flx_absiv)
    call read_real2d(ncid, fname, 'flx_absin'   , fi_flx_absin)
    call read_real1d(ncid, fname, 'qflx_snow_melt', fi_qflx_snow_melt)
    call read_real1d(ncid, fname, 'ZWT_PERCH'   , fi_zwt_perched)
    call read_real1d(ncid, fname, 'FROST_TABLE' , fi_frost_table)

    call read_real1d(ncid, fname, 'taf'         , fi_taf)
    call read_real1d(ncid, fname, 'qaf'         , fi_qaf)
    do s = 1, 5
       call read_real2d(ncid, fname, 'sabs_'//trim(sabs_name(s))//'_dir', fi_sabs_dir(:,:,s))
       call read_real2d(ncid, fname, 'sabs_'//trim(sabs_name(s))//'_dif', fi_sabs_dif(:,:,s))
    end do

    call read_real1d(ncid, fname, 'T_VEG'  , fi_t_veg)
    call read_real1d(ncid, fname, 'H2OCAN' , fi_h2ocan)
    call read_real1d(ncid, fname, 'FWET'   , fi_fwet)
    call read_real1d(ncid, fname, 'elai'   , fi_elai)
    call read_real1d(ncid, fname, 'esai'   , fi_esai)
    call read_real1d(ncid, fname, 'htop'   , fi_htop)
    call read_real2d(ncid, fname, 'albd'   , fi_albd)
    call read_real2d(ncid, fname, 'albi'   , fi_albi)
    call read_real2d(ncid, fname, 'tlai_z' , fi_tlai_z)
    call read_real2d(ncid, fname, 'fsun_z' , fi_fsun_z)
    call read_real1d(ncid, fname, 'vcmaxcintsun', fi_vcmaxcintsun)
    call read_real1d(ncid, fname, 'vcmaxcintsha', fi_vcmaxcintsha)

    call pio_closefile(ncid)
    finidat_read = .true.

    if (masterproc) then
       write(logunit,*) subname,'read finidat ',trim(fname)
       write(logunit,*) '    columns = ',fi_ncol,'  patches = ',fi_npft
       write(logunit,*) '    snl(1)  = ',fi_snl(1),'  h2osno(1) = ',fi_h2osno(1)
       write(logunit,*) '    t_grnd(1) = ',fi_t_grnd(1)
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_finidat_read

  !-----------------------------------------------------------------------
  subroutine kelm_finidat_clean()
    implicit none
    if (allocated(fi_snl))               deallocate(fi_snl)
    if (allocated(fi_t_soisno))          deallocate(fi_t_soisno)
    if (allocated(fi_h2osoi_liq))        deallocate(fi_h2osoi_liq)
    if (allocated(fi_h2osoi_ice))        deallocate(fi_h2osoi_ice)
    if (allocated(fi_dzsno))             deallocate(fi_dzsno)
    if (allocated(fi_zsno))              deallocate(fi_zsno)
    if (allocated(fi_zisno))             deallocate(fi_zisno)
    if (allocated(fi_snw_rds))           deallocate(fi_snw_rds)
    if (allocated(fi_mss_bcphi))       deallocate(fi_mss_bcphi)
    if (allocated(fi_mss_bcpho))       deallocate(fi_mss_bcpho)
    if (allocated(fi_mss_ocphi))       deallocate(fi_mss_ocphi)
    if (allocated(fi_mss_ocpho))       deallocate(fi_mss_ocpho)
    if (allocated(fi_mss_dst1))        deallocate(fi_mss_dst1)
    if (allocated(fi_mss_dst2))        deallocate(fi_mss_dst2)
    if (allocated(fi_mss_dst3))        deallocate(fi_mss_dst3)
    if (allocated(fi_mss_dst4))        deallocate(fi_mss_dst4)
    if (allocated(fi_qflx_snofrz_lyr))   deallocate(fi_qflx_snofrz_lyr)
    if (allocated(fi_snow_depth))        deallocate(fi_snow_depth)
    if (allocated(fi_h2osno))            deallocate(fi_h2osno)
    if (allocated(fi_int_snow))          deallocate(fi_int_snow)
    if (allocated(fi_frac_sno))          deallocate(fi_frac_sno)
    if (allocated(fi_frac_sno_eff))      deallocate(fi_frac_sno_eff)
    if (allocated(fi_t_grnd))            deallocate(fi_t_grnd)
    if (allocated(fi_t_h2osfc))          deallocate(fi_t_h2osfc)
    if (allocated(fi_h2osfc))            deallocate(fi_h2osfc)
    if (allocated(fi_frac_h2osfc))       deallocate(fi_frac_h2osfc)
    if (allocated(fi_coszen))            deallocate(fi_coszen)
    if (allocated(fi_wa))                deallocate(fi_wa)
    if (allocated(fi_zwt))               deallocate(fi_zwt)
    if (allocated(fi_albgrd))            deallocate(fi_albgrd)
    if (allocated(fi_albgri))            deallocate(fi_albgri)
    if (allocated(fi_flx_absdv))         deallocate(fi_flx_absdv)
    if (allocated(fi_flx_absdn))         deallocate(fi_flx_absdn)
    if (allocated(fi_flx_absiv))         deallocate(fi_flx_absiv)
    if (allocated(fi_flx_absin))         deallocate(fi_flx_absin)
    if (allocated(fi_qflx_snow_melt))    deallocate(fi_qflx_snow_melt)
    if (allocated(fi_zwt_perched))       deallocate(fi_zwt_perched)
    if (allocated(fi_frost_table))       deallocate(fi_frost_table)
    if (allocated(fi_taf))               deallocate(fi_taf)
    if (allocated(fi_qaf))               deallocate(fi_qaf)
    if (allocated(fi_sabs_dir))          deallocate(fi_sabs_dir)
    if (allocated(fi_sabs_dif))          deallocate(fi_sabs_dif)
    if (allocated(fi_t_veg))             deallocate(fi_t_veg)
    if (allocated(fi_h2ocan))            deallocate(fi_h2ocan)
    if (allocated(fi_fwet))              deallocate(fi_fwet)
    if (allocated(fi_elai))              deallocate(fi_elai)
    if (allocated(fi_esai))              deallocate(fi_esai)
    if (allocated(fi_htop))              deallocate(fi_htop)
    if (allocated(fi_albd))              deallocate(fi_albd)
    if (allocated(fi_tlai_z))            deallocate(fi_tlai_z)
    if (allocated(fi_fsun_z))            deallocate(fi_fsun_z)
    if (allocated(fi_vcmaxcintsun))      deallocate(fi_vcmaxcintsun)
    if (allocated(fi_vcmaxcintsha))      deallocate(fi_vcmaxcintsha)
    if (allocated(fi_albi))              deallocate(fi_albi)
    finidat_read = .false.
    fi_ncol = 0; fi_npft = 0; fi_nlun = 0
  end subroutine kelm_finidat_clean

  !-----------------------------------------------------------------------
  integer function get_dimlen(ncid, fname, dimname)
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, dimname
    integer :: dimid, status
    character(len=*), parameter :: subname = '(kelm_finidat_read::get_dimlen) '
    status = pio_inq_dimid(ncid, trim(dimname), dimid)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no '// &
         trim(dimname)//' on '//trim(fname))
    status = pio_inq_dimlen(ncid, dimid, get_dimlen)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot read '// &
         trim(dimname)//' from '//trim(fname))
  end function get_dimlen

  !-----------------------------------------------------------------------
  subroutine check_dim(ncid, fname, dimname, expected)
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, dimname
    integer          , intent(in)    :: expected
    character(len=*), parameter :: subname = '(kelm_finidat_read::check_dim) '
    if (get_dimlen(ncid, fname, dimname) /= expected) then
       call shr_sys_abort(subname//'ERROR: '//trim(dimname)//' on '// &
            trim(fname)//' is not the expected length')
    end if
  end subroutine check_dim

  !-----------------------------------------------------------------------
  subroutine read_real1d(ncid, fname, varname, out)
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    real(r8)         , intent(out)   :: out(:)
    integer :: varid, status
    character(len=*), parameter :: subname = '(kelm_finidat_read::read_real1d) '
    status = pio_inq_varid(ncid, trim(varname), varid)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no '// &
         trim(varname)//' on '//trim(fname))
    status = pio_get_var(ncid, varid, out)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot read '// &
         trim(varname)//' from '//trim(fname))
  end subroutine read_real1d

  !-----------------------------------------------------------------------
  subroutine read_real2d(ncid, fname, varname, out)
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    real(r8)         , intent(out)   :: out(:,:)
    integer :: varid, status
    character(len=*), parameter :: subname = '(kelm_finidat_read::read_real2d) '
    status = pio_inq_varid(ncid, trim(varname), varid)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no '// &
         trim(varname)//' on '//trim(fname))
    status = pio_get_var(ncid, varid, out)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot read '// &
         trim(varname)//' from '//trim(fname))
  end subroutine read_real2d

  !-----------------------------------------------------------------------
  subroutine read_int1d(ncid, fname, varname, out)
    implicit none
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, varname
    integer          , intent(out)   :: out(:)
    integer :: varid, status
    character(len=*), parameter :: subname = '(kelm_finidat_read::read_int1d) '
    status = pio_inq_varid(ncid, trim(varname), varid)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: no '// &
         trim(varname)//' on '//trim(fname))
    status = pio_get_var(ncid, varid, out)
    if (status /= PIO_NOERR) call shr_sys_abort(subname//'ERROR: cannot read '// &
         trim(varname)//' from '//trim(fname))
  end subroutine read_int1d


  !-----------------------------------------------------------------------
  subroutine kelm_finidat_apply_soilprop(logunit)
    !
    ! !DESCRIPTION:
    ! Overwrite kelmSoilPropMod's column state with the restart's.
    !
    ! WHY THIS IS SEPARATE FROM THE KOKKOS PUSH, AND WHY IT IS NOT OPTIONAL.
    ! kelm_soil_kernel_init runs on the FIRST STEP, not at init, because it
    ! needs the coupling timestep. It re-pushes t_soisno / h2osoi_liq /
    ! h2osoi_ice to the device from THESE arrays. So seeding the device at
    ! init and stopping there gets silently undone one step later: the
    ! snowpack comes from ELM and the soil column reverts to cold start.
    !
    ! That is not a hypothetical. It is what happened: soil liquid held its
    ! cold-start profile (2.63, 4.14, 6.82 ...) against ELM's (0.77, 2.07,
    ! 3.45 ...) with all the ice missing, and the resulting inconsistent
    ! column blew up in the snow-layer kernel.
    !
    ! These arrays are on the FULL column grid, the same shape as the restart,
    ! so no gather is needed here -- unlike the Kokkos push, which packs.
    !
    use kelmSoilPropMod, only : soil_prop_built, col_t_soisno, &
                                 col_h2osoi_liq, col_h2osoi_ice, &
                                 col_h2osoi_vol, col_dz, watsat, &
                                 nlevsno, nlevgrnd
    use kelmSubgridMod , only : col_landunit, lun_itype, istsoil, istcrop
    use shr_const_mod   , only : SHR_CONST_RHOFW, SHR_CONST_RHOICE
    implicit none
    integer, intent(in) :: logunit
    integer :: c, j, jj, lt
    real(r8) :: dzj, liq, ice, vol, maxwatsat, excess, totwat
    real(r8), parameter :: watmin = 0.01_r8           ! elm_varcon.F90:73
    real(r8), parameter :: pondmx = 0.0_r8            ! elm_varcon.F90:104
    real(r8), parameter :: denh2o = SHR_CONST_RHOFW   ! as elm_varcon
    real(r8), parameter :: denice = SHR_CONST_RHOICE
    character(len=*), parameter :: subname = '(kelm_finidat_apply_soilprop) '

    if (.not. finidat_read) then
       call shr_sys_abort(subname//'ERROR: finidat not read')
    end if
    if (.not. soil_prop_built) then
       call shr_sys_abort(subname//'ERROR: soil properties not built yet')
    end if
    if (size(col_t_soisno,1) /= fi_ncol .or. &
        size(col_t_soisno,2) /= nlevtot_r) then   ! soil-prop side is (col, lev)
       call shr_sys_abort(subname//'ERROR: soil-prop arrays are not the '// &
            'shape of the restart')
    end if

    do c = 1, fi_ncol
       do j = 1, nlevtot_r
          col_t_soisno  (c,j) = fi_t_soisno  (j,c)
          col_h2osoi_liq(c,j) = fi_h2osoi_liq(j,c)
          col_h2osoi_ice(c,j) = fi_h2osoi_ice(j,c)
       end do
    end do

    ! ELM bounds the soil water it reads on the first step of a run started
    ! from a restart (ColumnDataType.F90:2066-2101, bound_h2osoi = .true.):
    ! for soil/crop landunits, ground layers 1..nlevgrnd, clip negatives,
    ! remove water above saturation (layer 1 may also hold pondmx), then
    ! floor BOTH phases at watmin. The file itself is not bounded -- ELM's
    ! 0001-11-01 restart has 0 ice in unfrozen layers and 0 liquid in
    ! bedrock, which ELM's state at nstep 0 carries as 0.01. Copying the file
    ! verbatim left every identical-IC probe 0.01 kg/m2 short there; the
    ! latent heat of that missing ice put unfrozen layers 0.008-0.04 K off
    ! ELM at step 1. A cold start reads no restart, so the free run never
    ! sees this.
    do c = 1, fi_ncol
       lt = lun_itype(col_landunit(c))
       if (lt /= istsoil .and. lt /= istcrop) cycle
       do j = 1, nlevgrnd
          jj   = nlevsno + j
          dzj  = col_dz(c,jj)
          liq  = max(0._r8, col_h2osoi_liq(c,jj))
          ice  = max(0._r8, col_h2osoi_ice(c,jj))
          vol  = liq/(dzj*denh2o) + ice/(dzj*denice)
          if (j == 1) then
             maxwatsat = (watsat(c,j)*dzj*1000.0_r8 + pondmx) / (dzj*1000.0_r8)
          else
             maxwatsat = watsat(c,j)
          end if
          if (vol > maxwatsat) then
             excess = (vol - maxwatsat)*dzj*1000.0_r8
             totwat = liq + ice
             liq = liq - (liq/totwat)*excess
             ice = ice - (ice/totwat)*excess
          end if
          col_h2osoi_liq(c,jj) = max(watmin, liq)
          col_h2osoi_ice(c,jj) = max(watmin, ice)
          col_h2osoi_vol(c,j)  = col_h2osoi_liq(c,jj)/(dzj*denh2o) &
                               + col_h2osoi_ice(c,jj)/(dzj*denice)
       end do
    end do

    if (masterproc) then
       write(logunit,*) subname,'overwrote soil-prop column state from finidat'
       call shr_sys_flush(logunit)
    end if

  end subroutine kelm_finidat_apply_soilprop

end module kelmFinidatMod

module kelmPftvarconMod

  !-----------------------------------------------------------------------
  ! The PFT set and the crop parameters, from the paramfile (crop plan C2).
  !
  ! kelm_pftvarcon_init reads what ELM's pftconrd reads to decide which PFTs
  ! exist and which are crops, derives the set through
  ! kelmPftvarconKernelMod (ELM's rules, the default table and the
  ! user-defined one), aborts on any layout kELM cannot run, and logs the
  ! table. With use_crop it also reads ELM's per-PFT crop parameters.
  ! Nothing here is sized by a compile-time PFT or CFT count.
  !
  ! Every rank reads (the file is small), as kelm_read_pftcon does.
  !-----------------------------------------------------------------------

  use shr_kind_mod          , only : r8 => shr_kind_r8
  use shr_sys_mod           , only : shr_sys_abort, shr_sys_flush
  use pio
  use kelmIO                , only : io_type, pio_subsystem
  use kelmSpmdMod           , only : masterproc
  use kelmPftvarconKernelMod, only : kelm_pft_set_t, kelm_pftvarcon_derive, pftname_len

  implicit none
  private

  ! ELM: pftvarcon, after pftconrd
  type(kelm_pft_set_t), public, target :: pftset
  logical, public :: pftset_read = .false.
  character(len=pftname_len), allocatable, public :: pftname(:)   ! ELM: pftvarcon pftname (0:mxpft)

  ! ELM: pftvarcon's per-PFT crop parameters (0:mxpft), read with use_crop.
  ! Names are ELM's module variables; the paramfile name follows where it
  ! differs.
  type, public :: kelm_crop_pft_params_t
     real(r8), allocatable :: manunitro(:)        ! ELM: manunitro (fertnitro on older files) [gN/m2/yr]
     real(r8), allocatable :: fleafcn(:)          ! ELM: fleafcn, leaf C:N at the end of grain fill
     real(r8), allocatable :: ffrootcn(:)         ! ELM: ffrootcn, fine root C:N at the end of grain fill
     real(r8), allocatable :: fstemcn(:)          ! ELM: fstemcn, stem C:N at the end of grain fill
     real(r8), allocatable :: presharv(:)         ! ELM: presharv, fraction of residue harvested
     real(r8), allocatable :: convfact(:)         ! ELM: convfact, grain C to dry matter yield
     real(r8), allocatable :: fyield(:)           ! ELM: fyield, fraction of grain harvested
     real(r8), allocatable :: senestemp(:)        ! ELM: senestemp (senescence_temp) [K]
     real(r8), allocatable :: min_days_senes(:)   ! ELM: min_days_senes (min_days_senescence) [days]
     real(r8), allocatable :: pprodharv10(:)      ! ELM: pprodharv10, harvest to the 10-yr product pool
     real(r8), allocatable :: graincn(:)          ! ELM: graincn
     real(r8), allocatable :: graincp(:)          ! ELM: graincp
     real(r8), allocatable :: mxtmp(:)            ! ELM: mxtmp, GDD upper limit [degC]
     real(r8), allocatable :: baset(:)            ! ELM: baset, GDD base temperature [degC]
     real(r8), allocatable :: declfact(:)         ! ELM: declfact
     real(r8), allocatable :: bfact(:)            ! ELM: bfact
     real(r8), allocatable :: aleaff(:)           ! ELM: aleaff
     real(r8), allocatable :: arootf(:)           ! ELM: arootf
     real(r8), allocatable :: astemf(:)           ! ELM: astemf
     real(r8), allocatable :: arooti(:)           ! ELM: arooti
     real(r8), allocatable :: fleafi(:)           ! ELM: fleafi
     real(r8), allocatable :: allconsl(:)         ! ELM: allconsl
     real(r8), allocatable :: allconss(:)         ! ELM: allconss
     real(r8), allocatable :: ztopmx(:)           ! ELM: ztopmx [m]
     real(r8), allocatable :: laimx(:)            ! ELM: laimx
     real(r8), allocatable :: gddmin(:)           ! ELM: gddmin [degC-day]
     real(r8), allocatable :: hybgdd(:)           ! ELM: hybgdd [degC-day]
     real(r8), allocatable :: lfemerg(:)          ! ELM: lfemerg, fraction of GDD max
     real(r8), allocatable :: grnfill(:)          ! ELM: grnfill, fraction of GDD max
     real(r8), allocatable :: mxmat(:)            ! ELM: mxmat [days]
     real(r8), allocatable :: planttemp(:)        ! ELM: planttemp (planting_temp) [K]
     real(r8), allocatable :: minplanttemp(:)     ! ELM: minplanttemp (min_planting_temp) [K]
     real(r8), allocatable :: mnNHplantdate(:)    ! ELM: mnNHplantdate (min_NH_planting_date) [MMDD]
     real(r8), allocatable :: mnSHplantdate(:)    ! ELM: mnSHplantdate (min_SH_planting_date) [MMDD]
     real(r8), allocatable :: mxNHplantdate(:)    ! ELM: mxNHplantdate (max_NH_planting_date) [MMDD]
     real(r8), allocatable :: mxSHplantdate(:)    ! ELM: mxSHplantdate (max_SH_planting_date) [MMDD]
  end type kelm_crop_pft_params_t
  type(kelm_crop_pft_params_t), public, target :: croppar

  public :: kelm_pftvarcon_init
  public :: kelm_pftvarcon_clean

  character(len=*), parameter :: modname = '(kelm_pftvarcon_init) '

contains

  !-----------------------------------------------------------------------
  subroutine kelm_pftvarcon_init(logunit, fname, use_crop)
    integer         , intent(in) :: logunit
    character(len=*), intent(in) :: fname
    logical         , intent(in) :: use_crop
    !
    type(file_desc_t) :: ncid
    integer :: npft, status, dimid
    real(r8), allocatable :: crop(:), percrop(:), irrigated(:), woody(:), graminoid(:), &
                             nonvascular(:), iscft(:)
    integer , allocatable :: merge(:)
    logical :: has_flags, has_iscft, has_merge
    character(len=256) :: errmsg

    call kelm_pftvarcon_clean()
    if (len_trim(fname) == 0) call shr_sys_abort(modname//'ERROR: no paramfile (fparamfile) given')
    status = pio_openfile(pio_subsystem, ncid, io_type, trim(fname), pio_nowrite)
    if (status /= PIO_NOERR) call shr_sys_abort(modname//'ERROR: cannot open '//trim(fname))
    status = pio_inq_dimid(ncid, 'pft', dimid)
    if (status /= PIO_NOERR) call shr_sys_abort(modname//'ERROR: no pft dimension on '//trim(fname))
    status = pio_inq_dimlen(ncid, dimid, npft)

    allocate(pftname(0:npft-1), crop(0:npft-1), percrop(0:npft-1), irrigated(0:npft-1), &
             woody(0:npft-1), graminoid(0:npft-1), nonvascular(0:npft-1), iscft(0:npft-1), &
             merge(0:npft-1))
    call get_names(ncid, fname, pftname)
    ! ELM: crop and irrigated are required; percrop is required with
    ! use_crop and 0 without it.
    call getv(ncid, fname, 'crop', crop)
    call getv(ncid, fname, 'irrigated', irrigated)
    if (use_crop) then
       call getv(ncid, fname, 'percrop', percrop)
    else
       call get_or(ncid, fname, 'percrop', 0._r8, percrop)
    end if
    has_flags = has_var(ncid, 'woody') .and. has_var(ncid, 'graminoid') .and. has_var(ncid, 'nonvascular')
    woody = 0._r8; graminoid = 0._r8; nonvascular = 0._r8
    if (has_flags) then
       call getv(ncid, fname, 'woody', woody)
       call getv(ncid, fname, 'graminoid', graminoid)
       call getv(ncid, fname, 'nonvascular', nonvascular)
    end if
    has_iscft = has_var(ncid, 'iscft')
    iscft = 0._r8
    if (has_iscft) call getv(ncid, fname, 'iscft', iscft)
    ! ELM: mergetoclmpft, else mergetoelmpft. PFT 0 is _FillValue and unused.
    merge = 0
    has_merge = .true.
    if (has_var(ncid, 'mergetoclmpft')) then
       call getiv(ncid, fname, 'mergetoclmpft', merge)
    else if (has_var(ncid, 'mergetoelmpft')) then
       call getiv(ncid, fname, 'mergetoelmpft', merge)
    else
       has_merge = .false.
    end if

    call kelm_pftvarcon_derive(npft, pftname, crop, percrop, irrigated, woody, graminoid, nonvascular, &
                               has_flags, iscft, has_iscft, merge, has_merge, use_crop, pftset, errmsg)
    if (len_trim(errmsg) > 0) call shr_sys_abort(modname//'ERROR: '//trim(fname)//': '//trim(errmsg))

    if (use_crop) call read_crop_params(ncid, fname, npft)
    call pio_closefile(ncid)
    pftset_read = .true.

    if (masterproc) call log_set(logunit, fname)
    deallocate(crop, percrop, irrigated, woody, graminoid, nonvascular, iscft, merge)

  end subroutine kelm_pftvarcon_init

  !-----------------------------------------------------------------------
  subroutine read_crop_params(ncid, fname, npft)
    ! ELM: pftconrd, the crop members, with its fallbacks (manunitro from
    ! fertnitro). Every one is required, as ELM requires it.
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname
    integer          , intent(in)    :: npft
    type(kelm_crop_pft_params_t), pointer :: c

    c => croppar
    if (has_var(ncid, 'manunitro')) then
       call rd('manunitro', c%manunitro)
    else
       call rd('fertnitro', c%manunitro)
    end if
    call rd('fleafcn', c%fleafcn)
    call rd('ffrootcn', c%ffrootcn)
    call rd('fstemcn', c%fstemcn)
    call rd('presharv', c%presharv)
    call rd('convfact', c%convfact)
    call rd('fyield', c%fyield)
    call rd('senescence_temp', c%senestemp)
    call rd('min_days_senescence', c%min_days_senes)
    call rd('pprodharv10', c%pprodharv10)
    call rd('graincn', c%graincn)
    call rd('graincp', c%graincp)
    call rd('mxtmp', c%mxtmp)
    call rd('baset', c%baset)
    call rd('declfact', c%declfact)
    call rd('bfact', c%bfact)
    call rd('aleaff', c%aleaff)
    call rd('arootf', c%arootf)
    call rd('astemf', c%astemf)
    call rd('arooti', c%arooti)
    call rd('fleafi', c%fleafi)
    call rd('allconsl', c%allconsl)
    call rd('allconss', c%allconss)
    call rd('ztopmx', c%ztopmx)
    call rd('laimx', c%laimx)
    call rd('gddmin', c%gddmin)
    call rd('hybgdd', c%hybgdd)
    call rd('lfemerg', c%lfemerg)
    call rd('grnfill', c%grnfill)
    call rd('mxmat', c%mxmat)
    call rd('planting_temp', c%planttemp)
    call rd('min_planting_temp', c%minplanttemp)
    call rd('min_NH_planting_date', c%mnNHplantdate)
    call rd('min_SH_planting_date', c%mnSHplantdate)
    call rd('max_NH_planting_date', c%mxNHplantdate)
    call rd('max_SH_planting_date', c%mxSHplantdate)

  contains

    subroutine rd(vname, a)
      character(len=*)     , intent(in)    :: vname
      real(r8), allocatable, intent(inout) :: a(:)
      allocate(a(0:npft-1))
      call getv(ncid, fname, vname, a)
    end subroutine rd

  end subroutine read_crop_params

  !-----------------------------------------------------------------------
  subroutine log_set(logunit, fname)
    ! The table ELM's pftconrd prints, with the derived flags it does not
    ! (its iscft column prints the file's value, 0 for the default table).
    integer         , intent(in) :: logunit
    character(len=*), intent(in) :: fname
    integer :: i
    type(kelm_pft_set_t), pointer :: s

    s => pftset
    write(logunit,*) modname, 'PFT set from ', trim(fname), ': npft = ', s%npft, &
         ', default table = ', s%pft_default, ', use_crop = ', s%use_crop
    write(logunit,'(a,i4,a,i4,a,i4,a,i4,a,i4,a,i4)') ' (kelm_pftvarcon_init) numpft = ', s%numpft, &
         ' numcft = ', s%numcft, ' natpft ', s%natpft_lb, ':', s%natpft_ub, ' cft ', s%cft_lb, ':', s%cft_ub
    write(logunit,'(a,i4,a,i4,a,i4,a,i4,a,i4,a,i4)') ' (kelm_pftvarcon_init) npcropmin = ', s%npcropmin, &
         ' npcropmax = ', s%npcropmax, ' nppercropmin = ', s%nppercropmin, ' nppercropmax = ', &
         s%nppercropmax, ' noveg = ', s%noveg, ' num_cfts_known_to_model = ', s%num_cfts_known_to_model
    write(logunit,'(a)') ' (kelm_pftvarcon_init)  pft name                                     iscft crop percrop irrig merge known'
    do i = 0, s%mxpft
       write(logunit,'(a,i4,1x,a40,l6,3i6,i6,l6)') ' (kelm_pftvarcon_init) ', i, pftname(i), s%iscft(i), &
            nint(s%crop(i)), nint(s%percrop(i)), nint(s%irrigated(i)), s%mergetoelmpft(i), &
            s%is_pft_known_to_model(i)
    end do
    call shr_sys_flush(logunit)
  end subroutine log_set

  !-----------------------------------------------------------------------
  subroutine kelm_pftvarcon_clean()
    type(kelm_pft_set_t) :: empty
    type(kelm_crop_pft_params_t) :: empty_crop
    if (allocated(pftname)) deallocate(pftname)
    pftset = empty
    croppar = empty_crop
    pftset_read = .false.
  end subroutine kelm_pftvarcon_clean

  !-----------------------------------------------------------------------
  logical function has_var(ncid, vname)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: vname
    integer :: status, varid
    call pio_seterrorhandling(ncid, PIO_BCAST_ERROR)
    status = pio_inq_varid(ncid, trim(vname), varid)
    call pio_seterrorhandling(ncid, PIO_INTERNAL_ERROR)
    has_var = (status == PIO_NOERR)
  end function has_var

  subroutine getv(ncid, fname, vname, out)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, vname
    real(r8)         , intent(inout) :: out(:)
    integer :: status, varid
    if (.not. has_var(ncid, vname)) call shr_sys_abort(modname//'ERROR: no '//trim(vname)//' on '//trim(fname))
    status = pio_inq_varid(ncid, trim(vname), varid)
    status = pio_get_var(ncid, varid, out)
    if (status /= PIO_NOERR) call shr_sys_abort(modname//'ERROR: cannot read '//trim(vname)//' from '//trim(fname))
  end subroutine getv

  subroutine getiv(ncid, fname, vname, out)
    type(file_desc_t), intent(inout) :: ncid
    character(len=*) , intent(in)    :: fname, vname
    integer          , intent(inout) :: out(:)
    integer :: status, varid
    status = pio_inq_varid(ncid, trim(vname), varid)
    status = pio_get_var(ncid, varid, out)
    if (status /= PIO_NOERR) call shr_sys_abort(modname//'ERROR: cannot read '//trim(vname)//' from '//trim(fname))
  end subroutine getiv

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

  subroutine get_names(ncid, fname, names)
    type(file_desc_t)         , intent(inout) :: ncid
    character(len=*)          , intent(in)    :: fname
    character(len=pftname_len), intent(inout) :: names(:)
    integer :: status, varid
    if (.not. has_var(ncid, 'pftname')) call shr_sys_abort(modname//'ERROR: no pftname on '//trim(fname))
    status = pio_inq_varid(ncid, 'pftname', varid)
    names = ' '
    status = pio_get_var(ncid, varid, names)
    if (status /= PIO_NOERR) call shr_sys_abort(modname//'ERROR: cannot read pftname from '//trim(fname))
  end subroutine get_names

end module kelmPftvarconMod

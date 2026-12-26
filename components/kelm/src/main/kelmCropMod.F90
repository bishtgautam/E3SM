module kelmCropMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Crop mode (crop plan C4): the crop landunit's per-cell CFT weights and
  ! fertilizer after ELM's merge and fold, for the subgrid builder and the
  ! crop state. Host side; the arithmetic is kelmCropWeightsKernelMod's.
  !
  ! ELM: elm_varsur wt_cft, fert_cft, fert_p_cft (after surfrd_veg_all)
  !-----------------------------------------------------------------------

  use shr_kind_mod            , only : r8 => shr_kind_r8
  use shr_sys_mod             , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod             , only : masterproc
  use kelmPftvarconMod        , only : pftset, pftset_read
  use kelmCropWeightsKernelMod, only : kelm_crop_weights

  implicit none
  save
  private

  ! ELM: elm_varsur, (owned cell, cft_lb:cft_ub)
  real(r8), public, allocatable :: wt_cft(:,:)      ! ELM: wt_cft, fraction of the crop landunit
  real(r8), public, allocatable :: fert_cft(:,:)    ! ELM: fert_cft, NFERT [gN/m2/yr]
  real(r8), public, allocatable :: fert_p_cft(:,:)  ! ELM: fert_p_cft, PFERT [gP/m2/yr]
  logical , public :: crop_weights_set = .false.
  logical          :: irrigate_set = .false.        ! lnd_in's irrigate, for the yearly update

  public :: kelm_crop_weights_init
  public :: kelm_crop_weights_update   ! the same from another year's areas
  public :: kelm_crop_clean

contains

  !-----------------------------------------------------------------------
  subroutine kelm_crop_weights_init(logunit, irrigate, ncells, pct_cft, nfert, pfert)
    implicit none
    integer , intent(in) :: logunit
    logical , intent(in) :: irrigate
    integer , intent(in) :: ncells
    real(r8), intent(in) :: pct_cft(:,:), nfert(:,:), pfert(:,:)
    !
    character(len=256) :: errmsg
    integer :: m
    character(len=*), parameter :: subname = '(kelm_crop_weights_init) '

    if (.not. pftset_read) call shr_sys_abort(subname//'ERROR: the PFT set is not read')
    allocate(wt_cft(ncells, pftset%cft_lb:pftset%cft_ub), &
             fert_cft(ncells, pftset%cft_lb:pftset%cft_ub), &
             fert_p_cft(ncells, pftset%cft_lb:pftset%cft_ub))
    call kelm_crop_weights(pftset, irrigate, ncells, pct_cft, nfert, pfert, wt_cft, fert_cft, &
                           fert_p_cft, errmsg)
    if (len_trim(errmsg) > 0) call shr_sys_abort(subname//'ERROR: '//trim(errmsg))
    crop_weights_set = .true.
    irrigate_set = irrigate

    if (masterproc .and. ncells > 0) then
       write(logunit,*) subname,'irrigate = ',irrigate,'; cell 1 CFT weights after merge and fold:'
       do m = pftset%cft_lb, pftset%cft_ub
          if (wt_cft(1,m) > 0._r8 .or. fert_cft(1,m) > 0._r8) &
             write(logunit,'(a,i4,a,es24.16,a,es24.16,a,es24.16)') '   cft ',m,' wt ',wt_cft(1,m), &
                  ' nfert ',fert_cft(1,m),' pfert ',fert_p_cft(1,m)
       end do
       call shr_sys_flush(logunit)
    end if
  end subroutine kelm_crop_weights_init

  !-----------------------------------------------------------------------
  subroutine kelm_crop_weights_update(pct_cft, nfert, pfert)
    !
    ! Transient land use: a new year's CFT weights and fertilizer.
    ! ELM: dyncropFileMod :: dyncrop_interp (collapse_crop_types, collapse_crop_var)
    !
    implicit none
    real(r8), intent(in) :: pct_cft(:,:), nfert(:,:), pfert(:,:)
    character(len=256) :: errmsg
    character(len=*), parameter :: subname = '(kelm_crop_weights_update) '

    if (.not. crop_weights_set) call shr_sys_abort(subname//'ERROR: called before kelm_crop_weights_init')
    call kelm_crop_weights(pftset, irrigate_set, size(pct_cft, 1), pct_cft, nfert, pfert, wt_cft, &
                           fert_cft, fert_p_cft, errmsg)
    if (len_trim(errmsg) > 0) call shr_sys_abort(subname//'ERROR: '//trim(errmsg))
  end subroutine kelm_crop_weights_update

  !-----------------------------------------------------------------------
  subroutine kelm_crop_clean()
    implicit none
    if (allocated(wt_cft)) deallocate(wt_cft, fert_cft, fert_p_cft)
    crop_weights_set = .false.
  end subroutine kelm_crop_clean

end module kelmCropMod

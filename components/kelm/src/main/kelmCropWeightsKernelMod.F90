module kelmCropWeightsKernelMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! The crop landunit's CFT weights and fertilizer from the surface dataset
  ! (crop plan C4): ELM's surfrd_veg_all crop part and collapse_crop_types /
  ! collapse_crop_var.
  !
  ! ELM: surfrdMod :: surfrd_veg_all (PCT_CFT to fractions, the sum check,
  !      the irrigated merge), surfrdUtilsMod :: collapse_crop_types,
  !      collapse_crop_var
  !
  ! Pure: depends on its arguments only, so the standalone replay
  ! (tools/pftvarcon_replay.F90) drives the same source the run calls.
  !
  ! ELM merges irrigated into rainfed twice when irrigate is off: a named
  ! list in surfrd_veg_all, then the stride-2 loop in collapse_crop_types
  ! (a no-op after the first). The named list has a typo,
  ! wt_cft(npoplar) + wt_cft(npoplar), which doubles poplar and drops
  ! irrigated poplar, so ELM's sum check aborts whenever either has weight.
  ! kELM does the stride merge once (the named list's intent; the layout
  ! check in kelmPftvarconKernelMod guarantees the pairs), so it runs where
  ! ELM aborts and agrees with ELM everywhere else.
  !-----------------------------------------------------------------------

  use shr_kind_mod          , only : r8 => shr_kind_r8
  use kelmPftvarconKernelMod, only : kelm_pft_set_t

  implicit none
  private

  ! ELM: surfrdUtilsMod :: check_sums_equal_1_3d eps
  real(r8), parameter, public :: crop_wt_sum_eps = 1.e-14_r8

  public :: kelm_crop_weights

contains

  !-----------------------------------------------------------------------
  subroutine kelm_crop_weights(s, irrigate, ncells, pct_cft, nfert, pfert, wt_cft, fert_cft, &
                               fert_p_cft, errmsg)
    !
    ! pct_cft, nfert, pfert: (ncells, cft_size) as on the file (percent of
    ! the crop landunit; g/m2/yr). wt_cft, fert_cft, fert_p_cft: the same,
    ! after ELM's conversion, merge and fold, indexed (cell, cft_lb:cft_ub).
    !
    type(kelm_pft_set_t), intent(in)  :: s
    logical             , intent(in)  :: irrigate
    integer             , intent(in)  :: ncells
    real(r8)            , intent(in)  :: pct_cft(:,:), nfert(:,:), pfert(:,:)
    real(r8)            , intent(out) :: wt_cft(:,s%cft_lb:), fert_cft(:,s%cft_lb:)
    real(r8)            , intent(out) :: fert_p_cft(:,s%cft_lb:)
    character(len=*)    , intent(out) :: errmsg
    !
    integer  :: g, m, mt
    real(r8) :: wto, wfrom, wmerge
    character(len=16) :: num

    errmsg = ''
    if (s%cft_size <= 0) then
       errmsg = 'no crop functional types (cft_size = 0)'
       return
    end if
    if (size(pct_cft, 2) /= s%cft_size) then
       write(num, '(i0)') size(pct_cft, 2)
       errmsg = 'the surface dataset has '//trim(num)//' CFTs, the paramfile a different count'
       return
    end if

    ! ELM: surfrd_veg_all, wt_cft / 100 and check_sums_equal_1_3d
    do g = 1, ncells
       do m = s%cft_lb, s%cft_ub
          wt_cft(g, m)     = pct_cft(g, m - s%cft_lb + 1) / 100._r8
          fert_cft(g, m)   = nfert(g, m - s%cft_lb + 1)
          fert_p_cft(g, m) = pfert(g, m - s%cft_lb + 1)
       end do
    end do
    call check_sums(ncells, wt_cft, s, 'PCT_CFT', errmsg)
    if (len_trim(errmsg) > 0) return

    ! ELM: collapse_crop_types, irrigated into rainfed (stride 2 from cft_lb)
    if (.not. irrigate) then
       do g = 1, ncells
          do m = s%cft_lb, s%cft_ub - 1, 2
             wt_cft(g, m) = wt_cft(g, m) + wt_cft(g, m + 1)
             wt_cft(g, m + 1) = 0._r8
          end do
       end do
       call check_sums(ncells, wt_cft, s, 'wt_cft after the irrigation merge', errmsg)
       if (len_trim(errmsg) > 0) return
    end if

    ! ELM: collapse_crop_types, mergetoelmpft (m = 1..npcropmax: the CFT
    ! range of that loop; natural PFTs merge to themselves)
    do g = 1, ncells
       do m = s%cft_lb, min(s%npcropmax, s%cft_ub)
          mt = s%mergetoelmpft(m)
          if (m == mt) cycle
          wto = wt_cft(g, mt)
          wfrom = wt_cft(g, m)
          wmerge = wto + wfrom
          wt_cft(g, mt) = wmerge
          wt_cft(g, m) = 0._r8
          if (wmerge > 0._r8) then
             fert_cft(g, mt)   = (wto * fert_cft(g, mt)   + wfrom * fert_cft(g, m))   / wmerge
             fert_p_cft(g, mt) = (wto * fert_p_cft(g, mt) + wfrom * fert_p_cft(g, m)) / wmerge
          end if
       end do
    end do
    call check_sums(ncells, wt_cft, s, 'wt_cft after mergetoelmpft', errmsg)
    if (len_trim(errmsg) > 0) return

    ! ELM: collapse_crop_var, fertilizer zeroed on CFTs not known to the model
    do g = 1, ncells
       do m = s%cft_lb, s%cft_ub
          if (.not. s%is_pft_known_to_model(m)) then
             fert_cft(g, m) = 0._r8
             fert_p_cft(g, m) = 0._r8
          end if
       end do
    end do
  end subroutine kelm_crop_weights

  !-----------------------------------------------------------------------
  subroutine check_sums(ncells, wt, s, what, errmsg)
    ! ELM: surfrdUtilsMod :: check_sums_equal_1_3d (eps 1e-14, every cell)
    integer             , intent(in)  :: ncells
    type(kelm_pft_set_t), intent(in)  :: s
    real(r8)            , intent(in)  :: wt(:,s%cft_lb:)
    character(len=*)    , intent(in)  :: what
    character(len=*)    , intent(out) :: errmsg
    integer :: g
    character(len=16) :: num

    errmsg = ''
    do g = 1, ncells
       if (abs(sum(wt(g, s%cft_lb:s%cft_ub)) - 1._r8) > crop_wt_sum_eps) then
          write(num, '(i0)') g
          errmsg = 'sum of '//trim(what)//' is not 1 at owned cell '//trim(num)
          return
       end if
    end do
  end subroutine check_sums

end module kelmCropWeightsKernelMod

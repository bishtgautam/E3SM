program pftvarcon_replay

  !-----------------------------------------------------------------------
  ! Standalone check of kelmPftvarconKernelMod (crop plan C2): the same
  ! source the coupled run calls, driven with
  !   1. ELM's default 51-PFT table (clm_params_c251006.nc: its crop,
  !      percrop, irrigated and mergetoclmpft), use_crop on and off;
  !   2. the 25-PFT default table (clm_params_c211124.nc), use_crop off;
  !   3. a user-defined, reordered table (ELM's data-driven branch);
  !   4. layouts that must abort: CFTs not in one block, an unpaired
  !      irrigated CFT, a CFT merged into a natural PFT;
  !   5. kelmCropWeightsKernelMod (crop plan C4) on smallville's PCT_CFT
  !      and NFERT (surfdata_1x1_smallvilleIA_mp50_simyr2000_c230905.nc),
  !      irrigate off and on, against the weights in ELM's restarts of the
  !      smallville_crop_{noirr,irr} twins (cols1d_wtlunit, 2026-12-20).
  ! Expected values are ELM's: pftconrd's PFT_DEFAULT constants
  ! (npcropmin = ncorn ...) and elm_varpar_init's sizes.
  !
  !   gfortran -I<moddir> share/util/shr_kind_mod.F90 \
  !     src/main/kelmPftvarconKernelMod.F90 src/main/kelmCropWeightsKernelMod.F90 \
  !     tools/pftvarcon_replay.F90
  !   ./a.out        (exit 0 and "ALL PASS", else the failing checks)
  !-----------------------------------------------------------------------

  use shr_kind_mod          , only : r8 => shr_kind_r8
  use kelmPftvarconKernelMod
  use kelmCropWeightsKernelMod

  implicit none

  integer :: nfail = 0
  type(kelm_pft_set_t) :: s
  character(len=256) :: err
  real(r8) :: crop51(0:50), percrop51(0:50), irr51(0:50), zero51(0:50)
  integer :: merge51(0:50), i
  real(r8) :: pct(1,36), nf(1,36), pf(1,36), wt(1,15:50), fn(1,15:50), fp(1,15:50)

  crop51 = 0._r8; crop51(15:40) = 1._r8
  percrop51 = 0._r8; percrop51(41:50) = 1._r8
  irr51 = 0._r8
  do i = 16, 50, 2
     irr51(i) = 1._r8
  end do
  ! clm_params_c251006.nc mergetoclmpft (PFT 0 is _FillValue = 0)
  merge51 = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, &
             17, 18, 19, 20, 21, 22, 23, 24, 19, 20, 19, 20, 19, 20, 19, 20, 19, 20, &
             19, 20, 19, 20, 19, 20, 41, 42, 43, 44, 45, 46, 19, 20, 19, 20]
  zero51 = 0._r8

  ! ---- 1a. default 51, use_crop ----
  call kelm_pftvarcon_derive(51, expected_pftnames, crop51, percrop51, irr51, zero51, zero51, zero51, &
                             .false., zero51, .false., merge51, .true., .true., s, err)
  call expect_ok('51 crop', err)
  call ieq('51 crop npcropmin', s%npcropmin, 17)
  call ieq('51 crop npcropmax', s%npcropmax, 40)
  call ieq('51 crop nppercropmin', s%nppercropmin, 41)
  call ieq('51 crop nppercropmax', s%nppercropmax, 50)
  call ieq('51 crop natpft_ub', s%natpft_ub, 14)
  call ieq('51 crop cft_lb', s%cft_lb, 15)
  call ieq('51 crop cft_ub', s%cft_ub, 50)
  call ieq('51 crop numcft', s%numcft, 36)
  call ieq('51 crop numpft', s%numpft, 50)
  call ieq('51 crop nsoybean', s%nsoybean, 23)
  call ieq('51 crop nwcereal', s%nwcereal, 21)
  call ieq('51 crop ncorn', s%ncorn, 17)
  call ieq('51 crop nc3crop', s%nc3crop, 15)
  call ieq('51 crop nc3irrig', s%nc3irrig, 16)
  call ieq('51 crop noveg', s%noveg, 0)
  ! known CFTs: 15..24 and 41..46 (the rest fold into 19/20)
  call ieq('51 crop num_cfts_known_to_model', s%num_cfts_known_to_model, 16)
  call leq('51 crop iscft(16)', s%iscft(16), .false.)
  call leq('51 crop iscft(17)', s%iscft(17), .true.)
  call leq('51 crop iscft(50)', s%iscft(50), .true.)
  call leq('51 crop known(25)', s%is_pft_known_to_model(25), .false.)
  call leq('51 crop known(46)', s%is_pft_known_to_model(46), .true.)
  call leq('51 crop known(47)', s%is_pft_known_to_model(47), .false.)

  ! ---- 1b. default 51, no crop ----
  call kelm_pftvarcon_derive(51, expected_pftnames, crop51, percrop51, irr51, zero51, zero51, zero51, &
                             .false., zero51, .false., merge51, .true., .false., s, err)
  call expect_ok('51 nocrop', err)
  call ieq('51 nocrop natpft_ub', s%natpft_ub, 16)
  call ieq('51 nocrop cft_size', s%cft_size, 0)
  call ieq('51 nocrop numpft', s%numpft, 16)
  call ieq('51 nocrop npcropmin', s%npcropmin, 17)
  call ieq('51 nocrop npcropmax', s%npcropmax, 24)
  call leq('51 nocrop iscft(24)', s%iscft(24), .true.)
  call leq('51 nocrop iscft(25)', s%iscft(25), .false.)

  ! ---- 2. default 25 (c211124), no crop ----
  call kelm_pftvarcon_derive(25, expected_pftnames(0:24), crop51(0:24), zero51(0:24), irr51(0:24), &
                             zero51, zero51, zero51, .false., zero51, .false., merge51(0:24), .false., &
                             .false., s, err)
  call expect_ok('25 nocrop', err)
  call ieq('25 nocrop natpft_ub', s%natpft_ub, 16)
  call ieq('25 nocrop npcropmax', s%npcropmax, 24)
  ! 25 PFTs with use_crop must abort: the default table needs all 51
  call kelm_pftvarcon_derive(25, expected_pftnames(0:24), crop51(0:24), zero51(0:24), irr51(0:24), &
                             zero51, zero51, zero51, .false., zero51, .false., merge51(0:24), .false., &
                             .true., s, err)
  call expect_err('25 crop', err)

  ! ---- 3. user-defined, reordered: bare, grass, tree, shrub, then 2 CFT pairs ----
  block
    character(len=pftname_len) :: nm(0:7)
    real(r8) :: cr(0:7), pc(0:7), ir(0:7), wd(0:7), gr(0:7), nv(0:7), ic(0:7)
    integer :: mg(0:7)
    nm = [character(len=pftname_len) :: 'bare', 'grass', 'tree', 'shrub', 'maize', 'maize_irr', &
          'beans', 'beans_irr']
    cr = [0, 0, 0, 0, 1, 1, 1, 1]
    pc = 0._r8
    ir = [0, 0, 0, 0, 0, 1, 0, 1]
    wd = [0, 0, 1, 2, 0, 0, 0, 0]
    gr = [0, 1, 0, 0, 0, 0, 0, 0]
    nv = 0._r8
    ic = [0, 0, 0, 0, 1, 1, 1, 1]
    mg = [0, 1, 2, 3, 4, 5, 6, 7]
    call kelm_pftvarcon_derive(8, nm, cr, pc, ir, wd, gr, nv, .true., ic, .true., mg, .true., .true., s, err)
    call expect_ok('user crop', err)
    call leq('user crop pft_default', s%pft_default, .false.)
    call ieq('user crop noveg', s%noveg, 0)
    call ieq('user crop npcropmin', s%npcropmin, 4)
    call ieq('user crop npcropmax', s%npcropmax, 7)
    call ieq('user crop natpft_ub', s%natpft_ub, 3)
    call ieq('user crop cft_lb', s%cft_lb, 4)
    call ieq('user crop cft_ub', s%cft_ub, 7)
    call ieq('user crop num_cfts_known_to_model', s%num_cfts_known_to_model, 4)
    ! without iscft: ELM endruns for a user-defined table
    call kelm_pftvarcon_derive(8, nm, cr, pc, ir, wd, gr, nv, .true., ic, .false., mg, .true., .true., s, err)
    call expect_err('user no iscft', err)
    ! CFTs not in one block: move a CFT between natural PFTs
    call kelm_pftvarcon_derive(8, [nm(0:1), nm(4), nm(2:3), nm(5:7)], [cr(0:1), cr(4), cr(2:3), cr(5:7)], &
                               pc, [ir(0:1), ir(4), ir(2:3), ir(5:7)], [wd(0:1), wd(4), wd(2:3), wd(5:7)], &
                               [gr(0:1), gr(4), gr(2:3), gr(5:7)], nv, .true., [ic(0:1), ic(4), ic(2:3), ic(5:7)], &
                               .true., mg, .true., .true., s, err)
    call expect_err('user split block', err)
    ! unpaired irrigated: two irrigated in a row
    call kelm_pftvarcon_derive(8, nm, cr, pc, [0._r8, 0._r8, 0._r8, 0._r8, 1._r8, 1._r8, 0._r8, 1._r8], &
                               wd, gr, nv, .true., ic, .true., mg, .true., .true., s, err)
    call expect_err('user unpaired irrigated', err)
    ! a CFT merged into a natural PFT
    call kelm_pftvarcon_derive(8, nm, cr, pc, ir, wd, gr, nv, .true., ic, .true., [0, 1, 2, 3, 4, 5, 1, 7], &
                               .true., .true., s, err)
    call expect_err('user merge into natural', err)
    ! no crop: the same table has no crop landunit and no CFTs flagged
    call kelm_pftvarcon_derive(8, nm, cr, pc, ir, wd, gr, nv, .true., ic, .true., mg, .true., .false., s, err)
    call expect_ok('user nocrop', err)
    call ieq('user nocrop cft_size', s%cft_size, 0)
    call leq('user nocrop iscft(4)', s%iscft(4), .false.)
  end block

  ! default table with a wrong irrigated flag must abort (ELM pftconrd)
  call kelm_pftvarcon_derive(51, expected_pftnames, crop51, percrop51, [irr51(0:16), 1._r8, irr51(18:50)], &
                             zero51, zero51, zero51, .false., zero51, .false., merge51, .true., .true., s, err)
  call expect_err('51 crop bad irrigated', err)

  ! ---- 5. crop weights on smallville (irrigate off, then on) ----
  call kelm_pftvarcon_derive(51, expected_pftnames, crop51, percrop51, irr51, zero51, zero51, zero51, &
                             .false., zero51, .false., merge51, .true., .true., s, err)
  pct = 0._r8
  pct(1,1:10) = [0._r8, 0._r8, 30._r8, 5._r8, 24._r8, 6._r8, 13._r8, 7._r8, 7._r8, 8._r8]
  nf = 0._r8
  nf(1,1:12) = [0._r8, 0._r8, 18.22008_r8, 18.22008_r8, 6.523652_r8, 6.523652_r8, 6.523652_r8, &
                6.523652_r8, 22.35805_r8, 22.35805_r8, 4.744192e-05_r8, 4.744192e-05_r8]
  pf = 0._r8
  call kelm_crop_weights(s, .false., 1, pct, nf, pf, wt, fn, fp, err)
  call expect_ok('smallville noirr', err)
  ! ELM noirr restart: corn 0.35, scereal 0.30, wcereal 0.20, soybean 0.15
  call req('smallville noirr wt(17)', wt(1,17), 0.35_r8)
  call req('smallville noirr wt(19)', wt(1,19), 0.30_r8)
  call req('smallville noirr wt(21)', wt(1,21), 0.20_r8)
  call req('smallville noirr wt(23)', wt(1,23), 0.15_r8)
  call req('smallville noirr wt(18)', wt(1,18), 0._r8)
  call req('smallville noirr sum', sum(wt(1,:)), 1._r8)
  call req('smallville noirr nfert(17)', fn(1,17), 18.22008_r8)
  call kelm_crop_weights(s, .true., 1, pct, nf, pf, wt, fn, fp, err)
  call expect_ok('smallville irr', err)
  call req('smallville irr wt(17)', wt(1,17), 0.30_r8)
  call req('smallville irr wt(18)', wt(1,18), 0.05_r8)
  call req('smallville irr wt(24)', wt(1,24), 0.08_r8)
  ! a merged-away CFT: 25 (cotton... folds into 19); its weight moves, its fertilizer averages in
  pct(1,:) = 0._r8; pct(1,3) = 50._r8; pct(1,11) = 50._r8   ! corn 17 and 25 (-> 19)
  nf(1,:) = 0._r8; nf(1,11) = 4._r8; nf(1,5) = 2._r8        ! 25: 4, scereal 19: 2 (weight 0)
  call kelm_crop_weights(s, .false., 1, pct, nf, pf, wt, fn, fp, err)
  call expect_ok('merge 25', err)
  call req('merge 25 wt(19)', wt(1,19), 0.5_r8)
  call req('merge 25 wt(25)', wt(1,25), 0._r8)
  call req('merge 25 nfert(19)', fn(1,19), 4._r8)
  call req('merge 25 nfert(25)', fn(1,25), 0._r8)
  ! sums not 100 must abort
  pct(1,:) = 0._r8; pct(1,3) = 99._r8
  call kelm_crop_weights(s, .false., 1, pct, nf, pf, wt, fn, fp, err)
  call expect_err('pct_cft sum 99', err)

  if (nfail == 0) then
     write(*,'(a)') 'ALL PASS'
  else
     write(*,'(i0,a)') nfail, ' FAILED'
     error stop 1
  end if

contains

  subroutine ieq(what, got, want)
    character(len=*), intent(in) :: what
    integer, intent(in) :: got, want
    if (got /= want) then
       write(*,'(a,a,i0,a,i0)') 'FAIL ', what//': got ', got, ' want ', want
       nfail = nfail + 1
    end if
  end subroutine ieq

  subroutine req(what, got, want)
    character(len=*), intent(in) :: what
    real(r8), intent(in) :: got, want
    if (abs(got - want) > 1.e-14_r8) then
       write(*,'(a,a,es24.16,a,es24.16)') 'FAIL ', what, got, ' want ', want
       nfail = nfail + 1
    end if
  end subroutine req

  subroutine leq(what, got, want)
    character(len=*), intent(in) :: what
    logical, intent(in) :: got, want
    if (got .neqv. want) then
       write(*,'(a,a,l1,a,l1)') 'FAIL ', what//': got ', got, ' want ', want
       nfail = nfail + 1
    end if
  end subroutine leq

  subroutine expect_ok(what, e)
    character(len=*), intent(in) :: what, e
    if (len_trim(e) > 0) then
       write(*,'(a)') 'FAIL '//what//': unexpected error: '//trim(e)
       nfail = nfail + 1
    end if
  end subroutine expect_ok

  subroutine expect_err(what, e)
    character(len=*), intent(in) :: what, e
    if (len_trim(e) == 0) then
       write(*,'(a)') 'FAIL '//what//': no error'
       nfail = nfail + 1
    else
       write(*,'(a)') 'ok   '//what//' aborts: '//trim(e)
    end if
  end subroutine expect_err

end program pftvarcon_replay

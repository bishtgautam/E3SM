module kelmPftvarconKernelMod

  !-----------------------------------------------------------------------
  ! Argument-only derivation of the PFT set (crop plan C2, §2.3):
  !   ELM: pftvarcon :: pftconrd (PFT_DEFAULT test, named indices, the
  !        crop ranges, iscft, the user-defined branch and its checks),
  !        pftvarcon :: set_is_pft_known_to_model, set_num_cfts_known_to_model
  !   ELM: elm_varpar :: elm_varpar_init (numpft, numcft, the natural and
  !        CFT bounds for the default table)
  !
  ! Inputs are what the paramfile holds (pftname, crop, percrop, irrigated,
  ! woody, graminoid, nonvascular, iscft, mergetoclmpft) and use_crop. kELM
  ! creates a crop landunit exactly when use_crop is on, so ELM's
  ! create_crop_landunit is use_crop here.
  !
  ! Split from kelmPftvarconMod (which reads the file and logs) so a
  ! standalone program can drive the same source with a reordered table:
  ! tools/pftvarcon_replay.F90. No shr_sys_abort: a failure comes back in
  ! errmsg, and the caller aborts with it.
  !-----------------------------------------------------------------------

  use shr_kind_mod, only : r8 => shr_kind_r8

  implicit none
  private

  ! ELM: pftvarcon pftname_len and expected_pftnames(0:mxpft), mxpft = 50
  integer, parameter, public :: pftname_len = 40
  integer, parameter, public :: n_expected_pftnames = 51
  character(len=pftname_len), parameter, public :: expected_pftnames(0:n_expected_pftnames-1) = &
       [character(len=pftname_len) :: &
       'not_vegetated', 'needleleaf_evergreen_temperate_tree', 'needleleaf_evergreen_boreal_tree', &
       'needleleaf_deciduous_boreal_tree', 'broadleaf_evergreen_tropical_tree', &
       'broadleaf_evergreen_temperate_tree', 'broadleaf_deciduous_tropical_tree', &
       'broadleaf_deciduous_temperate_tree', 'broadleaf_deciduous_boreal_tree', &
       'broadleaf_evergreen_shrub', 'broadleaf_deciduous_temperate_shrub', &
       'broadleaf_deciduous_boreal_shrub', 'c3_arctic_grass', 'c3_non-arctic_grass', &
       'c4_grass', 'c3_crop', 'c3_irrigated', &
       'corn', 'irrigated_corn', 'spring_temperate_cereal', 'irrigated_spring_temperate_cereal', &
       'winter_temperate_cereal', 'irrigated_winter_temperate_cereal', 'soybean', 'irrigated_soybean', &
       'cassava', 'irrigated_cassava', 'cotton', 'irrigated_cotton', 'foddergrass', &
       'irrigated_foddergrass', 'oilpalm', 'irrigated_oilpalm', 'other_grains', &
       'irrigated_other_grains', 'rapeseed', 'irrigated_rapeseed', 'rice', 'irrigated_rice', &
       'root_tubers', 'irrigated_root_tubers', 'sugarcane', 'irrigated_sugarcane', 'miscanthus', &
       'irrigated_miscanthus', 'switchgrass', 'irrigated_switchgrass', 'poplar', 'irrigated_poplar', &
       'willow', 'irrigated_willow']

  ! ELM: elm_varpar numveg (natural PFTs plus the two generic crops, less bare)
  integer, parameter :: numveg = 16
  ! ELM: elm_varpar_init mxpft_nc, the last PFT without use_crop
  integer, parameter :: mxpft_nc_default = 24

  ! What ELM's pftvarcon and elm_varpar hold after pftconrd. Every index
  ! is a PFT number from 0, -1 where the table has no such PFT.
  type, public :: kelm_pft_set_t
     integer :: npft  = 0              ! ELM: pftvarcon npft (paramfile pft dimension)
     integer :: mxpft = -1             ! ELM: elm_varpar mxpft = npft - 1
     logical :: pft_default = .false.  ! ELM: pftconrd local PFT_DEFAULT
     logical :: use_crop = .false.     ! ELM: elm_varctl use_crop (= create_crop_landunit)
     ! ELM: pftvarcon named indices, set by name in the PFT_DEFAULT branch
     integer :: noveg = -1
     integer :: ndllf_evr_tmp_tree = -1, ndllf_evr_brl_tree = -1, ndllf_dcd_brl_tree = -1
     integer :: nbrdlf_evr_trp_tree = -1, nbrdlf_evr_tmp_tree = -1, nbrdlf_dcd_trp_tree = -1
     integer :: nbrdlf_dcd_tmp_tree = -1, nbrdlf_dcd_brl_tree = -1, nbrdlf_evr_shrub = -1
     integer :: nbrdlf_dcd_tmp_shrub = -1, nbrdlf_dcd_brl_shrub = -1
     integer :: nc3_arctic_grass = -1, nc3_nonarctic_grass = -1, nc4_grass = -1
     integer :: nc3crop = -1, nc3irrig = -1
     integer :: ncorn = -1, ncornirrig = -1, nscereal = -1, nscerealirrig = -1
     integer :: nwcereal = -1, nwcerealirrig = -1, nsoybean = -1, nsoybeanirrig = -1
     integer :: ncassava = -1, ncassavairrig = -1, ncotton = -1, ncottonirrig = -1
     integer :: nfoddergrass = -1, nfoddergrassirrig = -1, noilpalm = -1, noilpalmirrig = -1
     integer :: nograins = -1, nograinsirrig = -1, nrapeseed = -1, nrapeseedirrig = -1
     integer :: nrice = -1, nriceirrig = -1, nrtubers = -1, nrtubersirrig = -1
     integer :: nsugarcane = -1, nsugarcaneirrig = -1, nmiscanthus = -1, nmiscanthusirrig = -1
     integer :: nswitchgrass = -1, nswitchgrassirrig = -1, npoplar = -1, npoplarirrig = -1
     integer :: nwillow = -1, nwillowirrig = -1
     integer :: ntree = -1             ! ELM: pftvarcon ntree (last tree)
     ! ELM: pftvarcon crop ranges
     integer :: npcropmin = -1, npcropmax = -1, nppercropmin = -1, nppercropmax = -1
     ! ELM: elm_varpar sizes and bounds
     integer :: numpft = 0, numcft = 0
     integer :: natpft_lb = 0, natpft_ub = -1, natpft_size = 0
     integer :: cft_lb = 0, cft_ub = -1, cft_size = 0
     integer :: num_cfts_known_to_model = 0   ! ELM: pftvarcon num_cfts_known_to_model
     ! ELM: pftvarcon per-PFT flags, (0:mxpft)
     logical , allocatable :: iscft(:)                  ! ELM: pftvarcon iscft
     logical , allocatable :: is_pft_known_to_model(:)  ! ELM: pftvarcon is_pft_known_to_model
     integer , allocatable :: mergetoelmpft(:)          ! ELM: pftvarcon mergetoelmpft
     real(r8), allocatable :: crop(:)                   ! ELM: pftvarcon crop
     real(r8), allocatable :: percrop(:)                ! ELM: pftvarcon percrop
     real(r8), allocatable :: irrigated(:)              ! ELM: pftvarcon irrigated
  end type kelm_pft_set_t

  public :: kelm_pftvarcon_derive

contains

  !-----------------------------------------------------------------------
  subroutine kelm_pftvarcon_derive(npft, pftname, crop, percrop, irrigated, woody, graminoid, &
                                   nonvascular, has_flags, iscft_in, has_iscft, merge_in, has_merge, &
                                   use_crop, s, errmsg)
    !
    ! ELM's pftconrd PFT set. has_flags: woody/graminoid/nonvascular were
    ! all on the file (ELM requires them for a user-defined table);
    ! has_iscft / has_merge: iscft / mergetoclmpft (or mergetoelmpft) were.
    !
    integer                   , intent(in)  :: npft
    character(len=*)          , intent(in)  :: pftname(0:)
    real(r8)                  , intent(in)  :: crop(0:), percrop(0:), irrigated(0:)
    real(r8)                  , intent(in)  :: woody(0:), graminoid(0:), nonvascular(0:)
    logical                   , intent(in)  :: has_flags
    real(r8)                  , intent(in)  :: iscft_in(0:)
    logical                   , intent(in)  :: has_iscft
    integer                   , intent(in)  :: merge_in(0:)
    logical                   , intent(in)  :: has_merge
    logical                   , intent(in)  :: use_crop
    type(kelm_pft_set_t)      , intent(out) :: s
    character(len=*)          , intent(out) :: errmsg
    !
    integer :: i, m, ncft, ncft0, noncropmax, mxpft_nc, lastcft
    character(len=pftname_len) :: nm
    character(len=16) :: num

    errmsg = ''
    if (npft < 1) then
       errmsg = 'the paramfile has no PFTs'
       return
    end if
    s%npft = npft
    s%mxpft = npft - 1
    s%use_crop = use_crop
    allocate(s%iscft(0:s%mxpft), s%is_pft_known_to_model(0:s%mxpft), s%mergetoelmpft(0:s%mxpft), &
             s%crop(0:s%mxpft), s%percrop(0:s%mxpft), s%irrigated(0:s%mxpft))
    s%crop(:) = crop(0:s%mxpft)
    s%percrop(:) = percrop(0:s%mxpft)
    s%irrigated(:) = irrigated(0:s%mxpft)

    ! ELM: mergetoclmpft, else mergetoelmpft, else the identity
    if (has_merge) then
       s%mergetoelmpft(:) = merge_in(0:s%mxpft)
    else
       do i = 0, s%mxpft
          s%mergetoelmpft(i) = i
       end do
    end if

    ! ELM: PFT_DEFAULT -- the first min(npft, 51) names are ELM's
    s%pft_default = .true.
    do i = 0, min(npft, n_expected_pftnames) - 1
       if (trim(adjustl(pftname(i))) /= trim(expected_pftnames(i))) s%pft_default = .false.
    end do

    ! ELM: the iscft read (real 1/0 to logical); PFT_DEFAULT assigns it below
    s%iscft(:) = .false.
    if (has_iscft) then
       do i = 0, s%mxpft
          if (iscft_in(i) == 1._r8) s%iscft(i) = .true.
       end do
    else if (.not. s%pft_default) then
       errmsg = 'a user-defined PFT table must carry iscft (ELM pftconrd)'
       return
    end if
    if (.not. s%pft_default .and. .not. has_flags) then
       errmsg = 'a user-defined PFT table must carry woody, graminoid and nonvascular (ELM pftconrd)'
       return
    end if

    if (s%pft_default) then
       ! ELM: elm_varpar_init
       if (use_crop) then
          if (npft /= n_expected_pftnames) then
             write(num, '(i0)') npft
             errmsg = 'use_crop with the default PFT table needs all 51 PFTs; the paramfile has '//trim(num)
             return
          end if
          s%numpft = s%mxpft
          s%numcft = 36
          mxpft_nc = s%mxpft
       else
          s%numpft = numveg
          s%numcft = 2
          mxpft_nc = mxpft_nc_default
          if (npft < numveg + 1) then
             write(num, '(i0)') npft
             errmsg = 'the default PFT table needs at least 17 PFTs; the paramfile has '//trim(num)
             return
          end if
       end if
       ! ELM: pftconrd, the PFT_DEFAULT branch: names by index
       do i = 0, s%mxpft
          if (.not. use_crop .and. i > mxpft_nc) exit
          nm = trim(adjustl(pftname(i)))
          select case (trim(nm))
          case ('not_vegetated');                       s%noveg = i
          case ('needleleaf_evergreen_temperate_tree'); s%ndllf_evr_tmp_tree = i
          case ('needleleaf_evergreen_boreal_tree');    s%ndllf_evr_brl_tree = i
          case ('needleleaf_deciduous_boreal_tree');    s%ndllf_dcd_brl_tree = i
          case ('broadleaf_evergreen_tropical_tree');   s%nbrdlf_evr_trp_tree = i
          case ('broadleaf_evergreen_temperate_tree');  s%nbrdlf_evr_tmp_tree = i
          case ('broadleaf_deciduous_tropical_tree');   s%nbrdlf_dcd_trp_tree = i
          case ('broadleaf_deciduous_temperate_tree');  s%nbrdlf_dcd_tmp_tree = i
          case ('broadleaf_deciduous_boreal_tree');     s%nbrdlf_dcd_brl_tree = i
          case ('broadleaf_evergreen_shrub');           s%nbrdlf_evr_shrub = i
          case ('broadleaf_deciduous_temperate_shrub'); s%nbrdlf_dcd_tmp_shrub = i
          case ('broadleaf_deciduous_boreal_shrub');    s%nbrdlf_dcd_brl_shrub = i
          case ('c3_arctic_grass');                     s%nc3_arctic_grass = i
          case ('c3_non-arctic_grass');                 s%nc3_nonarctic_grass = i
          case ('c4_grass');                            s%nc4_grass = i
          case ('c3_crop');                             s%nc3crop = i
          case ('c3_irrigated');                        s%nc3irrig = i
          case ('corn');                                s%ncorn = i
          case ('irrigated_corn');                      s%ncornirrig = i
          case ('spring_temperate_cereal');             s%nscereal = i
          case ('irrigated_spring_temperate_cereal');   s%nscerealirrig = i
          case ('winter_temperate_cereal');             s%nwcereal = i
          case ('irrigated_winter_temperate_cereal');   s%nwcerealirrig = i
          case ('soybean');                             s%nsoybean = i
          case ('irrigated_soybean');                   s%nsoybeanirrig = i
          case ('cassava');                             s%ncassava = i
          case ('irrigated_cassava');                   s%ncassavairrig = i
          case ('cotton');                              s%ncotton = i
          case ('irrigated_cotton');                    s%ncottonirrig = i
          case ('foddergrass');                         s%nfoddergrass = i
          case ('irrigated_foddergrass');               s%nfoddergrassirrig = i
          case ('oilpalm');                             s%noilpalm = i
          case ('irrigated_oilpalm');                   s%noilpalmirrig = i
          case ('other_grains');                        s%nograins = i
          case ('irrigated_other_grains');              s%nograinsirrig = i
          case ('rapeseed');                            s%nrapeseed = i
          case ('irrigated_rapeseed');                  s%nrapeseedirrig = i
          case ('rice');                                s%nrice = i
          case ('irrigated_rice');                      s%nriceirrig = i
          case ('root_tubers');                         s%nrtubers = i
          case ('irrigated_root_tubers');               s%nrtubersirrig = i
          case ('sugarcane');                           s%nsugarcane = i
          case ('irrigated_sugarcane');                 s%nsugarcaneirrig = i
          case ('miscanthus');                          s%nmiscanthus = i
          case ('irrigated_miscanthus');                s%nmiscanthusirrig = i
          case ('switchgrass');                         s%nswitchgrass = i
          case ('irrigated_switchgrass');               s%nswitchgrassirrig = i
          case ('poplar');                              s%npoplar = i
          case ('irrigated_poplar');                    s%npoplarirrig = i
          case ('willow');                              s%nwillow = i
          case ('irrigated_willow');                    s%nwillowirrig = i
          end select
       end do
       s%ntree = s%nbrdlf_dcd_brl_tree
       s%npcropmin = s%ncorn
       if (.not. use_crop) then
          s%npcropmax = s%nsoybeanirrig
          s%nppercropmax = 0
       else
          s%npcropmax = s%nrtubersirrig
          s%nppercropmin = s%nsugarcane
          s%nppercropmax = s%nwillowirrig
       end if
       ! ELM: iscft(npcropmin:max(npcropmax,nppercropmax)) = .true. -- a
       ! table without the CFTs (c211124 has 25 PFTs, no corn before 17)
       ! sets nothing.
       if (s%npcropmin >= 0) s%iscft(s%npcropmin:max(s%npcropmax, s%nppercropmax)) = .true.
       ! ELM: elm_varpar_init with create_crop_landunit = use_crop
       if (use_crop) then
          s%natpft_size = (s%numpft + 1) - s%numcft
          s%cft_size = s%numcft
       else
          s%natpft_size = s%numpft + 1
          s%cft_size = 0
       end if
       s%natpft_lb = 0
       s%natpft_ub = s%natpft_lb + s%natpft_size - 1
       s%cft_lb = s%natpft_ub + 1
       s%cft_ub = s%cft_lb + s%cft_size - 1
    else
       ! ELM: pftconrd, the user-defined branch
       s%noveg = -1
       s%numcft = 0
       ncft = -1
       ncft0 = -1
       lastcft = -1
       noncropmax = 0
       do i = 0, npft - 1
          if (crop(i) >= 1._r8 .or. percrop(i) >= 1._r8 .or. s%iscft(i)) then
             s%numcft = s%numcft + 1
             if (use_crop) then
                if (crop(i) >= 1._r8 .and. s%iscft(i)) then
                   s%npcropmax = i
                   if (s%npcropmin <= 0) s%npcropmin = i
                end if
                if (percrop(i) == 1._r8) then
                   s%nppercropmax = i
                   if (s%nppercropmin <= 0) s%nppercropmin = i
                end if
                ncft = ncft + 1
                if (ncft0 < 0) ncft0 = i
                lastcft = i
             else
                if (crop(i) >= 1._r8 .or. percrop(i) >= 1._r8) s%iscft(i) = .false.
             end if
          else if (use_crop) then
             noncropmax = i
          end if
          if (woody(i) <= 0._r8 .and. graminoid(i) <= 0._r8 .and. nonvascular(i) <= 0._r8 .and. &
              .not. s%iscft(i) .and. crop(i) <= 0._r8 .and. percrop(i) <= 0._r8) then
             if (s%noveg >= 0) then
                errmsg = 'more than 1 not vegetated PFT on the paramfile (ELM pftconrd)'
                return
             end if
             s%noveg = i
          end if
       end do
       if (s%npcropmin < 0 .and. s%npcropmax < 0) then
          s%npcropmin = npft
          s%npcropmax = npft
       end if
       ! ELM: numpft = min(maxpatch_pft, npft) - 1; maxpatch_pft is the
       ! surface file's natpft, which C4 checks against this.
       s%numpft = npft - 1
       if (use_crop) then
          if (ncft0 /= noncropmax + 1) then
             errmsg = 'the crop PFTs must follow the natural PFTs in one block (ELM pftconrd)'
             return
          end if
          ! kELM-only: ELM tests ncft /= npft-1, but its ncft counts CFTs
          ! from -1, so every user-defined table with a natural PFT fails
          ! it. kELM tests what ELM's message says: the last CFT is the last
          ! PFT. (ELM cannot run such a table, so nothing to compare.)
          if (lastcft /= npft - 1) then
             errmsg = 'the last crop PFT must be the last PFT (ELM pftconrd)'
             return
          end if
          s%natpft_size = (s%numpft + 1) - s%numcft
          s%cft_size = s%numcft
       else
          s%natpft_size = s%numpft + 1
          s%cft_size = 0
       end if
       s%natpft_lb = 0
       s%natpft_ub = s%natpft_lb + s%natpft_size - 1
       s%cft_lb = s%natpft_ub + 1
       s%cft_ub = max(s%cft_lb, s%cft_lb + s%cft_size - 1)
    end if

    ! ELM: set_is_pft_known_to_model (type 0 always; merge targets of 1:mxpft)
    s%is_pft_known_to_model(:) = .false.
    s%is_pft_known_to_model(0) = .true.
    do m = 1, s%mxpft
       if (s%mergetoelmpft(m) < 0 .or. s%mergetoelmpft(m) > s%mxpft) then
          write(num, '(i0)') m
          errmsg = 'mergetoclmpft of PFT '//trim(num)//' is not a PFT on the paramfile'
          return
       end if
       s%is_pft_known_to_model(s%mergetoelmpft(m)) = .true.
    end do
    ! ELM: set_num_cfts_known_to_model, when cft_size > 0
    s%num_cfts_known_to_model = 0
    if (s%cft_size > 0) then
       do m = s%cft_lb, s%cft_ub
          if (s%is_pft_known_to_model(m)) s%num_cfts_known_to_model = s%num_cfts_known_to_model + 1
       end do
    end if

    call check_flags(s, errmsg)
    if (len_trim(errmsg) > 0) return
    if (use_crop) call check_crop_layout(s, errmsg)

  end subroutine kelm_pftvarcon_derive

  !-----------------------------------------------------------------------
  subroutine check_flags(s, errmsg)
    !
    ! ELM: pftconrd's checks of the default table (use_crop or not): the
    ! last perennial is the last PFT, and irrigated, percrop and crop are 1
    ! only where ELM's named indices say. Run on the default table only.
    !
    type(kelm_pft_set_t), intent(in)  :: s
    character(len=*)    , intent(out) :: errmsg
    integer :: i, last
    character(len=16) :: num
    logical :: irr_ok

    errmsg = ''
    if (.not. s%pft_default) return
    if (s%use_crop) then
       if (s%nppercropmax /= s%mxpft) then
          errmsg = 'nppercropmax is NOT the last value (ELM pftconrd)'
          return
       end if
       last = s%mxpft
    else
       last = min(s%mxpft, mxpft_nc_default)
    end if
    do i = 0, last
       write(num, '(i0)') i
       if (s%use_crop) then
          irr_ok = any(i == [s%nc3irrig, s%ncornirrig, s%nscerealirrig, s%nwcerealirrig, s%nsoybeanirrig, &
                             s%ncassavairrig, s%ncottonirrig, s%nfoddergrassirrig, s%noilpalmirrig, &
                             s%nograinsirrig, s%nrapeseedirrig, s%nriceirrig, s%nrtubersirrig, &
                             s%nsugarcaneirrig, s%nmiscanthusirrig, s%nswitchgrassirrig, &
                             s%npoplarirrig, s%nwillowirrig])
       else
          irr_ok = any(i == [s%nc3irrig, s%ncornirrig, s%nscerealirrig, s%nwcerealirrig, s%nsoybeanirrig])
       end if
       if (.not. ((s%irrigated(i) == 1._r8 .and. irr_ok) .or. s%irrigated(i) == 0._r8)) then
          errmsg = 'irrigated has wrong values at PFT '//trim(num)//' (ELM pftconrd)'
          return
       end if
       if (s%use_crop) then
          if (.not. ((s%percrop(i) == 1._r8 .and. i >= s%nsugarcane .and. i <= s%nppercropmax) .or. &
                     s%percrop(i) == 0._r8)) then
             errmsg = 'perennial crop has wrong values at PFT '//trim(num)//' (ELM pftconrd)'
             return
          end if
       end if
       if (.not. ((s%crop(i) == 1._r8 .and. i >= s%nc3crop .and. i <= s%npcropmax) .or. &
                  s%crop(i) == 0._r8)) then
          errmsg = 'crop has wrong values at PFT '//trim(num)//' (ELM pftconrd)'
          return
       end if
    end do
  end subroutine check_flags

  !-----------------------------------------------------------------------
  subroutine check_crop_layout(s, errmsg)
    !
    ! kELM-only (crop plan §2.3): the layout C4 relies on. ELM's
    ! collapse_crop_types folds irrigated into rainfed in strides of 2 from
    ! cft_lb, so the CFT block must be (rainfed, irrigated) pairs; and the
    ! merge targets of CFTs must be CFTs. ELM assumes both without checking.
    !
    type(kelm_pft_set_t), intent(in)  :: s
    character(len=*)    , intent(out) :: errmsg
    integer :: m
    character(len=16) :: num

    errmsg = ''
    if (s%cft_size <= 0) then
       errmsg = 'use_crop but the paramfile has no crop functional types'
       return
    end if
    if (mod(s%cft_size, 2) /= 0) then
       errmsg = 'the crop functional types are not (rainfed, irrigated) pairs: odd count'
       return
    end if
    do m = s%cft_lb, s%cft_ub, 2
       write(num, '(i0)') m
       if (s%irrigated(m) /= 0._r8 .or. s%irrigated(m+1) /= 1._r8) then
          errmsg = 'the crop functional types are not (rainfed, irrigated) pairs at PFT '//trim(num)
          return
       end if
    end do
    do m = s%cft_lb, s%cft_ub
       if (s%mergetoelmpft(m) < s%cft_lb .or. s%mergetoelmpft(m) > s%cft_ub) then
          write(num, '(i0)') m
          errmsg = 'mergetoclmpft folds crop PFT '//trim(num)//' into a non-crop PFT'
          return
       end if
    end do
  end subroutine check_crop_layout

end module kelmPftvarconKernelMod

module kelmSubgridMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Builds the kELM subgrid hierarchy: gridcell -> landunit -> column -> patch.
  !
  ! The rules and the ordering below are ELM's, deliberately. Stage 2's exit
  ! criterion is that this construction matches ELM exactly from the same
  ! surface dataset, so ELM is the specification here even where a different
  ! choice would look tidier. Rules were read out of
  ! components/elm/src/main/{subgridMod,initGridCellsMod,surfrdMod}.F90 -- no
  ! code was copied.
  !
  ! ORDERING (initGridCellsMod.F90's own comment): clump index varies most
  ! slowly, then LANDUNIT TYPE, then gridcell, then column, then patch. So it is
  ! landunit-type-major, NOT gridcell-major: every gridcell's natural-vegetation
  ! landunit comes before any gridcell's urban landunit. kELM has one clump per
  ! rank, so the outer loop drops out.
  !
  ! WHICH LANDUNITS EXIST (subgridMod.F90):
  !   istsoil     natural veg  ALWAYS, in every gridcell regardless of weight,
  !                            with all natpft patches allocated -- ELM does this
  !                            so the landunit can come into existence later
  !                            under dynamic landunits.
  !   isturb_tbd/hd/md         when URBAN_REGION_ID /= 0, again REGARDLESS OF
  !                            WEIGHT, 5 columns each. A 0%-weight urban landunit
  !                            is inactive, not absent. This is the trap URBANxx
  !                            hit: 93% of urban gridcells in f19 have at least
  !                            one density type at exactly 0%.
  !   istdlak     lake         only where weight > 0 (no dynamic expansion)
  !   istwet      wetland      only where weight > 0
  !   istice      glacier      only where weight > 0
  !   istcrop     crop         only if create_crop_landunit (kelm_use_crop), in
  !                            EVERY gridcell, with one column and one patch
  !                            per CFT (cft_lb..cft_ub) whatever their weight
  !                            (ELM: set_landunit_crop_noncompete). Second in
  !                            the order, after natural vegetation.
  !                            kelm_crop_skip_zero_weight (kELM-only) drops
  !                            the zero-weight ones. Without a crop landunit
  !                            ELM requires PCT_CROP == 0 everywhere.
  !
  ! GLACIER: built into the subgrid so the comparison against ELM stays valid,
  ! but no physics will run on it -- glacier is out of scope (STATUS.md §F). Do
  ! NOT drop it and renormalize the remaining weights: that would silently give
  ! kELM a different land surface from ELM and destroy the one exact check
  ! Stage 2 has.
  !-----------------------------------------------------------------------

  use shr_kind_mod    , only : r8 => shr_kind_r8
  use shr_sys_mod     , only : shr_sys_abort, shr_sys_flush
  use kelmSpmdMod    , only : masterproc, iam, npes, mpicom_lnd
  use kelmCropMod    , only : wt_cft, crop_weights_set
  use kelmSurfdataMod, only : numurbl, natpft, &
                               pct_natveg, pct_crop, pct_lake, pct_wetland, &
                               pct_glacier, pct_urban, pct_nat_pft, urban_region_id, &
                               wtlunit_roof, wtroad_perv, pft_type_cell

  implicit none
  save
  private

#include <mpif.h>

  !--------------------------------------------------------------------------
  ! Landunit type codes -- ELM's values (landunit_varcon.F90), so that dumps can
  ! be compared against ELM's without a translation table.
  !--------------------------------------------------------------------------
  integer, parameter, public :: istsoil    = 1
  integer, parameter, public :: istcrop    = 2
  integer, parameter, public :: istice     = 3
  integer, parameter, public :: istdlak    = 5
  integer, parameter, public :: istwet     = 6
  integer, parameter, public :: isturb_tbd = 7
  integer, parameter, public :: isturb_hd  = 8
  integer, parameter, public :: isturb_md  = 9

  !--------------------------------------------------------------------------
  ! Urban column type codes (column_varcon.F90): isturb_MIN*10 + n
  !--------------------------------------------------------------------------
  integer, parameter, public :: icol_roof        = 71
  integer, parameter, public :: icol_sunwall     = 72
  integer, parameter, public :: icol_shadewall   = 73
  integer, parameter, public :: icol_road_imperv = 74
  integer, parameter, public :: icol_road_perv   = 75

  integer, parameter, public :: maxpatch_urb = 5   ! columns per urban landunit
  integer, parameter :: urban_invalid_region = 0

  ! ELM's run_zero_weight_urban (namelist, read by kelmMod). .true., ELM's
  ! default: every gridcell with a valid URBAN_REGION_ID gets all three urban
  ! landunits, even at 0% weight (inactive). .false.: only urban landunits with
  ! PCT_URBAN > 0 are allocated (ELM: subgridMod :: urban_landunit_exists).
  logical, public :: run_zero_weight_urban = .true.

  ! ELM's use_single_pft (namelist, read by kelmMod). .true.: the natural
  ! vegetation landunit gets ONE patch, the PFT named by PFT_TYPE, carrying the
  ! sum of the cell's PCT_NAT_PFT weights; the other natpft patches are not
  ! allocated at all (ELM allocates them at zero weight, inactive, so the
  ! physics is the same). .false.: all natpft patches, as ELM.
  logical, public :: use_single_pft = .false.

  ! Transient land use (flanduse_timeseries, kelmDynPftMod): the natural
  ! patches' patch_wtcol is the init date's, then refreshed for history only;
  ! the weights in force are the library's.
  logical, public :: transient_pft = .false.
  ! The same file's crop areas (kelmDynCropMod, crop mode): lun_wtgcell of the
  ! natural and crop landunits and the crop columns' col_wtlunit are the
  ! model year's.
  logical, public :: transient_crop = .false.

  ! ELM's create_crop_landunit (= use_crop in kELM), and kELM's switch to
  ! leave out zero-weight crop columns (crop plan §2.2). Set by kelmMod.
  logical, public :: create_crop_landunit = .false.
  logical, public :: crop_skip_zero_weight = .false.
  integer, public :: cft_lb = 0, cft_ub = -1   ! ELM: elm_varpar, set with the flag

  !--------------------------------------------------------------------------
  ! Subgrid, for the cells this rank owns
  !--------------------------------------------------------------------------
  integer, public :: num_landunits = 0
  integer, public :: num_columns   = 0
  integer, public :: num_patches   = 0

  ! Summed over ranks; valid on the master only (an MPI_Reduce to rank 0).
  integer, public :: num_landunits_global = 0
  integer, public :: num_columns_global   = 0
  integer, public :: num_patches_global   = 0

  integer , public, pointer :: lun_gridcell(:) => null()  ! 1-based local cell index
  integer , public, pointer :: lun_itype(:)    => null()  ! istsoil, isturb_tbd, ...
  real(r8), public, pointer :: lun_wtgcell(:)  => null()  ! weight on the gridcell (0-1)

  integer , public, pointer :: col_landunit(:) => null()
  integer , public, pointer :: col_itype(:)    => null()
  real(r8), public, pointer :: col_wtlunit(:)  => null()  ! weight on the landunit

  integer , public, pointer :: patch_column(:) => null()
  integer , public, pointer :: patch_itype(:)  => null()  ! PFT index, 0-based
  real(r8), public, pointer :: patch_wtcol(:)  => null()  ! weight on the column

  logical, public :: subgrid_built = .false.

  public :: kelm_build_subgrid
  public :: kelm_subgrid_clean
  public :: kelm_subgrid_global_pos

contains

  !-----------------------------------------------------------------------
  subroutine kelm_build_subgrid(logunit, ncells)
    !
    ! !DESCRIPTION:
    ! Build the subgrid for this rank's cells. Two passes: count, then fill,
    ! so the arrays are sized exactly and the two loops can be checked against
    ! each other.
    !
    implicit none
    !
    integer, intent(in) :: logunit
    integer, intent(in) :: ncells    ! cells owned by this rank
    !
    integer :: nl, nc, np
    character(len=*), parameter :: subname = '(kelm_build_subgrid) '

    ! ELM requires PCT_CROP == 0 when there is no crop landunit (cft_size == 0),
    ! and SP mode has none. Anything else means this dataset needs crop support
    ! that does not exist here, and silently folding the area elsewhere would
    ! change the land surface.
    if (.not. create_crop_landunit .and. any(pct_crop(1:ncells) > 0.0_r8)) then
       call shr_sys_abort(subname//' ERROR: PCT_CROP > 0 but kELM has no crop landunit')
    end if
    if (create_crop_landunit .and. .not. crop_weights_set) then
       call shr_sys_abort(subname//' ERROR: crop landunit requested before the CFT weights')
    end if

    call count_subgrid(ncells, num_landunits, num_columns, num_patches)

    allocate(lun_gridcell(num_landunits), lun_itype(num_landunits), &
             lun_wtgcell(num_landunits))
    allocate(col_landunit(num_columns), col_itype(num_columns), &
             col_wtlunit(num_columns))
    allocate(patch_column(num_patches), patch_itype(num_patches), &
             patch_wtcol(num_patches))

    call fill_subgrid(ncells, nl, nc, np)

    ! The two passes must agree exactly; if they do not, one of them has a rule
    ! the other does not and every index below is suspect.
    if (nl /= num_landunits .or. nc /= num_columns .or. np /= num_patches) then
       write(logunit,*) subname,'counted ',num_landunits,num_columns,num_patches
       write(logunit,*) subname,'filled  ',nl,nc,np
       call shr_sys_abort(subname//' ERROR: subgrid count and fill disagree')
    end if

    subgrid_built = .true.

    call report_by_type(logunit)

    write(logunit,*) subname,'rank ',iam,' landunits ',num_landunits, &
                     ' columns ',num_columns,' patches ',num_patches
    call shr_sys_flush(logunit)

    call check_weights(logunit)
    call report_global_totals(logunit)

  end subroutine kelm_build_subgrid

  !-----------------------------------------------------------------------
  subroutine check_weights(logunit)
    !
    ! !DESCRIPTION:
    ! Check the subgrid weights are internally consistent.
    !
    ! Three separate partitions have to hold, and they fail in different ways:
    !   - landunit weights sum to 1 per gridcell (composition)
    !   - column weights sum to 1 per landunit (geometry within a landunit)
    !   - patch weights sum to 1 per column, EXCEPT on the natural-vegetation
    !     column, where they need not: ELM allocates all natpft patches whatever
    !     their weight, and PCT_NAT_PFT sums to 100 over the landunit only where
    !     the landunit exists. A gridcell with no natural vegetation has the
    !     landunit present at zero weight and all its patch weights zero.
    !
    ! Counts alone would not catch a weight error, and a wrong weight is exactly
    ! the kind of thing that produces plausible output and a wrong answer.
    !
    implicit none
    !
    integer, intent(in) :: logunit
    !
    integer  :: l, c, p, g
    real(r8) :: worst_lun, worst_col, s
    real(r8), allocatable :: gsum(:), lsum(:), csum(:)
    real(r8), parameter :: tol = 1.0e-10_r8
    character(len=*), parameter :: subname = '(kelm_check_weights) '

    ! ---- landunit weights per gridcell ----
    allocate(gsum(maxval(lun_gridcell)))
    gsum = 0.0_r8
    do l = 1, num_landunits
       gsum(lun_gridcell(l)) = gsum(lun_gridcell(l)) + lun_wtgcell(l)
    end do
    worst_lun = maxval(abs(gsum - 1.0_r8))
    deallocate(gsum)

    ! ---- column weights per landunit ----
    allocate(lsum(num_landunits))
    lsum = 0.0_r8
    do c = 1, num_columns
       lsum(col_landunit(c)) = lsum(col_landunit(c)) + col_wtlunit(c)
    end do
    worst_col = maxval(abs(lsum - 1.0_r8))
    deallocate(lsum)

    write(logunit,*) subname,'rank ',iam, &
                     ' worst |sum(landunit wt per gridcell)-1| = ',worst_lun
    write(logunit,*) subname,'rank ',iam, &
                     ' worst |sum(column wt per landunit)-1|   = ',worst_col
    call shr_sys_flush(logunit)

    if (worst_lun > tol) then
       call shr_sys_abort(subname//' ERROR: landunit weights do not sum to 1 per gridcell')
    end if
    if (worst_col > tol) then
       call shr_sys_abort(subname//' ERROR: column weights do not sum to 1 per landunit')
    end if

  end subroutine check_weights

  !-----------------------------------------------------------------------
  subroutine report_global_totals(logunit)
    !
    ! !DESCRIPTION:
    ! Sum the subgrid across ranks and report the totals on the master.
    !
    ! This is the number that gets compared against ELM, which reports its
    ! subgrid globally ("total number of landunits = ..."). Per-rank counts
    ! cannot be compared directly: the decomposition differs, and only the
    ! master's line reaches lnd.log anyway.
    !
    implicit none
    !
    integer, intent(in) :: logunit
    !
    integer :: mine(3), total(3), ier
    character(len=*), parameter :: subname = '(kelm_subgrid_global) '

    mine = (/ num_landunits, num_columns, num_patches /)
    call mpi_reduce(mine, total, 3, MPI_INTEGER, MPI_SUM, 0, mpicom_lnd, ier)

    if (masterproc) then
       num_landunits_global = total(1)
       num_columns_global   = total(2)
       num_patches_global   = total(3)
       write(logunit,*) subname,'GLOBAL total landunits = ',total(1)
       write(logunit,*) subname,'GLOBAL total columns   = ',total(2)
       write(logunit,*) subname,'GLOBAL total patches   = ',total(3)
       call shr_sys_flush(logunit)
    end if

  end subroutine report_global_totals

  !-----------------------------------------------------------------------
  subroutine report_by_type(logunit)
    !
    ! !DESCRIPTION:
    ! Break the subgrid down by landunit type.
    !
    ! This is what gets compared against ELM. Totals alone are too weak: two
    ! different compositions can add up the same, and the failure mode this
    ! guards against -- a landunit type included or omitted under the wrong
    ! condition -- moves counts between types while leaving the total intact.
    !
    implicit none
    !
    integer, intent(in) :: logunit
    !
    integer :: l, c, p, t
    integer :: nlun(9), ncol(9), npat(9)
    character(len=12) :: tname(9)
    character(len=*), parameter :: subname = '(kelm_subgrid_by_type) '

    nlun = 0; ncol = 0; npat = 0
    tname = '            '
    tname(istsoil)    = 'natveg'
    tname(istcrop)    = 'crop'
    tname(istice)     = 'glacier'
    tname(istdlak)    = 'lake'
    tname(istwet)     = 'wetland'
    tname(isturb_tbd) = 'urban_tbd'
    tname(isturb_hd)  = 'urban_hd'
    tname(isturb_md)  = 'urban_md'

    do l = 1, num_landunits
       t = lun_itype(l)
       nlun(t) = nlun(t) + 1
    end do
    do c = 1, num_columns
       t = lun_itype(col_landunit(c))
       ncol(t) = ncol(t) + 1
    end do
    do p = 1, num_patches
       t = lun_itype(col_landunit(patch_column(p)))
       npat(t) = npat(t) + 1
    end do

    do t = 1, 9
       if (nlun(t) > 0) then
          write(logunit,*) subname,'rank ',iam,' ',trim(tname(t)), &
                           ': landunits ',nlun(t),' columns ',ncol(t), &
                           ' patches ',npat(t)
       end if
    end do
    call shr_sys_flush(logunit)

  end subroutine report_by_type

  !-----------------------------------------------------------------------
  logical function urban_valid(g)
    !
    ! !DESCRIPTION:
    ! Whether this gridcell has valid urban parameters. Note this is entirely
    ! independent of PCT_URBAN: a cell with 0% urban still gets its three urban
    ! landunits if the region ID is valid.
    !
    implicit none
    integer, intent(in) :: g

    urban_valid = (urban_region_id(g) /= urban_invalid_region)

  end function urban_valid

  !-----------------------------------------------------------------------
  logical function urban_landunit_exists(g, u)
    !
    ! !DESCRIPTION:
    ! Whether gridcell g gets urban landunit type u (1 = TBD, 2 = HD, 3 = MD),
    ! as ELM's subgridMod :: urban_landunit_exists decides it.
    !
    implicit none
    integer, intent(in) :: g, u

    if (run_zero_weight_urban) then
       urban_landunit_exists = urban_valid(g)
    else
       urban_landunit_exists = (pct_urban(g,u) > 0.0_r8)
    end if

  end function urban_landunit_exists

  !-----------------------------------------------------------------------
  logical function crop_landunit_exists(g)
    !
    ! ELM: subgridMod, a crop landunit in every gridcell when
    ! create_crop_landunit. With kelm_crop_skip_zero_weight, only where
    ! PCT_CROP > 0.
    !
    implicit none
    integer, intent(in) :: g

    crop_landunit_exists = create_crop_landunit
    if (crop_landunit_exists .and. crop_skip_zero_weight) &
       crop_landunit_exists = pct_crop(g) > 0.0_r8
  end function crop_landunit_exists

  !-----------------------------------------------------------------------
  logical function crop_column_exists(g, m)
    !
    ! ELM: every CFT cft_lb..cft_ub gets a column. With
    ! kelm_crop_skip_zero_weight, only CFTs of nonzero weight after the
    ! merge and fold (kelmCropMod).
    !
    implicit none
    integer, intent(in) :: g, m

    crop_column_exists = .true.
    if (crop_skip_zero_weight) crop_column_exists = wt_cft(g, m) > 0.0_r8
  end function crop_column_exists

  !-----------------------------------------------------------------------
  subroutine count_subgrid(ncells, nlun, ncol, npat)
    !
    implicit none
    integer, intent(in)  :: ncells
    integer, intent(out) :: nlun, ncol, npat
    integer :: g, u, m

    nlun = 0; ncol = 0; npat = 0

    do g = 1, ncells
       ! natural vegetation: always
       nlun = nlun + 1
       ncol = ncol + 1
       if (use_single_pft) then
          npat = npat + 1
       else
          npat = npat + natpft
       end if
       ! crop: see crop_landunit_exists / crop_column_exists
       if (crop_landunit_exists(g)) then
          nlun = nlun + 1
          do m = cft_lb, cft_ub
             if (crop_column_exists(g, m)) then
                ncol = ncol + 1
                npat = npat + 1
             end if
          end do
       end if
       ! urban x3: see urban_landunit_exists
       do u = 1, 3
          if (urban_landunit_exists(g, u)) then
             nlun = nlun + 1
             ncol = ncol + maxpatch_urb
             npat = npat + maxpatch_urb
          end if
       end do
       ! lake, wetland, glacier: only where present
       if (pct_lake(g)    > 0.0_r8) then; nlun = nlun+1; ncol = ncol+1; npat = npat+1; end if
       if (pct_wetland(g) > 0.0_r8) then; nlun = nlun+1; ncol = ncol+1; npat = npat+1; end if
       if (pct_glacier(g) > 0.0_r8) then; nlun = nlun+1; ncol = ncol+1; npat = npat+1; end if
    end do

  end subroutine count_subgrid

  !-----------------------------------------------------------------------
  subroutine fill_subgrid(ncells, nl, nc, np)
    !
    ! !DESCRIPTION:
    ! Fill the subgrid in ELM's order: landunit type outermost, then gridcell.
    !
    implicit none
    integer, intent(in)  :: ncells
    integer, intent(out) :: nl, nc, np
    integer :: g, m, u, ltype

    nl = 0; nc = 0; np = 0

    ! ---- 1. natural vegetation (every gridcell) ----
    do g = 1, ncells
       nl = nl + 1
       lun_gridcell(nl) = g
       lun_itype(nl)    = istsoil
       lun_wtgcell(nl)  = pct_natveg(g) / 100.0_r8

       nc = nc + 1
       col_landunit(nc) = nl
       col_itype(nc)    = 1              ! ELM uses ctype=1 for the soil column
       col_wtlunit(nc)  = 1.0_r8         ! one column, so it is the whole landunit

       ! All natpft patches are allocated whatever their weight, matching ELM.
       ! PCT_NAT_PFT is a percentage of the natural-vegetated landunit, not of
       ! the gridcell, so it becomes the patch weight on the column directly.
       if (use_single_pft) then
          ! One patch, PFT_TYPE, with the whole weight. Summed as ELM's
          ! surfrd_single_pft does: the sum of the PCT_NAT_PFT/100 terms.
          np = np + 1
          patch_column(np) = nc
          patch_itype(np)  = pft_type_cell(g)
          patch_wtcol(np)  = 0.0_r8
          do m = 1, natpft
             patch_wtcol(np) = patch_wtcol(np) + pct_nat_pft(g,m) / 100.0_r8
          end do
       else
          do m = 1, natpft
             np = np + 1
             patch_column(np) = nc
             patch_itype(np)  = m - 1       ! 0-based PFT index, bare ground = 0
             patch_wtcol(np)  = pct_nat_pft(g,m) / 100.0_r8
          end do
       end if
    end do

    ! ---- 2. crop (every gridcell, ELM: set_landunit_crop_noncompete) ----
    do g = 1, ncells
       if (.not. crop_landunit_exists(g)) cycle
       nl = nl + 1
       lun_gridcell(nl) = g
       lun_itype(nl)    = istcrop
       lun_wtgcell(nl)  = pct_crop(g) / 100.0_r8
       do m = cft_lb, cft_ub
          if (.not. crop_column_exists(g, m)) cycle
          nc = nc + 1
          col_landunit(nc) = nl
          col_itype(nc)    = istcrop*100 + m   ! ELM: ctype = istcrop*100 + m
          col_wtlunit(nc)  = wt_cft(g, m)
          np = np + 1
          patch_column(np) = nc
          patch_itype(np)  = m
          patch_wtcol(np)  = 1.0_r8
       end do
    end do

    ! ---- 3. urban, one landunit type at a time ----
    do u = 1, 3
       select case (u)
       case (1); ltype = isturb_tbd
       case (2); ltype = isturb_hd
       case (3); ltype = isturb_md
       end select

       do g = 1, ncells
          if (.not. urban_landunit_exists(g, u)) cycle

          nl = nl + 1
          lun_gridcell(nl) = g
          lun_itype(nl)    = ltype
          lun_wtgcell(nl)  = pct_urban(g,u) / 100.0_r8

          call add_urban_columns(nl, nc, np, wtlunit_roof(g,u), wtroad_perv(g,u))
       end do
    end do

    ! ---- 4. lake, then wetland, then glacier ----
    do g = 1, ncells
       if (pct_lake(g) > 0.0_r8) &
            call add_simple_landunit(g, istdlak, pct_lake(g), nl, nc, np)
    end do
    do g = 1, ncells
       if (pct_wetland(g) > 0.0_r8) &
            call add_simple_landunit(g, istwet, pct_wetland(g), nl, nc, np)
    end do
    do g = 1, ncells
       if (pct_glacier(g) > 0.0_r8) &
            call add_simple_landunit(g, istice, pct_glacier(g), nl, nc, np)
    end do

  end subroutine fill_subgrid

  !-----------------------------------------------------------------------
  subroutine add_urban_columns(nl, nc, np, wt_roof, wt_perv)
    !
    ! !DESCRIPTION:
    ! Add the five columns of an urban landunit, one patch each, in ELM's order:
    ! roof, sunwall, shadewall, impervious road, pervious road.
    !
    ! Weights within the landunit, from initGridCellsMod's set_landunit_urban:
    !   roof         wt_roof
    !   sunwall      (1 - wt_roof)/3
    !   shadewall    (1 - wt_roof)/3
    !   improad      (1 - wt_roof)/3 * (1 - wt_perv)
    !   perroad      (1 - wt_roof)/3 * wt_perv
    ! The canyon floor is one third of the non-roof area, same as each wall, and
    ! the roads split it. They sum to 1 by construction, which is checked.
    !
    implicit none
    integer , intent(inout) :: nl, nc, np
    real(r8), intent(in)    :: wt_roof, wt_perv
    !
    integer  :: k
    real(r8) :: wt(maxpatch_urb), canyon, wsum
    real(r8), parameter :: wt_tol = 1.0e-12_r8
    integer, parameter :: ctypes(maxpatch_urb) = &
         (/ icol_roof, icol_sunwall, icol_shadewall, icol_road_imperv, icol_road_perv /)

    canyon = (1.0_r8 - wt_roof) / 3.0_r8
    wt(1)  = wt_roof
    wt(2)  = canyon
    wt(3)  = canyon
    wt(4)  = canyon * (1.0_r8 - wt_perv)
    wt(5)  = canyon * wt_perv

    wsum = sum(wt)
    if (abs(wsum - 1.0_r8) > wt_tol) then
       call shr_sys_abort('(add_urban_columns) ERROR: urban column weights do not sum to 1')
    end if

    do k = 1, maxpatch_urb
       nc = nc + 1
       col_landunit(nc) = nl
       col_itype(nc)    = ctypes(k)
       col_wtlunit(nc)  = wt(k)

       np = np + 1
       patch_column(np) = nc
       patch_itype(np)  = 0
       patch_wtcol(np)  = 1.0_r8        ! one patch per urban column
    end do

  end subroutine add_urban_columns

  !-----------------------------------------------------------------------
  subroutine add_simple_landunit(g, ltype, pct, nl, nc, np)
    !
    ! !DESCRIPTION:
    ! Add a landunit with a single column and a single patch: lake, wetland or
    ! glacier.
    !
    implicit none
    integer , intent(in)    :: g, ltype
    real(r8), intent(in)    :: pct
    integer , intent(inout) :: nl, nc, np

    nl = nl + 1
    lun_gridcell(nl) = g
    lun_itype(nl)    = ltype
    lun_wtgcell(nl)  = pct / 100.0_r8

    nc = nc + 1
    col_landunit(nc) = nl
    col_itype(nc)    = ltype    ! ELM uses the landunit type as the column type here
    col_wtlunit(nc)  = 1.0_r8

    np = np + 1
    patch_column(np) = nc
    patch_itype(np)  = 0
    patch_wtcol(np)  = 1.0_r8

  end subroutine add_simple_landunit

  !-----------------------------------------------------------------------
  subroutine kelm_subgrid_clean()
    !
    implicit none

    if (associated(lun_gridcell)) deallocate(lun_gridcell)
    if (associated(lun_itype))    deallocate(lun_itype)
    if (associated(lun_wtgcell))  deallocate(lun_wtgcell)
    if (associated(col_landunit)) deallocate(col_landunit)
    if (associated(col_itype))    deallocate(col_itype)
    if (associated(col_wtlunit))  deallocate(col_wtlunit)
    if (associated(patch_column)) deallocate(patch_column)
    if (associated(patch_itype))  deallocate(patch_itype)
    if (associated(patch_wtcol))  deallocate(patch_wtcol)

    num_landunits = 0; num_columns = 0; num_patches = 0
    subgrid_built = .false.

  end subroutine kelm_subgrid_clean

  !-----------------------------------------------------------------------
  subroutine kelm_subgrid_global_pos(n, cell, ncell, ncell_global, pos, nglob)
    !
    ! Layout-independent global positions of n local entities (columns,
    ! patches, ...): ordered by global cell ordinal, then by occurrence within
    ! the cell. Rank iam's local cell g is global ordinal iam+1+(g-1)*npes,
    ! kelm_init's round-robin decomposition. Collective.
    !
    integer, intent(in)  :: n                  ! this rank's entities
    integer, intent(in)  :: cell(:)            ! (n) 1-based local cell of each
    integer, intent(in)  :: ncell, ncell_global
    integer, intent(out) :: pos(:)             ! (n) 1-based global position
    integer, intent(out) :: nglob              ! entities on all ranks
    integer, allocatable :: cnt(:), cntg(:), off(:), occ(:)
    integer :: e, g, gg, ierr
    character(len=*), parameter :: subname = '(kelm_subgrid_global_pos) '

    allocate(cnt(ncell_global), cntg(ncell_global), off(ncell_global), occ(max(ncell,1)))
    cnt = 0
    do e = 1, n
       if (cell(e) < 1 .or. cell(e) > ncell) call shr_sys_abort(subname// &
            'ERROR: entity maps outside this rank''s cells')
       gg = iam + 1 + (cell(e) - 1) * npes
       cnt(gg) = cnt(gg) + 1
    end do
    call mpi_allreduce(cnt, cntg, ncell_global, MPI_INTEGER, MPI_SUM, mpicom_lnd, ierr)
    off(1) = 0
    do gg = 2, ncell_global
       off(gg) = off(gg-1) + cntg(gg-1)
    end do
    pos(:) = 0
    occ = 0
    do e = 1, n
       g  = cell(e)
       occ(g) = occ(g) + 1
       pos(e) = off(iam + 1 + (g - 1) * npes) + occ(g)
    end do
    nglob = sum(cntg)
  end subroutine kelm_subgrid_global_pos

end module kelmSubgridMod

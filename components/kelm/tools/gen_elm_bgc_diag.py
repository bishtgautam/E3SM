#!/usr/bin/env python3
"""Generate ELM's BGC boundary recorder, ``ElmBgcDiagMod.F90``.

BGC plan step B1 (``plans/2026_12_16_bgc_development_plan.md``). ELM's CN code
touches well over a thousand fields, too many to list by hand the way the dust
recorder does. Instead this script reads ELM's own type definitions and emits a
module that writes EVERY real(r8) pointer member of the BGC types (and, at the
boundaries that ask for it, the biophysical types BGC reads) to the diagnostic
binary. A kELM replay of one routine group then reads the snapshot taken before
the group as its input and the one after it as the expected output.

Records are restricted to the soil filter: a patch-indexed member is written at
the patches of ``filter_soilp``, a column-indexed one at the columns of
``filter_soilc`` (the filters themselves are written as ``<tag>:soilp`` /
``<tag>:soilc``, 1-based within the clump). A member indexed by anything else
(gridcell, topounit, a parameter dimension) is written whole. 3-D members
``x(c,j,k)`` are written as one 2-D record per k, labelled ``name#k``.

Labels are ``<tag>:<instance>%<member>``. The binary truncates labels at 64
characters, so the script fails if the longest label (with the longest tag,
``bgc_s13``) would not fit.

Usage::

    python3 components/kelm/tools/gen_elm_bgc_diag.py            # writes the module
    python3 components/kelm/tools/gen_elm_bgc_diag.py --check    # exit 1 if stale
"""
import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ELM_SRC = os.path.normpath(os.path.join(HERE, '..', '..', 'elm', 'src'))
OUT = os.path.join(ELM_SRC, 'main', 'ElmBgcDiagMod.F90')

LABEL_LEN = 64
LONGEST_TAG = 'bgc_s13'

# (instance, type name, file relative to ELM_SRC, use-module, biophysical?)
INSTANCES = [
    ('veg_cs', 'vegetation_carbon_state', 'data_types/VegetationDataType.F90', 'VegetationDataType', False),
    ('veg_ns', 'vegetation_nitrogen_state', 'data_types/VegetationDataType.F90', 'VegetationDataType', False),
    ('veg_ps', 'vegetation_phosphorus_state', 'data_types/VegetationDataType.F90', 'VegetationDataType', False),
    ('veg_cf', 'vegetation_carbon_flux', 'data_types/VegetationDataType.F90', 'VegetationDataType', False),
    ('veg_nf', 'vegetation_nitrogen_flux', 'data_types/VegetationDataType.F90', 'VegetationDataType', False),
    ('veg_pf', 'vegetation_phosphorus_flux', 'data_types/VegetationDataType.F90', 'VegetationDataType', False),
    ('col_cs', 'column_carbon_state', 'data_types/ColumnDataType.F90', 'ColumnDataType', False),
    ('col_ns', 'column_nitrogen_state', 'data_types/ColumnDataType.F90', 'ColumnDataType', False),
    ('col_ps', 'column_phosphorus_state', 'data_types/ColumnDataType.F90', 'ColumnDataType', False),
    ('col_cf', 'column_carbon_flux', 'data_types/ColumnDataType.F90', 'ColumnDataType', False),
    ('col_nf', 'column_nitrogen_flux', 'data_types/ColumnDataType.F90', 'ColumnDataType', False),
    ('col_pf', 'column_phosphorus_flux', 'data_types/ColumnDataType.F90', 'ColumnDataType', False),
    ('cnstate_vars', 'cnstate_type', 'data_types/CNStateType.F90', 'elm_instMod', False),
    ('ch4_vars', 'ch4_type', 'biogeochem/CH4Mod.F90', 'elm_instMod', False),
    # Biophysical state BGC reads; written only where the caller asks.
    ('col_es', 'column_energy_state', 'data_types/ColumnDataType.F90', 'ColumnDataType', True),
    ('col_ws', 'column_water_state', 'data_types/ColumnDataType.F90', 'ColumnDataType', True),
    ('col_wf', 'column_water_flux', 'data_types/ColumnDataType.F90', 'ColumnDataType', True),
    ('veg_es', 'vegetation_energy_state', 'data_types/VegetationDataType.F90', 'VegetationDataType', True),
    ('veg_ws', 'vegetation_water_state', 'data_types/VegetationDataType.F90', 'VegetationDataType', True),
    ('soilstate_vars', 'soilstate_type', 'biogeophys/SoilStateType.F90', 'elm_instMod', True),
    ('canopystate_vars', 'canopystate_type', 'biogeophys/CanopyStateType.F90', 'elm_instMod', True),
    ('photosyns_vars', 'photosyns_type', 'biogeophys/PhotosynthesisType.F90', 'elm_instMod', True),
    ('atm2lnd_vars', 'atm2lnd_type', 'main/atm2lndType.F90', 'elm_instMod', True),
]

# Parameters, written once per run as 'bgc_init:<key>%<member>' (whole arrays,
# no filter). (label key, instance, type name, file, use-module)
PARAMS = [
    ('vp', 'veg_vp', 'vegetation_properties_type', 'data_types/VegetationPropertiesType.F90', 'VegetationPropertiesType'),
    ('dcc', 'decomp_cascade_con', 'decomp_cascade_type', 'biogeochem/CNDecompCascadeConType.F90', 'CNDecompCascadeConType'),
    ('soc', 'soilordercon', 'soilordercon_type', 'main/SoilorderConType.F90', 'SoilorderConType'),
    ('dcn', 'DecompCNParamsInst', 'DecompCNParamsType', 'biogeochem/DecompCascadeCNMod.F90', 'DecompCascadeCNMod'),
    ('sld', 'CNDecompParamsInst', 'CNDecompParamsType', 'biogeochem/SoilLittDecompMod.F90', 'SoilLittDecompMod'),
    ('phen', 'PhenolParamsInst', 'PnenolParamsType', 'biogeochem/PhenologyMod.F90', 'PhenologyMod'),
    ('alloc', 'AllocParamsInst', 'AllocParamsType', 'biogeochem/AllocationMod.F90', 'AllocationMod'),
    ('ndyn', 'CNNDynamicsParamsInst', 'CNNDynamicsParamsType', 'biogeochem/NitrogenDynamicsMod.F90', 'NitrogenDynamicsMod'),
    ('gapm', 'CNGapMortParamsInst', 'CNGapMortParamsType', 'biogeochem/GapMortalityMod.F90', 'GapMortalityMod'),
    ('nitr', 'NitrifDenitrifParamsInst', 'NitrifDenitrifParamsType', 'biogeochem/NitrifDenitrifMod.F90', 'NitrifDenitrifMod'),
    ('svt', 'SoilLittVertTranspParamsInst', 'SoilLittVertTranspParamsType', 'biogeochem/SoilLittVertTranspMod.F90', 'SoilLittVertTranspMod'),
    ('ch4p', 'CH4ParamsInst', 'CH4ParamsType', 'biogeochem/CH4Mod.F90', 'CH4Mod'),
    ('share', 'ParamsShareInst', 'ParamsShareType', 'biogeochem/SharedParamsMod.F90', 'SharedParamsMod'),
]

# Loose module scalars the BGC routines read, written once: (label, expression, use).
EXTRA_INIT = [
    ('bgc_init:br_mr_Inst', 'br_mr_Inst', ('MaintenanceRespMod', 'br_mr_Inst')),
    ('bgc_init:nfix_timeconst', 'nfix_timeconst', ('ColumnDataType', 'nfix_timeconst')),
    ('bgc_init:spinup_state', 'real(spinup_state, r8)', ('elm_varctl', 'spinup_state')),
    ('bgc_init:nyears_ad_carbon_only', 'real(nyears_ad_carbon_only, r8)', ('elm_varctl', 'nyears_ad_carbon_only')),
    ('bgc_init:spinup_mortality_factor', 'spinup_mortality_factor', ('elm_varctl', 'spinup_mortality_factor')),
    ('bgc_init:anoxia', 'merge(1._r8, 0._r8, anoxia)', ('elm_varctl', 'anoxia')),
    ('bgc_init:anoxia_wtsat', 'merge(1._r8, 0._r8, anoxia_wtsat)', ('SharedParamsMod', 'anoxia_wtsat')),
    ('bgc_init:nlevdecomp', 'real(nlevdecomp, r8)', ('elm_varpar', 'nlevdecomp')),
    ('bgc_init:nlevdecomp_full', 'real(nlevdecomp_full, r8)', ('elm_varpar', 'nlevdecomp_full')),
    ('bgc_init:ndecomp_pools', 'real(ndecomp_pools, r8)', ('elm_varpar', 'ndecomp_pools')),
    ('bgc_init:ndecomp_cascade_transitions', 'real(ndecomp_cascade_transitions, r8)', ('elm_varpar', 'ndecomp_cascade_transitions')),
    ('bgc_init:i_cwd', 'real(i_cwd, r8)', ('elm_varpar', 'i_cwd')),
    ('bgc_init:zsoi', '@zsoi', ('elm_varcon', 'zsoi')),
    ('bgc_init:surfprof_exp', 'surfprof_exp', ('VerticalProfileMod', 'surfprof_exp')),
    ('bgc_init:rootprof_exp', 'rootprof_exp', ('VerticalProfileMod', 'rootprof_exp')),
    ('bgc_init:exponential_rooting_profile', 'merge(1._r8, 0._r8, exponential_rooting_profile)', ('VerticalProfileMod', 'exponential_rooting_profile')),
    ('bgc_init:pftspecific_rootingprofile', 'merge(1._r8, 0._r8, pftspecific_rootingprofile)', ('VerticalProfileMod', 'pftspecific_rootingprofile')),
    ('bgc_init:maxpatch_pft', 'real(maxpatch_pft, r8)', ('elm_varpar', 'maxpatch_pft')),
    ('bgc_init:zisoi', '@zisoi', ('elm_varcon', 'zisoi')),
    ('bgc_init:dzsoi_decomp', '@dzsoi_decomp', ('elm_varcon', 'dzsoi_decomp')),
    ('bgc_init:r_mort_soilorder', '&r_mort_soilorder', ('soilorder_varcon', 'r_mort_soilorder')),  # (0:nsoilorder)
]

# Module-level real allocatable arrays written whole as 'bgc_init:<key>%<name>',
# imported renamed (<key>_<name>) so they cannot clash: (key, file, module).
MODULE_ARRAYS = [('pft', 'main/pftvarcon.F90', 'pftvarcon')]
MDECL = re.compile(r'^\s*real\s*\(\s*r8\s*\)\s*,\s*allocatable\s*::(.*)$', re.I)


def module_arrays(path):
    """Return [(name, rank)] for the module's real(r8) allocatable arrays (before 'contains')."""
    out = []
    for line in open(path):
        if re.match(r'^\s*contains\b', line, re.I):
            break
        m = MDECL.match(line.split('!')[0])
        if not m:
            continue
        for name, dims in VAR.findall(m.group(1)):
            rank = dims.count(':')
            if rank in (1, 2):
                out.append((name, rank))
    return out


PDECL = re.compile(r'^\s*(real\s*\(\s*r8\s*\)|integer)\s*(,[^:]*)?::(.*)$', re.I)
PVAR = re.compile(r'(\w+)\s*(\(([^)]*)\))?')


def param_members(path, tname):
    """Return [(name, base, attr, rank)] for real/integer members of a parameter type.

    base is 'real' or 'int'; attr is 'pointer', 'allocatable' or 'fixed'.
    Members inside a preprocessor block are skipped.
    """
    out = []
    depth = 0
    for line in type_body(path, tname).split('\n'):
        stripped = line.strip()
        if stripped.startswith('#if'):
            depth += 1
            continue
        if stripped.startswith('#endif'):
            depth -= 1
            continue
        if depth > 0:
            continue
        m = PDECL.match(line.split('!')[0])
        if not m:
            continue
        base = 'real' if m.group(1).lower().startswith('real') else 'int'
        attrs = (m.group(2) or '').lower()
        attr = 'pointer' if 'pointer' in attrs else ('allocatable' if 'allocatable' in attrs else 'fixed')
        rhs = re.sub(r'=>\s*null\s*\(\s*\)', '', m.group(3), flags=re.I)
        rhs = re.sub(r'=[^,]*', '', rhs)          # drop initializers
        for name, _, dims in PVAR.findall(rhs):
            if not name or name.lower() == 'null':
                continue
            rank = 0 if not dims else dims.count(',') + 1
            if rank <= 2:
                out.append((name, base, attr, rank))
    return out


IDECL = re.compile(r'^\s*integer\s*,([^:]*)::(.*)$', re.I)
DECL = re.compile(r'^\s*real\s*\(\s*r8\s*\)\s*,([^:]*)::(.*)$', re.I)
VAR = re.compile(r'(\w+)\s*\(([:,\s]*)\)')


def type_body(path, tname):
    src = open(path).read()
    m = re.search(r'^\s*type\b[^\n(]*::\s*' + tname + r'\b(.*?)^\s*end\s+type',
                  src, re.S | re.I | re.M)
    if not m:
        sys.exit('type %s not found in %s' % (tname, path))
    return m.group(1)


def members(path, tname):
    """Return [(name, rank)] for every real(r8) pointer array member.

    Members inside a preprocessor block (``#ifdef CPL_BYPASS`` in
    atm2lnd_type, for one) are skipped: they may not exist in the build.
    """
    out = []
    depth = 0
    for line in type_body(path, tname).split('\n'):
        stripped = line.strip()
        if stripped.startswith('#if'):
            depth += 1
            continue
        if stripped.startswith('#endif'):
            depth -= 1
            continue
        if depth > 0:
            continue
        code = line.split('!')[0]
        m = DECL.match(code)
        mi = IDECL.match(code)
        if m and 'pointer' in m.group(1).lower():
            rhs = re.sub(r'=>\s*null\s*\(\s*\)', '', m.group(2), flags=re.I)
            for name, dims in VAR.findall(rhs):
                rank = dims.count(':')
                if rank in (1, 2, 3):
                    out.append((name, rank))
        elif mi and 'pointer' in mi.group(1).lower():
            rhs = re.sub(r'=>\s*null\s*\(\s*\)', '', mi.group(2), flags=re.I)
            for name, dims in VAR.findall(rhs):
                if dims.count(':') == 1:
                    out.append((name, 'i1'))
    return out


def generate():
    calls_bgc, calls_bio, uses = [], [], {}
    worst = ('', 0)
    for inst, tname, rel, mod, bio in INSTANCES:
        mem = members(os.path.join(ELM_SRC, rel), tname)
        uses.setdefault(mod, []).append(inst)
        for name, rank in mem:
            label = '%s%%%s' % (inst, name)
            full = len(LONGEST_TAG) + 1 + len(label) + (3 if rank == 3 else 0)
            rank = 'i1' if rank == 'i1' else rank
            if full > worst[1]:
                worst = (label, full)
            line = "    call snap%s(trim(tag)//':%s', %s%%%s)" % (rank, label, inst, name)
            (calls_bio if bio else calls_bgc).append(line)
    if worst[1] > LABEL_LEN:
        sys.exit('label too long (%d > %d): %s' % (worst[1], LABEL_LEN, worst[0]))

    calls_par = []
    for key, inst, tname, rel, mod in PARAMS:
        uses.setdefault(mod, []).append(inst)
        for name, base, attr, rank in param_members(os.path.join(ELM_SRC, rel), tname):
            label = 'bgc_init:%s%%%s' % (key, name)
            if len(label) > LABEL_LEN:
                sys.exit('label too long: ' + label)
            ref = '%s%%%s' % (inst, name)
            guard = {'pointer': 'associated(%s)' % ref, 'allocatable': 'allocated(%s)' % ref,
                     'fixed': ''}[attr]
            if base == 'int' and rank == 2:
                continue
            if base == 'real':
                call = ["call diag_snapshot_scalar('%s', %s)" % (label, ref),
                        "call w1('%s', %s)" % (label, ref),
                        "call w2('%s', %s)" % (label, ref)][rank]
            else:
                call = ["call diag_snapshot_scalar('%s', real(%s, r8))" % (label, ref),
                        "call diag_snapshot_int_1d('%s', %s, size(%s))" % (label, ref, ref)][rank]
            calls_par.append('    ' + ('if (%s) ' % guard if guard else '') + call)

    for label, expr, (mod, name) in EXTRA_INIT:
        uses.setdefault(mod, []).append(name)
        if expr.startswith('@'):   # an allocatable array, written whole
            calls_par.append("    if (allocated(%s)) call w1('%s', %s)" % (expr[1:], label, expr[1:]))
        elif expr.startswith('&'):   # a pointer array, written whole
            calls_par.append("    if (associated(%s)) call w1('%s', %s)" % (expr[1:], label, expr[1:]))
        else:
            calls_par.append("    call diag_snapshot_scalar('%s', %s)" % (label, expr))

    renames = []
    for key, rel, mod in MODULE_ARRAYS:
        for name, rank in module_arrays(os.path.join(ELM_SRC, rel)):
            alias = '%s_%s' % (key, name)
            renames.append((mod, '%s => %s' % (alias, name)))
            calls_par.append("    if (allocated(%s)) call w%d('bgc_init:%s%%%s', %s)" % (alias, rank, key, name, alias))

    use_lines = []
    mods = ['VegetationDataType', 'ColumnDataType', 'elm_instMod'] + [p[4] for p in PARAMS]
    mods += [m for _, _, (m, _) in EXTRA_INIT if m not in mods]
    for mod, ren in renames:
        use_lines.append('  use %-20s, only : %s' % (mod, ren))
    for mod in dict.fromkeys(mods):
        names = sorted(set(uses.get(mod, [])))
        use_lines.append('  use %-20s, only : %s' % (mod, ', '.join(names)))

    return TEMPLATE.format(
        uses='\n'.join(use_lines),
        nbgc=len(calls_bgc), nbio=len(calls_bio), npar=len(calls_par), worst=worst[1],
        calls_bgc='\n'.join(calls_bgc), calls_bio='\n'.join(calls_bio),
        calls_par='\n'.join(calls_par))


TEMPLATE = '''module ElmBgcDiagMod
  ! GENERATED by components/kelm/tools/gen_elm_bgc_diag.py -- do not edit.
  !
  ! BGC boundary recorder for kELM replay (kELM BGC plan, step B1). Writes every
  ! real(r8) pointer member of ELM's BGC types ({nbgc} members) and, when
  ! with_biophys is true, of the biophysical types BGC reads ({nbio} members),
  ! restricted to the soil filters. On its first call it also writes the BGC
  ! parameters once, as 'bgc_init:' records ({npar} members, whole arrays).
  ! Silent unless ELM_DIAG is set.
  ! Longest label: {worst} of 64 characters.
  !
  use shr_kind_mod        , only : r8 => shr_kind_r8
  use decompMod           , only : bounds_type
  use VegetationType      , only : veg_pp
  use ColumnType          , only : col_pp
  use GridcellType        , only : grc_pp
  use TopounitDataType    , only : top_af, top_as
  use elm_instMod         , only : energyflux_vars, soilhydrology_vars
  use FireMod             , only : fire_hdm => forc_hdm  ! FireArea's (no CPL_BYPASS); forc_lnfm is private
  use elm_time_manager    , only : get_curr_date, get_step_size, get_days_per_year, get_nstep
  use ElmDiagnostics      , only : diag_enabled, diag_snapshot_1d, diag_snapshot_2d, diag_snapshot_scalar, &
                                   diag_snapshot_int_1d
{uses}
  implicit none
  private

  public :: bgc_diag_snap

  ! Context of the snapshot being written (set by bgc_diag_snap).
  integer :: begp, endp, begc, endc
  integer :: nsp, nsc
  integer, allocatable :: sp(:), sc(:)
  logical :: params_written = .false.

contains

  !-----------------------------------------------------------------------
  subroutine bgc_diag_snap(tag, bounds, num_soilc, filter_soilc, num_soilp, filter_soilp, &
       with_biophys)
    character(len=*) , intent(in) :: tag
    type(bounds_type), intent(in) :: bounds
    integer          , intent(in) :: num_soilc, filter_soilc(:)
    integer          , intent(in) :: num_soilp, filter_soilp(:)
    logical          , intent(in) :: with_biophys

    if (.not. diag_enabled) return

    begp = bounds%begp; endp = bounds%endp
    begc = bounds%begc; endc = bounds%endc
    nsp = num_soilp; nsc = num_soilc
    if (allocated(sp)) deallocate(sp)
    if (allocated(sc)) deallocate(sc)
    allocate(sp(max(nsp,1)), sc(max(nsc,1)))
    sp(1:nsp) = filter_soilp(1:nsp)
    sc(1:nsc) = filter_soilc(1:nsc)

    if (.not. params_written) then
       call bgc_diag_params()
       params_written = .true.
    end if

    call diag_snapshot_int_1d(trim(tag)//':soilp', sp(1:nsp) - begp + 1, nsp)
    call diag_snapshot_int_1d(trim(tag)//':soilc', sc(1:nsc) - begc + 1, nsc)

    ! Clock and topology: the year-gated AD branches read the model year, and
    ! the replays map soil patches to their PFT and column.
    block
      integer :: yr, mon, day, tod, i
      integer :: iv(max(nsp,1)), pc(max(nsp,1))
      call get_curr_date(yr, mon, day, tod)
      call diag_snapshot_scalar(trim(tag)//':year', real(yr, r8))
      call diag_snapshot_scalar(trim(tag)//':mon', real(mon, r8))
      call diag_snapshot_scalar(trim(tag)//':day', real(day, r8))
      call diag_snapshot_scalar(trim(tag)//':tod', real(tod, r8))
      call diag_snapshot_scalar(trim(tag)//':dt', real(get_step_size(), r8))
      call diag_snapshot_scalar(trim(tag)//':dayspyr', real(get_days_per_year(), r8))
      call diag_snapshot_scalar(trim(tag)//':nstep', real(get_nstep(), r8))
      do i = 1, nsp
         iv(i) = veg_pp%itype(sp(i))
         pc(i) = veg_pp%column(sp(i)) - begc + 1
      end do
      call diag_snapshot_int_1d(trim(tag)//':itype', iv, nsp)
      if (nsc > 0) call diag_snapshot_int_1d(trim(tag)//':nlevbed', col_pp%nlevbed(sc(1:nsc)), nsc)
      call diag_snapshot_int_1d(trim(tag)//':patch_column', pc, nsp)
      if (nsp > 0) call diag_snapshot_1d(trim(tag)//':wtcol', veg_pp%wtcol(sp(1:nsp)), nsp)
    end block

    ! Phenology's gridcell and topounit inputs, gathered per soil patch.
    block
      real(r8) :: a(max(nsp,1)), b(max(nsp,1)), q(max(nsp,1))
      integer :: i
      do i = 1, nsp
         a(i) = grc_pp%dayl(veg_pp%gridcell(sp(i)))
         b(i) = grc_pp%prev_dayl(veg_pp%gridcell(sp(i)))
         q(i) = top_af%prec10d(veg_pp%topounit(sp(i)))
      end do
      call diag_snapshot_1d(trim(tag)//':grc_pp%dayl', a, nsp)
      call diag_snapshot_1d(trim(tag)//':grc_pp%prev_dayl', b, nsp)
      call diag_snapshot_1d(trim(tag)//':top_af%prec10d', q, nsp)
    end block

    ! FireArea's gridcell, topounit and biophysical inputs, gathered per soil
    ! patch (fsat per soil column).
    block
      real(r8) :: v(max(nsp,1)), w(max(nsc,1))
      integer :: i, g, t
      character(len=24), parameter :: nm(11) = [character(len=24) :: &
           'top_as%tbot', 'top_as%rhbot', 'top_as%windbot', 'top_af%rain', 'top_af%snow', &
           'top_af%prec60d', 'fire%forc_hdm', 'grc_pp%lat', &
           'grc_pp%latdeg', 'col_pp%wttopounit', 'energyflux%btran2']
      integer :: k
      do k = 1, size(nm)
         do i = 1, nsp
            g = veg_pp%gridcell(sp(i))
            t = veg_pp%topounit(sp(i))
            select case (k)
            case (1);  v(i) = top_as%tbot(t)
            case (2);  v(i) = top_as%rhbot(t)
            case (3);  v(i) = top_as%windbot(t)
            case (4);  v(i) = top_af%rain(t)
            case (5);  v(i) = top_af%snow(t)
            case (6);  v(i) = top_af%prec60d(t)
            case (7);  v(i) = fire_hdm(g)
            case (8);  v(i) = grc_pp%lat(g)
            case (9);  v(i) = grc_pp%latdeg(g)
            case (10); v(i) = col_pp%wttopounit(veg_pp%column(sp(i)))
            case (11); v(i) = energyflux_vars%btran2_patch(sp(i))
            end select
         end do
         call diag_snapshot_1d(trim(tag)//':'//trim(nm(k)), v, nsp)
      end do
      do i = 1, nsc
         w(i) = soilhydrology_vars%fsat_col(sc(i))
      end do
      call diag_snapshot_1d(trim(tag)//':soilhydrology%fsat_col', w, nsc)
    end block

{calls_bgc}

    if (with_biophys) then
{calls_bio}
    end if

  end subroutine bgc_diag_snap

  !-----------------------------------------------------------------------
  subroutine bgc_diag_params()
    ! The BGC parameters, written whole, once per run.
{calls_par}
  end subroutine bgc_diag_params

  !-----------------------------------------------------------------------
  subroutine w1(label, x)
    character(len=*), intent(in) :: label
    real(r8)        , intent(in) :: x(:)
    call diag_snapshot_1d(label, x, size(x))
  end subroutine w1

  !-----------------------------------------------------------------------
  subroutine w2(label, x)
    character(len=*), intent(in) :: label
    real(r8)        , intent(in) :: x(:,:)
    call diag_snapshot_2d(label, x, size(x,1), size(x,2))
  end subroutine w2

  !-----------------------------------------------------------------------
  ! Which entity a member is indexed by, from its first-dimension bounds:
  ! 1 = patch, 2 = column, 0 = anything else (written whole).
  integer function entity(lb, ub)
    integer, intent(in) :: lb, ub
    entity = 0
    if (lb == begp .and. ub == endp) entity = 1
    if (lb == begc .and. ub == endc) entity = 2
  end function entity

  !-----------------------------------------------------------------------
  subroutine snap1(label, x)
    character(len=*), intent(in) :: label
    real(r8), pointer, intent(in) :: x(:)
    real(r8), allocatable :: t(:)
    integer :: i
    if (.not. associated(x)) return
    select case (entity(lbound(x,1), ubound(x,1)))
    case (1)
       allocate(t(max(nsp,1)))
       do i = 1, nsp
          t(i) = x(sp(i))
       end do
       call diag_snapshot_1d(label, t, nsp)
    case (2)
       allocate(t(max(nsc,1)))
       do i = 1, nsc
          t(i) = x(sc(i))
       end do
       call diag_snapshot_1d(label, t, nsc)
    case default
       allocate(t(size(x)))
       t(:) = x(:)
       call diag_snapshot_1d(label, t, size(t))
    end select
  end subroutine snap1

  !-----------------------------------------------------------------------
  subroutine snapi1(label, x)
    character(len=*), intent(in) :: label
    integer, pointer, intent(in) :: x(:)
    integer, allocatable :: t(:)
    integer :: i
    if (.not. associated(x)) return
    select case (entity(lbound(x,1), ubound(x,1)))
    case (1)
       allocate(t(max(nsp,1)))
       do i = 1, nsp
          t(i) = x(sp(i))
       end do
       call diag_snapshot_int_1d(label, t, nsp)
    case (2)
       allocate(t(max(nsc,1)))
       do i = 1, nsc
          t(i) = x(sc(i))
       end do
       call diag_snapshot_int_1d(label, t, nsc)
    case default
       allocate(t(size(x)))
       t(:) = x(:)
       call diag_snapshot_int_1d(label, t, size(t))
    end select
  end subroutine snapi1

  !-----------------------------------------------------------------------
  subroutine snap2_core(label, x, lb1)
    character(len=*), intent(in) :: label
    real(r8)        , intent(in) :: x(:,:)   ! first dim starts at lb1
    integer         , intent(in) :: lb1
    real(r8), allocatable :: t(:,:)
    integer :: i, n2
    n2 = size(x,2)
    select case (entity(lb1, lb1 + size(x,1) - 1))
    case (1)
       allocate(t(max(nsp,1), max(n2,1)))
       do i = 1, nsp
          t(i,1:n2) = x(sp(i)-lb1+1, :)
       end do
       call diag_snapshot_2d(label, t, nsp, n2)
    case (2)
       allocate(t(max(nsc,1), max(n2,1)))
       do i = 1, nsc
          t(i,1:n2) = x(sc(i)-lb1+1, :)
       end do
       call diag_snapshot_2d(label, t, nsc, n2)
    case default
       allocate(t(size(x,1), n2))
       t(:,:) = x(:,:)
       call diag_snapshot_2d(label, t, size(x,1), n2)
    end select
  end subroutine snap2_core

  !-----------------------------------------------------------------------
  subroutine snap2(label, x)
    character(len=*), intent(in) :: label
    real(r8), pointer, intent(in) :: x(:,:)
    if (.not. associated(x)) return
    call snap2_core(label, x, lbound(x,1))
  end subroutine snap2

  !-----------------------------------------------------------------------
  subroutine snap3(label, x)
    character(len=*), intent(in) :: label
    real(r8), pointer, intent(in) :: x(:,:,:)
    integer :: k
    character(len=8) :: ks
    if (.not. associated(x)) return
    do k = lbound(x,3), ubound(x,3)
       write(ks, '(i0)') k
       call snap2_core(label//'#'//trim(ks), x(:,:,k), lbound(x,1))
    end do
  end subroutine snap3

end module ElmBgcDiagMod
'''


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--check', action='store_true', help='exit 1 if the module is stale')
    args = ap.parse_args()
    text = generate()
    if args.check:
        cur = open(OUT).read() if os.path.exists(OUT) else ''
        sys.exit(0 if cur == text else 1)
    with open(OUT, 'w') as f:
        f.write(text)
    print('wrote', OUT)


if __name__ == '__main__':
    main()

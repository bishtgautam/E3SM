#!/usr/bin/env python3
"""Generate kELM's BGC finidat map: ELM restart variable -> kELM registry field.

B7e reads an ELM BGC restart as finidat (owner decision B-7). Each BGC
registry field of class STATE (restart_classes.txt) must come from the ELM
restart variable that holds the same ELM member. This pairs them:

  1. The registry: every STATE field named "bgcpatch:..." or "bgccol:..." in
     external_models/kelm/src/main/RestartRegistry.inc.
  2. Its ELM member, from the `// ELM:` comment of its declaration in the
     data_types headers (rule R6/R6a). An element base member lists C, N and
     P names; the field's own container (cs/ns/ps, cf/nf/pf) picks one, and
     CH4's sat/unsat record picks the _sat or _unsat name.
  3. Its restart variable, from ELM's restartvar calls: the literal varname
     of the call whose data= (or the pointer it was given) is that member.
     The decomposing pools are ELM's loop over decomp_pool_name_restart:
     litr1..3, cwd, soil1..4, + 'c_vr' / 'n_vr' / 'p_vr' (kELM pool k-1).

With --restart FILE (an ELM BGC restart) the variables are checked to exist;
with --binary FILE as well (an ELM BGC diagnostic binary that started from
FILE), each pair is checked by value: the file's values at the recorded
patches/columns must equal ELM's bgc_s0 record at timestep 0, the state ELM
read from the file. A pair that fails, or a field with no pair, is listed;
the include is written only when every field has a checked pair or is listed
in NOT_ON_RESTART with ELM's reason.

Output: src/main/kelmBgcFinidatMap.inc (Fortran DATA for kelmBgcInitMod).

Usage:
    gen_bgc_finidat_map.py --restart R.nc --binary B.bin [--write]
"""
import argparse
import math
import os
import re
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KELM = os.path.normpath(os.path.join(HERE, '..'))
LIB = os.path.join(KELM, 'external_models', 'kelm')
ELM_SRC = os.path.normpath(os.path.join(KELM, '..', 'elm', 'src'))
REGISTRY = os.path.join(LIB, 'src', 'main', 'RestartRegistry.inc')
HEADERS = [os.path.join(LIB, 'src', 'data_types', h)
           for h in ('BgcElementData.h', 'BgcPatchData.h', 'BgcColumnData.h')]
OUT = os.path.join(KELM, 'src', 'main', 'kelmBgcFinidatMap.inc')

POOLS = ['litr1', 'litr2', 'litr3', 'cwd', 'soil1', 'soil2', 'soil3', 'soil4']

# STATE fields ELM does not restart, with what ELM does instead. kELM gives
# them ELM's startup value (kelmBgcInitMod), not a finidat value.
NOT_ON_RESTART = {
    'bgcpatch:cs.base.dispveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:cs.base.storveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:cs.base.totpft': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:cs.woodc': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ns.base.totveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ns.base.dispveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ns.base.storveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ns.base.totpft': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ps.base.totveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ps.base.dispveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ps.base.storveg': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgcpatch:ps.base.totpft': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgccol:cs.base.cwd': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgccol:ns.base.totlit': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgccol:ns.base.totsom': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgccol:ns.base.cwd': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    'bgccol:ns.sminn': 'summary: elm_drv cnpvegsumm/begcnpbal recompute it at the top of every step (BgcStateSummary)',
    # Crop-only records (crop_prog), never on a natural-vegetation restart:
    # ELM keeps its InitCold values. Set to them in kelm_bgc_apply_finidat.
    'bgcpatch:cs.base.grain': 'const 1e36: crop only (spval from InitAllocate)',
    'bgcpatch:ns.base.grain': 'const 1e36: crop only (spval from InitAllocate)',
    'bgcpatch:ps.base.grain': 'const 1e36: crop only (spval from InitAllocate)',
    'bgcpatch:cnstate.htmx': 'const 0: crop_prog only (CNStateType InitCold)',
    'bgcpatch:cnstate.peaklai': 'const 0: crop_prog only (CNStateType InitCold)',
    # use_polygonal_tundra only:
    'bgccol:biophys.altmax_ever': 'const 0: polygonal tundra only (CanopyStateType InitCold)',
    'bgccol:biophys.altmax_ever_indx': 'const 0: polygonal tundra only (CanopyStateType InitCold)',
    # InitDaylength at every initialization; kELM does it on its first step.
    'bgccol:biophys.dayl': 'daylength: InitDaylength (BgcStepBegin, bgc_first_step)',
    'bgccol:biophys.prev_dayl': 'daylength: InitDaylength (BgcStepBegin, bgc_first_step)',
}

# ELM members restarted under a record other than a restartvar call: the
# accumulators (accumulMod writes <NAME>_VALUE, per its own subgrid level).
SPECIAL = {
    'top_af%prec10d': 'PREC10D_VALUE',
    'top_af%prec60d': 'PREC60D_VALUE',
    # Two owners restart a member of the same name under different records.
    'cnstate_vars%annsum_counter_col': 'annsum_counter',
    'ch4_vars%annsum_counter_col': 'annsum_counter_ch4',
}

INSTANCE = {  # container member -> ELM instance prefix, per level
    ('bgcpatch', 'cs'): 'veg_cs', ('bgcpatch', 'ns'): 'veg_ns', ('bgcpatch', 'ps'): 'veg_ps',
    ('bgcpatch', 'cf'): 'veg_cf', ('bgcpatch', 'nf'): 'veg_nf', ('bgcpatch', 'pf'): 'veg_pf',
    ('bgccol', 'cs'): 'col_cs', ('bgccol', 'ns'): 'col_ns', ('bgccol', 'ps'): 'col_ps',
    ('bgccol', 'cf'): 'col_cf', ('bgccol', 'nf'): 'col_nf', ('bgccol', 'pf'): 'col_pf',
}


def registry_fields(classes=('STATE',)):
    out = []
    pat = re.compile(r'KELM_RESTART_FIELD\("((?:bgcpatch|bgccol):[^"]+)",\s*([^,]+),\s*(\w+),\s*(\w+)\)')
    for line in open(REGISTRY):
        m = pat.search(line)
        if m and (classes is None or m.group(4) in classes):
            out.append((m.group(1), m.group(2).strip(), m.group(3)))
    return out


def header_structs():
    """struct name -> {member: (type, [ELM names])}."""
    structs = {}
    cur = None
    for h in HEADERS:
        for line in open(h):
            m = re.match(r'^struct (\w+)\s*\{', line)
            if m:
                cur = structs.setdefault(m.group(1), {})
                continue
            if cur is None:
                continue
            if re.match(r'^\};', line):
                cur = None
                continue
            m = re.match(r'\s*DECLARE_DEVICE_VIEW\((\w+),\s*(\w+)\)\s*//\s*ELM:\s*([^—\n]*)', line)
            if m:
                names = [n.strip() for n in m.group(3).split(',') if '%' in n]
                cur[m.group(2)] = ('view', [n.split()[0] for n in names])
                continue
            m = re.match(r'\s*(\w+)\s+(\w+);', line)
            if m and m.group(1)[0].isupper():
                cur[m.group(2)] = (m.group(1), [])
    return structs


def elm_name(field, access, structs):
    """The ELM instance%member a registry field stands for."""
    level, path = field.split(':')
    parts = access.split('.')  # bgcPatch.cs.base.leaf
    top = {'bgcPatch': 'BgcPatchData', 'bgcColumn': 'BgcColumnData'}[parts[0]]
    t = top
    for p in parts[1:-1]:
        t = structs[t][p][0]
    names = structs[t][parts[-1]][1]
    if not names:
        return None
    if len(names) == 1:
        return names[0]
    first = path.split('.')[0]
    inst = INSTANCE.get((level, first))
    if inst:
        for n in names:
            if n.startswith(inst + '%'):
                return n
    if '.sat.' in path:
        return next((n for n in names if '_sat' in n and '_unsat' not in n), None)
    if '.unsat.' in path:
        return next((n for n in names if '_unsat' in n), None)
    return names[0]


def restartvar_index():
    """member -> set of literal restart varnames, from every restartvar call."""
    idx = {}
    for root, _, files in os.walk(ELM_SRC):
        for f in files:
            if not f.endswith('.F90'):
                continue
            text = open(os.path.join(root, f), errors='replace').read()
            text = re.sub(r'!.*', '', text)
            text = re.sub(r'&\s*\n\s*&?', ' ', text)
            ptr = {}
            for stmt in text.split('\n'):
                m = re.search(r'(\w+)\s*=>\s*this%(\w+)', stmt)
                if m:
                    ptr[m.group(1)] = m.group(2)
                if 'call restartvar' not in stmt:
                    continue
                v = re.search(r"varname\s*=\s*['\"]([^'\"]+)['\"]", stmt)
                if not v:
                    continue
                d = re.search(r'data\s*=\s*this%(\w+)', stmt)
                member = d.group(1) if d else None
                if member is None:
                    p = re.search(r'data\s*=\s*(\w+)', stmt)
                    if p and p.group(1) in ptr:
                        member = ptr[p.group(1)]
                if member:
                    idx.setdefault(member, set()).add(v.group(1))
    return idx


def nc_vars(path):
    out = subprocess.run(['ncdump', '-h', path], capture_output=True, text=True).stdout
    return set(re.findall(r'^\s*(?:double|int|float)\s+(\w+)\(', out, re.M))


_cache = {}


def nc_values(path, var):
    if var in _cache:
        return _cache[var]
    out = subprocess.run(['ncdump', '-p', '17,17', '-v', var, path], capture_output=True, text=True).stdout
    body = out.split('data:')[1]
    body = body[body.index(var + ' =') + len(var) + 2:body.rindex(';')]
    # An unwritten element prints as '_'; PIO reads the stored fill, ELM's spval.
    vals = [1.0e36 if x.strip() == '_' else float(x) for x in body.replace('\n', ' ').split(',') if x.strip()]
    _cache[var] = vals
    return vals


def read_ts0(path, tag='bgc_s0', want=0):
    out = {}
    with open(path, 'rb') as f:
        f.read(8)
        raw = f.read(4)
        e = '<' if struct.unpack('<i', raw)[0] == 64 else '>'
        L = struct.unpack(e + 'i', raw)[0]
        while True:
            h = f.read(4)
            if len(h) < 4:
                break
            ts = struct.unpack(e + 'i', h)[0]
            lab = f.read(L).decode('ascii', 'replace').strip()
            nd = struct.unpack(e + 'i', f.read(4))[0]
            if nd == 0:
                n, sz, fmt, shape = 1, 8, 'd', (1,)
            elif nd == -1:
                n = struct.unpack(e + 'i', f.read(4))[0]
                sz, fmt, shape = 4, 'i', (n,)
            else:
                shape = struct.unpack(e + 'i' * nd, f.read(4 * nd))
                n = 1
                for s in shape:
                    n *= s
                sz, fmt = 8, 'd'
            if ts == want and lab.startswith(tag + ':'):
                key = lab[len(tag) + 1:]
                if key.startswith('energyflux%'):  # the recorder's short label
                    key = key.replace('energyflux%', 'energyflux_vars%', 1) + '_patch'
                out[key] = (shape, list(struct.unpack(e + fmt * n, f.read(sz * n))))
            else:
                f.seek(sz * n, 1)
            if ts > want:
                break
    return out


def same(a, b):
    if math.isnan(a) and math.isnan(b):
        return True
    return a == b or abs(a - b) <= 1e-13 * max(abs(a), abs(b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--restart', required=True)
    ap.add_argument('--binary', required=True)
    ap.add_argument('--write', action='store_true')
    a = ap.parse_args()

    structs = header_structs()
    idx = restartvar_index()
    on_file = nc_vars(a.restart)
    rec = read_ts0(a.binary)
    nlev = 15

    # Which file patches/columns ELM recorded: its bgc_s0 arrays run over the
    # soil filter. Found from two members distinct across patches/columns.
    def locate(var, label):
        fv = nc_values(a.restart, var)
        rv = rec[label][1]
        pos, start = [], 0
        for x in rv:
            for i in range(start, len(fv)):
                if same(fv[i], x):
                    pos.append(i)
                    start = i + 1
                    break
        return pos

    ppos = locate('leafc', 'veg_cs%leafc')
    cpos = [0]  # one soil column on brazil: column 1 of the file
    print('recorded patches at file pft index', [p + 1 for p in ppos], '; column', [c + 1 for c in cpos])

    def check(name, kind, en, var, pool):
        if var not in on_file:
            return '%s: %s not on file' % (en, var)
        label = en + ('#%d' % pool if pool else '')
        if label not in rec:
            return '%s: not recorded at bgc_s0' % label
        shape, rv = rec[label]
        fv = nc_values(a.restart, var)
        pos = ppos if kind == 'NATPATCH' else cpos
        if len(fv) == 1:   # a topounit record (one topounit); ELM may record it per patch
            got = [fv[0]] * len(rv)
        elif len(rv) == len(pos):
            got = [fv[i] for i in pos]
        elif len(rv) == len(pos) * nlev:   # (column, levgrnd), row-major per column
            got = [fv[i * nlev + j] for i in pos for j in range(nlev)]
        else:
            return '%s: recorded %d values, %d places' % (var, len(rv), len(pos))
        bad = [k for k in range(len(rv)) if not same(got[k], rv[k])]
        if bad:
            k = bad[0]
            return '%s: %d of %d differ (first: file %r, ELM %r)' % (var, len(bad), len(rv), got[k], rv[k])
        return None

    rows, problems = [], []
    for name, access, kind in registry_fields():
        en = elm_name(name, access, structs)
        if en is None:
            problems.append((name, 'no // ELM: name'))
            continue
        member = en.split('%')[1]
        if name in NOT_ON_RESTART:
            continue
        if member.startswith('decomp_') and member.endswith('pools_vr'):
            el = member[len('decomp_')]  # c, n, p
            pairs = [(k + 1, POOLS[k] + el + '_vr') for k in range(len(POOLS))]
        elif en in SPECIAL:
            pairs = [(0, SPECIAL[en])]
        else:
            cands = sorted(v for v in idx.get(member, ()) if v in on_file)
            if not cands:
                stem = re.sub(r'_(col|patch)$', '', member)
                cands = sorted({v for v in (member, stem, stem.upper()) if v in on_file})
            if len(cands) > 1:   # several calls name the member: keep those that agree with ELM
                agree = [v for v in cands if check(name, kind, en, v, 0) is None]
                if len(agree) == 1:
                    cands = agree
            if len(cands) != 1:
                problems.append((name, '%s: restart vars %s' % (en, cands or 'none')))
                continue
            pairs = [(0, cands[0])]
        for pool, var in pairs:
            why = check(name, kind, en, var, pool)
            if why:
                problems.append((name, why))
                continue
            rows.append((name, var, pool))

    print('%d pairs checked by value' % len(rows))
    for n, why in problems:
        print('UNPAIRED  %-45s %s' % (n, why))
    if a.write:
        if problems:
            print('not written: unpaired fields remain')
            return 1
        consts = sorted((n, float(w.split()[1].rstrip(':'))) for n, w in NOT_ON_RESTART.items()
                        if w.startswith('const '))
        with open(OUT, 'w') as f:
            f.write('! Generated by tools/gen_bgc_finidat_map.py -- do not edit.\n')
            f.write('! Executable statements, included in kelmBgcInitMod :: finidat_map_fill.\n')
            f.write('! kELM registry field <- ELM restart variable; pool: the decomp pool (1-based),\n')
            f.write('! 0 for a field that is not a pool slice. Checked by value against ELM\n')
            f.write('! (bgc_s0 of ad_y11_jan_d2 vs ad50 r.0011).\n')
            f.write('nmap = %d\n' % len(rows))
            f.write('allocate(map_field(nmap), map_var(nmap), map_pool(nmap))\n')
            for k, (n, v, pl) in enumerate(rows, 1):
                f.write("map_field(%d) = '%s'; map_var(%d) = '%s'; map_pool(%d) = %d\n" % (k, n, k, v, k, pl))
            f.write('! Not on an ELM restart of this configuration: ELM keeps its InitCold value.\n')
            f.write('nconst = %d\n' % len(consts))
            f.write('allocate(const_field(nconst), const_value(nconst))\n')
            for k, (n, v) in enumerate(consts, 1):
                f.write("const_field(%d) = '%s'; const_value(%d) = %r_r8\n" % (k, n, k, v))
        print('wrote', OUT)
    return 0 if not problems else 1


if __name__ == '__main__':
    sys.exit(main())

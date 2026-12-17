#!/usr/bin/env python3
"""List which members ELM's CNZero zeroes each step, and which it leaves alone.

CNZero (EcosystemDynNoLeaching1) calls veg_cf/veg_nf/veg_pf_SetValues on the
soil patches and col_cf/col_nf/col_pf_SetValues on the soil columns with 0.
A member those routines do not assign persists across steps even though it
lives in a "flux" type (veg_cf%annsum_npp, col_cf%lag_npp, ...), so a kELM
flux container must restart it. This reads the SetValues bodies and the type
definitions (the same parser as gen_elm_bgc_diag.py) and prints, per type,
the members zeroed and the real pointer members not zeroed.

With --classify, each persisting member is also sorted by what kELM needs
when it starts from an ELM restart (B-7, finidat):
  restart  ELM's <type>_restart reads it: kELM must take it from finidat.
  spval/nan/zero/other  not restarted; ELM starts a run with the value its
           allocation sets, so kELM's initial value must be the same.
A member that is not restarted and starts at spval or nan is one ELM
writes before it reads after every startup, or ELM itself would carry the
fill value into the physics.

The allocation line is not the whole story: the type's init routine resets
some members to 0 on soil patches and columns. --binary FILE settles it by
reading ELM's actual values at the first bgc_s0 record of an ELM BGC
diagnostic binary (a startup), per member: spval, zero, value, or
mixed-spval (spval only below nlevdecomp, say).

Usage:
    list_bgc_setvalues.py [--persistent-only] [--classify [--binary FILE]]
"""
import os
import re
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_elm_bgc_diag as gen  # noqa: E402

ROUTINES = [
    ('veg_cf', 'vegetation_carbon_flux', 'data_types/VegetationDataType.F90', 'veg_cf_setvalues'),
    ('veg_nf', 'vegetation_nitrogen_flux', 'data_types/VegetationDataType.F90', 'veg_nf_setvalues'),
    ('veg_pf', 'vegetation_phosphorus_flux', 'data_types/VegetationDataType.F90', 'veg_pf_setvalues'),
    ('col_cf', 'column_carbon_flux', 'data_types/ColumnDataType.F90', 'col_cf_setvalues'),
    ('col_nf', 'column_nitrogen_flux', 'data_types/ColumnDataType.F90', 'col_nf_setvalues'),
    ('col_pf', 'column_phosphorus_flux', 'data_types/ColumnDataType.F90', 'col_pf_setvalues'),
]


def assigned(path, routine):
    src = open(path).read()
    m = re.search(r'^\s*subroutine\s+' + routine + r'\b(.*?)^\s*end\s+subroutine', src,
                  re.S | re.I | re.M)
    if not m:
        sys.exit('%s not found in %s' % (routine, path))
    body = '\n'.join(l.split('!')[0] for l in m.group(1).split('\n'))
    return set(re.findall(r'this\s*%\s*(\w+)\s*\(', body, re.I))


RESTARTS = {'veg_cf_setvalues': 'veg_cf_restart', 'veg_nf_setvalues': 'veg_nf_restart',
            'veg_pf_setvalues': 'veg_pf_restart', 'col_cf_setvalues': 'col_cf_restart',
            'col_nf_setvalues': 'col_nf_restart', 'col_pf_setvalues': 'col_pf_restart'}


def initial_values(path):
    """member -> the value its allocation line sets: spval, nan, zero or other."""
    out = {}
    for line in open(path):
        line = line.split('!')[0]
        for m in re.finditer(r'this\s*%\s*(\w+)\s*\([^)]*\)\s*=\s*([^;\n]+)', line, re.I):
            v = m.group(2).strip().lower()
            kind = ('spval' if v.startswith('spval') else 'nan' if v.startswith('nan') else
                    'zero' if re.fullmatch(r'0(\.0*)?(_r8)?|0\._r8', v) else 'other:' + v)
            out.setdefault(m.group(1).lower(), kind)
    return out


def assigned_any(path, routine):
    """Every this%member a routine names (restartvar's data=this%x or ptr => this%x)."""
    src = open(path).read()
    m = re.search(r'^\s*subroutine\s+' + routine + r'\b(.*?)^\s*end\s+subroutine', src,
                  re.S | re.I | re.M)
    if not m:
        sys.exit('%s not found in %s' % (routine, path))
    body = '\n'.join(l.split('!')[0] for l in m.group(1).split('\n'))
    return set(re.findall(r'this\s*%\s*(\w+)', body, re.I))


def first_s0_values(fn):
    """member -> ELM's values at the first bgc_s0 step of a diagnostic binary."""
    out, ts0 = {}, None
    with open(fn, 'rb') as f:
        f.read(8)
        lab_len = struct.unpack('<i', f.read(4))[0]
        while True:
            h = f.read(4)
            if len(h) < 4:
                break
            ts = struct.unpack('<i', h)[0]
            lab = f.read(lab_len).decode().strip()
            nd = struct.unpack('<i', f.read(4))[0]
            if nd == 0:
                v = struct.unpack('<d', f.read(8))
            elif nd == 1:
                k = struct.unpack('<i', f.read(4))[0]
                v = struct.unpack('<%dd' % k, f.read(8 * k))
            elif nd == 2:
                a, b = struct.unpack('<ii', f.read(8))
                v = struct.unpack('<%dd' % (a * b), f.read(8 * a * b))
            else:
                k = struct.unpack('<i', f.read(4))[0]
                f.read(4 * k)
                continue
            if lab.startswith('bgc_s0:'):
                ts0 = ts if ts0 is None else ts0
                if ts != ts0:
                    break
                out.setdefault(lab[7:].split('#')[0].lower(), []).extend(v)
    return out


def observed(v):
    if v is None:
        return 'unrecorded'
    if all(abs(x) >= 1e35 for x in v):
        return 'spval'
    if any(abs(x) >= 1e35 for x in v):
        return 'mixed-spval'
    return 'zero' if all(x == 0 for x in v) else 'value'


def main():
    persistent_only = '--persistent-only' in sys.argv
    classify = '--classify' in sys.argv
    seen = None
    if '--binary' in sys.argv:
        seen = first_s0_values(sys.argv[sys.argv.index('--binary') + 1])
    if classify:
        totals = {}
    for inst, tname, rel, routine in ROUTINES:
        path = os.path.join(gen.ELM_SRC, rel)
        zeroed = {n.lower() for n in assigned(path, routine)}
        members = [n for n, _ in gen.members(path, tname)]
        kept = [n for n in members if n.lower() not in zeroed]
        print('%s (%s): %d real pointer members, %d zeroed by %s, %d persist'
              % (inst, tname, len(members), len(members) - len(kept), routine, len(kept)))
        if classify:
            restarted = {n.lower() for n in assigned_any(path, RESTARTS[routine])}
            init = initial_values(path)
            groups = {}
            for n in kept:
                k = 'restart' if n.lower() in restarted else init.get(n.lower(), 'unset')
                if seen is not None:
                    k = k.split(':')[0] + '->' + observed(seen.get(('%s%%%s' % (inst, n)).lower()))
                groups.setdefault(k.split(':')[0], []).append(n + ('' if ':' not in k else '=' + k.split(':', 1)[1]))
            for k in sorted(groups):
                print('  %-8s %3d: %s' % (k, len(groups[k]), ' '.join(groups[k])))
                totals[k] = totals.get(k, 0) + len(groups[k])
            continue
        print('  persist: ' + ' '.join(kept))
        if not persistent_only:
            print('  zeroed:  ' + ' '.join(n for n in members if n.lower() in zeroed))
    if classify:
        print('all six types: ' + ', '.join('%s %d' % kv for kv in sorted(totals.items())))


if __name__ == '__main__':
    main()

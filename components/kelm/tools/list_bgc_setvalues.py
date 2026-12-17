#!/usr/bin/env python3
"""List which members ELM's CNZero zeroes each step, and which it leaves alone.

CNZero (EcosystemDynNoLeaching1) calls veg_cf/veg_nf/veg_pf_SetValues on the
soil patches and col_cf/col_nf/col_pf_SetValues on the soil columns with 0.
A member those routines do not assign persists across steps even though it
lives in a "flux" type (veg_cf%annsum_npp, col_cf%lag_npp, ...), so a kELM
flux container must restart it. This reads the SetValues bodies and the type
definitions (the same parser as gen_elm_bgc_diag.py) and prints, per type,
the members zeroed and the real pointer members not zeroed.

Usage:
    list_bgc_setvalues.py [--persistent-only]
"""
import os
import re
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


def main():
    persistent_only = '--persistent-only' in sys.argv
    for inst, tname, rel, routine in ROUTINES:
        path = os.path.join(gen.ELM_SRC, rel)
        zeroed = {n.lower() for n in assigned(path, routine)}
        members = [n for n, _ in gen.members(path, tname)]
        kept = [n for n in members if n.lower() not in zeroed]
        print('%s (%s): %d real pointer members, %d zeroed by %s, %d persist'
              % (inst, tname, len(members), len(members) - len(kept), routine, len(kept)))
        print('  persist: ' + ' '.join(kept))
        if not persistent_only:
            print('  zeroed:  ' + ' '.join(n for n in members if n.lower() in zeroed))


if __name__ == '__main__':
    main()

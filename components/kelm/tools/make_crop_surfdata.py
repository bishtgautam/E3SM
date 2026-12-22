#!/usr/bin/env python3
"""Make a crop variant of a single-cell surface dataset (crop plan, C9a).

Rewrites PCT_CFT (percent of the crop landunit) of a 1-cell surfdata file
whose cell is all crop, and optionally NFERT and PFERT of given types (the
smallville file holds 0 for the perennial crops). Every other variable is
left alone. Built by CDL round trip (ncdump/ncgen; no NCO or netCDF4 needed),
as make_glacier_surfdata.py.

Usage:
    make_crop_surfdata.py <input surfdata> <output surfdata> PFT:PCT[:NFERT:PFERT] ...
PFT is ELM's 0-based type index (15..50; 41-46 are sugarcane, miscanthus
and switchgrass, each rainfed then irrigated). The PCTs must add up to 100; types not
listed get 0. NFERT and PFERT are gN/m2 and gP/m2 a year.
"""
import os
import re
import subprocess
import sys

FIRST_CFT = 15  # ELM: pftvarcon, first crop type on the crop landunit


def values(body, name):
    m = re.search(r'\n %s =\s*([^;]*);' % name, body)
    if m is None:
        sys.exit('ERROR: %s not found in the data section' % name)
    return m.group(1).replace(',', ' ').split()


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    src, dst = sys.argv[1:3]
    if os.path.exists(dst):
        sys.exit('ERROR: %s exists' % dst)
    want, fert = {}, {}
    for a in sys.argv[3:]:
        f = a.split(':')
        if len(f) not in (2, 4):
            sys.exit('ERROR: %s is not PFT:PCT or PFT:PCT:NFERT:PFERT' % a)
        pft, pct = f[:2]
        if int(pft) in want:
            sys.exit('ERROR: type %s given twice' % pft)
        want[int(pft)] = float(pct)
        if len(f) == 4:
            fert[int(pft)] = {'NFERT': float(f[2]), 'PFERT': float(f[3])}
    if abs(sum(want.values()) - 100.0) > 1e-10 or min(want.values()) < 0.0:
        sys.exit('ERROR: the percentages must be >= 0 and add up to 100')

    # %17g round trip: every other variable must come back bit for bit
    cdl = subprocess.run(['ncdump', '-p', '9,17', src], check=True, capture_output=True, text=True).stdout
    data = cdl.index('\ndata:')
    head, body = cdl[:data], cdl[data:]
    ncft = len(values(body, 'PCT_CFT'))
    if [float(v) for v in values(body, 'PCT_CROP')] != [100.0]:
        sys.exit('ERROR: %s is not one cell of 100%% crop' % src)
    if not all(FIRST_CFT <= p < FIRST_CFT + ncft for p in want):
        sys.exit('ERROR: types must be in %d..%d' % (FIRST_CFT, FIRST_CFT + ncft - 1))
    new = ', '.join('%.17g' % want.get(FIRST_CFT + i, 0.0) for i in range(ncft))
    body, n = re.subn(r'(\n PCT_CFT =\s*)[^;]*;', lambda m: m.group(1) + new + ' ;', body)
    assert n == 1
    for name in ('NFERT', 'PFERT') if fert else ():
        v = values(body, name)
        for p, x in fert.items():
            v[p - FIRST_CFT] = '%.9g' % x[name]
        body, n = re.subn(r'(\n %s =\s*)[^;]*;' % name, lambda m: m.group(1) + ', '.join(v) + ' ;', body)
        assert n == 1
    note = '\t\t:kelm_crop_variant = "from %s: PFT:PCT[:NFERT:PFERT] %s (components/kelm/tools/make_crop_surfdata.py)" ;\n' % (
        os.path.basename(src), ' '.join(sys.argv[3:]))
    kind = subprocess.run(['ncdump', '-k', src], check=True, capture_output=True, text=True).stdout.strip()
    subprocess.run(['ncgen', '-k', kind, '-o', dst], check=True, input=head + '\n' + note + body, text=True)
    print('wrote %s' % dst)


if __name__ == '__main__':
    main()

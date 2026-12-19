#!/usr/bin/env python3
"""Make the 4-cell surface dataset for the BGC multi-rank tests.

The multi-rank test grid (make_4cell_rsttest.py) has SP surface data: one
vegetation, no P pools. BGC reads more per cell, and a field that is the same
in every cell hides a wrong order, so here every BGC surface field and the PFT
mix differ by cell (values within brazil's range, not real data). Built by CDL
round trip; use with domain_4x1_rsttest.nc.

Usage:
    make_4cell_bgctest.py <surfdata_4x1_rsttest.nc> <output file>
"""
import os
import sys

from make_4cell_rsttest import ncdump, ncgen, setv

NATPFT = 17
# PFT index: percent of the natural landunit. 4 evergreen and 6 deciduous
# tropical trees, 13 C3 and 14 C4 grass, 0 bare ground.
PFTS = [{4: 74.8104652936917, 6: 24.6892539755466, 14: 0.500280730761742},
        {4: 40., 6: 20., 14: 30., 0: 10.},
        {4: 90., 13: 10.},
        {6: 25., 14: 60., 0: 15.}]
NEW = [('SOIL_ORDER', 'int', ['11', '10', '9', '12']),      # rows of CNP_parameters
       ('LABILE_P', 'double', ['15.6781728360686', '9.5', '21.25', '12.75']),
       ('SECONDARY_P', 'double', ['25.6270086125273', '18.5', '33.25', '22.75']),
       ('OCCLUDED_P', 'double', ['97.9620489229546', '70.5', '120.25', '85.75']),
       ('APATITE_P', 'double', ['20.2555307085796', '30.5', '8.25', '15.75'])]
SET = [('gdp', ['4.62634196887617', '2.5', '1.25', '7.75']),
       ('peatf', ['0', '0.02', '0.05', '0.01']),
       ('abm', ['7', '8', '9', '10'])]


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    src, out = sys.argv[1:]
    cdl = ncdump(src)
    for name, v in SET:
        cdl = setv(cdl, name, v)
    cdl = setv(cdl, 'PCT_NAT_PFT', [repr(float(c.get(m, 0.))) for m in range(NATPFT) for c in PFTS])
    hdr, data = cdl.split('\ndata:\n', 1)
    decl = ''.join(f'\t{t} {n}(gridcell) ;\n' for n, t, _ in NEW)
    vals = ''.join(f' {n} = {", ".join(v)} ;\n\n' for n, _, v in NEW)
    i = hdr.index('\n// global attributes')
    data = data.rstrip()
    assert data.endswith('}')
    cdl = hdr[:i] + '\n' + decl + hdr[i:] + '\ndata:\n' + data[:-1] + '\n' + vals + '}\n'
    ncgen(cdl, out)
    print('wrote', os.path.abspath(out))


if __name__ == '__main__':
    main()

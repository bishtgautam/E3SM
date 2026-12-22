#!/usr/bin/env python3
"""Build an N-cell crop domain and surface dataset from smallville's one cell.

For the crop layout tests (1/2/4 ranks, cross-layout continue): the cells must
differ, or a permutation compares equal. Each cell takes one of ten farming
sites (two in the Southern Hemisphere, so DATM gives each its own weather and
the crop calendar its own hemisphere) and gets

  * its own CFT mix and irrigated share: smallville's PCT_CFT list rotated over
    the CFTs it plants, with the irrigated columns' share growing by cell;
  * its own crop/natural split: 100, 60, 0 or 30 % crop, the rest natural
    vegetation (bare ground, broadleaf tree, C3 grass), so some cells hold
    crop only, one in four none at all, and the others both;
  * 10 % lake, 5 % urban and 5 % glacier on cell 6 of every ten, for the
    history rules over the landunits crop never touches;
  * its own sand and clay.

CDL round trip (ncdump/ncgen); no NCO or netCDF4 needed.

Usage:
    make_crop_cells.py DOMAIN.nc SURFDATA.nc N OUTDIR
writes domain_cropN.nc and surfdata_cropN.nc.
"""
import os
import re
import sys

from make_4cell_rsttest import ncdump, ncgen, setv, vals, fmt

SITES = [(40.7, 267.0), (44.5, 262.5), (36.5, 240.5), (33.5, 269.5), (49.0, 2.5),
         (30.5, 76.0), (36.0, 115.5), (-22.5, 311.5), (-34.5, 299.0), (47.5, 40.0)]
CROP = [100, 60, 0, 30]


def grow(cdl, dim, n):
    """1 cell -> n: repeat every value of a variable whose last dim is `dim`."""
    hdr, data = cdl.split('\ndata:\n', 1)
    hdr, k = re.subn(r'(\n\s*%s = )1 ;' % dim, r'\g<1>%d ;' % n, hdr)
    if k != 1:
        sys.exit(f'{dim} = 1 not found in the header')
    dims = {m[2]: [x.strip() for x in m[3].split(',')]
            for m in re.finditer(r'\n\s*(\w+) (\w+)\(([^)]*)\) ;', hdr)}

    def repl(m):
        d = dims.get(m[1], [''])
        if m[1] == dim:
            return ' %s =%s ;' % (m[1], fmt([str(i + 1) for i in range(n)]))
        if d[-1] != dim:
            return m[0]
        return ' %s =%s ;' % (m[1], fmt([x for x in vals(m[2]) for _ in range(n)]))

    return hdr + '\ndata:\n' + re.sub(r'^ (\w+) =(.*?);\s*$', lambda m: repl(m) + '\n',
                                      data, flags=re.S | re.M)


def get(cdl, name):
    return [float(x) for x in vals(re.search(r'^ %s =(.*?);' % name, cdl, re.S | re.M)[1])]


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    dom_in, sd_in, n, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    where = [(la + 1.7 * (i // 10), (lo + 2.3 * (i // 10)) % 360.0)
             for i, (la, lo) in ((i, SITES[i % 10]) for i in range(n))]
    lat, lon = [w[0] for w in where], [w[1] for w in where]

    c = ncdump(dom_in)
    # The corners are on (nj, ni, nv): grow them by hand after the centers.
    c = grow(c, 'ni', n)
    c = setv(c, 'xc', [f'{x:.4f}' for x in lon])
    c = setv(c, 'yc', [f'{x:.4f}' for x in lat])
    c = setv(c, 'xv', [f'{x + s:.4f}' for x in lon for s in (-.5, .5, .5, -.5)])
    c = setv(c, 'yv', [f'{x + s:.4f}' for x in lat for s in (-.5, -.5, .5, .5)])
    ncgen(c, os.path.join(out, f'domain_crop{n}.nc'))

    one = ncdump(sd_in)
    cft, sand, clay = get(one, 'PCT_CFT'), get(one, 'PCT_SAND'), get(one, 'PCT_CLAY')
    used = [k for k in range(0, len(cft), 2) if cft[k] + cft[k + 1] > 0]
    mix = [[0.0] * n for _ in cft]
    crop, nat, lake, urb, glc = [], [], [], [], []
    for i in range(n):
        total = 80.0 if i % 10 == 5 else 100.0
        lake.append(10.0 if total < 100 else 0.0)
        urb.append(5.0 if total < 100 else 0.0)
        glc.append(5.0 if total < 100 else 0.0)
        crop.append(total * CROP[i % 4] / 100.0)
        nat.append(total - crop[-1])
        irr = (i % 5) / 5.0
        for j, k in enumerate(used):
            src = used[(j + i) % len(used)]
            t = cft[src] + cft[src + 1]
            mix[k][i], mix[k + 1][i] = t * (1.0 - irr), t * irr
    s = grow(one, 'lsmlon', n)
    f = lambda rows: [repr(round(x, 10)) for r in rows for x in r]
    s = setv(s, 'LATIXY', [f'{x:.4f}' for x in lat])
    s = setv(s, 'LONGXY', [f'{x:.4f}' for x in lon])
    s = setv(s, 'PCT_CFT', f(mix))
    s = setv(s, 'PCT_CROP', f([crop]))
    s = setv(s, 'PCT_NATVEG', f([nat]))
    s = setv(s, 'PCT_LAKE', f([lake]))
    s = setv(s, 'PCT_GLACIER', f([glc]))
    s = setv(s, 'PCT_URBAN', f([[0.0] * n, [0.0] * n, urb]))
    pft = [[0.0] * n for _ in range(15)]
    for i in range(n):
        pft[0][i], pft[7][i], pft[13][i] = 20.0, 10.0 + 5 * (i % 5), 70.0 - 5 * (i % 5)
    s = setv(s, 'PCT_NAT_PFT', f(pft))
    s = setv(s, 'PCT_SAND', f([[x + 2 * (i % 7) for i in range(n)] for x in sand]))
    s = setv(s, 'PCT_CLAY', f([[x - 2 * (i % 5) for i in range(n)] for x in clay]))
    ncgen(s, os.path.join(out, f'surfdata_crop{n}.nc'))
    print(f'wrote domain_crop{n}.nc and surfdata_crop{n}.nc in {out}: '
          f'{sum(x > 0 for x in crop)} of {n} cells with crop')


if __name__ == '__main__':
    main()

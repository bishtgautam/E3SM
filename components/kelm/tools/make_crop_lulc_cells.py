#!/usr/bin/env python3
"""A flanduse_timeseries for make_crop_cells.py's N-cell crop grid.

For the layout tests of transient crops: years 1850-1852, one area change on
January 1, 1851. 1850 is the surface dataset's own land use. In 1851 the crop
landunit shrinks, vanishes, appears, grows or stays, by cell; every second cell
also rotates its CFT shares, so CFTs go to and from zero; the natural PFT shares
shift a little; and there is some wood harvest. Cell 6 of every ten keeps its
lake, urban and glacier areas, which land-use change must not touch.

    make_crop_lulc_cells.py TEMPLATE_FLANDUSE SURFDATA_CROPN OUT

TEMPLATE_FLANDUSE: a one-cell file with the same CFTs (smallville's); it gives
the variables, their attributes and the fertilizer. Needs netCDF4.
"""
import os
import sys

import netCDF4
import numpy as np

# PCT_CROP of 1851 as a share of what crop and natural vegetation hold together
CROP_1851 = [60, 30, 40, 0, 100, 25, 0, 55, 0, 60]


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    tmpl, surf, out = sys.argv[1:]
    if os.path.exists(out):
        sys.exit(f'{out} exists, not overwritten')
    with netCDF4.Dataset(tmpl) as t, netCDF4.Dataset(surf) as s, \
            netCDF4.Dataset(out, 'w', format='NETCDF3_64BIT_OFFSET') as d:
        crop0 = np.asarray(s['PCT_CROP'][:], float).ravel()
        n = crop0.size
        both = crop0 + np.asarray(s['PCT_NATVEG'][:], float).ravel()
        crop1 = both * np.resize(CROP_1851, n) / 100.0
        cft0 = np.asarray(s['PCT_CFT'][:], float).reshape(-1, n)
        cft1 = np.where(np.arange(n) % 2 == 0, np.roll(cft0, 2, axis=0), cft0)
        nat0 = np.asarray(s['PCT_NAT_PFT'][:], float).reshape(-1, n)
        nat1 = 0.9 * nat0 + 0.1 * np.roll(nat0, 1, axis=1)
        new = {'PCT_CROP': (crop0, crop1), 'PCT_CFT': (cft0, cft1), 'PCT_NAT_PFT': (nat0, nat1)}
        for name, dim in t.dimensions.items():
            d.createDimension(name, n if name == 'lsmlon' else 3 if name == 'time' else len(dim))
        for name, v in t.variables.items():
            w = d.createVariable(name, 'f8' if name in new else v.dtype, v.dimensions)
            w.setncatts({a: v.getncattr(a) for a in v.ncattrs() if a != '_FillValue'})
            if name in new:
                a, b = new[name]
                x = np.stack([a, b, b])
            elif name == 'LONGXY':
                x = np.asarray(s['LONGXY'][:]).ravel()
            elif name == 'LATIXY':
                x = np.asarray(s['LATIXY'][:]).ravel()[:len(d.dimensions['lsmlat'])]
            else:
                x = np.asarray(v[:3] if v.dimensions[0] == 'time' else v[:])
                if name.startswith('HARVEST_'):
                    x = np.full(x.shape, 0.01)
                if v.dimensions[-1] == 'lsmlon':
                    x = np.repeat(x, n, axis=-1)
            w[:] = np.asarray(x).reshape(w.shape if v.dimensions[0] != 'time' else (3,) + w.shape[1:])
        print(f'wrote {out}: PCT_CROP', crop0, '->', crop1)


if __name__ == '__main__':
    main()

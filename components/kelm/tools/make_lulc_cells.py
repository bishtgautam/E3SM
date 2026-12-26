#!/usr/bin/env python3
"""Cut cells of an unstructured grid out of a domain, a surface dataset and its
flanduse_timeseries, for a small transient land-use case.

The three outputs have one row of N cells (surface files: gridcell = N; domain:
nj = 1, ni = N). Values are copied bit for bit, with one exception:
PCT_NAT_PFT of the surface dataset becomes the land-use file's slice of --year.
A spin-up with that file has the PFTs a transient run starts with on January 1
of that year, so every patch the run needs has a spun-up state.

    make_lulc_cells.py DOMAIN FSURDAT FLANDUSE OUTDIR --name NAME --year 1985 \\
        --cells 2 9 12 ...        (0-based indices)

The 30-cell case of the BGC transient land-use work: ne4pg2 c210722 files, the
domain without wetland, cells 2 9 12 30 44 45 57 60 91 94 96 102 104 105 118
126 133 218 219 220 234 248 328 330 334 344 349 351 373 381. 16 of them have a
natural PFT that appears or vanishes in 1985-2005; the others have strong
tropical forest loss, wood harvest or PFT change, and two are boreal forest.
Needs netCDF4.
"""
import argparse
import os
import sys

import netCDF4
import numpy as np


def cut(src, out, hdim, cells, note, replace=None):
    if os.path.exists(out):
        sys.exit(f'{out} exists, not overwritten')
    with netCDF4.Dataset(src) as s, netCDF4.Dataset(out, 'w', format='NETCDF3_64BIT_DATA') as d:
        s.set_auto_maskandscale(False)
        d.set_auto_maskandscale(False)
        for name, dim in s.dimensions.items():
            size = len(cells) if name == hdim else None if dim.isunlimited() else len(dim)
            d.createDimension(name, size)
        d.setncatts({a: s.getncattr(a) for a in s.ncattrs()})
        d.cells_note = note
        for name, v in s.variables.items():
            x = v[...]
            if hdim in v.dimensions:
                x = np.take(x, cells, axis=v.dimensions.index(hdim))
            if replace and name in replace:
                assert replace[name].shape == x.shape, name
                x = replace[name]
            fill = v.getncattr('_FillValue') if '_FillValue' in v.ncattrs() else None
            w = d.createVariable(name, v.dtype, v.dimensions, fill_value=fill)
            w.setncatts({a: v.getncattr(a) for a in v.ncattrs() if a != '_FillValue'})
            w[...] = x


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('domain')
    p.add_argument('fsurdat')
    p.add_argument('flanduse')
    p.add_argument('outdir')
    p.add_argument('--name', required=True)
    p.add_argument('--year', type=int, required=True)
    p.add_argument('--cells', type=int, nargs='+', required=True)
    a = p.parse_args()
    cells = np.array(a.cells)

    with netCDF4.Dataset(a.domain) as d, netCDF4.Dataset(a.fsurdat) as s, \
         netCDF4.Dataset(a.flanduse) as f:
        for q in (s, f):
            for u, v in (('xc', 'LONGXY'), ('yc', 'LATIXY')):
                if np.abs(d[u][:].ravel() - q[v][:].ravel()).max() > 1e-6:
                    sys.exit(f'{u} and {v} differ: not the same grid')
        if not (d['mask'][:].ravel()[cells] == 1).all():
            sys.exit('a cell is not land in the domain')
        t = list(f['YEAR'][:]).index(a.year)
        f.set_auto_maskandscale(False)
        pct = f['PCT_NAT_PFT'][t][:, cells]

    note = f'0-based cells {" ".join(map(str, a.cells))} of '
    base = os.path.join(a.outdir, '%s_' + a.name + '.nc')
    cut(a.domain, base % 'domain.lnd', 'ni', cells, note + os.path.basename(a.domain))
    cut(a.fsurdat, base % f'surfdata_pft{a.year}', 'gridcell', cells,
        note + os.path.basename(a.fsurdat) + f'; PCT_NAT_PFT of {a.year} from '
        + os.path.basename(a.flanduse), {'PCT_NAT_PFT': pct})
    cut(a.flanduse, base % 'landuse.timeseries', 'gridcell', cells, note + os.path.basename(a.flanduse))


if __name__ == '__main__':
    main()

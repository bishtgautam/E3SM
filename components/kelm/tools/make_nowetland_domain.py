#!/usr/bin/env python3
"""Mask out the land cells that have wetland, which kELM does not support.

Copies a land domain file and sets mask = 0 and frac = 0 in every cell where
the surface dataset has PCT_WETLAND > 0. Nothing else changes. Both models of
an ELM/kELM pair use the result as LND and ATM domain.

Used for the ne4pg2 transient land-use twins (kELM's I20TRKELM):

    make_nowetland_domain.py domain.lnd.ne4pg2_oQU480.200527.nc \\
        surfdata_ne4pg2_simyr1850_c210722.nc \\
        domain.lnd.ne4pg2_oQU480_nowetland.c20261225.nc

There, one of the 201 land cells is dropped: index 24 (0-based), 5.65E 16.81S,
100% wetland, land fraction 0.037. Needs netCDF4.
"""
import os
import shutil
import sys

import netCDF4
import numpy as np


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    src, surf, out = sys.argv[1:]
    if os.path.exists(out):
        sys.exit(f'{out} exists, not overwritten')

    with netCDF4.Dataset(surf) as s, netCDF4.Dataset(src) as d:
        wet = np.ma.filled(s['PCT_WETLAND'][:], 0.0).ravel() > 0
        for a, b in (('xc', 'LONGXY'), ('yc', 'LATIXY')):
            if np.abs(d[a][:].ravel() - s[b][:].ravel()).max() > 1e-6:
                sys.exit(f'{a} and {b} differ: not the same grid')

    shutil.copyfile(src, out)
    os.chmod(out, 0o644)
    with netCDF4.Dataset(out, 'a') as d:
        mask, frac = d['mask'][:], d['frac'][:]
        drop = wet.reshape(mask.shape) & (mask == 1)
        before = int((mask == 1).sum())
        for i in np.flatnonzero(drop):
            print(f'drop {i}: lon {d["xc"][:].flat[i]:.2f} '
                  f'lat {d["yc"][:].flat[i]:.2f} frac {frac.flat[i]:.4f}')
        mask[drop], frac[drop] = 0, 0.0
        d['mask'][:], d['frac'][:] = mask, frac
        d.nowetland = (f'mask and frac set to 0 where PCT_WETLAND > 0 in '
                       f'{os.path.basename(surf)}')
    print(f'{out}: {before} land cells -> {int((mask == 1).sum())}')


if __name__ == '__main__':
    main()

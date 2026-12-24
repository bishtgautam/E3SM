#!/usr/bin/env python3
"""Write the yearly LAI and SAI files that kELM's use_lai_streams reads.

Takes LAI and SAI from the global 1 km dataset (LAI_YYYY_1k_c230606.nc and
SAI_YYYY_1k_c230606.nc, 12 monthly means on a 21600 x 43200 grid) at the cells
of a surface dataset, and writes one file per year with LAI(time, gridcell) and
SAI(time, gridcell), in the order of that surface dataset. No interpolation:
each cell centre of the surface dataset must be a cell centre of the 1 km grid.

The raw files are chunked in bands of 216 latitude rows over all longitudes, so
they are read a band at a time.

Fill values become 0 and are counted. The report also counts the vegetated
cells (PCT_NATVEG > 0, PFT_TYPE > 0) that have no LAI or SAI all year: there
the year's land cover differs from the surface dataset's PFT.

Usage:
    make_lai_sai_stream.py SURFDATA OUT_TEMPLATE YEAR [YEAR ...]

OUT_TEMPLATE holds %y, as stream_fldfilename_lai does, e.g.
    lai_sai_region13_%y.nc
"""
import argparse
import os

import netCDF4
import numpy as np

RAW = "/global/cfs/cdirs/e3sm/landgen/rawdata/global_1k_surface_parameter/VEGE"
NLAT, NLON, PER_DEG = 21600, 43200, 120
BAND = 216


def raw_index(lat, lon):
    """Row and column of cell centres on the raw grid (from -90, -180)."""
    lon = np.where(lon > 180.0, lon - 360.0, lon)
    y = (lat + 90.0) * PER_DEG - 0.5
    x = (lon + 180.0) * PER_DEG - 0.5
    j = np.rint(y).astype(np.int64)
    i = np.rint(x).astype(np.int64)
    off = max(np.abs(y - j).max(), np.abs(x - i).max())
    if off > 0.01:
        raise SystemExit(f"ERROR: cell centres are off the 1 km grid by {off} cells")
    if j.min() < 0 or j.max() >= NLAT or i.min() < 0 or i.max() >= NLON:
        raise SystemExit("ERROR: cells outside the 1 km grid")
    return j, i


def read_year(name, year, j, i):
    """(12, ncell) float32 of one raw variable, and the count of fill values."""
    out = np.empty((12, j.size), dtype=np.float32)
    band = j // BAND
    with netCDF4.Dataset(f"{RAW}/{name}_{year}_1k_c230606.nc") as ds:
        var = ds[name]
        var.set_auto_mask(False)
        if var.shape != (12, NLAT, NLON):
            raise SystemExit(f"ERROR: unexpected shape {var.shape} for {name} {year}")
        for b in np.unique(band):
            sel = np.flatnonzero(band == b)
            rows = j[sel]
            r0, r1 = rows.min(), rows.max() + 1
            c0, c1 = i[sel].min(), i[sel].max() + 1
            data = var[:, r0:r1, c0:c1]
            out[:, sel] = data[:, rows - r0, i[sel] - c0]
    bad = ~(out >= 0.0)
    out[bad] = 0.0
    return out, int(bad.sum())


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("surfdata")
    p.add_argument("out_template")
    p.add_argument("years", type=int, nargs="+")
    a = p.parse_args()
    if "%y" not in a.out_template:
        raise SystemExit("ERROR: OUT_TEMPLATE must hold %y")

    with netCDF4.Dataset(a.surfdata) as ds:
        ds.set_auto_mask(False)
        j, i = raw_index(ds["LATIXY"][:], ds["LONGXY"][:])
        veg = (ds["PCT_NATVEG"][:] > 0.0) & (ds["PFT_TYPE"][:] > 0)
    print(f"{a.surfdata}: {j.size} cells, {veg.sum()} vegetated", flush=True)

    for year in a.years:
        fname = a.out_template.replace("%y", f"{year:04d}")
        tmp = fname + ".tmp"
        # CDF-5, which PnetCDF reads and which has no 4 GB variable limit.
        with netCDF4.Dataset(tmp, "w", format="NETCDF3_64BIT_DATA") as ds:
            ds.createDimension("time", 12)
            ds.createDimension("gridcell", j.size)
            ds.source = f"{RAW}/{{LAI,SAI}}_{year}_1k_c230606.nc"
            ds.surfdata = os.path.abspath(a.surfdata)
            ds.year = np.int32(year)
            none = np.ones(j.size, dtype=bool)
            for name, long_name in (("LAI", "leaf area index"), ("SAI", "stem area index")):
                data, nfill = read_year(name, year, j, i)
                none &= (data == 0.0).all(axis=0)
                v = ds.createVariable(name, "f4", ("time", "gridcell"))
                v.long_name = f"monthly mean {long_name}"
                v.units = "m2 m-2"
                v[:] = data
                print(f"  {year} {name}: max {data.max():.3f}, {nfill} fill values set to 0")
        os.replace(tmp, fname)
        n = int((none & veg).sum())
        print(f"  {year}: {n} vegetated cells without LAI or SAI all year "
              f"({100.0 * n / max(veg.sum(), 1):.3f}%); wrote {fname}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Write the yearly LAI and SAI files that kELM's use_lai_streams reads.

Takes LAI and SAI from the global 1 km dataset (12 monthly means a year on a
21600 x 43200 grid) at the cells of a surface dataset, and writes one file per
year with LAI(time, gridcell) and SAI(time, gridcell), in the order of that
surface dataset. No interpolation: each cell centre of the surface dataset must
be a cell centre of the 1 km grid.

The model runs each cell with one fixed PFT, its dominant land cover class over
BASE years (--dominant, --base). In a year when the 1 km land cover puts the
cell in another class, that year's LAI and SAI belong to other vegetation. They
are replaced, month by month, by the cell's own mean over the base years in
which it is in its dominant class. Cells whose dominant class is not a
vegetated PFT get zero; the model gives them no canopy.

Also writes one mask file for the region, with
    FILLED(year, gridcell)     1 where the values of that year are the mean
    N_MATCH(gridcell)          base years in the dominant class
    DOMINANT_CLASS(gridcell)   as given
for all base and output years.

The class of a year follows lulc_change.py: PFT 0-16, 20 lake or wetland,
21 glacier, 22-24 urban.

Usage:
    make_lai_sai_stream.py --surfdata FILE --dominant FILE --out TEMPLATE
        --mask FILE --years 2001 2011 [--base 2001 2014] [--nproc N]

TEMPLATE holds %y, as stream_fldfilename_lai does. The arrays for all years
are held in shared memory (--tmp): about 100 bytes per cell and year. The
largest region (30 million cells) needs about 45 GB, so run it on a compute
node.
"""
import argparse
import os
import shutil
import tempfile
from multiprocessing import get_context

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
import netCDF4  # noqa: E402
import numpy as np  # noqa: E402

RAW = "/global/cfs/cdirs/e3sm/landgen/rawdata/global_1k_surface_parameter"
NLAT, NLON, PER_DEG = 21600, 43200, 120
BAND = 216      # rows in a chunk of the raw files; chunks span all longitudes
CHUNK = 500000  # cells filled at a time
NAMES = ("LAI", "SAI")
G = {}          # shared by the forked workers


def raw_index(lat, lon):
    """Row and column of cell centres on the raw grid (from -90, -180)."""
    lon = np.where(lon > 180.0, lon - 360.0, lon)
    y = (lat + 90.0) * PER_DEG - 0.5
    x = (lon + 180.0) * PER_DEG - 0.5
    j = np.rint(y).astype(np.int32)
    i = np.rint(x).astype(np.int32)
    off = max(np.abs(y - j).max(), np.abs(x - i).max())
    if off > 0.01:
        raise SystemExit(f"ERROR: cell centres are off the 1 km grid by {off} cells")
    if j.min() < 0 or j.max() >= NLAT or i.min() < 0 or i.max() >= NLON:
        raise SystemExit("ERROR: cells outside the 1 km grid")
    return j, i


def raw(folder, name, year, rows, j, i, sel):
    """Raw field at the cells sel, all in the band of rows."""
    with netCDF4.Dataset(f"{RAW}/{folder}/{name}_{year}_1k_c230606.nc") as ds:
        ds.set_auto_mask(False)
        data = ds[name][..., rows, :]
    return data[..., j[sel] - rows.start, i[sel]]


def read_band(task):
    """Read one band of one year: class of the cells, LAI and SAI."""
    b, t = task
    year = G["years"][t]
    sel = np.flatnonzero(G["band"] == b)
    rows = slice(b * BAND, (b + 1) * BAND)

    def get(folder, name):
        return raw(folder, name, year, rows, G["j"], G["i"], sel)

    cls = np.full(sel.size, 255, np.uint8)
    veg = get("LULC", "PCT_NATVEG") == 100
    cls[veg] = get("LULC", "PCT_NAT_PFT_INDEX")[veg]
    urban = get("LULC", "PCT_URBAN")
    for k in range(3):
        cls[urban[k] == 100] = 22 + k
    cls[(get("LULC", "PCT_LAKE") == 100) | (get("LULC", "PCT_WETLAND") == 100)] = 20
    cls[get("LULC", "PCT_GLACIER") == 100] = 21
    G["cls"][t, sel] = cls

    nbad = 0
    for k, name in enumerate(NAMES):
        v = get("VEGE", name)
        bad = ~(v >= 0.0)
        nbad += int((bad & G["veg"][sel]).sum())
        v[bad] = 0.0
        G["val"][k, t][:, sel] = v
    return nbad


def fill_cells(c0):
    """Replace the years out of the dominant class, for one run of cells."""
    s = slice(c0, c0 + CHUNK)
    veg = G["veg"][s]
    match = G["cls"][:, s] == G["dom"][s]                    # (year, cell)
    nmatch = match[G["is_base"]].sum(axis=0)
    if (nmatch[veg] == 0).any():
        raise RuntimeError("a cell is never in its dominant class in the base years")
    filled = ~match & veg
    weight = (match & G["is_base"][:, None]).astype(np.float64)
    for k in range(2):
        v = G["val"][k][:, :, s]                             # (year, month, cell)
        mean = np.einsum("yc,ymc->mc", weight, v) / np.maximum(nmatch, 1)
        v = np.where(filled[:, None, :], mean[None].astype(np.float32), v)
        v[:, :, ~veg] = 0.0
        G["val"][k][:, :, s] = v
    G["filled"][:, s] = filled
    G["nmatch"][s] = nmatch


def write_year(year):
    """Write one output file; return a line for the log."""
    t = G["years"].index(year)
    fname = G["out"].replace("%y", f"{year:04d}")
    # CDF-5, which PnetCDF reads and which has no 4 GB variable limit.
    with netCDF4.Dataset(fname + ".tmp", "w", format="NETCDF3_64BIT_DATA") as ds:
        ds.createDimension("time", 12)
        ds.createDimension("gridcell", G["dom"].size)
        ds.setncatts(G["atts"])
        ds.year = np.int32(year)
        for k, long_name in enumerate(("leaf area index", "stem area index")):
            v = ds.createVariable(NAMES[k], "f4", ("time", "gridcell"))
            v.long_name = f"monthly mean {long_name}"
            v.units = "m2 m-2"
            v[:] = G["val"][k, t]
    os.replace(fname + ".tmp", fname)
    veg, f = G["veg"], G["filled"][t].astype(bool)
    none = ((G["val"][0, t] == 0.0).all(axis=0) & (G["val"][1, t] == 0.0).all(axis=0) & veg).sum()
    return (f"  {year}: {f.sum()} vegetated cells filled ({100.0 * f.sum() / max(veg.sum(), 1):.2f}%), "
            f"{none} without LAI or SAI all year; wrote {fname}")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--surfdata", required=True, help="for LATIXY, LONGXY and the cell order")
    p.add_argument("--dominant", required=True, help="dominant class file, same cell order")
    p.add_argument("--dominant-var", default="DOMINANT_2001_2014")
    p.add_argument("--out", required=True, help="output files, with %%y for the year")
    p.add_argument("--mask", required=True, help="mask file to write")
    p.add_argument("--years", type=int, nargs=2, required=True, metavar=("FIRST", "LAST"))
    p.add_argument("--base", type=int, nargs=2, default=(2001, 2014), metavar=("FIRST", "LAST"))
    p.add_argument("--nproc", type=int, default=1)
    p.add_argument("--tmp", default="/dev/shm")
    a = p.parse_args()
    if "%y" not in a.out:
        p.error("--out must hold %y")

    with netCDF4.Dataset(a.surfdata) as ds:
        ds.set_auto_mask(False)
        G["j"], G["i"] = raw_index(ds["LATIXY"][:], ds["LONGXY"][:])
    with netCDF4.Dataset(a.dominant) as ds:
        ds.set_auto_mask(False)
        G["dom"] = ds[a.dominant_var][:]
    n = G["dom"].size
    if n != G["j"].size:
        raise SystemExit("ERROR: the dominant class file and surface dataset differ in size")
    G["veg"] = (G["dom"] > 0) & (G["dom"] <= 16)
    G["band"] = G["j"] // BAND
    out_years = list(range(a.years[0], a.years[1] + 1))
    base_years = range(a.base[0], a.base[1] + 1)
    G["years"] = sorted(set(out_years) | set(base_years))
    G["is_base"] = np.array([y in base_years for y in G["years"]])
    G["out"] = a.out
    G["atts"] = dict(
        source=f"{RAW}/VEGE/{{LAI,SAI}}_YYYY_1k_c230606.nc",
        cell_order=os.path.abspath(a.surfdata),
        dominant_class=f"{a.dominant_var} of {os.path.abspath(a.dominant)}",
        fill_rule=f"in years out of the dominant class: the cell's own monthly mean over the years "
                  f"{a.base[0]}-{a.base[1]} in that class; zero where the dominant class is not PFT 1-16")
    nyr = len(G["years"])
    print(f"{a.surfdata}: {n} cells, {G['veg'].sum()} with a vegetated dominant PFT", flush=True)

    tmp = tempfile.mkdtemp(prefix="lai_sai_", dir=a.tmp)
    try:
        def shared(name, dtype, shape):
            G[name] = np.memmap(f"{tmp}/{name}", dtype, "w+", shape=shape)

        shared("val", np.float32, (2, nyr, 12, n))
        shared("cls", np.uint8, (nyr, n))
        shared("filled", np.uint8, (nyr, n))
        shared("nmatch", np.uint8, (n,))
        ctx = get_context("fork")
        with ctx.Pool(a.nproc) as pool:
            tasks = [(b, t) for b in np.unique(G["band"]) for t in range(nyr)]
            nbad = sum(pool.imap_unordered(read_band, tasks, 1))
            print(f"  {nbad} fill values in vegetated cells set to 0", flush=True)
            pool.map(fill_cells, range(0, n, CHUNK), 1)
        with ctx.Pool(min(a.nproc, 4)) as pool:
            for line in pool.imap(write_year, out_years):
                print(line, flush=True)

        with netCDF4.Dataset(a.mask + ".tmp", "w", format="NETCDF4") as ds:
            ds.createDimension("year", nyr)
            ds.createDimension("gridcell", n)
            ds.setncatts(G["atts"])
            v = ds.createVariable("year", "i4", ("year",))
            v[:] = G["years"]

            def put(name, dims, data, long_name):
                v = ds.createVariable(name, "u1", dims, zlib=True, complevel=1, fill_value=False)
                v.long_name = long_name
                v[:] = data

            put("FILLED", ("year", "gridcell"), G["filled"],
                "1 where LAI and SAI of the year are the cell's mean over matching years")
            put("N_MATCH", ("gridcell",), G["nmatch"], "base years in the dominant class")
            put("DOMINANT_CLASS", ("gridcell",), G["dom"],
                "0-16 PFT; 20 lake or wetland; 21 glacier; 22-24 urban")
        os.replace(a.mask + ".tmp", a.mask)
        few = G["nmatch"][G["veg"]]
        print(f"  matching base years: min {few.min() if few.size else 0}; wrote {a.mask}", flush=True)
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    main()

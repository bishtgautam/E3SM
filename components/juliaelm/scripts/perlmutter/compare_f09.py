#!/usr/bin/env python3
"""Compare monthly h0 files of f09 runs with ELM's, field by field.

Every run is held to the reference over the land cells of the first run, so that JuliaELM's
differences from ELM can be read beside kELM's. ELM and JuliaELM write (lat, lon) grids, kELM
a list of cells (lndgrid) with their coordinates; cells are matched by longitude and latitude.

Per field, over the months compared: the largest area-weighted RMS difference, relative to the
area-weighted RMS of the reference, and the largest single difference relative to the largest
value. "miss" counts values that only one of the two runs has.

Usage:
    compare_f09.py <ELM run dir> <JuliaELM run dir> [<kELM run dir> ...] [--months N]

Needs netCDF4: module load python.
"""
import argparse
import glob
import os
import re

import netCDF4
import numpy as np

SPVAL = 1.0e30
SKIP = {"time", "time_bounds", "lon", "lat", "area", "landfrac", "landmask", "pftmask"}


def months(run_dir):
    found = {}
    for path in sorted(glob.glob(os.path.join(run_dir, "*.h0.*.nc"))):
        stamp = re.search(r"\.h0\.(\d{4}-\d{2})\.nc$", path)
        if stamp:
            found[stamp.group(1)] = path
    if not found:
        raise SystemExit(f"ERROR: no monthly h0 file in {run_dir}")
    return found


def key(lon, lat):
    return round(float(lon) % 360.0, 2) % 360.0, round(float(lat), 2)


class Tape:
    """One h0 file, read at a list of cells."""

    def __init__(self, path):
        self.ds = netCDF4.Dataset(path)
        self.ds.set_auto_mask(False)
        lon, lat = self.ds["lon"][:], self.ds["lat"][:]
        self.gridded = "lndgrid" not in self.ds.dimensions
        if self.gridded:
            self.where = {key(x, y): (j, i) for j, y in enumerate(lat) for i, x in enumerate(lon)}
        else:
            self.where = {key(x, y): (n,) for n, (x, y) in enumerate(zip(lon, lat))}

    def land(self):
        """Coordinates of the cells with land."""
        if not self.gridded:
            return list(self.where)
        mask = self.ds["landmask"][:] == 1
        return [k for k, at in self.where.items() if mask[at]]

    def at(self, cells):
        absent = [c for c in cells if c not in self.where]
        if absent:
            raise SystemExit(f"ERROR: {len(absent)} cells not in {self.ds.filepath()}")
        return tuple(np.array(x) for x in zip(*(self.where[c] for c in cells)))

    def read(self, name, index):
        """(levels, cells), or None if the field is not by cell."""
        v = self.ds[name]
        cell_dims = ("lat", "lon") if self.gridded else ("lndgrid",)
        if "time" not in v.dimensions or v.dimensions[-len(cell_dims):] != cell_dims:
            return None
        x = np.asarray(v[0], dtype=float)[(...,) + index]
        return x.reshape(-1, x.shape[-1])


def difference(ref, x, area):
    if ref.shape != x.shape:
        return None
    none_ref = ~(np.abs(ref) < SPVAL)
    none_x = ~(np.abs(x) < SPVAL)
    ok = ~none_ref & ~none_x
    miss = int((none_ref != none_x).sum())
    if not ok.any():
        return 0.0, 0.0, miss
    w = np.broadcast_to(area, ref.shape)[ok]
    r, d = ref[ok], x[ok] - ref[ok]
    size = np.sqrt((w * r * r).sum() / w.sum())
    rms = np.sqrt((w * d * d).sum() / w.sum())
    largest = np.abs(r).max()
    return (rms / size if size > 0 else float(rms > 0),
            np.abs(d).max() / largest if largest > 0 else float(np.abs(d).max() > 0), miss)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("reference")
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--months", type=int, default=0, help="only the first N months")
    args = parser.parse_args()

    files = [months(d) for d in [args.reference] + args.runs]
    common = sorted(set.intersection(*(set(f) for f in files)))
    if not common:
        raise SystemExit("ERROR: the runs have no month in common")
    common = common[:args.months or None]
    worst = {}   # field: per run (rms, max, miss)
    ncell = 0
    for month in common:
        ref, *tapes = [Tape(f[month]) for f in files]
        cells = tapes[0].land()
        ncell = len(cells)
        area = np.array([np.cos(np.radians(lat)) for _, lat in cells])
        iref = ref.at(cells)
        index = [t.at(cells) for t in tapes]
        for name in tapes[0].ds.variables:
            if name in SKIP or name not in ref.ds.variables:
                continue
            r = ref.read(name, iref)
            if r is None:
                continue
            for n, (tape, i) in enumerate(zip(tapes, index)):
                x = tape.read(name, i) if name in tape.ds.variables else None
                d = None if x is None else difference(r, x, area)
                if d is not None:
                    old = worst.setdefault(name, {}).get(n, (0.0, 0.0, 0))
                    worst[name][n] = tuple(max(a, b) for a, b in zip(old, d))

    print(f"months {', '.join(common)}; {ncell} cells; reference {args.reference}")
    for n, d in enumerate(args.runs):
        print(f"  run {n + 1}: {d}")
    print(f"{'field':20s}" + "".join(f" | {f'rms {n + 1}':>8s} {f'max {n + 1}':>8s} {'miss':>5s}"
                                     for n in range(len(args.runs))))
    for name, by_run in sorted(worst.items(), key=lambda t: -t[1].get(0, (0,))[0]):
        cols = [by_run.get(n) for n in range(len(args.runs))]
        print(f"{name:20s}" + "".join(" | " + (f"{c[0]:8.1e} {c[1]:8.1e} {c[2]:5d}" if c else " " * 23)
                                      for c in cols))
    print(f"{len(worst)} fields")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Where JuliaELM parts from ELM on the runs of run_cells.sh, next to each model's own spread.

  compare_cells.py <name> [--cell <n>] [--fields A,B,...] [--ref elm] [--test juliaelm] [--tag T]

Without --cell: for each field the relative rms of the mean over the run, of JuliaELM against
ELM and of each model's perturbed members (surfdata.<name>.p*) against itself, and the
cell with the largest difference. With --cell: that cell's fields in the order in which
they first differ by more than 1e-9 and by more than 1e-6 of their largest value.
"""
import argparse
import glob
import os

import netCDF4
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("name")
p.add_argument("--cell", type=int)
p.add_argument("--fields")
p.add_argument("--ref", default="elm")
p.add_argument("--test", default="juliaelm")
p.add_argument("--tag", default="")
a = p.parse_args()
RUNS = os.environ.get("CELLS", os.environ["PSCRATCH"] + "/juelm/cells") + "/runs/"


def load(run):
    out = {}
    fs = sorted(glob.glob(f"{RUNS}{run}/*.h0.*.nc"))
    if not fs:
        return None
    for f in fs:
        with netCDF4.Dataset(f) as d:
            d.set_auto_mask(False)
            for k, v in d.variables.items():
                if v.dimensions[:1] == ("time",) and v.dimensions[-1] in ("lndgrid", "gridcell") and v.dtype.kind == "f":
                    x = np.asarray(v[:], float)
                    x = np.where(np.abs(x) > 1e30, np.nan, x).reshape(x.shape[0], -1, x.shape[-1])
                    out.setdefault(k, []).append(x)
            out.setdefault("nstep", []).append(np.asarray(d["nstep"][:]) if "nstep" in d.variables else np.asarray(d["time"][:]) * 48)
            out["lon"], out["lat"] = np.asarray(d["lon"][:]), np.asarray(d["lat"][:])
    return {k: (v if k in ("lon", "lat") else np.concatenate(v)) for k, v in out.items()}


tag = "." + a.tag if a.tag else ""
ref, tst = load(f"{a.name}.{a.ref}"), load(f"{a.name}.{a.test}{tag}")
fields = [k for k in tst if k in ref and k not in ("lon", "lat", "nstep") and ref[k].shape[1:] == tst[k].shape[1:]]
if a.fields:
    fields = a.fields.split(",")
nt = min(len(ref["nstep"]), len(tst["nstep"]))
assert np.allclose(ref["nstep"][:nt], tst["nstep"][:nt]), (ref["nstep"][:4], tst["nstep"][:4])

if a.cell is None:
    pairs = [("juliaelm-elm", ref, tst)]
    for m, base in ((a.ref, ref), (a.test, tst)):
        for q in sorted(glob.glob(f"{RUNS}{a.name}.{m}.p?{tag}")):
            x = load(os.path.basename(q))
            if x:
                pairs.append((os.path.basename(q)[len(a.name) + 1:], base, x))
    rows = []
    for k in fields:
        mean = np.nanmean(ref[k][1:nt], 0)
        size = np.sqrt(np.nansum(mean**2)) or 1e-300
        r = []
        for _, x, y in pairs:
            d = np.nanmean(y[k][1:nt], 0) - np.nanmean(x[k][1:nt], 0)
            r.append(np.sqrt(np.nansum(d**2)) / size)
            if len(r) == 1:
                c = np.nansum(d**2, 0)
        rows.append((r, k, c.argmax(), 100 * c.max() / max(c.sum(), 1e-300)))
    print(f"{a.name}: {nt} steps, {len(ref['lon'])} cells")
    print(f"{'field':14s}" + "".join(f"{q[0]:>12s}" for q in pairs) + "  worst cell")
    for r, k, c, s in sorted(rows, key=lambda q: -q[0][0]):
        if r[0] > 1e-8:
            print(f"{k:14s}" + "".join(f"{v:12.1e}" for v in r) + f"  {c} ({ref['lon'][c]:.2f},{ref['lat'][c]:.2f}) {s:.0f}%")
else:
    c = a.cell
    rows = []
    for k in fields:
        x, y = ref[k][:nt, :, c], tst[k][:nt, :, c]
        size = np.nanmax(np.abs(x), initial=0) or 1.0
        d = np.nan_to_num(np.abs(y - x)) / size
        first = [int(np.argmax(d.max(1) > t)) if (d > t).any() else 10**9 for t in (1e-9, 1e-6, 1e-4)]
        if first[0] < 10**9:
            s = first[1] if first[1] < 10**9 else first[0]
            rows.append((first, k, int(d[s].argmax()), x[s, d[s].argmax()], y[s, d[s].argmax()], d.max()))
    print(f"{a.name} cell {c} ({ref['lon'][c]:.2f},{ref['lat'][c]:.2f}): steps where the difference passes 1e-9, 1e-6, 1e-4 of the field's size")
    for f, k, l, x, y, m in sorted(rows)[:70]:
        print(f"{k:14s}" + "".join(f"{v if v < 10**9 else '-':>7}" for v in f) + f"  level {l:2d}  elm {x: .10e} juliaelm {y: .10e}  max {m:.1e}")

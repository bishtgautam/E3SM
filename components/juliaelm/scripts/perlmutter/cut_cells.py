#!/usr/bin/env python3
"""Cut a few cells out of an f09 domain and surface file, as an N x 1 grid.

Land columns do not talk to each other, so each cell behaves as in the global run.

  cut_cells.py <domain> <surfdata> <outdir> <name> <lon,lat> [<lon,lat> ...]
      writes <outdir>/domain.<name>.nc and surfdata.<name>.nc
  cut_cells.py --perturb <n> ...     also writes n copies of the surface file,
      surfdata.<name>.p<k>.nc, whose sand and clay (leaf area for urban and lake too)
      differ by about 1e-13 of their value: the spread of a model's own roundoff
"""
import sys
import netCDF4
import numpy as np


def cut(src, dst, dims, index, perturb=None):
    """Copy src to dst with the two dimensions `dims` = (y, x) reduced to the cells."""
    y, x = dims
    n = len(index[0])
    rng = np.random.default_rng(perturb)
    with netCDF4.Dataset(src) as s, netCDF4.Dataset(dst, "w", format="NETCDF3_64BIT_OFFSET") as d:
        s.set_auto_mask(False)
        d.setncatts({k: s.getncattr(k) for k in s.ncattrs()})
        for k, v in s.dimensions.items():
            size = {y: 1, x: n, "n": n}.get(k, None if v.isunlimited() else len(v))
            d.createDimension(k, size)
        for k, v in s.variables.items():
            o = d.createVariable(k, v.dtype, v.dimensions)
            o.setncatts({a: v.getncattr(a) for a in v.ncattrs() if a != "_FillValue"})
            a = v[...]
            if y in v.dimensions and x in v.dimensions:
                p = v.dimensions.index(y)
                assert v.dimensions[p + 1] == x, k
                a = a[(slice(None),) * p + (index[0], index[1])]
                a = np.expand_dims(a, p)
            if perturb and k in ("PCT_SAND", "PCT_CLAY", "MONTHLY_LAI", "T_BUILDING_MIN"):
                a = a * (1 + 1e-13 * rng.uniform(-1, 1, a.shape))
            o[...] = a


def main():
    args = sys.argv[1:]
    members = 0
    if args[:1] == ["--perturb"]:
        members, args = int(args[1]), args[2:]
    if len(args) < 5:
        sys.exit(__doc__)
    domain, surf, out, name = args[:4]
    want = np.array([[float(z) for z in c.split(",")] for c in args[4:]])
    with netCDF4.Dataset(domain) as d:
        xc, yc = np.asarray(d["xc"][:]), np.asarray(d["yc"][:])
        mask = np.asarray(d["mask"][:])
    j = np.abs(yc[:, :1] - want[:, 1]).argmin(0)
    i = np.abs(xc[:1].T - want[:, 0]).argmin(0)
    assert (mask[j, i] == 1).all(), "a cell is not land in this domain"
    for w, a, b in zip(want, j, i):
        print(f"cell {w[0]:8.2f} {w[1]:7.2f}: f09 j={a + 1} i={b + 1}")
    cut(domain, f"{out}/domain.{name}.nc", ("nj", "ni"), (j, i))
    cut(surf, f"{out}/surfdata.{name}.nc", ("lsmlat", "lsmlon"), (j, i))
    for m in range(1, members + 1):
        cut(surf, f"{out}/surfdata.{name}.p{m}.nc", ("lsmlat", "lsmlon"), (j, i), m)


if __name__ == "__main__":
    main()

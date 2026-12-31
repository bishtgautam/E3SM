"""Set sand and clay to E3SM's loam default (43, 18: mksoilMod.F90) in cells where both are 0."""
import sys, netCDF4, numpy as np
f = netCDF4.Dataset(sys.argv[1], 'r+'); f.set_auto_mask(False)
s, c = f['PCT_SAND'][:], f['PCT_CLAY'][:]
z = (s + c) == 0
print('cells', z.any(0).sum(), 'layers', z.sum())
s[z], c[z] = 43.0, 18.0
f['PCT_SAND'][:] = s; f['PCT_CLAY'][:] = c
f.close()
f = netCDF4.Dataset(sys.argv[1]); print('left', ((f['PCT_SAND'][:] + f['PCT_CLAY'][:]) == 0).sum())

#!/usr/bin/env python3
"""How much of a difference from ELM is ELM's own sensitivity to roundoff, on the f09 grid.

  compare_spread.py <natural|urban|lake> [<run> ...]

Relative rms (area weighted) from ELM of the January means of JuliaELM, of ELM with sand, clay
and leaf area changed by 1e-13 (run_cells.sh <kind>_f09:elm:p1 with RANKS=128 NHTFRQ=0) and
of kELM (<kind>_f09:kelm); <run>: more of run_cells.sh's runs, by <model>[.<member>][.<TAG>].
"""
import netCDF4,glob,os,sys,numpy as np
P=os.environ['PSCRATCH']+'/'; k=sys.argv[1]
g=lambda p:(glob.glob(P+p) or [None])[0]
R={'elm':g(f'e3sm_scratch/pm-cpu/f09_{k}.elm.pm-cpu.f6b5ab3cdd/run/*h0.0001-01.nc'),'juliaelm':g(f'juelm/cases/f09_{k}.I1850JU*ELM*n128*g1/run/*h0.0001-01.nc'),
 'elm 1e-13':g(f'juelm/cells/runs/{k}_f09.elm.p1/*h0.0001-01.nc'),'kelm':g(f'juelm/cells/runs/{k}_f09.kelm/*h0.0001-01.nc')}
for x in sys.argv[2:]: R[x]=g(f'juelm/cells/runs/{k}_f09.{x}/*h0.0001-01.nc')
D={n:netCDF4.Dataset(f) for n,f in R.items() if f}
print(k,'missing:',[n for n in R if not R[n]])
e=D.pop('elm');A=np.ma.filled(e['area'][:],0).astype(float);rows=[]
for v in e.variables:
    if e[v].dimensions[:1]!=('time',) or e[v].dimensions[-2:]!=('lat','lon') or e[v].dtype.kind!='f' or v not in D['juliaelm'].variables or v.startswith('ERR'): continue
    x=np.ma.filled(e[v][0].astype(float),np.nan);r=[]
    for n,d in D.items():
        if v not in d.variables: r.append(np.nan);continue
        y=np.ma.filled(d[v][0].astype(float),np.nan)
        if y.shape!=x.shape:
            if y.shape[:-1]!=x.shape[:-2]: r.append(np.nan);continue
            i=abs(np.asarray(e['lat'][:])[:,None]-np.asarray(d['lat'][:])).argmin(0);j=abs(np.asarray(e['lon'][:])[:,None]-np.asarray(d['lon'][:])%360).argmin(0)
            q=np.full(x.shape,np.nan);q[...,i,j]=y;y=q
        z=np.where(np.isfinite(x+y)&(abs(x)<1e30)&(abs(y)<1e30),y-x,0);s=np.where(np.isfinite(x)&(abs(x)<1e30),x,0)
        r.append(np.sqrt((z**2*A).sum()/max((s**2*A).sum(),1e-300)))
    rows.append((v,r))
print(f"{'field':14s}"+''.join(f'{n:>11s}' for n in D))
for v,r in sorted(rows,key=lambda q:-np.nanmax(q[1]))[:28]: print(f'{v:14s}'+''.join(f'{z:11.1e}' for z in r))

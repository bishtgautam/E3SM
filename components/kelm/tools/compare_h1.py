#!/usr/bin/env python3
"""Compare kELM's per-patch/per-column history (h1) with ELM's, entry by entry.

    compare_h1.py ELM_H1 KELM_H1 [--rtol 1e-6] [--fields A,B] [--worst 3]

ELM's file is its tape 2 with hist_dov2xy = .false.; kELM's is written by
kelm_hist_fincl2. Entries (landunits, columns, patches) are paired by
(longitude, latitude, landunit type, PFT, occurrence in that group), never by
position, so the two files may order or decompose their grids differently. The
weights and active flags must agree. For each field on both files it reports the
largest difference, relative to the field's own largest ELM value, and where
it is; missing values must be missing in both. Uses ncdump only.

kELM's per-patch FSH is ELM's FSH_NODYNLNDUSE (ELM's FSH is a cell mean).
A field the two models write on different levels (ELM: TBUILD on the landunit,
RAIN on the topounit) is compared through the kELM entry's landunit or cell.
"""
import argparse, re, subprocess, sys
from collections import defaultdict

FILL = 1.0e35


def dump(path, *args):
    r = subprocess.run(['ncdump', *args, path], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f'ncdump {path}: {r.stderr.strip()}')
    return r.stdout


class File:
    def __init__(self, path):
        self.path = path
        h = dump(path, '-h')
        self.dims = {m[1]: int(m[2]) for m in re.finditer(r'\n\t(\w+) = (?:UNLIMITED ; // \()?(\d+)', h)}
        self.vars = {m[1]: [d.strip() for d in m[2].split(',')]
                     for m in re.finditer(r'\n\t(?:float|double|int) (\w+)\(([^)]*)\) ;', h)}
        self.cache = {}

    def load(self, names):
        names = [n for n in names if n not in self.cache]
        if not names:
            return
        t = dump(self.path, '-p', '9,17', '-v', ','.join(names)).split('\ndata:\n', 1)[1]
        for n in names:
            body = re.search(r'\n %s =(.*?) ;' % re.escape(n), t, re.S)[1]
            self.cache[n] = [None if x.strip() == '_' or abs(float(x)) > FILL else float(x)
                             for x in body.replace('\n', ' ').split(',')]

    def __getitem__(self, n):
        self.load([n])
        return self.cache[n]


# kELM field -> ELM's per-patch name for it, where ELM's own name is a cell mean.
ALIAS = {'FSH': 'FSH_NODYNLNDUSE'}

PRE = {'landunit': 'land1d_', 'column': 'cols1d_', 'pft': 'pfts1d_'}


def keys(f, dim):
    """(lon, lat, landunit type, PFT, occurrence) of each entry of dim."""
    p = PRE[dim]
    ltype = f[p + ('ityplunit' if dim == 'landunit' else 'itype_lunit')]
    veg = f['pfts1d_itype_veg'] if dim == 'pft' else [0] * len(ltype)
    seen, out = defaultdict(int), []
    for lon, lat, lt, v in zip(f[p + 'lon'], f[p + 'lat'], ltype, veg):
        k = (round(lon, 4), round(lat, 4), int(lt), int(v))
        out.append(k + (seen[k],))
        seen[k] += 1
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('elm')
    ap.add_argument('kelm')
    ap.add_argument('--rtol', type=float, default=1.0e-6)
    ap.add_argument('--fields')
    ap.add_argument('--worst', type=int, default=0, help='also list each failing field\'s N worst entries')
    a = ap.parse_args()
    E, K = File(a.elm), File(a.kelm)
    bad = 0

    pairs = {}
    for dim in PRE:
        ke, kk = keys(E, dim), keys(K, dim)
        if sorted(ke) != sorted(kk):
            sys.exit(f'{dim}: the two files hold different entries: only ELM {set(ke)-set(kk)}, '
                     f'only kELM {set(kk)-set(ke)}')
        at = {k: i for i, k in enumerate(ke)}
        pairs[dim] = [at[k] for k in kk]          # kELM entry -> ELM entry
        for v in ('wtgcell', 'wtlunit', 'wtcol', 'active'):
            n = PRE[dim] + v
            if n in E.vars and n in K.vars:
                w = max(abs(E[n][i] - x) for i, x in zip(pairs[dim], K[n]))
                if w > 1e-12:
                    print(f'{n}: differs by {w:.3g}')
                    bad += 1
    print(', '.join(f'{len(pairs[d])} {d}s' for d in PRE), 'paired')

    for n, m in ALIAS.items():
        if n in K.vars and m in E.vars:
            E.vars[n] = E.vars[m]
            E.cache[n] = E[m]
    skip = set(E.vars) & set(K.vars)
    names = [n for n in K.vars if n in skip and K.vars[n][0] == 'time' and len(K.vars[n]) > 1
             and K.vars[n][-1] in PRE]
    if a.fields:
        names = [n for n in names if n in a.fields.split(',')]
    E.load(names)
    K.load(names)
    ok = 0
    skipped = []
    for n in sorted(names):
        kd, ed = K.vars[n][-1], E.vars[n][-1]
        nk, nt = K.dims[kd], len(K[n])
        ne = E.dims[ed]
        if kd == ed:
            to = pairs[kd]
        elif ed == 'landunit':
            lk = {k[:3] + (k[4] // 5 if 7 <= k[2] <= 9 else 0,): i for i, k in enumerate(keys(E, 'landunit'))}
            to = [lk[k[:3] + (k[4] // 5 if 7 <= k[2] <= 9 else 0,)] for k in keys(K, kd)]
        elif ne == 1:
            to = [0] * nk
        else:
            skipped.append(n)
            continue
        scale = max((abs(x) for x in E[n] if x is not None), default=0.0)
        act = K[PRE[kd] + 'active']
        miss, rows = 0, []
        for q in range(nt):
            r, i = divmod(q, nk)
            x, y = E[n][r * ne + to[i]], K[n][q]
            if kd != ed and not act[i]:
                continue
            if (x is None) != (y is None):
                miss += 1
                rows.append((float('inf'), r, i, x, y))
            elif x is not None:
                rows.append((abs(x - y), r, i, x, y))
        rows.sort(key=lambda t: -t[0])
        d = next((t for t in rows if t[0] != float('inf')), (0.0, 0, 0, 0, 0))
        rel = d[0] / scale if scale else d[0]
        good = miss == 0 and rel <= a.rtol
        ok += good
        if not good:
            bad += 1
            kk = keys(K, kd)
            print(f'{n:22s} {kd:7s} max|d| {d[0]:.3g} rel {rel:.3g}  missing-mismatch {miss}')
            for t in rows[:max(a.worst, 0)]:
                print(f'      {kk[t[2]]} rec/lev {t[1]}: ELM {t[3]} kELM {t[4]}')
    if skipped:
        print('not comparable (ELM level):', ' '.join(skipped))
    print(f'{ok} of {len(names) - len(skipped)} fields within {a.rtol:g}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()

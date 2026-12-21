#!/usr/bin/env python3
"""Compare kELM's crop subgrid with ELM's (crop plan C4).

kELM logs every crop column/patch at init ("(kelm_crop_subgrid) ..." lines
in lnd.log, kelmMod :: kelm_report_crop_subgrid). ELM's restart lists them
in cols1d_* / pfts1d_*. This pairs them by (cell, column type) and checks
the column type, PFT, landunit weight and active flag, and that the two
lists hold the same set of crop columns.

    compare_crop_subgrid.py <kelm lnd.log> <ELM restart .nc>

One rank, one cell (smallville) is what this was written for: the cell
index is the rank-local one kELM logs and ELM's 1-based gridcell index.
Exit 0 when every column agrees.
"""
import re
import subprocess
import sys


def ncvar(path, name):
    out = subprocess.run(['ncdump', '-p', '17,17', '-v', name, path],
                         capture_output=True, text=True, check=True).stdout
    body = out.split('data:')[1].split('=', 1)[1].rsplit(';', 1)[0]
    # ncdump writes an unwritten element as a bare "_": map it to None,
    # never let it shift the values after it.
    return [None if v.strip() == '_' else v.strip() for v in body.split(',')]


def elm_crop(path):
    ityp = ncvar(path, 'cols1d_ityp')
    ilun = ncvar(path, 'cols1d_ityplun')
    wlnd = ncvar(path, 'cols1d_wtlnd')
    cact = ncvar(path, 'cols1d_active')
    cgrd = ncvar(path, 'cols1d_gridcell_index')
    pcol = ncvar(path, 'pfts1d_column_index')
    pveg = ncvar(path, 'pfts1d_itypveg')
    lwt = ncvar(path, 'land1d_wttopounit')
    llun = ncvar(path, 'land1d_ityplun')
    lgrd = ncvar(path, 'land1d_gridcell_index')
    crop_wt = {int(g): float(w) for g, w, t in zip(lgrd, lwt, llun) if int(t) == 2}
    pft_of_col = {int(c): int(v) for c, v in zip(pcol, pveg)}
    rows = {}
    for i, (t, l) in enumerate(zip(ityp, ilun)):
        if int(l) != 2:
            continue
        g = int(cgrd[i])
        wl = crop_wt[g]
        # ELM writes wtlnd = weight on the gridcell's land; the landunit
        # weight of the column is wtlnd / (crop landunit weight).
        wtlunit = float(wlnd[i]) / wl if wl > 0 else float('nan')
        rows[(g, int(t))] = dict(pft=pft_of_col[i + 1], wtlunit=wtlunit,
                                 wtgcell=wl, active=cact[i] == '1')
    return rows


LINE = re.compile(r'\(kelm_crop_subgrid\) rank\s+\d+ patch\s+\d+ column\s+\d+ cell\s+(\d+)'
                  r' ctype\s+(\d+) pft\s+(\d+) wtgcell\s+(\S+) wtlunit\s+(\S+) active\s+([TF])')


def kelm_crop(path):
    rows = {}
    with open(path) as f:
        for line in f:
            m = LINE.search(line)
            if m:
                g, t, p, wg, wl, a = m.groups()
                rows[(int(g), int(t))] = dict(pft=int(p), wtlunit=float(wl),
                                              wtgcell=float(wg), active=a == 'T')
    return rows


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    k = kelm_crop(sys.argv[1])
    e = elm_crop(sys.argv[2])
    bad = 0
    if set(k) != set(e):
        print('column sets differ: kELM only', sorted(set(k) - set(e)),
              'ELM only', sorted(set(e) - set(k)))
        bad += 1
    nact = 0
    for key in sorted(set(k) & set(e)):
        a, b = k[key], e[key]
        nact += a['active']
        # wtlnd round trip through the landunit weight: compare at 1e-14.
        ok = (a['pft'] == b['pft'] and a['active'] == b['active']
              and abs(a['wtlunit'] - b['wtlunit']) <= 1e-14
              and abs(a['wtgcell'] - b['wtgcell']) <= 1e-14)
        if not ok:
            bad += 1
            print('DIFF cell %d ctype %d: kELM %s ELM %s' % (key + (a, b)))
    print('%d crop columns compared, %d active, %d differences' %
          (len(set(k) & set(e)), nact, bad))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()

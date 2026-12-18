#!/usr/bin/env python3
"""Compare the BGC parameters kELM's host sends with instrumented ELM's.

kELM writes every parameter kelmBgcParamsMod sends the library to the file
named by kelm_bgc_params_dump (lnd_in), one per line: name, count, values.
Instrumented ELM records the same members, under the same names, as the
bgc_init:<name> labels of its diagnostic binary (timestep 0). This pairs
them over their common leading length (ELM records veg_vp over its 17
natural PFTs, kELM sends the file's 25) and same values to
--rtol (default 1e-15; the reads are the same file values, so they agree
exactly, and derived values agree to rounding).

ELM leaves spinup_factor(i_atm) unset (0 in kELM's dump, ELM's fill in the
binary): index 0 of dcc%spinup_factor is skipped. Names ELM does not record
(the namelist switches) are listed as unchecked, not failed.

Usage:
    check_bgc_params.py DUMP ELM_DIAG_BINARY
Exit status is 0 only when every sent value agrees.
"""
import math
import struct
import sys


def read_bgc_init(path):
    """bgc_init:* records at timestep 0 of an ELM diagnostic binary."""
    out = {}
    with open(path, 'rb') as f:
        f.read(8)
        raw = f.read(4)
        e = '<' if struct.unpack('<i', raw)[0] == 64 else '>'
        lab_len = struct.unpack(e + 'i', raw)[0]
        while True:
            h = f.read(4)
            if len(h) < 4:
                break
            ts = struct.unpack(e + 'i', h)[0]
            lab = f.read(lab_len).decode('ascii', 'replace').strip()
            nd = struct.unpack(e + 'i', f.read(4))[0]
            if nd == 0:
                n, size, fmt = 1, 8, 'd'
            elif nd == -1:
                n = struct.unpack(e + 'i', f.read(4))[0]
                size, fmt = 4, 'i'
            else:
                shape = struct.unpack(e + 'i' * nd, f.read(4 * nd))
                n = 1
                for s in shape:
                    n *= s
                size, fmt = 8, 'd'
            if ts == 0 and lab.startswith('bgc_init:'):
                out[lab[len('bgc_init:'):]] = list(struct.unpack(e + fmt * n, f.read(size * n)))
            else:
                f.seek(size * n, 1)
            if ts > 0 and out:
                break
    return out


def read_dump(path):
    out = {}
    with open(path) as f:
        for line in f:
            w = line.split()
            if not w:
                continue
            out[w[0]] = [float(x) for x in w[2:2 + int(w[1])]]
    return out


def elm_name(name, elm):
    """kELM's vp%X is ELM's veg_vp%X, recorded as pft%X when pftcon holds it."""
    if name in elm:
        return name
    if name.startswith('vp%') and 'pft%' + name[3:] in elm:
        return 'pft%' + name[3:]
    return None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    rtol = 1e-15
    for a in sys.argv[1:]:
        if a.startswith('--rtol='):
            rtol = float(a.split('=', 1)[1])
    if len(args) != 2:
        print(__doc__)
        return 2
    sent = read_dump(args[0])
    elm = read_bgc_init(args[1])
    if not elm:
        print('no bgc_init records at timestep 0 in', args[1])
        return 2
    bad = 0
    unchecked = []
    for name, vals in sent.items():
        key = elm_name(name, elm)
        if key is None:
            unchecked.append(name)
            continue
        ref = elm[key]
        first = 1 if name == 'dcc%spinup_factor' else 0
        worst = 0.0
        for a, b in zip(vals[first:], ref[first:]):
            if math.isnan(a) and math.isnan(b):
                continue
            d = abs(a - b)
            if d > rtol * abs(b):
                worst = max(worst, d / max(abs(b), 1e-300))
        if worst > 0:
            print('DIFF  %s (%s): worst relative %.3e' % (name, key, worst))
            bad += 1
    if unchecked:
        print('not recorded by ELM (unchecked): ' + ' '.join(unchecked))
    print('%d names sent, %d checked, %d disagree' % (len(sent), len(sent) - len(unchecked), bad))
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    sys.exit(main())

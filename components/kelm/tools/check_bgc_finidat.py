#!/usr/bin/env python3
"""Check kELM's BGC state after an ELM-restart finidat read (B7e).

    check_bgc_finidat.py DUMP BIN
    check_bgc_finidat.py --tag bgc_s13 [--ts N] STEP_DUMP BIN
    check_bgc_finidat.py --tag bgc_s0 --state on STEP_DUMP BIN

--state compares the whole state at bgc_s0 too: a cold start's dump
(<kelm_bgc_params_dump>.cold) against an ELM recording that cold-started.

With --tag (a failed first step's <kelm_bgc_params_dump>.failstep dump), every
BGC field is compared with ELM's record at that stage of ts 0 and the
differences are listed, largest first: spval where ELM has a number first.

DUMP: kelm_bgc_apply_finidat's dump (<kelm_bgc_params_dump>.finidat): each
mapped registry field and constant as kELM holds it after the read.
BIN: an instrumented ELM diagnostic binary started from the same restart;
its bgc_s0 at ts 0 is the state ELM read (the soil filter only).

Every field is compared with its ELM name's bgc_s0 record (pool slices by
pool): this checks the Fortran path (index maps, level/pool transposes,
integer records) that gen_bgc_finidat_map.py's own by-value check does not.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_bgc_finidat_map as g  # noqa: E402


INIT_CLASS = {}


def read_dump(path):
    out, maps = {}, {}
    toks = open(path).read().split()
    i = 0
    while i < len(toks):
        name = toks[i]
        if name in ('patch_of_kpatch', 'col_of_kcol'):
            n = int(toks[i + 1])
            maps[name] = [int(x) for x in toks[i + 2:i + 2 + n]]
            i += 2 + n
            continue
        if name == 'unmapped':
            name = 'unmapped ' + toks[i + 1]
            i += 1
        m1, m2 = int(toks[i + 1]), int(toks[i + 2])
        n = m1 * max(m2, 1)
        out[name] = (m1, m2, [float(x) for x in toks[i + 3:i + 3 + n]])
        i += 3 + n
    return out, maps


def step_compare(dump, rec, structs, kinds, ppos, cpos):
    rows, ncmp = [], 0
    for name, (m1, m2, v) in dump.items():
        name = name.replace('unmapped ', '')
        if name not in kinds:
            continue
        access, kind = kinds[name]
        en = g.elm_name(name, access, structs)
        if en is None or kind not in ('NATPATCH', 'NATCOL'):
            continue
        pos = ppos if kind == 'NATPATCH' else cpos
        if en + '#1' in rec and m2:
            # (col, level, pool or transition): one ELM record per pool
            nlev = len(rec[en + '#1'][1]) // len(pos)
            if nlev == 0 or m2 % nlev:
                continue
            npool = m2 // nlev
            for p in range(npool):
                rv = rec.get('%s#%d' % (en, p + 1), (None, []))[1]
                got = [v[(i * nlev + j) * npool + p] for i in pos for j in range(nlev)]
                d = [(abs(x - y) / max(abs(y), 1e-30), x, y) for x, y in zip(got, rv) if not g.same(x, y)]
                if d:
                    w = max(d)
                    rows.append((w[0], '%s#%d' % (name, p + 1), en, w[1], w[2]))
                ncmp += 1
            continue
        if en not in rec:
            continue
        rv = rec[en][1]
        n = max(m2, 1)
        if len(rv) != n * len(pos):
            continue
        ncmp += 1
        # read_ts0 flattens ELM's (entity, level) arrays in Fortran order,
        # level outermost: match it.
        got = [v[i * n + j] for j in range(n) for i in pos]
        worst, at = 0.0, None
        for k, (x, y) in enumerate(zip(got, rv)):
            if g.same(x, y):
                continue
            if abs(x) >= 1e35 and not abs(y) >= 1e35:
                d = float('inf')
            else:
                d = abs(x - y) / max(abs(y), 1e-30)
            if d > worst or at is None:
                worst, at = d, k
        if at is not None:
            rows.append((worst, name, en, got[at], rv[at]))
    rows.sort(key=lambda r: -r[0] if r[0] == r[0] else 0)
    print('%d records compared, %d differ' % (ncmp, len(rows)))
    for w, name, en, x, y in rows:
        print('%-10.3g %-48s %-40s kELM %r ELM %r' % (w, name, en, x, y))
    return 0


def main():
    tag, ts, state = 'bgc_s0', 0, False
    while sys.argv[1].startswith('--'):
        if sys.argv[1] == '--tag':
            tag = sys.argv[2]
        elif sys.argv[1] == '--ts':
            ts = int(sys.argv[2])
        elif sys.argv[1] == '--state':
            state = sys.argv[2] == 'on'
        del sys.argv[1:3]
    dump, maps = read_dump(sys.argv[1])
    rec = g.read_ts0(sys.argv[2], tag, ts)
    structs = g.header_structs()
    kinds = {n: (a, k) for n, a, k in g.registry_fields(classes=None)}
    INIT_CLASS.update({n: True for n, a, k in g.registry_fields(classes=('INIT',))})
    nlev = 15
    # The recorded patches: kELM patches whose leaf C matches ELM's, in order.
    if tag != 'bgc_s0' or state:
        # The recorded patches by ELM patch index (the bgc_s0 finidat check
        # finds them as [5, 7, 15] on brazil): the soil filter's active ones.
        ppos = [maps['patch_of_kpatch'].index(p) for p in (5, 7, 15)]
        return step_compare(dump, rec, structs, kinds, ppos, [0])
    leaf = dump['bgcpatch:cs.base.leaf'][2]
    ppos, start = [], 0
    for x in rec['veg_cs%leafc'][1]:
        for k in range(start, len(leaf)):
            if g.same(leaf[k], x):
                ppos.append(k)
                start = k + 1
                break
    cpos = [0]
    print('recorded kELM patches', [p + 1 for p in ppos], '-> ELM patches',
          [maps['patch_of_kpatch'][p] for p in ppos])
    nok, bad, skipped = 0, [], []
    unset = []
    # kelmBgcInitMod's InitCold constants and every INIT field: set at init,
    # so they must equal ELM's ts-0 state exactly, like the mapped fields.
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src', 'main',
                            'kelmBgcInitMod.F90')).read()
    block = src[src.index('cold_field(ncold)'):src.index('cold_value(ncold)')]
    strict = set(re.findall(r"'(bgc[^']+)'", block))
    strict |= {n for n, (a, k) in kinds.items() if INIT_CLASS.get(n)}
    for name in list(dump):
        if name.startswith('unmapped ') and name[9:] in strict:
            dump[name[9:]] = dump.pop(name)
    for name, (m1, m2, v) in dump.items():
        if name.startswith('unmapped '):
            # Not read from the file: list those kELM leaves at spval where
            # ELM's step-0 state holds a number (ELM set it at init).
            name = name[9:]
            if name not in kinds:
                continue
            access, kind = kinds[name]
            en = g.elm_name(name, access, structs)
            if en is None or en not in rec:
                continue
            pos = ppos if kind == 'NATPATCH' else cpos
            rv = rec[en][1]
            n = len(rv) // len(pos) if len(rv) % len(pos) == 0 else 0
            if n == 0 or (m2 == 0 and n != 1) or (m2 and n != m2):
                continue
            got = [v[i * max(m2, 1) + j] for i in pos for j in range(n)]
            if any(abs(x) >= 1e35 and abs(y) < 1e35 for x, y in zip(got, rv)):
                unset.append('%s (%s): kELM %r, ELM %r' % (name, en, got[:3], rv[:3]))
            continue
        access, kind = kinds[name]
        en = g.elm_name(name, access, structs)
        pos = ppos if kind == 'NATPATCH' else cpos
        member = en.split('%')[1]
        pooled = member.startswith('decomp_') and member.endswith('pools_vr')
        ntr = 9 if member.endswith('_decomp_cascade_col') else 0
        if ntr:
            pooled = True
            labels = [(k + 1, '%s#%d' % (en, k + 1)) for k in range(ntr)]
        else:
            labels = [(k + 1, '%s#%d' % (en, k + 1)) for k in range(len(g.POOLS))] if pooled else [(0, en)]
        for pool, lab in labels:
            if lab not in rec:
                skipped.append(lab)
                continue
            rv = rec[lab][1]
            if pooled:
                npool = m2 // nlev
                got = [v[(i * nlev + j) * npool + pool - 1] for i in pos for j in range(nlev)]
            elif m2 > 0:
                got = [v[i * m2 + j] for i in pos for j in range(m2)]
            else:
                got = [v[i] for i in pos]
            if len(got) == 1 and len(rv) > 1:   # a per-topounit value ELM records per patch
                got = got * len(rv)
            if len(got) != len(rv):
                bad.append('%s: %d values vs ELM %d' % (lab, len(got), len(rv)))
                continue
            # ELM's NaN (never set: an unused member) and kELM's spval agree.
            d = [k for k in range(len(rv)) if not (g.same(got[k], rv[k]) or
                                                  (rv[k] != rv[k] and abs(got[k]) >= 1e35))]
            if d:
                bad.append('%s: %d of %d differ (first: kELM %r, ELM %r)' % (lab, len(d), len(rv), got[d[0]], rv[d[0]]))
            else:
                nok += 1
    print('%d records equal ELM\'s bgc_s0' % nok)
    for s in skipped:
        print('NOT RECORDED', s)
    for b in bad:
        print('DIFFER', b)
    for u in unset:
        print('UNSET', u)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())

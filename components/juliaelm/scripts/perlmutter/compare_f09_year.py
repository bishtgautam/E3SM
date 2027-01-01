#!/usr/bin/env python3
"""Compare a year of monthly h0 files of f09 runs with ELM's: is JuliaELM as close to ELM as kELM and jELM are?

Per field and run, over the twelve months, all levels and the land cells of the first run:
    re     mean |run - ELM| / mean |ELM|, weighted by cell area and days in the month (the
           relative error of the kELM paper)
    bias   mean (run - ELM) / mean |ELM|, same weights
    max    largest |run - ELM| of a monthly mean, in the field's units
"miss" counts values that only one of the two models has.

With --pass NAME, prints which fields of run NAME have a larger re than every other run
(except runs named elm*), which is the agreed test for JuliaELM.

Usage:
    compare_f09_year.py <ELM run dir> juliaelm=<run dir> kelm=<run dir> [jelm=<run dir> ...]
        [--pass juliaelm] [--csv FILE] [--tol 1e-7]

Needs netCDF4: module load python. Takes about ten seconds.
"""
import argparse
import csv
import multiprocessing
import sys

import numpy as np

from compare_f09 import SKIP, SPVAL, Tape, months

DAYS = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]


def one_month(job):
    """{(field, run): sums} of one month."""
    month, ref_path, paths = job
    days = DAYS[int(month[-2:]) - 1]
    ref = Tape(ref_path)
    tapes = {n: Tape(p) for n, p in paths.items()}
    cells = next(iter(tapes.values())).land()
    area = np.array([np.cos(np.radians(lat)) for _, lat in cells]) * days
    iref = ref.at(cells)
    index = {n: t.at(cells) for n, t in tapes.items()}
    out = {}
    names = [k for k in next(iter(tapes.values())).ds.variables if k in ref.ds.variables and k not in SKIP]
    for name in names:
        r = ref.read(name, iref)
        if r is None:
            continue
        units = getattr(ref.ds[name], "units", "")
        for n, tape in tapes.items():
            x = tape.read(name, index[n]) if name in tape.ds.variables else None
            if x is None or x.shape != r.shape:
                continue
            has_r, has_x = np.abs(r) < SPVAL, np.abs(x) < SPVAL
            ok = has_r & has_x
            w = np.broadcast_to(area, r.shape)[ok]
            d = x[ok] - r[ok]
            out[name, n] = np.array([w.sum(), (w * np.abs(r[ok])).sum(), (w * np.abs(d)).sum(), (w * d).sum(),
                                     np.abs(d).max() if d.size else 0.0, (has_r != has_x).sum()]), units
    return out, len(cells)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("reference")
    parser.add_argument("runs", nargs="+", help="name=run directory")
    parser.add_argument("--pass", dest="test", help="run to hold against the others")
    parser.add_argument("--csv")
    parser.add_argument("--tol", type=float, default=1e-7,
                        help="re below this is the single precision of the files, and passes")
    args = parser.parse_args()
    runs = dict(r.split("=", 1) for r in args.runs)
    files = {n: months(d) for n, d in runs.items()}
    ref = months(args.reference)
    common = sorted(set(ref).intersection(*files.values()))
    if len(common) != 12:
        print(f"WARNING: only {len(common)} months in common", file=sys.stderr)
    jobs = [(m, ref[m], {n: f[m] for n, f in files.items()}) for m in common]
    total, units, worst = {}, {}, {}
    with multiprocessing.Pool(6) as pool:
        for out, ncell in pool.imap(one_month, jobs):
            for key, (s, u) in out.items():
                old = total.setdefault(key, np.zeros(6))
                old[4] = max(old[4], s[4])
                old[[0, 1, 2, 3, 5]] += s[[0, 1, 2, 3, 5]]
                units[key[0]] = u
    rows = []
    for name in dict.fromkeys(k for k, _ in total):
        row = {"field": name, "units": units[name]}
        for n in runs:
            if (name, n) not in total:
                continue
            w, size, absd, d, largest, miss = total[name, n]
            row["mean_abs_elm"] = size / w if w else 0.0
            row[f"re_{n}"] = absd / size if size > 0 else float(absd > 0)
            row[f"bias_{n}"] = d / size if size > 0 else 0.0
            row[f"max_{n}"], row[f"miss_{n}"] = largest, int(miss)
        rows.append(row)
    first = next(iter(runs))
    rows.sort(key=lambda r: -r.get(f"re_{first}", 0.0))

    print(f"{len(common)} months, {ncell} cells, {len(rows)} fields; reference {args.reference}")
    for n, d in runs.items():
        print(f"  {n}: {d}")
    print(f"{'field':14s} {'units':10s} {'mean|ELM|':>10s}" + "".join(
        f" | {'re ' + n:>13s} {'bias':>8s} {'max':>8s} {'miss':>4s}" for n in runs))
    for r in rows:
        print(f"{r['field']:14s} {r['units'][:10]:10s} {r['mean_abs_elm']:10.3g}" + "".join(
            f" | {r['re_' + n]:13.1e} {r['bias_' + n]:8.0e} {r['max_' + n]:8.1e} {r['miss_' + n]:4d}"
            if f"re_{n}" in r else " | " + " " * 36 for n in runs))
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            cols = ["field", "units", "mean_abs_elm"] + [f"{q}_{n}" for n in runs for q in ("re", "bias", "max", "miss")]
            writer = csv.DictWriter(f, cols)
            writer.writeheader()
            writer.writerows(rows)
    if args.test:
        others = [n for n in runs if n != args.test and not n.startswith("elm")]
        have = [r for r in rows if any(f"re_{n}" in r for n in others)]
        bad = [r for r in have if r[f"re_{args.test}"] > max(args.tol, *(r.get(f"re_{n}", 0.0) for n in others))]
        print(f"\n{args.test}: {len(have) - len(bad)} of {len(have)} fields have a relative error no larger than the larger "
              f"of {', '.join(others)} (or below {args.tol:g}). Larger:")
        for r in bad:
            print(f"  {r['field']:14s} {r['re_' + args.test]:.2e} against " +
                  ", ".join(f"{n} {r['re_' + n]:.2e}" for n in others if f"re_{n}" in r))


if __name__ == "__main__":
    main()

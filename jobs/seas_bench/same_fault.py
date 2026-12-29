#!/usr/bin/env python3
"""same_fault.py <folder A> <folder B> <limit>: two runs of one deck give the same numbers.
Compared: the last fault CSV (points matched by their place) and every line of the scalar CSV (largest damage and breakage,
largest value and integral of the averaged xi).  Each column may differ by at most <limit> times its largest value in A."""
import csv, glob, sys


def last(folder):
    f = sorted(glob.glob(folder + "/*main_fault_[0-9]*.csv"))[-1]
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(f))]
    return f, sorted(rows, key=lambda r: tuple(round(r[c], 3) for c in "xyz"))


def scalars(folder):
    f = [f for f in glob.glob(folder + "/*.csv") if "_fault_" not in f]
    if len(f) != 1:
        sys.exit(f"FAIL {folder}: {len(f)} scalar CSV files")
    return f[0], [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(f[0]))]


limit, bad = float(sys.argv[3]), 0
for read in (last, scalars):
    (fa, a), (fb, b) = read(sys.argv[1]), read(sys.argv[2])
    if fa.split("/")[-1] != fb.split("/")[-1] or len(a) != len(b) or not a:
        sys.exit(f"FAIL {fa} and {fb} are not the same output")
    for k in a[0]:
        if k in ("id", "peak_mem"):
            continue
        top = max(abs(r[k]) for r in a)
        d = max(abs(r[k] - s[k]) for r, s in zip(a, b))
        ok = d <= limit * top
        bad += not ok
        print(f"   {k:24s} largest {top:.6e}  difference {d:.3e}  {'ok' if ok else 'DIFFERS'}")
if bad:
    sys.exit(f"FAIL {bad} columns differ by more than {limit} of their largest value")
print("same values in both runs")

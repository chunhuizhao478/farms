#!/usr/bin/env python3
"""check_restart.py <first run folder> <restarted run folder> <step of the checkpoint> <end time>

The restarted run reached its end time and gives the same fault values as the first run at the steps that both wrote.
Run 1272583 wrote every 10 steps, so these are only steps 2780, 2790 and 2800.  Largest difference over the fault, relative
to the largest value: at most 1e-2, a choice, ten times what the coarse test in README.md gave.
"""
import csv, glob, re, sys


def read(name):
    with open(name) as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


old, new, step, end = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
same = 0
for name in sorted(glob.glob(new + "/*main_fault_[0-9]*.csv")):
    n = int(re.findall(r"_(\d+)\.csv$", name)[0])
    first = f"{old}/test_planarfault_main_csv_main_fault_{n + step:04d}.csv"
    if n < 2 or not glob.glob(first):       # the restarted run's slip rate needs one step of its own
        continue
    a, b = read(first), read(name)
    if not b or [r["x"] for r in a] != [r["x"] for r in b]:
        sys.exit(f"FAIL {name}: not the fault points of {first}")
    for k in ("jump_x", "traction_x", "traction_y", "tangent_jump_rate"):
        size, diff = max(abs(r[k]) for r in a), max(abs(r[k] - s[k]) for r, s in zip(a, b))
        print(f"step {n + step} {k:18s} largest {size:.6e} difference {diff:.2e}")
        if not diff <= 1e-2 * size:
            sys.exit(f"FAIL step {n + step}: {k} differs")
    same += 1
if not same:
    sys.exit("FAIL no common step")
scalars = [f for f in glob.glob(new + "/*.csv") if "main_fault" not in f]
last = read(scalars[0])[-1]["time"] if len(scalars) == 1 else 0
if abs(last - end) > 1e-6:
    sys.exit(f"FAIL {same} common steps, but the run ended at {last} s, not {end} s")
print(f"PASS {same} common steps")

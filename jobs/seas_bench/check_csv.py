#!/usr/bin/env python3
"""check_csv.py <2|3> <run folder> <slip|noslip> <alpha rule> [end time]

The fault CSV files are there, finite, on the fault, sorted by x, and carry a nonzero traction.
slip: the last file must also show slip.  alpha rule, on the largest damage of the last step: any, "alpha>1e-3",
"alpha>0", "alpha<1e-12", "alpha<1e-9" or "alpha=0".  end time: the last time in the scalar CSV file must be this.
"""
import csv, glob, math, sys


def fail(text):
    sys.exit("FAIL " + text)


def read(name):
    with open(name) as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    if not rows or not all(math.isfinite(v) for r in rows for v in r.values()):
        fail(f"{name}: empty or not finite")
    return rows


dim, folder, slip, rule = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
files = sorted(glob.glob(folder + "/*main_fault_[0-9]*.csv"))
if files and len(open(files[0]).read().splitlines()) < 2:
    files = files[1:]     # frame 0 (t = 0) holds only a header
if len(files) < 2:
    fail(f"{folder}: {len(files)} fault CSV files")
for name in (files[0], files[-1]):
    rows = read(name)
    x = [r["x"] for r in rows]
    lim = 10e3 if dim == 2 else 20e3
    if x != sorted(x):
        fail(f"{name}: not sorted by x")
    if min(x) < -lim or max(x) > lim or any(abs(r["y"]) > 1e-3 for r in rows):
        fail(f"{name}: points off the fault")
    print(f"{name}: {len(rows)} points, x {min(x):.1f} to {max(x):.1f} m")
    for k in rows[0]:
        if k.startswith(("jump", "traction", "tangent", "alpha", "B_", "xi")):
            print(f"   {k:28s} {min(r[k] for r in rows): .6e} {max(r[k] for r in rows): .6e}")
if not any(v for r in rows for k, v in r.items() if k.startswith("traction")):
    fail(f"{name}: the traction is zero everywhere")
jump = next(k for k in ("jump_x", "jump_x_aux", "jump_strike_aux") if k in rows[0])
if slip == "slip" and not max(abs(r[jump]) for r in rows) > 0:
    fail(f"{name}: no slip")

scalars = [f for f in glob.glob(folder + "/*.csv") if "_fault_" not in f]     # not main_fault, not off_fault
if len(scalars) != 1:
    fail(f"{folder}: {len(scalars)} scalar CSV files")
last = read(scalars[0])[-1]
alpha = last["max_alpha"]
print(f"{scalars[0]}: t = {last['time']}, largest damage {alpha:.6e}")
ok = {"any": True, "alpha=0": alpha == 0, "alpha>0": alpha > 0, "alpha>1e-3": alpha > 1e-3, "alpha<1e-12": alpha < 1e-12,
      "alpha<1e-9": alpha < 1e-9}[rule]
if not ok:
    fail(f"{folder}: largest damage {alpha:.6e}, expected {rule}")
if len(sys.argv) > 5 and abs(last["time"] - float(sys.argv[5])) > 1e-6:
    fail(f"{folder}: ends at t = {last['time']}, expected {sys.argv[5]}")

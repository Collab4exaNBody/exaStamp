#!/usr/bin/env python3
"""Check the CSV files of stats_files.msp: time steps, and last line against stats_files.xyz.
usage (in the run folder): check_stats.py"""
import csv, re, sys
from collections import Counter

lines = open("stats_files.xyz").read().split("\n")
n = int(lines[0]); names = []
for name, _, k in re.findall(r"([^:=\s]+):([SRI]):(\d+)", lines[1].split("Properties=")[1].split()[0]):
    names += [name.lstrip(":")] * int(k)
rows = [l.split() for l in lines[2:2+n]]
col = lambda name: [float(r[names.index(name)]) for r in rows]
count = lambda name: Counter(int(round(v)) for v in col(name))
bad = 0

def check(fname, expected):
    global bad
    t = list(csv.DictReader(open(fname))); last = t[-1]
    steps = [int(r["timestep"]) for r in t]
    ok = steps == [1, 10, 20, 21] or fname == "grains.csv" and sorted(set(steps)) == [1, 10, 20, 21]
    diff = {k: (last[k], v) for k, v in expected.items() if abs(float(last[k]) - v) > 1e-6 * max(1.0, abs(v))}
    if not ok or diff: bad += 1
    print("%-17s %d lines, %s" % (fname, len(t), "OK" if ok and not diff else "FAILED steps=%s %s" % (steps, diff)))

types = ["other", "FCC", "HCP", "BCC", "ICO", "SC"]
c = col("cnp"); lae, cna, ptm, sfd = map(count, ("carbon_lae", "cna_type", "ptm_type", "sfd_class"))
grains = Counter(g for g in map(lambda v: int(round(v)), col("grain_id")) if g >= 0)
check("cnp.csv", {"atoms": n, "mean": sum(c)/n, "min": min(c), "max": max(c), "below_1": sum(v < 1 for v in c),
                  "from_1_to_5": sum(1 <= v < 5 for v in c), "above_5": sum(v >= 5 for v in c)})
check("lae.csv", dict({"atoms": n}, **{k: lae[i] for i, k in enumerate(["unknown", "C1", "C2", "C3alpha", "C3beta", "C3gamma", "C3delta", "C4"])}))
check("cna.csv", dict({"atoms": n}, **{k: cna[i] for i, k in enumerate(types[:5])}))
check("ptm.csv", {"atoms": n})
check("ptm_shrink.csv", dict({"atoms": n}, **{k: ptm[i] for i, k in enumerate(types)}))
n_classes = open("sfd_classes.csv").readline().count(",class")
check("sfd_classes.csv", dict({"atoms": n, "unassigned": sfd[-1]}, **{"class%d" % k: sfd[k] for k in range(n_classes)}))
check("grains_stats.csv", {"atoms": n, "grains": len(grains), "atoms_in_grains": sum(grains.values()), "largest_grain_atoms": max(grains.values(), default=0)})
g = [r for r in csv.DictReader(open("grains.csv")) if r["timestep"] == "21"]
check("grains.csv", {})
if {int(r["grain_id"]): int(r["atoms"]) for r in g} != dict(grains): bad += 1; print("grains.csv: grain sizes FAILED")
r = list(csv.DictReader(open("ptm_shrink.csv")))[-1]; p = list(csv.DictReader(open("ptm.csv")))[-1]
if int(p["other"]) - int(r["recovered"]) != int(r["other"]): bad += 1; print("ptm.csv / ptm_shrink.csv: recovered FAILED")
sys.exit(int(bad > 0))

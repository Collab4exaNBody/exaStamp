#!/usr/bin/env python3
"""Compare the cnp field of an exaStamp run with reference values.
usage: compare.py fcc_noisy.xyz fcc_noisy.ref"""
import re, sys
import numpy as np

def read_xyz(fn):
    lines = open(fn).read().split("\n")
    n = int(lines[0]); names = []
    for name, _, k in re.findall(r"([^:=\s]+):([SRI]):(\d+)", lines[1].split("Properties=")[1].split()[0]):
        names += [name.lstrip(":")] * int(k)
    rows = [l.split() for l in lines[2:2+n]]
    return {name: np.array([r[i] for r in rows]) for i, name in enumerate(names) if name != "species"}

d = read_xyz(sys.argv[1]); ref = np.loadtxt(sys.argv[2])
ids = d["id"].astype(int) + 1  # exaStamp ids start at 0
q = np.argsort(ids)
assert np.array_equal(ids[q], ref[:, 0].astype(int)), "different atoms"
err = np.abs(d["cnp"].astype(float)[q] - ref[:, 1]).max()
print("%s: %d atoms, max |CNP - ref| = %.2e ang^2" % (sys.argv[1], len(q), err))
sys.exit(int(err > 1e-6))

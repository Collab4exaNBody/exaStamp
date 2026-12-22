#!/usr/bin/env python3
"""Compare carbon_lae, lae_legacy and the ring counts of an exaStamp run with reference values.
usage: compare.py graphene_test.xyz graphene_test_r10.ref graphene_test_table1.ref"""
import re, sys
import numpy as np

lines = open(sys.argv[1]).read().split("\n")
n = int(lines[0]); names = []
for name, _, k in re.findall(r"([^:=\s]+):([SRI]):(\d+)", lines[1].split("Properties=")[1].split()[0]):
    names += [name.lstrip(":")] * int(k)
rows = [l.split() for l in lines[2:2+n]]
col = lambda name: np.array([float(r[names.index(name)]) for r in rows]).astype(int)
ref = np.loadtxt(sys.argv[2]).astype(int)
ids = col("id") + 1  # exaStamp ids start at 0
q = np.argsort(ids)
present = np.isin(ids[q], ref[:, 0])   # ignored atoms (other species) must be of class 0
assert present.sum() == len(ref), "different atoms"
out = np.stack([col("lae_legacy")] + [col("nring%d" % s) for s in range(3, ref.shape[1] + 1)], 1)[q]
bad_lae = (out[present, 0] != ref[:, 1]).sum() + (out[~present] != 0).sum()
bad_rings = (out[present, 1:] != ref[:, 2:]).any(1).sum()
t1 = np.loadtxt(sys.argv[3]).astype(int); lae = col("carbon_lae")[q]
assert np.array_equal(t1[:, 0], ref[:, 0])
bad_t1 = (lae[present] != t1[:, 1]).sum() + (lae[~present] != 0).sum()
print("%s: %d atoms, legacy: different class %d, different ring counts %d; Table I: different class %d"
      % (sys.argv[1], len(ref), bad_lae, bad_rings, bad_t1))
sys.exit(int(bad_lae or bad_rings or bad_t1))

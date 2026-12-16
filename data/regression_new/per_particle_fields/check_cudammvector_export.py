"""Check the xyz files written by cudammvector_to_flat_arrays.msp.

usage: python check_cudammvector_export.py run_a/bispectrum [run_b/bispectrum ...]
For each file: 30 scalar columns bs0..bs29 (SNAP ncoeff) not all zero, and the
Vec3d arrays bv<g> hold the same numbers as bs<3g>, bs<3g+1>, bs<3g+2>.
Across files (e.g. 1 and 2 MPI processes): per atom id, identical bs values.
"""
import re
import sys

import numpy as np

NCOEFF = 30


def read(path):
    with open(path) as f:
        n = int(f.readline())
        header = f.readline()
        rows = [f.readline().split() for _ in range(n)]
    props = re.search(r'Properties=(\S+)', header).group(1).split(':')
    cols, k = {}, 0
    for i in range(0, len(props), 3):
        cols[props[i]] = (k, int(props[i + 2]))
        k += int(props[i + 2])
    d = {name: np.array([[float(x) for x in r[s:s + n]] for r in rows])
         for name, (s, n) in cols.items() if name != 'species'}
    ids = d['id'][:, 0].astype(np.int64)
    order = np.argsort(ids)
    bs = sorted((int(k[2:]), v[:, 0]) for k, v in d.items() if re.fullmatch(r'bs\d+', k))
    bv = sorted((int(k[2:]), v) for k, v in d.items() if re.fullmatch(r'bv\d+', k))
    B = np.column_stack([v for _, v in bs])[order]
    V = np.column_stack([v for _, v in bv])[order] if bv else np.zeros((len(ids), 0))
    return ids[order], B, V


def main(paths):
    ok = True
    ref = None
    for p in paths:
        ids, B, V = read(p)
        vec_err = np.abs(V - B[:, :V.shape[1]]).max() if V.size else np.inf
        good = B.shape[1] == NCOEFF and V.shape[1] == NCOEFF and np.abs(B).max() > 0.0 and vec_err == 0.0
        spread = np.abs(B - B[0]).max()
        print(f"{p}: {len(ids)} atoms, {B.shape[1]} bs, {V.shape[1] // 3} bv, max |bv-bs| {vec_err:.1e}, row spread {spread:.3e}")
        if ref is not None:
            same_ids = np.array_equal(ids, ref[0])
            diff = np.abs(B - ref[1]).max() if same_ids else np.inf
            rel = diff / np.abs(ref[1]).max()
            print(f"  vs {paths[0]}: same ids {same_ids}, max rel diff by id {rel:.3e}")
            good = good and same_ids and rel < 1.0e-10
        else:
            ref = (ids, B)
        ok = ok and good and spread > 0.0
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

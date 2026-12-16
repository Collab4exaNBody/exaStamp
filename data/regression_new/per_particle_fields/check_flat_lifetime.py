"""Check whether a grid flat array still belongs to the right atoms.

usage: python check_flat_lifetime.py flat_t0 flat_tend [flat_tend_rank1 ...]

flat_t0   : write_xyz right after copy_position_to_flat_array (first iteration)
flat_tend : write_xyz files at the end of the run (one per rank if needed)

flat_rx/ry/rz were filled once with the positions at t0, so on every row the
flat value must equal the t0 position of the atom of that row (looked up by
id). A row whose flat value is the t0 position of another atom (or garbage)
is stale.
"""
import re
import sys

import numpy as np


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
    data = {}
    for name, (start, n) in cols.items():
        if name == 'species':
            continue
        data[name] = np.array([[float(x) for x in r[start:start + n]] for r in rows])
    data['id'] = data['id'][:, 0].astype(np.int64)
    data['flat'] = np.hstack([data[k] for k in ('flat_rx', 'flat_ry', 'flat_rz')])
    return data


def check(path, r0_by_id, tol=1.0e-6):
    d = read(path)
    ref = np.array([r0_by_id[i] for i in d['id']])
    err = np.linalg.norm(d['flat'] - ref, axis=1)
    bad = int((err > tol).sum())
    print(f"{path}: {len(err)} atoms, stale = {bad} ({100.0 * bad / max(len(err), 1):.1f} %), max error = {err.max():.3e}")
    return bad


if __name__ == "__main__":
    t0 = read(sys.argv[1])
    r0 = dict(zip(t0['id'].tolist(), t0['pos']))
    check(sys.argv[1], r0)
    for p in sys.argv[2:]:
        check(p, r0)

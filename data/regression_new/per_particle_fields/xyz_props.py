"""Minimal extended-xyz reader shared by the per_particle_fields checkers."""
import re

import numpy as np


def read_props(path):
    """Columns of one extxyz frame, by property name (species skipped).

    Returns a dict name -> ndarray of shape (n_atoms, n_columns).
    """
    with open(path) as f:
        f.readline()
        header = f.readline()
    props = re.search(r'Properties=(\S+)', header).group(1).split(':')
    names = props[0::3]
    widths = [int(w) for w in props[2::3]]
    keep = [i for i, name in enumerate(names) if name != 'species']
    starts = np.cumsum([0] + widths)
    usecols = [c for i in keep for c in range(starts[i], starts[i + 1])]
    table = np.loadtxt(path, skiprows=2, usecols=usecols, ndmin=2)
    out, k = {}, 0
    for i in keep:
        out[names[i]] = table[:, k:k + widths[i]]
        k += widths[i]
    return out

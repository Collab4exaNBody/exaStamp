#!/usr/bin/env python3
#
# Licensed to the Apache Software Foundation (ASF) under one
# or more contributor license agreements. See the NOTICE file
# distributed with this work for additional information
# regarding copyright ownership. The ASF licenses this file
# to you under the Apache License, Version 2.0 (the
# "License"); you may not use this file except in compliance
# with the License. You may obtain a copy of the License at
#   http://www.apache.org/licenses/LICENSE-2.0
# Unless required by applicable law or agreed to in writing,
# software distributed under the License is distributed on an
# "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
# KIND, either express or implied. See the License for the
# specific language governing permissions and limitations
# under the License.
#
"""Small random moment tensor potential (.almtp, MLIP-3 text format) for the exaStamp MTP regression tests.

mtp_test_model.py out.almtp [seed]

Two species, Chebyshev radial basis, 3 radial functions per species pair. Basic moments of rank 0 to 3; scalar
moments: the rank-0 moments, the full contractions <M_mu,n , M_nu,n> of equal-rank moments (multinomial weights, so
the model is rotation invariant) and a few products of scalars (second level of the contraction tape). Random
coefficients, not fitted: for regression tests only.
"""

import sys
from math import factorial
import numpy as np


def tensor_indices(n):
    """(p, q, s) with p + q + s = n, the order used for the basic moments."""
    return [(p, q, n - p - q) for p in range(n, -1, -1) for q in range(n - p, -1, -1)]


def multinomial(n, p, q, s):
    return factorial(n) // (factorial(p) * factorial(q) * factorial(s))


def build_tape(ranks):
    """ranks[mu]: ranks of the basic moments of radial function mu. Returns basic, times, scalars, count."""
    basic, bidx = [], {}
    for mu, rlist in enumerate(ranks):
        for n in rlist:
            bidx[(mu, n)] = []
            for (p, q, s) in tensor_indices(n):
                bidx[(mu, n)].append(len(basic))
                basic.append((mu, p, q, s))
    nxt = len(basic)
    times, scalars = [], []
    for mu, rlist in enumerate(ranks):
        if 0 in rlist:
            scalars.append(bidx[(mu, 0)][0])
    for n in range(1, max(max(r) for r in ranks) + 1):
        mus = [mu for mu, rlist in enumerate(ranks) if n in rlist]
        for a in range(len(mus)):
            for b in range(a, len(mus)):
                for k, (p, q, s) in enumerate(tensor_indices(n)):
                    times.append((bidx[(mus[a], n)][k], bidx[(mus[b], n)][k], multinomial(n, p, q, s), nxt))
                scalars.append(nxt)
                nxt += 1
    # second level: products of scalars (contracted ones included)
    first = list(scalars)
    for (a, b) in [(0, len(first) - 1), (1, len(first) - 2), (len(first) - 1, len(first) - 1), (2, 3)]:
        times.append((first[a], first[b], 1, nxt))
        scalars.append(nxt)
        nxt += 1
    return basic, times, scalars, nxt


def braces(values, fmt):
    return "{" + ", ".join(fmt(v) for v in values) + "}"


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    out = sys.argv[1]
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 2026)
    nsp, nrb, nrf = 2, 8, 3
    min_dist, max_dist, scaling = 2.0, 5.0, 7.0e-3
    basic, times, scalars, count = build_tape([[0, 1, 2, 3], [0, 1, 2], [0, 2]])
    f = lambda v: "%.16e" % v
    lines = ["MTP", "version = 1.1.0", "potential_name = exaStamp_test", "scaling = %s" % f(scaling),
             "species_count = %d" % nsp, "potential_tag = ", "radial_basis_type = RBChebyshev",
             "\tmin_dist = %s" % f(min_dist), "\tmax_dist = %s" % f(max_dist),
             "\tradial_basis_size = %d" % nrb, "\tradial_funcs_count = %d" % nrf, "\tradial_coeffs"]
    for a in range(nsp):
        for b in range(nsp):
            lines.append("\t\t%d-%d" % (a, b))
            for _ in range(nrf):
                lines.append("\t\t\t" + braces(rng.normal(0.0, 0.5, nrb) / (1.0 + np.arange(nrb)), f))
    lines.append("alpha_moments_count = %d" % count)
    lines.append("alpha_index_basic_count = %d" % len(basic))
    lines.append("alpha_index_basic = " + braces(basic, lambda t: "{%d, %d, %d, %d}" % t))
    lines.append("alpha_index_times_count = %d" % len(times))
    lines.append("alpha_index_times = " + braces(times, lambda t: "{%d, %d, %d, %d}" % t))
    lines.append("alpha_scalar_moments = %d" % len(scalars))
    lines.append("alpha_moment_mapping = " + braces(scalars, lambda v: "%d" % v))
    lines.append("species_coeffs = " + braces([-3.5, -4.2], f))
    lines.append("moment_coeffs = " + braces(rng.normal(0.0, 2.0, len(scalars)), f))
    with open(out, "w") as fp:
        fp.write("\n".join(lines) + "\n")
    print("%s: %d basic moments, %d tape entries, %d scalar moments, %d moments" % (out, len(basic), len(times), len(scalars), count))


if __name__ == "__main__":
    main()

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
"""Small random n2p2 model (input.nn, scaling.data, weights.ZZZ.data) for the exaStamp n2p2 regression tests.

n2p2_test_model.py directory [seed]

Two elements (Ni, Cu), radial (2, 20), angular (3, 9, 21, 22) and weighted (12, 13, 23, 24, 25) symmetry functions,
polynomial cutoff, two hidden layers (the first one smaller for Cu, element_nodes_short in its n2p2 2.x form), min/max
scaling with centering, energy normalisation and per-element offsets. The scaling statistics are those of the symmetry
functions on a noisy fcc Cu/Ni crystal (a = 3.615 A), computed here with numpy. Random weights, not fitted: for
regression tests only.
"""

import os
import sys
import numpy as np

ELEMENTS = ["Ni", "Cu"]          # by atomic number, the n2p2 element order
Z = {"Ni": 28, "Cu": 29}
RC = 5.0


def symfuncs():
    """symmetry functions of each central element, as (type, e1, e2, params dict), in the n2p2 order"""
    out = {}
    for ec in ELEMENTS:
        s = []
        for e1 in ELEMENTS:
            for eta in (0.01, 0.1, 0.5):
                s.append((2, e1, None, dict(eta=eta, rs=0.0, rc=RC)))
        for e1 in ELEMENTS:
            for rl, sub in ((0.0, "p2"), (-RC, "p2a")):
                s.append((20, e1, None, dict(rl=rl, rc=RC, sub=sub)))
        pairs = [("Ni", "Ni"), ("Ni", "Cu"), ("Cu", "Cu")]
        for e1, e2 in pairs:
            for lam in (-1.0, 1.0):
                for zeta in (1.0, 4.0):
                    s.append((3, e1, e2, dict(eta=0.01, lam=lam, zeta=zeta, rc=RC, rs=0.0)))
        for e1, e2 in pairs:
            s.append((9, e1, e2, dict(eta=0.05, lam=1.0, zeta=2.0, rc=RC, rs=0.0)))
        for e1, e2 in pairs:
            s.append((21, e1, e2, dict(rl=0.0, rc=RC, al=0.0, ar=180.0, sub="p2")))
            s.append((22, e1, e2, dict(rl=0.0, rc=RC, al=60.0, ar=180.0, sub="p3")))
        # weighted: every neighbour, weight Z_j (Z_j Z_k)
        s.append((12, None, None, dict(eta=0.05, rs=0.0, rc=RC)))
        s.append((12, None, None, dict(eta=0.3, rs=2.5, rc=RC)))
        for lam in (-1.0, 1.0):
            s.append((13, None, None, dict(eta=0.01, rs=0.0, lam=lam, zeta=2.0, rc=RC)))
        s.append((23, None, None, dict(rl=-RC, rc=RC, sub="p2a")))
        s.append((24, None, None, dict(rl=0.0, rc=RC, al=0.0, ar=180.0, sub="p2")))
        s.append((25, None, None, dict(rl=0.0, rc=RC, al=60.0, ar=180.0, sub="p3")))
        # n2p2 order: type, then cutoff / radius / eta / rs / zeta / lambda / elements (exponential types), subtype /
        # elements / radii / angles (compact types); element index = position in ELEMENTS
        def key(f):
            t, e1, e2, p = f
            i1, i2 = (ELEMENTS.index(e1) if e1 else -1), (ELEMENTS.index(e2) if e2 else -1)
            if t < 20:
                return (t, 0, p["rc"], p["eta"], p["rs"], p.get("zeta", 0.0), p.get("lam", 0.0), i1, i2)
            return (t, 1, p["sub"], i1, i2, p["rc"], p["rl"], p.get("al", 0.0), p.get("ar", 0.0))
        out[ec] = sorted(s, key=key)
    return out


def poly(core, x):
    return {"p2": ((15.0 - 6.0 * x) * x - 10.0) * x ** 3 + 1.0, "p3": (x * (x * (20.0 * x - 70.0) + 84.0) - 35.0) * x ** 4 + 1.0}[core]


def compact(sub, lo, hi, x):
    a = np.abs((x - 0.5 * (lo + hi)) * 2.0 / (hi - lo))
    if sub.endswith("a"):
        a = (2.0 - a) * a
    return poly(sub[:2], a)


def fcut(r):   # cutoff_type 6 (poly2), alpha 0
    return poly("p2", r / RC)


def values(sf, pos, types, L):
    """symmetry function values of every atom (minimum image, cubic box L >= 2 rc)"""
    n = len(pos)
    G = []
    for i in range(n):
        d = pos - pos[i]
        d -= L * np.round(d / L)
        r = np.linalg.norm(d, axis=1)
        nb = [j for j in range(n) if j != i and r[j] < RC]
        g = []
        for t, e1, e2, p in sf[types[i]]:
            v = 0.0
            weighted = t in (12, 13, 23, 24, 25)
            if t in (2, 12, 20, 23):
                for j in nb:
                    if not weighted and types[j] != e1:
                        continue
                    w = Z[types[j]] if weighted else 1.0
                    v += w * (np.exp(-p["eta"] * (r[j] - p["rs"]) ** 2) * fcut(r[j]) if t in (2, 12) else (compact(p["sub"], p["rl"], p["rc"], r[j]) if p["rl"] < r[j] < p["rc"] else 0.0))
            else:
                for a, j in enumerate(nb):
                    for k in nb[a + 1:]:
                        if not weighted and not ((types[j] == e1 and types[k] == e2) or (types[j] == e2 and types[k] == e1)):
                            continue
                        w = Z[types[j]] * Z[types[k]] if weighted else 1.0
                        rj, rk = r[j], r[k]
                        rjk = np.linalg.norm(d[k] - d[j])
                        cs = np.dot(d[j], d[k]) / (rj * rk)
                        narrow = t in (3, 13, 21, 24)
                        if narrow and rjk >= RC:
                            continue
                        if t in (3, 9, 13):
                            P = 1.0 + p["lam"] * cs
                            if P <= 0.0:
                                continue
                            e = np.exp(-p["eta"] * ((rj - p["rs"]) ** 2 + (rk - p["rs"]) ** 2 + ((rjk - p["rs"]) ** 2 if narrow else 0.0)))
                            v += w * 2.0 ** (1.0 - p["zeta"]) * P ** p["zeta"] * e * fcut(rj) * fcut(rk) * (fcut(rjk) if narrow else 1.0)
                        else:
                            if cs <= -1.0 or cs >= 1.0:
                                continue
                            th = np.degrees(np.arccos(cs))
                            if th < p["al"] or th > p["ar"]:
                                continue
                            rad = compact(p["sub"], p["rl"], p["rc"], rj) * compact(p["sub"], p["rl"], p["rc"], rk)
                            if narrow:
                                rad *= compact(p["sub"], p["rl"], p["rc"], rjk) if rjk > p["rl"] else 0.0
                            v += w * rad * compact(p["sub"][:2], np.radians(p["al"]), np.radians(p["ar"]), np.radians(th))
            g.append(v)
        G.append(g)
    return G


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    out = sys.argv[1]
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 2026)
    os.makedirs(out, exist_ok=True)
    sf = symfuncs()
    nodes = [12, 12]
    nodes_el = {"Ni": [12, 12], "Cu": [10, 12]}
    with open(os.path.join(out, "input.nn"), "w") as f:
        f.write("# random n2p2 test model (exaStamp/scripts/python/n2p2_test_model.py)\n")
        f.write("number_of_elements 2\nelements %s\n" % " ".join(ELEMENTS))
        f.write("cutoff_type 6 0.0\nscale_symmetry_functions\ncenter_symmetry_functions\nscale_min_short 0.0\nscale_max_short 1.0\n")
        f.write("global_hidden_layers_short 2\nglobal_nodes_short %d %d\nglobal_activation_short t p l\n" % tuple(nodes))
        f.write("element_nodes_short Cu 1 10\n")
        f.write("mean_energy -4.2\nconv_energy 2.5\nconv_length 1.0\natom_energy Ni -0.3\natom_energy Cu 0.2\n")
        for ec in ELEMENTS:
            for t, e1, e2, p in sf[ec]:
                if t == 2:
                    f.write("symfunction_short %s 2 %s %g %g %g\n" % (ec, e1, p["eta"], p["rs"], p["rc"]))
                elif t in (3, 9):
                    f.write("symfunction_short %s %d %s %s %g %g %g %g\n" % (ec, t, e1, e2, p["eta"], p["lam"], p["zeta"], p["rc"]))
                elif t == 20:
                    f.write("symfunction_short %s 20 %s %g %g %s\n" % (ec, e1, p["rl"], p["rc"], p["sub"]))
                elif t == 12:
                    f.write("symfunction_short %s 12 %g %g %g\n" % (ec, p["eta"], p["rs"], p["rc"]))
                elif t == 13:
                    f.write("symfunction_short %s 13 %g %g %g %g %g\n" % (ec, p["eta"], p["rs"], p["lam"], p["zeta"], p["rc"]))
                elif t == 23:
                    f.write("symfunction_short %s 23 %g %g %s\n" % (ec, p["rl"], p["rc"], p["sub"]))
                elif t in (24, 25):
                    f.write("symfunction_short %s %d %g %g %g %g %s\n" % (ec, t, p["rl"], p["rc"], p["al"], p["ar"], p["sub"]))
                else:
                    f.write("symfunction_short %s %d %s %s %g %g %g %g %s\n" % (ec, t, e1, e2, p["rl"], p["rc"], p["al"], p["ar"], p["sub"]))
    # scaling statistics on a noisy fcc Cu/Ni crystal, 3x3x3 cells
    a, nc = 3.615, 3
    basis = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]]) * a
    btypes = ["Cu", "Ni", "Ni", "Cu"]
    pos, types = [], []
    for x in range(nc):
        for y in range(nc):
            for z in range(nc):
                for b, t in zip(basis, btypes):
                    pos.append(b + a * np.array([x, y, z]))
                    types.append(t)
    pos = np.array(pos) + rng.normal(0.0, 0.1, (len(pos), 3))
    G = values(sf, pos, types, nc * a)
    with open(os.path.join(out, "scaling.data"), "w") as f:
        f.write("# e_index sf_index sf_min sf_max sf_mean sf_sigma (fcc Cu/Ni, a = 3.615, noise 0.1)\n")
        for ie, ec in enumerate(ELEMENTS):
            g = np.array([G[i] for i in range(len(types)) if types[i] == ec])
            for s in range(g.shape[1]):
                lo, hi, mean, sig = g[:, s].min(), g[:, s].max(), g[:, s].mean(), g[:, s].std()
                pad = 0.1 * (hi - lo) + 1e-3 * (abs(hi) + 1e-3)
                f.write("%d %d %.16e %.16e %.16e %.16e\n" % (ie + 1, s + 1, lo - pad, hi + pad, mean, sig + 1e-12))
    for ec in ELEMENTS:
        sizes = [len(sf[ec])] + nodes_el[ec] + [1]
        idx = 0
        with open(os.path.join(out, "weights.%03d.data" % Z[ec]), "w") as f:
            f.write("# connection t index l_s n_s l_e n_e (random, n2p2_test_model.py)\n")
            for l in range(len(sizes) - 1):
                for ns in range(sizes[l]):
                    for ne in range(sizes[l + 1]):
                        idx += 1
                        f.write("%.16e a %d %d %d %d %d\n" % (rng.normal(0.0, 1.0 / np.sqrt(sizes[l])), idx, l, ns + 1, l + 1, ne + 1))
                for ne in range(sizes[l + 1]):
                    idx += 1
                    f.write("%.16e b %d %d %d\n" % (rng.normal(0.0, 0.1), idx, l + 1, ne + 1))
    print("%s: %d symmetry functions per element, networks %s" % (out, len(sf["Ni"]), ", ".join("%s %s" % (e, "-".join(map(str, [len(sf[e])] + nodes_el[e] + [1]))) for e in ELEMENTS)))


if __name__ == "__main__":
    main()

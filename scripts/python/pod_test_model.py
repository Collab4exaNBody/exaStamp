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
"""Small random POD model (LAMMPS pair_style pod parameter + coefficient files) for the exaStamp POD regression tests.

pod_test_model.py prefix [seed]   -> prefix_param.pod, prefix_coefficients.pod

Two elements (Ta, W), two-, three- and four-body descriptors, the three cross products (five-, six- and seven-body
descriptors of the parameter file) and two environment clusters (random projection matrix and centroids). Random
coefficients scaled down with the order of the descriptors, not fitted: for regression tests only.
"""

import sys
import numpy as np

PARAMS = dict(rin=1.0, rcut=5.0, number_of_environment_clusters=2, number_of_principal_components=2,
              bessel_polynomial_degree=3, inverse_polynomial_degree=6,
              twobody_number_radial_basis_functions=6, threebody_number_radial_basis_functions=5,
              threebody_angular_degree=4, fourbody_number_radial_basis_functions=3, fourbody_angular_degree=3,
              fivebody_number_radial_basis_functions=2, fivebody_angular_degree=2,
              sixbody_number_radial_basis_functions=2, sixbody_angular_degree=1,
              sevenbody_number_radial_basis_functions=1, sevenbody_angular_degree=1)
SPECIES = ["Ta", "W"]
N_ANGULAR_4B = [1, 2, 4, 7, 11, 16, 23]                                     # four-body angular functions up to degree P
ANGULAR_DEGREE_4B = [0, 1, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6]   # their degrees


def cross_count(ang_degree1, n_ang1, n_rad1, n_elem_comb1, ang_degree2, n_ang2, n_rad2, n_elem_comb2, pmax, n_rad_max):
    """number of products of two descriptors kept by the cross-descriptor rule"""
    n = 0
    for i1 in range(n_elem_comb1):
        for j1 in range(n_rad1):
            for k1 in range(n_ang1):
                m1 = k1 + j1 * n_ang1
                for i2 in range(n_elem_comb2):
                    for j2 in range(n_rad2):
                        for k2 in range(n_ang2):
                            m2 = k2 + j2 * n_ang2
                            if m2 >= m1 and i2 >= i1 and ang_degree1[k1] + ang_degree2[k2] <= pmax and j1 + j2 < n_rad_max:
                                n += 1
    return n


def sizes(p, ne):
    n_ang3 = p["threebody_angular_degree"] + 1
    n_ang4 = N_ANGULAR_4B[p["fourbody_angular_degree"]]
    n_rad3, n_rad4 = p["threebody_number_radial_basis_functions"], p["fourbody_number_radial_basis_functions"]
    e3, e4 = ne * (ne + 1) // 2, ne * (ne + 1) * (ne + 2) // 6
    ang_degree3 = list(range(13))
    blocks = [("2", p["twobody_number_radial_basis_functions"] * ne), ("3", n_ang3 * n_rad3 * e3), ("4", n_ang4 * n_rad4 * e4)]
    blocks.append(("33", cross_count(ang_degree3, n_ang3, n_rad3, e3, ang_degree3, n_ang3, n_rad3, e3,
                                     p["fivebody_angular_degree"], p["fivebody_number_radial_basis_functions"])
                   if p["fivebody_number_radial_basis_functions"] > 0 else 0))
    blocks.append(("34", cross_count(ang_degree3, n_ang3, n_rad3, e3, ANGULAR_DEGREE_4B, n_ang4, n_rad4, e4,
                                     p["sixbody_angular_degree"], p["sixbody_number_radial_basis_functions"])
                   if p["sixbody_number_radial_basis_functions"] > 0 else 0))
    blocks.append(("44", cross_count(ANGULAR_DEGREE_4B, n_ang4, n_rad4, e4, ANGULAR_DEGREE_4B, n_ang4, n_rad4, e4,
                                     p["sevenbody_angular_degree"], p["sevenbody_number_radial_basis_functions"])
                   if p["sevenbody_number_radial_basis_functions"] > 0 else 0))
    return blocks


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    prefix = sys.argv[1]
    rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 2026)
    ne = len(SPECIES)
    with open(prefix + "_param.pod", "w") as f:
        f.write("# random POD test model (exaStamp/scripts/python/pod_test_model.py)\n")
        f.write("species " + " ".join(SPECIES) + "\n")
        f.write("pbc 1 1 1\n")
        for k, v in PARAMS.items():
            f.write("%s %s\n" % (k, v))
    blocks = sizes(PARAMS, ne)
    n_desc = sum(n for _, n in blocks)
    n_clusters, n_components = PARAMS["number_of_environment_clusters"], PARAMS["number_of_principal_components"]
    # descriptor magnitudes grow with the body order: smaller coefficients for the higher orders
    scale = {"2": 1e-1, "3": 1e-3, "4": 1e-5, "33": 1e-7, "34": 1e-9, "44": 1e-11}
    coef = []
    for e in range(ne):
        coef.append(-4.0 - 0.5 * e)                                  # one-body energy
        for k in range(n_clusters):
            for name, n in blocks:
                coef.extend(rng.normal(0.0, scale[name], n))
    sm = np.concatenate([np.full(n, scale[name]) for name, n in blocks])      # per-descriptor scale
    proj = rng.normal(0.0, 1.0, n_components * n_desc * ne) * np.tile(np.repeat(sm, n_components), ne)   # [k + n_components*m + n_components*n_desc*e]
    centroids = rng.normal(0.0, 1.0, n_components * n_clusters * ne)
    with open(prefix + "_coefficients.pod", "w") as f:
        f.write("model_coefficients: %d %d %d\n" % (len(coef), len(proj), len(centroids)))
        for v in list(coef) + list(proj) + list(centroids):
            f.write("%.16e\n" % v)
    print("%s: descriptors %d (%s), %d coefficients" % (prefix, n_desc, ", ".join("%s:%d" % b for b in blocks), len(coef)))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Time per step without the start-up, from the logs of a short and a long run of the same input, and check of the physics.

  time_per_step.py <force field> <short log> <long log>

ms/step = (md_loop of the long run - md_loop of the short run) / difference of steps.
Prints: atoms, ms/step, million atom-steps per second. Fails if an atom is lost, if the potential energy of step 0 is not the
reference, or if the total energy changes too much during the long run."""
import re, sys
# potential energy of step 0 (eV/atom), tolerance, largest change of the total energy (eV/atom)
REF = {'lj_Ar': (-6.5377197821e-02, 1e-7, 1e-4), 'sw_Si': (-4.3366, 1e-7, 3e-4), 'eam_Cu': (-3.54, 1e-7, 1.5e-3), 'meam_Ni': (-4.45, 1e-7, 1e-4), 'rebo_CH': (-4.2456708002, 1e-7, 1e-3),
       'reaxff_HNS': (-4.9122134767, 3e-6, 5e-4), 'uo2_EAM_PPPM': (-13.55876, 5e-4, 3e-3), 'snap_W': (-11.02832461, 2.5e-8, 1e-5)}   # uo2: depends a little on the PPPM mesh
def read(log):
    rows, loop = {}, None
    for l in open(log, errors='replace'):
        w = l.split()
        if len(w) > 5 and re.fullmatch(r'\d+', w[0]) and re.fullmatch(r'[\d.]+e[+-]\d+', w[1]) and re.fullmatch(r'\d+', w[2]):
            e = [float(x) for x in w[3:] if re.fullmatch(r'-\d\.\d+e[+-]\d+', x)]      # negative values: total then potential energy
            if len(e) >= 2: rows[int(w[0])] = (int(w[2]), e[0], e[1])
        elif w[:1] == ['md_loop'] and loop is None: loop = float(w[2])
    if len(rows) < 2 or loop is None: sys.exit(f'{log}: run not finished')
    return rows, loop
if len(sys.argv) != 4 or sys.argv[1] not in REF: sys.exit(__doc__)
e0, tol, drift = REF[sys.argv[1]]
(a, ta), (b, tb) = read(sys.argv[2]), read(sys.argv[3])
first, last = min(b), max(b); n = b[first][0]
if any(r[0] != n for r in list(a.values()) + list(b.values())): sys.exit('WRONG: number of atoms not constant')
for r in (a, b):
    if abs(r[0][2] - e0) > tol: sys.exit(f'WRONG: potential energy of step 0 is {r[0][2]:.10e} eV/atom instead of {e0:.10e}')
if abs(b[last][1] - b[first][1]) > drift: sys.exit(f'WRONG: total energy from {b[first][1]:.10e} to {b[last][1]:.10e} eV/atom')
t = (tb - ta) / (last - max(a))
print(f'{sys.argv[1]} {n} atoms {t:.4f} ms/step {n/t/1000:.2f} Matom-steps/s')

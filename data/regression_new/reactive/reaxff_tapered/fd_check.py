"""Finite-difference check of the ReaxFF forces: F = -dE/dx by central differences, for random atoms.
usage: python3 fd_check.py base.msp config.xyz "reaxff_init options" [natoms] [h]
FD_SPECIES=H in the environment restricts the atoms to one species, FD_ATOMS=3,17 selects atoms (0-based).
e.g.   python3 fd_check.py ../reaxff_rdx/forces_fixedq.msp ../reaxff_rdx/rdx27.xyz "tapered: true, taper_bo: 100" 8 1e-4"""
import os, sys, random, math
import singlepoint as sp

base, xyz, opts = sys.argv[1], sys.argv[2], sys.argv[3]
nat = int(sys.argv[4]) if len(sys.argv) > 4 else 8
h = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-4
lat, atoms = sp.read_xyz(xyz)
E0, F0 = sp.single_point(base, lat, atoms, opts, threads=4)
random.seed(1)
only = os.environ.get('FD_SPECIES')        # e.g. FD_SPECIES=H: only atoms of that species
pool = [k for k, (s, x) in enumerate(atoms) if only is None or s == only]
sel = [int(a) for a in os.environ['FD_ATOMS'].split(',')] if os.environ.get('FD_ATOMS') else random.sample(pool, nat)
jobs = []
for a in sel:
    for d in range(3):
        for sgn in (1, -1):
            at = [(s, list(x)) for s, x in atoms]
            at[a][1][d] += sgn * h
            jobs.append((lat, at))
res = sp.many(base, jobs, opts)
worst = 0.0; fmax = 0.0
print('# atom dir   F_analytic       F_fd            diff')
for n, a in enumerate(sel):
    for d in range(3):
        ep, em = res[6 * n + 2 * d][0], res[6 * n + 2 * d + 1][0]
        ffd = -(ep - em) / (2 * h)
        fa = F0[a][d]
        worst = max(worst, abs(fa - ffd)); fmax = max(fmax, abs(fa))
        print('%5d %d %15.6f %15.6f %12.3e' % (a, d, fa, ffd, fa - ffd))
print('options [%s]: E0 = %.8f kcal/mol, max |F - F_fd| = %.3e kcal/mol/ang (max |F| %.1f)' % (opts, E0, worst, fmax))

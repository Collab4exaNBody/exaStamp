"""Parity of tapered vs standard ReaxFF: energies and forces of a set of configurations (single points).
usage: python parity_plot.py out_prefix snapshot.xyz [snapshot.xyz ...]
Variants: standard, tapered (paper), tapered + taper_products. Writes <out_prefix>.npz (data) and <out_prefix>.png."""
import sys, glob, os
import numpy as np
import singlepoint as sp

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'singlepoint_qeq.msp')
VARIANTS = [('standard', ''), ('tapered', 'tapered: true'), ('tapered, taper_products', 'tapered: true, taper_products: true')]

out = sys.argv[1]
files = sorted(sum((glob.glob(a) for a in sys.argv[2:]), []))
confs = [sp.read_xyz(f) for f in files]
nat = len(confs[0][1])
workers = int(os.environ.get('SP_WORKERS', '4')); threads = int(os.environ.get('SP_THREADS', '2'))
E, F = {}, {}
for name, opts in VARIANTS:
    res = sp.many(BASE, confs, opts, workers=workers, threads=threads)
    E[name] = np.array([r[0] for r in res]) / nat                                   # kcal/mol/atom
    F[name] = np.array([[r[1][i] for i in sorted(r[1])] for r in res]).reshape(-1)   # kcal/mol/ang
    print('%-26s done (%d configurations)' % (name, len(res)), flush=True)
np.savez(out + '.npz', files=np.array(files), **{'E_' + k: v for k, v in E.items()}, **{'F_' + k: v for k, v in F.items()})

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 2, figsize=(11, 10))
cols = {'tapered': '#1f77b4', 'tapered, taper_products': '#d62728'}
e0, f0 = E['standard'], F['standard']
lines = []
for name in ('tapered', 'tapered, taper_products'):
    de, df = E[name] - e0, F[name] - f0
    st = '%s: dE/atom rms %.2e max %.2e | dF rms %.2e max %.2e kcal/mol/ang (|F| rms %.1f)' % (
        name, np.sqrt(np.mean(de**2)), np.abs(de).max(), np.sqrt(np.mean(df**2)), np.abs(df).max(), np.sqrt(np.mean(f0**2)))
    print(st); lines.append(st)
    ax[0, 0].plot(e0, E[name], 'o', ms=4, mfc='none', color=cols[name], label=name)
    ax[0, 1].plot(np.arange(len(e0)), de, 'o-', ms=3, color=cols[name], label=name)
    ax[1, 0].plot(f0, F[name], '.', ms=1, alpha=0.3, color=cols[name], label=name)
    ax[1, 1].hist(np.abs(df) + 1e-12, bins=np.logspace(-12, 2, 85), histtype='step', color=cols[name], label=name)
lo, hi = e0.min(), e0.max(); ax[0, 0].plot([lo, hi], [lo, hi], 'k-', lw=0.6)
ax[0, 0].set_xlabel('E standard (kcal/mol/atom)'); ax[0, 0].set_ylabel('E tapered (kcal/mol/atom)'); ax[0, 0].legend()
ax[0, 1].set_xlabel('configuration (time order)'); ax[0, 1].set_ylabel('E tapered - E standard (kcal/mol/atom)'); ax[0, 1].axhline(0, color='k', lw=0.6)
lo, hi = f0.min(), f0.max(); ax[1, 0].plot([lo, hi], [lo, hi], 'k-', lw=0.6)
ax[1, 0].set_xlabel('F standard (kcal/mol/ang)'); ax[1, 0].set_ylabel('F tapered (kcal/mol/ang)')
ax[1, 1].set_xscale('log'); ax[1, 1].set_yscale('log'); ax[1, 1].set_xlabel('|F tapered - F standard| per component (kcal/mol/ang)'); ax[1, 1].set_ylabel('count'); ax[1, 1].legend()
fig.suptitle('Tapered vs standard ReaxFF, %d configurations x %d atoms\n' % (len(files), nat) + '\n'.join(lines), fontsize=8)
fig.tight_layout(); fig.savefig(out + '.png', dpi=130)

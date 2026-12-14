"""Energy conservation of NVE runs (thermodynamic_state.csv of exaStamp): total energy drift, temperature, NMF
concentrations. usage: python plot_nve.py out.png label:run_dir [label:run_dir ...]
Drift: least-squares slope of E_tot(t) (kcal/mol/ps for the whole system, as Furman & Wales Table 2) and
(<dE^2>/<dKE^2>)^1/2 (fluctuations of the total energy relative to those of the kinetic energy)."""
import sys, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

EV = 23.060548  # kcal/mol per eV


def load(d):
    rows = [l.split() for l in open(os.path.join(d, 'thermodynamic_state.csv')) if l.strip() and l.split()[0].isdigit()]
    a = np.array([[float(x) for x in r[:2] + r[3:7]] for r in rows])  # step, t, Etot, Ekin, Epot (eV/atom), T
    n = int(rows[0][2])
    return a[:, 1], a[:, 2] * EV * n, a[:, 3] * EV * n, a[:, 5], n   # t (ps), Etot, Ekin (kcal/mol), T


out = sys.argv[1]
runs = [a.split(':', 1) for a in sys.argv[2:]]
fig, ax = plt.subplots(3, 1, figsize=(9, 11), sharex=True)
txt = []
for k, (label, d) in enumerate(runs):
    t, E, K, T, n = load(d)
    dE = E - E[0]
    slope = np.polyfit(t, E, 1)[0]
    ratio = np.sqrt(np.var(E) / np.var(K))
    s = '%-28s drift %+8.3f kcal/mol/ps  |Emax-E0| %7.2f kcal/mol  (<dE2>/<dKE2>)^1/2 %.2f %%  (%d atoms, %.1f ps)' % (
        label, slope, np.abs(dE).max(), 100 * ratio, n, t[-1])
    print(s); txt.append(s)
    ax[0].plot(t, dE, lw=1, label=label)
    ax[1].plot(t, T, lw=0.8, label=label)
    c = os.path.join(d, 'rdx_concentrations_3comp.dat')
    if os.path.exists(c):
        C = np.loadtxt(c)
        for j in range(1, C.shape[1]):
            ax[2].plot(C[:, 0], C[:, j], lw=1, color='C%d' % k, ls=['-', '--', ':'][(j - 1) % 3], label='%s C%d' % (label, j))
ax[0].set_ylabel('E_tot - E_tot(0) (kcal/mol)'); ax[0].legend(fontsize=8); ax[0].axhline(0, color='k', lw=0.5)
ax[1].set_ylabel('T (K)')
ax[2].set_ylabel('NMF concentration (3 comp.)'); ax[2].set_xlabel('t (ps)'); ax[2].legend(fontsize=6, ncol=2)
fig.suptitle('\n'.join(txt), fontsize=7, family='monospace')
fig.tight_layout(); fig.savefig(out, dpi=130)

# Compares exaStamp per-atom forces/energies (write_xyz, kcal/mol) with a LAMMPS dump (id type x y z q fx fy fz c_pe).
# exaStamp ids are 0-based LAMMPS id - 1 (read order). usage: python3 -I compare_forces.py lammps.dump exastamp.xyz
import sys, math
L = open(sys.argv[1]).read().split('\n')
ia = [k for k, l in enumerate(L) if l.startswith('ITEM: ATOMS')][0]
cols = L[ia].split()[2:]; c = {n: k for k, n in enumerate(cols)}
ref = {}
for l in L[ia+1:]:
    w = l.split()
    if len(w) < len(cols): continue
    ref[int(w[c['id']])] = ([float(w[c[a]]) for a in ('fx','fy','fz')], float(w[c['c_pe']]), float(w[c['q']]))
X = open(sys.argv[2]).read().split('\n')
n = int(X[0]); props = X[1].split('Properties=')[1].split()[0].split(':')
off = {}; k = 0
for t in range(0, len(props), 3):
    off[props[t]] = k; k += int(props[t+2])
maxdq = 0.0; qsum = 0.0; maxdf = 0.0; maxrel = 0.0; sumf2 = 0.0; esum = 0.0; eref = 0.0; maxde = 0.0
for l in X[2:2+n]:
    w = l.split()
    i = int(w[off['id']]) + 1
    f = [float(w[off['force']+d]) for d in range(3)]
    e = float(w[off['ep']])
    fr, er, qr = ref[i]
    if 'charge' in off:
        qx = float(w[off['charge']]); maxdq = max(maxdq, abs(qx-qr)); qsum += qx
    df = math.sqrt(sum((a-b)**2 for a, b in zip(f, fr)))
    maxdf = max(maxdf, df); sumf2 += sum(b*b for b in fr)
    maxrel = max(maxrel, df / max(1.0, math.sqrt(sum(b*b for b in fr))))
    esum += e; eref += er; maxde = max(maxde, abs(e-er))
print(f"atoms {n}  max|df| {maxdf:.3e} kcal/mol/ang  max rel {maxrel:.3e}  rms|f| {math.sqrt(sumf2/n):.3e}")
print(f"sum ep exaStamp {esum:.10f}  LAMMPS {eref:.10f}  max per-atom |de| {maxde:.3e}")
if 'charge' in off:
    print(f"max per-atom |dq| {maxdq:.3e} e  total charge exaStamp {qsum:.3e}")

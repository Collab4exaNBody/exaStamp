# LAMMPS dump (sorted by id, orthogonal box from 0) -> extended xyz in id order (exaStamp ids = LAMMPS id - 1)
# usage: python3 -I dump_to_xyz.py forces_lammps.dump out.xyz [type names...]
import sys
L = open(sys.argv[1]).read().split('\n')
names = sys.argv[3:] or ['H', 'C']
ib = [k for k, l in enumerate(L) if l.startswith('ITEM: BOX')][0]
lo_hi = [list(map(float, L[ib+1+d].split()[:2])) for d in range(3)]
ia = [k for k, l in enumerate(L) if l.startswith('ITEM: ATOMS')][0]
cols = L[ia].split()[2:]; c = {n: k for k, n in enumerate(cols)}
rows = [l.split() for l in L[ia+1:] if len(l.split()) >= len(cols)]
rows.sort(key=lambda w: int(w[c['id']]))
a = [h - l for l, h in lo_hi]
with open(sys.argv[2], 'w') as f:
    f.write('%d\nLattice="%.12f 0 0 0 %.12f 0 0 0 %.12f" Properties=species:S:1:pos:R:3\n' % (len(rows), a[0], a[1], a[2]))
    for w in rows:
        f.write('%s %s %s %s\n' % (names[int(w[c['type']])-1], *(repr(float(w[c[x]]) - lo_hi[d][0]) for d, x in enumerate('xyz'))))

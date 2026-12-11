# Converts a LAMMPS custom dump (id type x y z ...) into the extended xyz read by exaStamp
# (read_xyz_file_with_xform), positions shifted so that the box starts at 0.
# usage: python3 -I dump_to_xyz.py rdx27.dump out.xyz C H O N
import sys
dump, out, names = sys.argv[1], sys.argv[2], sys.argv[3:]
lines = open(dump).read().split('\n')
n = int(lines[lines.index('ITEM: NUMBER OF ATOMS') + 1])
ib = [k for k, l in enumerate(lines) if l.startswith('ITEM: BOX BOUNDS')][0]
lo, hi = zip(*[map(float, lines[ib + 1 + d].split()[:2]) for d in range(3)])
ia = [k for k, l in enumerate(lines) if l.startswith('ITEM: ATOMS')][0]
cols = lines[ia].split()[2:]
c = {name: k for k, name in enumerate(cols)}
with open(out, 'w') as f:
    L = [h - l for l, h in zip(lo, hi)]
    f.write(f"{n}\nLattice=\"{L[0]:.10f} 0. 0. 0. {L[1]:.10f} 0. 0. 0. {L[2]:.10f}\"\n")
    for l in lines[ia + 1: ia + 1 + n]:
        w = l.split()
        t = int(w[c['type']])
        x = [float(w[c[a]]) - lo[d] for d, a in enumerate('xyz')]
        f.write(f"{names[t-1]} {x[0]:.14f} {x[1]:.14f} {x[2]:.14f}\n")

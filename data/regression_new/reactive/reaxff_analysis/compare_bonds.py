"""Compare two fix reaxff/bonds dumps (first frame of each), atom by atom (neighbour order ignored).
usage: python3 -I compare_bonds.py ref.reaxc test.reaxc"""
import sys

def first_frame(path):
    atoms, inframe = {}, False
    for line in open(path):
        if line.startswith('# Timestep'):
            if inframe: break
            inframe = True
            continue
        if line.startswith('#') or not line.strip():
            continue
        w = line.split()
        aid, typ, nb = int(w[0]), int(w[1]), int(w[2])
        ids = [int(x) for x in w[3:3 + nb]]
        bos = [float(x) for x in w[4 + nb:4 + 2 * nb]]
        abo, nlp, q = (float(x) for x in w[4 + 2 * nb:7 + 2 * nb])
        atoms[aid] = (typ, dict(zip(ids, bos)), abo, nlp, q)
    return atoms

ref, test = first_frame(sys.argv[1]), first_frame(sys.argv[2])
nbad = 0; dmax = {'bo': 0.0, 'abo': 0.0, 'nlp': 0.0, 'q': 0.0}; borderline = 0
for aid, (t, b, abo, nlp, q) in ref.items():
    t2, b2, abo2, nlp2, q2 = test[aid]
    if t != t2: nbad += 1; continue
    if set(b) != set(b2):
        # a bond on one side only is acceptable only at the cutoff (0.3 printed as 0.300/0.301)
        diff = set(b) ^ set(b2)
        if all(abs(b.get(j, b2.get(j)) - 0.3) <= 0.0015 for j in diff): borderline += 1
        else: nbad += 1; print('bonds differ for atom', aid, sorted(b.items()), sorted(b2.items()))
    for j in set(b) & set(b2): dmax['bo'] = max(dmax['bo'], abs(b[j] - b2[j]))
    dmax['abo'] = max(dmax['abo'], abs(abo - abo2)); dmax['nlp'] = max(dmax['nlp'], abs(nlp - nlp2)); dmax['q'] = max(dmax['q'], abs(q - q2))
print('atoms %d/%d, mismatches %d, bonds at the cutoff %d, max diffs %s' % (len(test), len(ref), nbad, borderline,
      ' '.join('%s=%.3g' % kv for kv in dmax.items())))
sys.exit(1 if nbad or len(test) != len(ref) else 0)

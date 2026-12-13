"""Single-point ReaxFF energies and forces with exaStamp, for the tapered ReaxFF validation.

A base msp (e.g. ../reaxff_rdx/forces_fixedq.msp: species, reaxff_init, compute_force, write_xyz of id/type/force/ep)
is patched for each evaluation: options appended to reaxff_init, positions from a given extended xyz, output to a
temporary directory. Energies are the sum of the per-atom energies (kcal/mol), forces in kcal/mol/ang, by id.
"""
import os, re, shutil, subprocess, tempfile, concurrent.futures as cf

# exaStamp launcher: $EXASTAMP, else exaStamp in the PATH (e.g. the wrapper of a build directory)
EXASTAMP = os.environ.get('EXASTAMP') or shutil.which('exaStamp')


def read_xyz(path):
    L = open(path).read().split('\n')
    n = int(L[0])
    m = re.search(r'Lattice="[^"]*"', L[1])
    lat = m.group(0) if m else L[1]
    atoms = [(w[0], [float(x) for x in w[1:4]]) for w in (l.split() for l in L[2:2 + n])]
    return lat, atoms


def write_xyz(path, lat, atoms):
    with open(path, 'w') as f:
        f.write('%d\n%s\n' % (len(atoms), lat))
        for s, x in atoms:
            f.write('%s %.14f %.14f %.14f\n' % (s, x[0], x[1], x[2]))


def read_output(path):
    X = open(path).read().split('\n')
    n = int(X[0])
    props = X[1].split('Properties=')[1].split()[0].split(':')
    off, k = {}, 0
    for t in range(0, len(props), 3):
        off[props[t]] = k
        k += int(props[t + 2])
    E, F = 0.0, {}
    for l in X[2:2 + n]:
        w = l.split()
        F[int(w[off['id']])] = [float(w[off['force'] + d]) for d in range(3)]
        E += float(w[off['ep']])
    return E, F


def make_msp(base, xyz, out, opts):
    d = os.path.dirname(os.path.abspath(base))
    s = open(base).read()
    s = re.sub(r'reaxff_init: \{ file: (\S+?) \}', lambda m: 'reaxff_init: { file: %s%s }' % (os.path.join(d, m.group(1)), (', ' + opts) if opts else ''), s)
    s = re.sub(r'(read_xyz_file_with_xform:\s*\n\s*filename:) \S+', r'\1 ' + xyz, s)
    s = re.sub(r'write_xyz: \{ filename: \S+,', 'write_xyz: { filename: %s,' % out, s)
    s = s.replace(': { print_energies: true }', '')
    s = re.sub(r'(qeq_reaxff: \{ param_file: )(\S+?),', lambda m: m.group(1) + os.path.join(d, m.group(2)) + ',', s)
    return s


def single_point(base, lat, atoms, opts='', threads=2):
    if not EXASTAMP:
        raise RuntimeError('exaStamp not found: set EXASTAMP to the exaStamp launcher or put it in the PATH')
    with tempfile.TemporaryDirectory(dir=os.environ.get('SP_TMP')) as td:
        xyz, out, msp = (os.path.join(td, f) for f in ('in.xyz', 'out.xyz', 'run.msp'))
        write_xyz(xyz, lat, atoms)
        open(msp, 'w').write(make_msp(base, xyz, out, opts))
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        r = subprocess.run([EXASTAMP, msp], cwd=td, env=env, capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(out):
            raise RuntimeError('exaStamp failed:\n' + r.stdout[-3000:] + r.stderr[-2000:])
        return read_output(out)


def many(base, jobs, opts='', workers=6, threads=2):
    """jobs: list of (lat, atoms); returns [(E, F)] in order"""
    with cf.ThreadPoolExecutor(workers) as ex:
        return list(ex.map(lambda j: single_point(base, j[0], j[1], opts, threads), jobs))

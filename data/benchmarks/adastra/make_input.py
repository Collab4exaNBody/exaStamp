#!/usr/bin/env python3
"""Input file of a force field benchmark, for any size.

  make_input.py mi250x|mi300a <force field> <atoms> [--cells h|n|b] [-o file]

machine     : sets the cells of the grid, the fastest ones measured on this GPU
force field : lj_Ar, sw_Si, eam_Cu, meam_Ni, rebo_CH, reaxff_HNS, uo2_EAM_PPPM, snap_W
atoms       : wanted number of atoms, e.g. 262144, 256K, 2M (K = 1000). The closest size is used: a small box doubled n
              times, each time along its shortest side. The boxes are cubes or 1x1x2, 1x2x2 boxes.
--cells     : other cells, h (small), n (medium) or b (large): same physics, different speed
-o          : default <force field>/<force field>_<machine>_<atoms>.msp. The file finds its common part by a relative path.
"""
import argparse, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
FCC = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]
DIAMOND = FCC + [(.25, .25, .25), (.25, .75, .75), (.75, .25, .75), (.75, .75, .25)]
PE = [(0.289357,0.315565,0.0), (0.26037,0.529109,0.0), (0.433969,0.294645,0.0), (0.210643,0.184435,0.5), (0.066031,0.205355,0.5), (0.23963,0.970891,0.5),
      (0.789357,0.684435,0.0), (0.933969,0.705355,0.0), (0.76037,0.470891,0.0), (0.710643,0.815565,0.5), (0.73963,0.029109,0.5), (0.566031,0.794645,0.5)]

# unit cell (ang), unit cells of the smallest box, its size, cells of the grid in the smallest box, temperature, types, positions
def cubic(a, n, cells, T, types, pos): return dict(unit=(a,)*3, start=(n,)*3, box=(n*a,)*3, cells={k: (c,)*3 for k, c in cells.items()}, T=T, types=types, pos=pos)
FF = {
  'lj_Ar':        cubic(5.719025031657437, 6, dict(h=3, n=2, b=1.5), 172.512, ['Ar']*4, FCC),     # b: 4 unit cells, from 55K atoms on
  'sw_Si':        cubic(5.431, 8, dict(h=8, n=4), 1000, ['Si']*8, DIAMOND),
  'eam_Cu':       cubic(3.615, 12, dict(h=6, n=4, b=3), 1600, ['Cu']*4, FCC),
  'meam_Ni':      cubic(3.52, 8, dict(h=5, n=4), 300, ['Ni']*4, FCC),
  'snap_W':       cubic(3.1803, 10, dict(n=5), 800, ['W']*2, [(0, 0, 0), (.5, .5, .5)]),
  'uo2_EAM_PPPM': cubic(5.47, 8, dict(h=6, n=4, b=3), 2000, ['U']*4 + ['O']*8, FCC + [(x, y, z) for x in (.25, .75) for y in (.25, .75) for z in (.25, .75)]),
  'rebo_CH':      dict(unit=(7.5, 5.0, 2.5), start=(2, 3, 12), box=(15.0, 15.0, 30.0), cells=dict(h=(3, 3, 6), n=(2, 2, 4), b=(1, 1, 2)), T=300,
                       types='C H H C H H C H H C H H'.split(), pos=PE),
  'reaxff_HNS':   dict(unit=(22.0, 11.0, 44.0/3), start=(2, 4, 3), box=(44.0,)*3, cells=dict(h=(8,)*3, n=(6,)*3, b=(3,)*3), T=300),
}
# fastest cells of each machine, full node, campaign of 2026-12-28 (n: not in the list). eam_Cu on mi300a: n is faster on small systems
CELLS = {'mi300a': {'eam_Cu': 'b', 'rebo_CH': 'b', 'reaxff_HNS': 'b', 'uo2_EAM_PPPM': 'b'},
         'mi250x': {'lj_Ar': 'b', 'meam_Ni': 'h', 'rebo_CH': 'h', 'reaxff_HNS': 'h', 'uo2_EAM_PPPM': 'h'}}
EXTRA = {'uo2_EAM_PPPM': '  - copy_charge_species_to_particle\n  - sum_charges\n  - coulombic_pppm_init\n'}

def hns(p):
    """HNS is monoclinic: the crystal is made in an orthogonal box, then given its tilted cell, reduced coordinates kept."""
    L = open(HERE + '/reaxff_HNS/hns_1x1x1.xyz').read().split('\n')
    H = [float(x) for x in L[1].split('"')[1].split()]                 # vectors a, b, c
    ax, by, cx, cz = H[0], H[4], H[6], H[8]
    assert H[1] == H[2] == H[3] == H[5] == H[7] == 0
    p['types'], p['pos'] = [], []
    for l in L[2:2+int(L[0])]:
        s, x, y, z = l.split()[:4]; x, y, w = float(x), float(y), float(z)/cz
        p['types'].append(s); p['pos'].append(((x - w*cx)/ax % 1.0, y/by % 1.0, w % 1.0))
    u = p['unit']
    xform = [[ax/u[0], 0.0, cx/u[2]], [0.0, by/u[1], 0.0], [0.0, 0.0, cz/u[2]]]
    return '  - domain_set_xform:\n      xform: [ %s ]\n  - copy_charge_species_to_particle\n' % ', '.join('[ %r, %r, %r ]' % tuple(r) for r in xform)

def number(s):
    s = s.upper(); m = {'K': 1e3, 'M': 1e6}.get(s[-1], 1)
    return float(s[:-1] if m > 1 else s) * m

def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('machine', choices=sorted(CELLS)); a.add_argument('ff', choices=sorted(FF)); a.add_argument('atoms', type=number); a.add_argument('--cells', choices='hnb'); a.add_argument('-o', '--output')
    o = a.parse_args(); ff = o.ff; p = FF[ff]; cell = o.cells or CELLS[o.machine].get(ff, 'n')
    if cell not in p['cells']: a.error(f'{ff}: cells {", ".join(p["cells"])} only')
    extra = hns(p) if ff == 'reaxff_HNS' else EXTRA.get(ff, '')
    smallest = len(p['types']) * p['start'][0] * p['start'][1] * p['start'][2]
    doublings = max(0, round(math.log2(o.atoms / smallest)))
    m = [1, 1, 1]
    for _ in range(doublings):
        i = min((2, 1, 0), key=lambda d: round(p['box'][d]*m[d], 6)); m[i] *= 2
    atoms = smallest * 2**doublings
    L = [p['box'][d]*m[d] for d in range(3)]
    n = [p['cells'][cell][d]*m[d] for d in range(3)]
    if not o.cells and any(x != int(x) for x in n): cell = 'n'; n = [p['cells'][cell][d]*m[d] for d in range(3)]     # box too small for these cells
    if any(x != int(x) for x in n): a.error(f'{ff}: cells {cell} need a larger box')
    n = [int(x) for x in n]; size = L[0]/n[0]
    assert all(abs(L[d]/n[d] - size) < 1e-9 for d in range(3))
    out = o.output or f'{HERE}/{ff}/{ff}_{o.machine}_{atoms}.msp'
    common = os.path.relpath(f'{HERE}/{ff}/{ff}_common.msp', os.path.dirname(os.path.abspath(out)))
    shift = '' if ff == 'reaxff_HNS' else '      shift: [ 0.01 ang, 0.01 ang, 0.01 ang ]   # keeps atoms off the faces of the box\n'
    with open(out, 'w') as f:
        f.write(f'# {ff}, {atoms} atoms, cells for {o.machine}, made by make_input.py. See ../README.md.\nincludes:\n  - {common}\n\nsetup_system:\n')
        f.write(f'  - domain:\n      cell_size: {size!r} ang\n      grid_dims: {n}\n')
        f.write('      bounds: [ [ 0.0 ang, 0.0 ang, 0.0 ang ], [ %r ang, %r ang, %r ang ] ]\n' % tuple(L))
        f.write('      periodic: [ true, true, true ]\n      expandable: false\n  - init_rcb_grid\n  - lattice:\n      structure: CUSTOM\n')
        f.write('      types: [ ' + ', '.join(p['types']) + ' ]\n      positions: [ ' + ',\n                   '.join('[ %.12g, %.12g, %.12g ]' % x for x in p['pos']) + ' ]\n')
        f.write('      size: [ %r ang, %r ang, %r ang ]\n' % tuple(p['unit']) + shift + extra)
        f.write(f'  - init_temperature_new:\n      T: {p["T"]} K\n      override_velocities: true\n      add_velocities: false\n      scale_velocities: false\n'
                '      zero_linear_momentum: true\n      distribution: "gaussian"\n      deterministic_noise: true\n')
    print(out)

if __name__ == '__main__': main()

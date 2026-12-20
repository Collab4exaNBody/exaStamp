# exaStampMDStressLab plugin

Stress fields on the exaStamp grid with [MDStressLab++](https://github.com/nikhil-admal/MDStressLab)
(Admal and Tadmor): Hardy or virial spherical averaging of the potential and kinetic stress, with bond
forces evaluated by an OpenKIM model.

## Build

MDStressLab++ has no install rules: build it in its source tree, then point exaStamp at that tree.

```bash
git clone https://github.com/nikhil-admal/MDStressLab.git
cmake -S MDStressLab -B MDStressLab/build -DCMAKE_BUILD_TYPE=Release     # needs KIM-API
cmake --build MDStressLab/build --target MDStressLab++
cmake ... -DEXASTAMP_MDSTRESSLAB_BUILD=ON -DMDSTRESSLAB_ROOT=$PWD/MDStressLab \
          [-DMDSTRESSLAB_LIBRARY_DIR=<dir of libMDStressLab++>]          # default <root>/build/src
kim-api-collections-management install user <model>
```

macOS: MDStressLab++ links Homebrew's `libomp` by path. If exaStamp is built with LLVM clang (LLVM's
`libomp`), the two runtimes abort at start (`OMP: Error #15`); relink the library to the runtime of
exaStamp:

```bash
install_name_tool -change /opt/homebrew/opt/libomp/lib/libomp.dylib /opt/homebrew/opt/llvm/lib/libomp.dylib \
  MDStressLab/build/src/libMDStressLab++.dylib && codesign -f -s - MDStressLab/build/src/libMDStressLab++.dylib
```

## Usage

```yaml
init_parameters:
  - species
  - ...                                   # the potential of the run
  - mdstresslab_init:
      model: EAM_Dynamo_RaveloGermannGuerrero_2013Ta1_Ta__MO_816821594689_001
      radius: 6.0 ang                     # averaging sphere
      weight: hardy                       # or virial

write_snapshot:
  - ghost_update_r_v                      # ghost velocities, for the kinetic stress
  - compute_stress_grid_mdstresslab: { grid_subdiv: 1, method: dedr }
  - timestep_file: "stress/stress_%09d"
  - write_grid_vtk
```

- `mdstresslab_init` loads the model once and raises `ghost_dist_max` to radius + 2 x influence distance:
  every atom contributing to the stress at a point of a sub-domain is then in its ghost layer.
- `compute_stress_grid_mdstresslab` evaluates the stress at the centers of the `grid_subdiv`^3 subcells of
  each local cell. Each MPI process works on its own cells, atoms and ghosts, with no extra
  communication: it follows load balancing as is, and the result does not depend on the decomposition.
- Results go to `grid_cell_values` (one field per quantity, written by `write_grid_vtk` as one ParaView
  image over all processes):

| Field | Components | Unit |
|---|---|---|
| `<prefix>_stress` | 9, Cauchy stress (potential + kinetic), tension positive | GPa |
| `<prefix>_mass_density` | 1 | g/cm^3 |
| `<prefix>_velocity` | 3, continuum velocity p / rho | m/s |
| `<prefix>_piola` | 9, first Piola-Kirchhoff stress (`piola: true`) | GPa |

  `<prefix>` is `field_prefix`, default the weight name (`hardy`, `virial`). The kinetic stress uses the
  velocities relative to the continuum velocity.
- `method: dedr` builds bond forces from the model's dE/dr (pair and EAM-like models); `method: projected`
  projects the atomic forces on the bonds (any model). Both give the same mean stress; point values differ,
  the bond decomposition of a many-body force not being unique.
- `method: dedr` relies on the model's `process_dEdr` callback being the bond derivatives of its energy, which some
  many-body models do not provide. At its first call, `compute_stress_grid_mdstresslab` checks `dedr` against
  `projected` on an isolated cluster cut from the configuration, inside one averaging sphere that encloses all its
  bonds, where any valid decomposition gives the same stress; it stops with an error if they differ by more than
  0.1 %. Si models tested: Stillinger-Weber and Tersoff (`dedr` and `projected`, difference ~1e-6), MEAM (`dedr`
  refused by the model, use `projected`), SNAP (`dedr` gives the wrong stress, 500 % off: caught by the check,
  use `projected`).
- `piola: true` also gives the Piola stress, at the same grid-space points in the reference configuration.
  It needs `grid_t0`, the reference positions of the same particles in the same layout, and `backup_r_lt` for
  the reference xform; see `data/samples/mdstresslab/pore_collapse.msp`. Reference positions are taken at
  the periodic image closest to the current position (atoms that crossed a periodic boundary).
- The Piola stress at a point gathers atoms by their reference positions, but each sub-domain holds atoms by
  their current positions: set `displacement_margin` in `mdstresslab_init` to the largest expected
  displacement, which widens the ghost layer. Each call reports the actual largest displacement when it
  exceeds what the ghost layer covers (Piola values near sub-domain boundaries are then incomplete).

## Validation

Ta EAM (Ravelo 2013), 2000 atoms, BCC compressed (a = 3.24 A) at 300 K, Hardy sphere 6 A, `grid_subdiv: 2`
(1728 points):

- mean of the grid stress vs the exact virial stress of the box -(sum of per-atom virials + sum m v v)/V:
  -13.178 / -13.178 / -13.184 GPa vs -13.186 / -13.184 / -13.190 GPa (6e-4 relative, quadrature of the
  averaging sphere on the grid), off-diagonal terms equal to 1e-4 GPa;
- mass density 17.672 g/cm^3 = total mass / volume;
- 1, 2 and 4 MPI processes on the same input: fields identical to 3e-15.
- Piola, same box drifting at 2000 m/s for 0.2 ps (atoms cross the periodic boundary, displacement 4.2 A,
  `displacement_margin: 5 ang`): 1, 2, 4 processes identical to 1e-11; without the periodic-image
  correction the mean P_xx was -10.39 GPa instead of -13.37. Mean P_xx - sigma_xx = -0.23 GPa = -n k T:
  the Piola stress has no kinetic term, and its reference bond vectors carry the thermal force-displacement
  correlation instead.

## Cost

The ghost layer is radius + 2 x influence distance (+ displacement_margin) thick (16.6 A for Ta with a 6 A
sphere) for the whole run, not only at snapshots: more ghost atoms to update at each step. MDStressLab++ recomputes the bond
forces of the local atoms and ghosts at each call.

## Limitations

- CPU only (MDStressLab++ and OpenKIM are host libraries).
- Spherical averaging only (`MethodSphere`); MDStressLab++'s LDAD method and user-defined weights are not
  exposed.
- Points at subcell centers of the exaStamp grid; for other point sets, use MDStressLab++ directly.

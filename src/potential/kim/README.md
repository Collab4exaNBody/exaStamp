# exaStampKIM: OpenKIM models in exaStamp

Runs [OpenKIM](https://openkim.org/) portable models through the KIM API (>= 2.2).

## Build and models

```bash
brew install kim-api          # or: spack install kim-api
cmake ... -DEXASTAMP_KIM_BUILD=ON [-DCMAKE_PREFIX_PATH=<kim-api prefix>]
kim-api-collections-management install user SW_StillingerWeber_1985_Si__MO_405512056662_006
kim-api-collections-management list
```

## Usage

```yaml
includes:
  - config_kim.msp        # zero the ghost layer before kim_force, fold ghost forces / virials back after

species:
  - Si: { mass: 28.0855 Da, z: 14, charge: 0 e- }

init_parameters:
  - species
  - kim_init: { model: SW_StillingerWeber_1985_Si__MO_405512056662_006 }   # verbose: true for KIM messages

compute_force:
  - kim_force             # block_cells: 3 (default)
```

The species names must be species known to the model. The KIM API writes its log to `kim.log` in the run
directory. With a grid flavor without virial field, use `update_force_energy_from_ghost` in `compute_force_epilog`.

## How it works

- `kim_init` (`kim_init.cpp`) loads the model once and checks everything `kim_force` relies on: routines, units
  (angstrom / eV requested; models with fixed other units are converted), compute arguments and callbacks
  (`partialParticleEnergy`, `partialForces`, `partialParticleVirial`, `GetNeighborList`), species codes,
  neighbor-list cutoffs and influence distance. Anything unsupported is a fatal error at start-up, not a wrong
  result later. It raises `rcut_max` to the influence distance, which sizes the ghost layer.
- `kim_force` (`kim_force.cu`) cuts the owned cells into blocks of `block_cells`^3 cells and makes one KIM call per
  block: the block atoms are contributing, their neighbors (ghosts included) are not. Inside one call the model
  evaluates each pair of block atoms once, and the per-call cost is shared by a few hundred atoms.
- The clusters (particles, species codes, neighbor lists in KIM's CSR form) are built only when neighbor lists are
  rebuilt (`trigger_move_particles`, or a change of cell occupancy), with neighbors up to cutoff + `rcut_inc`, the
  skin that keeps them valid until the next rebuild. KIM allows neighbors beyond the cutoff; the models test
  distances. Other steps only refresh coordinates, call the model and add the results. Without
  `trigger_move_particles` in the graph, clusters are rebuilt at every call.
- Forces and per-atom virials of every particle of a call are added atomically, ghosts included, and folded back
  to their owners by `update_virial_force_energy_from_ghost`; energies go to the block atoms.
- One model instance per OpenMP thread, each with its own `ComputeArguments` (`kim_context.cpp`); blocks are
  distributed dynamically over threads. Nothing is changed in the KIM API or in the models.

Models that ask for neighbors of non-contributing particles
(`modelWillNotRequestNeighborsOfNoncontributingParticles` = 0 on a list, e.g. the Tersoff and MEAM drivers
ported from other codes, which evaluate bond-order terms from both ends of a bond) get two rings of padding atoms:
the neighbors of the block atoms have complete neighbor lists, and their own neighbors are added with empty lists.
The ghost layer is then 2 x cutoff thick (`kim_init` raises the influence distance). Tersoff Si
(`Tersoff_LAMMPS_Tersoff_1988T3_Si__MO_186459956893_004`) through this path gives the same positions, energies and
per-atom virials to round-off (1e-12 A, 1e-10 eV) for `block_cells` 1 and 3 and on 1 and 2 MPI processes, and its
published lattice and elastic constants.

## Per-atom virial

The per-atom virial is the model's `partialParticleVirial`: each dE/dr_ij term of the energy is split half to i
and half to j. For EAM this is the split of exaStamp's native EAM, and the per-atom virials are identical
(see Validation).

Per-atom virials are not unique, only their sum is. An earlier version of this interface called the model on one
cluster per atom and gave atom i the whole virial of its own energy E_i = F(rho_i) + 1/2 sum_j phi(r_ij). The pair
part is the same in both splits, but the embedding part of bond ij then used F'(rho_i) for atom i instead of the
average 1/2 (F'(rho_i) + F'(rho_j)): per-atom difference 1/2 sum_j (F'(rho_i) - F'(rho_j)) rho'(r_ij)/r_ij
r_ij (x) r_ij, zero on a perfect lattice, antisymmetric in i,j, so it cancels in the total.

exaStamp's native Stillinger-Weber gives the whole triplet virial to the central atom, so per-atom virials of an
SW model through KIM differ from `sw_force` while totals agree.

## GPU

The KIM API has no device interface: models are host libraries called with host pointers, so `kim_force` runs on
the CPU (OpenMP). In a GPU build of exaStamp it still works, the grid being in unified memory, but every step
moves positions, forces and virials between device and host: use CPU runs for KIM models. A model driver may use
a GPU internally (e.g. machine-learning drivers built on libtorch), copying the arrays itself; exaStamp only sees
host calls.

## Validation

`data/regression_new/potentials/kim/<case>/{kim,native}.msp` (registered with `EXASTAMP_KIM_BUILD=ON`): the OpenKIM
model and the native exaStamp potential with the same parameters run against the same references (made with
`native.msp`), seq / mt / par.

| Case | OpenKIM model | Native | Agreement |
|---|---|---|---|
| `sw_si` (512 Si, 20 NVE steps) | `SW_StillingerWeber_1985_Si__MO_405512056662_006` | `sw_force` (epsilon 2.1682 eV, the model's value) | energies to 1e-16, accelerations L2 1e-9 (internal units) |
| `eam_ta` (2000 Ta, disturbed BCC) | `EAM_Dynamo_RaveloGermannGuerrero_2013Ta1_Ta__MO_816821594689_001` | `eam_alloy_force`, same setfl tables | per-atom energies identical, forces 2e-13 and per-atom virials 2e-11 relative |
| `eam_alcu` (2048 atoms, FCC Al with 30 % Cu, disturbed) | `EAM_Dynamo_CaiYe_1996_AlCu__MO_942551040047_006` | `eam_alloy_force`, `AlCu.eam.alloy` | energies identical, accelerations L2 5e-12 |

Cost: Ta BCC with noise, 16000 atoms, 300 NVE steps (9 neighbor list rebuilds), macOS laptop, `md_loop` time:

| Threads | native EAM (multipass) | KIM, block_cells 1 | 2 | 3 |
|---|---|---|---|---|
| 1 | 4.71 s | 7.01 s | 4.56 s | 4.20 s |
| 4 | 1.38 s | 1.97 s | 1.33 s | 1.22 s |
| 8 | 0.92 s | 1.21 s | 0.88 s | 0.88 s |

The first version (one KIM call per atom, rebuilt every step) took about twice the native time.

## Limitations

- CPU only.
- Models needing extra compute arguments (e.g. particle charges) or
  callbacks other than `GetNeighborList` are refused, and so are models without per-atom energies
  (`partialParticleEnergy`, e.g. EDIP Si `EDIP_JustoBazantKaxiras_1998_Si__MO_958932894036_002`).
- Each block of cells is a separate KIM call (one model instance per thread); `block_cells` trades the halo
  (neighbors computed as non contributing) against the number of blocks available to the threads.

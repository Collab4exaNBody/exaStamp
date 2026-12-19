# Per-particle computed fields: grid flat arrays or standalone CudaMMVector

Study of how exaStamp operators store per-particle results (scalar, Vec3d,
Mat3d, N components), what each storage gives, and what survives when particles
move on the grid. State: exaStamp `main` a3b3bdb3, exaNBody v2.2.0; `file:line`
references are as of these versions.

## 1. The storage kinds

| Kind | How | Indexed by |
|---|---|---|
| **G** grid field (compile time) | field in the grid flavour FieldSet (`include/exaStamp/fields.h:63-84`), `XNB_DECLARE_FIELD` | (cell, p), stored in the cell |
| **F** grid flat array ("generic field") | `grid->flat_array_data(field::mk_generic_real(name))`, `grid->field_accessor(field::mk_generic_vec3(name))`, or a `XNB_DECLARE_FIELD` id absent from the flavour (`flat_rx`, `flat_ep`, ...) | `cell_particle_offset[cell] + p` |
| **S** standalone CudaMMVector | an `onika::memory::CudaMMVector<T>` the operator owns: held in an `ADD_SLOT` (shared through the graph by slot name), a PRIVATE slot, or a member of a work struct; filled at `cell_particle_offset[cell] + p` (times a stride) | same as F, or the operator's own order |
| **E** exaNBody extra storage | `exaNBody/src/extra_storage/` (`CellExtraDynamicDataStorageT`, `migrate_cell_particles_es`) | per cell, items tagged with the particle id |
| **I** id-keyed | operator keeps ids and remaps itself (QEq history, `backup_r_lt`, `ParticleGroups`) | `field::id` |

F and S are the two kinds the question is about. They are **the same container**:
a flat array is a `CudaMMVector<uint8_t>` held by the grid
(`exaNBody/src/core/include/exanb/core/flat_arrays.h`), so GPU/unified-memory
behaviour, layout and index are identical. Comparing the containers gives no
difference; what differs is where the CudaMMVector is kept and who can find it:

| | F flat array | S standalone CudaMMVector |
|---|---|---|
| Kept in | the grid (`grid->m_flat_arrays`, looked up by name) | the operator: an `ADD_SLOT` output (wired to other operators by slot name / `rebind`), a PRIVATE slot, or a work-struct member |
| Found by | any operator holding the grid, plus IO and ghost exchange | only operators wired to that slot |
| Value type | typed by the field id; IO/ghosts handle double, Vec3d, Mat3d | any T, any stride |
| Sizing | automatic, to `number_of_particles()` on each access | by hand |
| After particles move | stale | stale |

(An onika *slot* is an operator data port declared with `ADD_SLOT`; its value
is stored by the simulation graph and shared by name. In exaStamp a standalone
per-particle CudaMMVector is almost always held in one.)

## 2. What each kind gives

| | G grid field | F flat array | S standalone CudaMMVector | E extra storage |
|---|---|---|---|---|
| Visible to other operators | by type | **by name**, from anywhere holding the grid | only operators wired to its slot (name / `rebind`) | by type |
| GPU | yes | yes (UM) | yes (UM) | host-oriented |
| Value types | any | any; double / Vec3d / Mat3d are the only ones IO and ghosts discover (`grid.h:601-618`, typeid) | any, any stride | any item type, variable count |
| N components | fixed at compile time | one array per component (e.g. `sda_0..sda_k`, SNAP); name <= 15 chars | one array, stride N | variable |
| `write_xyz` / `write_paraview` / `atom_cell_projection` | yes | **yes, automatically** (`GridAdditionalFields`, `grid_additional_fields.h:61-64`) | no: copy to F with `cudammvector_to_flat_arrays` (section 5) | no |
| Ghost exchange | `ghost_update_*` | `ghost_update_opt { opt_fields: [regex] }`, `update_opt_from_ghost` (`update_ghosts.h:150-170`, `update_from_ghosts.h:106-108`) | not by `ghost_update_opt` / `update_opt_from_ghost` (they only walk the grid's flat arrays); in C++ use exaNBody `flat_buffer_ghost_exchange<ToGhost>` (`exanb/mpi/flat_buffer_ghosts.h:81`, raw double/float rows, any width), or copy to F first | no |
| Ghost **creation** carries it | yes | no (`update_ghosts.h:83` static_assert) | no | no |
| Restart / dump | yes (dump FieldSets `io/write_dump_atoms.cpp:59`) | **no** | no | yes (`sim_dump_writer_es`) |
| Memory | every particle, whole run, every flavour user pays | only while it exists, `remove_flat_array` | only while its owner keeps it | per item |
| **Survives move_particles / migration / load balance** | **yes** | **no** | **no** | **yes** |

## 3. What survives particle motion

Nothing in exaNBody moves F or S data with particles:
`m_flat_arrays` is only referenced in `grid.h`; `migrate_cell_particles.cpp` and
`move_particles` only move the cell (G) fields (and E with the `_es` variants).
`rebuild_particle_offsets()` (`grid.h:321-357`) recomputes offsets and does
**not** clear the flat arrays, although the comment at `grid.h:681-682` says their
content is "lost". It is kept, unchanged, at the old indices. The next
`flat_array_data()` silently resizes the array to the new particle count
(`grid.h:547-560`); `flat_array_data_nocreate()` only asserts the size in debug.

Because the global index runs over ghost cells too, **any** change of any cell
count, ghost layer included, shifts the index of almost every particle, even on
one MPI rank and even when the total is unchanged.

Measured (`data/regression_new/per_particle_fields/flat_array_lifetime.msp`,
6912 Cu atoms, Sutton-Chen, positions copied once into `flat_rx/ry/rz` at the
first iteration, rows checked against the t0 position of the same id by
`check_flat_lifetime.py`):

| Run | Stale rows at the end |
|---|---|
| 5 steps, no move_particles, 2 ranks | 0 / 6912 |
| 200 steps (move_particles + load balancing), 1 rank | 6910-6912 / 6912 (~100 %) |
| 200 steps, 2 ranks | 6908-6912 / 6912 (~100 %) |

(Initial noise is not deterministic, so the exact count changes from run to run.)

Reproduce (not registered in ctest, it demonstrates a limitation):

```
cd /some/run/dir
<build>/exaStamp <src>/data/regression_new/per_particle_fields/flat_array_lifetime.msp
python <src>/data/regression_new/per_particle_fields/check_flat_lifetime.py flat_t0 flat_tend
```

The values are not lost: they are wrong (up to 70 A off, some taken from
former ghosts). Nothing fails, so the error is silent.

So the lifetime of F and S data is: **from the operator that writes it to the
next `move_particles` / `migrate_cell_particles` / ghost rebuild / load
balance.** Across plain timesteps without a move it stays valid (positions are
updated in place).

Places that already cope with this:
- QEq history (`potential/coulombic/qeq/qeq_reaxff.cu:366-400`): checks that the
  flat order is unchanged, otherwise remaps by id.
- `backup_r_lt` / `backup_r_rf_lt` (`mpi/backup_r_rf_lt_move_data.cpp:56-110`):
  move with particles by id.
- `ParticleGroups` (`include/exaStamp/particle_group.h`): ids replicated on all
  ranks, saved in restarts.
- reaxff bond dumps / bond graph / NMF (`reaxff_bonds_dump.cu:124`,
  `reaxff_bond_graph.cu:130`, `nmf_project.cu:224`): fatal unless timestep and
  atom count match.
- `sfd_gmm.cu:473,734`: fatal on size mismatch (catches a count change, not a reorder).
- `atom_file_reader.h:36-42`: documents that read generic fields are valid only
  before the first particle update.

Other consumers only test existence (`has_allocated_field`), not freshness
(PTM/grain/strain chain, `*_global` descriptor ops, CNA/PTM converters).

## 4. Inventory (exaStamp main)

**F, flat arrays** (all recomputed and consumed in the same step, or analysis snapshots):
EAM `rho_dEmb` (`eam/include/exaStamp/potential/eam/eam_buffer.h:37`, ghosts via
`ghost_update_opt`/`update_opt_from_ghost` or computed with `eam_ghost`);
CNA `cna_type`, PTM `ptm_type/orientation(Mat3d)/rmsd`, strain functional `sfd_*`,
`sfd_gmm`, SLCSA, grain `grain_id/grain_color`, velocity / deformation gradient
(`velgrad`, `defgrad`, `slip`), strain chain, microrotation gradient
(`analysis_particle/*`); descriptor derivatives `<prefix>k` of SNAP/POD/MTP/K2B
(`compute_descriptor_*.cu`), read by the `*_global` ops; generic columns of
`atom_file_reader.h`; `molufpos` (`molecule/molecule_unfold.cu`), `idmol/cmol`
fallback (`read_stamp_v4.h:669-706`); `flat_*` copy/blender ops
(`compute/generic_*`, only used by `data/config_obsolete/config_flat_*.msp`).

**S, standalone CudaMMVector (slots, PRIVATE slots, work structs)**: CNA `cna_struct_type`, PTM `ptm_struct_type`,
`ptm_orientation`(x4 quaternion), `ptm_rmsd`; `sfd_invariants`(x36) /
`sfd_spherical_tensors`(x35); grain bond arrays (x`MAX_GRAIN_NEIGHBORS`);
descriptors `bispectrum`, `pod/mtp/k2b_descriptors`, CSR derivative arrays;
reactive work buffers (ReaxFF, REBO, QEq), CG position backup
(`minimizer_kernels.h:148`), Delaunay vertex index, MLIP scratch
(DeePMD, MACE). EAM `m_rho_emb` in `EamAdditionalFields` is resized
(`eam_potential.cu:132`) but unused (the flat array is used instead).

**Bridges**: S -> F `cna_fields` (`compute_cna.cu:274-281`), `ptm_fields`
(`compute_ptm.cu:295-309`), `strain_functional_fields`
(`compute_strain_functional.cu:254-284`); G <-> F `copy_*_to/from_flat_array`,
`blend_*` (`src/compute/generic_*`).

No per-particle state is kept across moves in F or S except the remapped cases
listed in section 3. Thermostats keep no per-particle state
(`include/exaStamp/particle_noise.h` is keyed on id and timestep).

## 5. Recommendation: one rule

1. **Result of one operator, read by other operators, IO or ghosts, type double /
   Vec3d / Mat3d** -> flat array, through `grid->field_accessor(field::mk_generic_*(name))`
   (or a named `XNB_DECLARE_FIELD` id outside the flavour). Expose the name as
   an operator input (`ADD_SLOT(std::string, ..., "default_name")`), keep it
   <= 15 chars. Free it with `remove_flat_array` when it is scratch.
   This is better than a standalone CudaMMVector here: same memory, same speed, and output,
   ghost exchange and discovery come for free.
2. **Internal buffer, other types, N > 9 components, strides, CSR, per-pair or
   per-bond data, or data shared by a known pair of operators** -> standalone
   `CudaMMVector` (in a PRIVATE slot or work struct when no one else reads it).
   If a user may want to see it, export it with `cudammvector_to_flat_arrays`
   (below) instead of making the CudaMMVector itself the public format, or
   writing one more converter.
3. **Data that must survive a move (history, memory, per-atom state over time)**
   -> neither. Use a grid field in the flavour (if every run needs it), extra
   storage (E), or keep ids and remap like QEq / `backup_r_lt`.
4. **For both F and S**: produce and consume between two particle moves. In a
   deck, place the producer in the same step, after `move_particles`, as its
   consumers (analysis ops in `perform_analysis` are fine; a value computed at
   iteration 0 and read at iteration 100 is not).

Decision in short: *who reads it?* others/IO -> F; only me or a fixed partner,
or not double/Vec3d/Mat3d -> S; *must it outlive a move?* -> G, E or id remap.

### Exporting a standalone CudaMMVector: `cudammvector_to_flat_arrays`

Generic operator (`src/compute/cudammvector_to_flat_arrays.cu`) that copies any
`CudaMMVector<double>` slot holding `ncomp` values per particle, row-major
(`values[ncomp*(cell_particle_offset[cell]+p)+k]`), into flat arrays, so that
`write_xyz`, `write_paraview`, `atom_cell_projection` and `ghost_update_opt`
see it. GPU-compatible kernels.

| Input | Default | Meaning |
|---|---|---|
| `values` | required | the CudaMMVector, connected with `rebind` on a batch |
| `ncomp` | 0 | components per particle; 0 = `values.size() / number_of_particles()` |
| `prefix` | `v` | one array: named `prefix`; several: `prefix0`, `prefix1`, ... (<= 15 chars) |
| `layout` | `scalar` | `scalar`: one double array per component; `vec3`: one Vec3d per 3; `mat3`: one Mat3d per 9 (row-major) |
| `ghost` | false | also copy ghost rows |
| `mpi` | `MPI_COMM_WORLD` | ranks agree on `ncomp`, so a rank without particles still creates the (empty) arrays |

A size different from `ncomp * number_of_particles()` is fatal (catches values
computed before a move that changed the count; a pure reordering cannot be
detected). Run it in the same step as the producer.

```yaml
export_bispectrum:
  rebind: { values: bispectrum }   # rebind works on a batch, not inline on one operator
  body:
    - cudammvector_to_flat_arrays: { prefix: bs }               # bs0..bs29
    - cudammvector_to_flat_arrays: { prefix: bv, layout: vec3 } # bv0..bv9

simulation_epilog:
  - compute_descriptor_snap
  - export_bispectrum
  - write_paraview: { fields: [ "id", "bs.*" ] }
```

Tested by `data/regression_new/per_particle_fields/cudammvector_to_flat_arrays.msp`
(SNAP bispectrum, BCC Ta with rank-independent noise): with 1, 2 and 4 MPI
processes the exported values agree per atom id to 1e-16 (relative), and the Vec3d
export equals the scalar one; `layout: mat3` with 30 components aborts with
`ncomp=30 is not a multiple of 9`. Other element types (int, uint64, float)
are not handled: convert in the producer, or add a variant.

## 6. Possible follow-ups (not done)

- exaNBody: give the grid a "particle order epoch" counter, bumped by
  `rebuild_particle_offsets`, stored in each `FlatArrayDescriptor` on write;
  `flat_array_data_nocreate` / `field_const_accessor` then fail (or warn) on stale
  data instead of returning it. Same counter usable by owners of standalone CudaMMVector.
- exaNBody: fix the `grid.h:681-682` comment, or actually clear flat arrays in
  `rebuild_particle_offsets` (cheap, turns silent errors into zeros).
- exaStamp: drop the unused `EamAdditionalFields::m_rho_emb` resize
  (`eam_potential.cu:132`).

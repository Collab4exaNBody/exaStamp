# ReaxFF bond analysis (exaStamp operators)

| operator | plugin | what |
|---|---|---|
| `reaxff_bonds_dump` | exaStampReaxFF | bond orders in the LAMMPS `fix reaxff/bonds` format (`filename`, `bo_cut` 0.3, `id_offset` 1, `%` in the name: one file per step) |
| `reaxff_bond_graph` | exaStampReaxFF | per frame, count of local environments (species + species of the `max_bonds`=4 strongest bonds with BO > `bo_cut`=0.5), as `2_bonds_to_graph.py`; graph file rewritten at each call, series kept in memory (`bond_graph`) |
| `nmf_concentrations` | exaStampReactiveAnalysis | sklearn-identical NMF (init random, seed 0, CD, tol 1e-4) of the series or of a `graph_file`, as `3_nmf_concentrations.py`: `<prefix>concentrations_<k>comp.dat`, `<prefix>nmf_basis_<k>comp.dat` |
| `nmf_project` | exaStampReactiveAnalysis | projection (NNLS) of the current frame on a fixed basis: global `concentrations_insitu.dat`; `per_cell: true` -> cell fields `nmf_C`, `nmf_natoms` (neighbourhood of `radius` cells) for `write_grid_vtk` |

`reaxff_bonds_dump` and `reaxff_bond_graph` use the bond orders of the last force evaluation: put them in
`perform_analysis` (or in `compute_force_epilog`). Species order of the msp = order of the environment labels
(C H N O for the HMX scripts). Frame times: `(timestep - time_origin) * dt` in ps.

Tests (run from this directory):
- `bonds_step0.msp`: dump and graph at step 0 of RDX x27, vs LAMMPS `lammps/in.bonds_step0` -> `lammps/bonds_lammps.reaxc`:
  `python3 compare_bonds.py lammps/bonds_lammps.reaxc bonds_exastamp.reaxc` (identical), graph identical to
  `2_bonds_to_graph.py` on either dump.
- `insitu.msp` then `insitu_project.msp`: graph every 10 steps, NMF in the epilog, then global and per-cell projection.
- Standalone NMF of an existing graph file (identical to `3_nmf_concentrations.py` outputs):
  ```
  simulation:
    - nmf_concentrations: { graph_file: bonds_0GPa_1500K.reaxc, ncomp: [2,3,4], prefix: "0GPa_1500K_" }
  ```

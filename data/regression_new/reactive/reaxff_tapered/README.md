# Tapered ReaxFF (Furman & Wales, J. Phys. Chem. Lett. 10, 7215 (2019))

`reaxff_init: { file: ..., tapered: true }` replaces the hard bond-order cutoffs of the bonded terms by 7th-order
switches S (0 -> 1, zero 1st to 3rd derivatives at both ends), see the header of `reaxff_init.cu`:

| term | standard (LAMMPS) | tapered |
|---|---|---|
| uncorrected BO' | bond kept if BO' >= bo_cut, BO_s - bo_cut | S(BO'_s)(BO'_s - bo_cut) + S(BO'_pi)BO'_pi + S(BO'_pipi)BO'_pipi, S over [bo_cut, (1+taper_bo) bo_cut] |
| corrected BO | set to 0 below 1e-10 | no truncation |
| angles (val, pen, coa) | BO > thb_cut, BO_ij BO_ik > thb_cutsq | x S(BO_ij) S(BO_ik), S over [thb_cut, (1+taper_bo) thb_cut]; product cutoff removed (or switched: `taper_products: true`) |
| torsions (tor, conj) | BO > thb_cut, BO_ij BO_ik BO_jl > thb_cut | x S(BO_ij) S(BO_ik) S(BO_jl); product cutoff removed (or switched) |
| hydrogen bonds | BO_ij >= 0.01, r_ik <= hbond_cut | x S(BO_ij) over [0.01, (1+taper_bo) 0.01] x S(r_ik) from 1 at (1-taper_hb) hbond_cut to 0 at hbond_cut |

Options: `taper_bo` (3: switch width in units of the cutoff, paper), `taper_hb` (0.9: paper, the switch spans
0.75-7.5 ang and changes typical hydrogen bond energies by ~10 %; 0.1 restricts it to 6.75-7.5 ang),
`taper_products` (false: paper). Identical to the standard form wherever all the switches are 1.

Related: `qeq_reaxff: { consistent_coulomb: true }` uses C_ele/23.02 = 14.4250 eV.ang in the QEq matrix instead of
LAMMPS' 14.4, so that the charges minimise the energy that is reported and integrated: with 14.4 the forces are not the
exact gradient of the energy (finite-difference mismatch ~0.2 kcal/mol/ang on short N-O pairs), a drift source that
the tapering does not address.

Tools (Python 3; parity/plots need numpy + matplotlib):
- `singlepoint.py`: single-point energies/forces with exaStamp (patched base msp, parallel runs). `EXASTAMP` selects the
  binary, `SP_TMP` the scratch directory.
- `fd_check.py base.msp config.xyz "options" [natoms] [h]`: finite-difference check of the forces (`FD_ATOMS`, `FD_SPECIES`).
- `parity_plot.py out snapshots/*.xyz`: standard vs tapered (paper, taper_products) energies and forces, `singlepoint_qeq.msp`.
- `rdx_decomposition.msp`: RDX x27 NVE at ~4000 K (QEq tol 1e-8), 20 ps, thermo/bond graph/NMF/snapshots.
- `plot_nve.py out.png label:dir ...`: total energy drift, temperature, NMF concentrations of NVE runs.

Validation (12/2026):
- standard form unchanged (RDX x27 forces vs LAMMPS 5e-9 kcal/mol/ang, CPU and GPU);
- finite differences of the tapered forces: max |F - F_fd| <= 7e-4 kcal/mol/ang (h = 1e-4) for RDX (crystal and
  ~4000 K decomposing), FeOH3 (hydrogen bonds), with taper_bo up to 100 (switches active everywhere), taper_products,
  fixed charges and QEq (consistent_coulomb);
- GPU == CPU (1e-10).

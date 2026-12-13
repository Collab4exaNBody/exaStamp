# REBO (rebo_force) vs LAMMPS pair_style rebo

Potential file: `data/potentials/CH.rebo`, through the `data` link of this folder. CH216 replicated 2x2x2 (1728 atoms, `ch1728.xyz` written from the LAMMPS dump in id order, so exaStamp id = LAMMPS id - 1).

- `lammps/in.forces`: LAMMPS reference (energy, forces, per-atom energy at step 0): E = -4349.909296124697 eV,
  P = 94208.110 bar. `lammps/dump_to_xyz.py` converts the dump to `ch1728.xyz`.
- `forces.msp`: `rebo_force` (reactive bond list), writes `forces_exastamp.xyz`.
- `compare_forces.py lammps/forces_lammps.dump forces_exastamp.xyz`: max force difference and energies.

Results (12/2026, CPU): rebo_force max|df| 4.7e-9 eV/ang (rms |f| 8.9), E - E_LAMMPS = -1.7e-9 eV, pressure 9.421e9 Pa
(LAMMPS 9.4208e9), identical on 1 and 4 MPI ranks and 1-2 threads.

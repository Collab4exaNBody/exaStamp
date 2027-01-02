# Files taken from LAMMPS

Five files of this folder, and one structure of the benchmarks, come from the LAMMPS distribution (https://www.lammps.org,
https://github.com/lammps/lammps). LAMMPS is distributed under the GNU General Public License, version 2: these files keep the terms of
LAMMPS, they are not covered by the Apache 2.0 license of exaStamp. exaStamp only reads them at run time, as input data.

| file | taken from (LAMMPS folder) | changes | reference |
|---|---|---|---|
| `ffield.reax.hns` | `examples/reaxff/HNS/ffield.reax.hns` | none | T.-R. Shan, R. R. Wixom, A. P. Thompson, Proc. 15th International Detonation Symposium, 962-969, SAND2014-15518J |
| `ffield.reax.rdx` | `examples/reaxff/RDX/ffield.reax.rdx` | none | A. Strachan et al., Phys. Rev. Lett. 91, 098301 (2003) |
| `ffield.reax.cho` | `examples/reaxff/CHO/ffield.reax.cho` | none | K. Chenoweth, A. C. T. van Duin, W. A. Goddard, J. Phys. Chem. A 112, 1040-1053 (2008) |
| `Ni_elements.meam` | `potentials/library.meam`, first entry `Ni` | this entry only, written in the format of exaStamp, same values | M. I. Baskes, Phys. Rev. B 46, 2727 (1992) |
| `Ni.meam` | `potentials/Ni.meam` | comment line, same values | same file set, contributed to LAMMPS by G. Wagner |
| `../benchmarks/adastra/reaxff_HNS/hns_1x1x1.xyz` | `examples/reaxff/HNS/data.hns-equil` | converted to extended xyz, atoms moved by whole cell vectors, velocities and charges left out | crystal: F. Gérard, A. Hardy, Acta Cryst. (1988) 1283-1287 |

## Why these files

They are used by the benchmarks in `data/benchmarks/adastra`:

- `reaxff_HNS`: same system and force field as the ReaxFF benchmark of LAMMPS (`in.reaxff.hns`, by M. Wood, S. Moore and A. Thompson),
  so that times and energies of the two codes can be compared directly.
- `meam_Ni`: a published MEAM potential of a simple metal, whose energies can be checked against LAMMPS with the same parameters.

`ffield.reax.rdx` (nitramines) and `ffield.reax.cho` (combustion of C, H, O) are used by the ReaxFF regression cases, in
`data/regression_new/reactive` (comparison with LAMMPS, same files on both sides) and `data/regression_new/physics_regression`.

The other files of this folder are not described here. Before adding a file from another code, write its origin and its license in this table.

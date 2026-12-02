# snap_force_optim: staged, GPU-oriented SNAP force kernel

Same physics, inputs and outputs as `snap_force_fp64` (exaNBody `md/snap`): forces, per-atom energies (when the
thermodynamic state is requested) and virials, ghost forces accumulated (symmetric scheme, use with
`config_update_symmetric_forces.msp`). `snap_force_optim_fp32` runs the recursions and contractions in single
precision (geometry and force accumulation stay in double), like `snap_force_fp32`.

```yaml
compute_force:
  - zbl_multi_force
  - snap_force_optim:
      parameters: { param: "W.snapparam", coef: "W.snapcoeff" }
```

Supported: linear SNAP (`quadraticflag 0`), 2J = 2, 4, 6, 8, one or several species without `chemflag`, no inner
switching function, at most 256 neighbors per atom. Anything else stops with a message pointing to
`snap_force_fp64`. Build: `EXASTAMP_MLIP_SNAPOPTIM_BUILD` (default: same as `EXASTAMP_MLIP_SNAP_BUILD`), needs
exaNBody's `mdSnap` contrib. Only the force/energy computation is new: exaNBody's neighbor lists are used as they
are, decoded once per rebuild into a transposed fixed-width index list.

## Design

After Gayatri et al., *Rapid Exploration of Optimization Strategies on Advanced Architectures using TestSNAP and
LAMMPS* (arXiv:2011.12875), adapted to the onika execution model (`block_parallel_for`, one block = one wavefront):

| Paper | Here |
|---|---|
| Adjoint refactorisation: Y = dE/dU, no Z or dB storage | same; Y only on the half elements |
| Separate kernels per stage | pack / (index list) / U+Y(+E) / forces / unpack (`snap_optim_kernels.h`) |
| U recursion in shared memory, threads over the elements of a level | same, G = 2 (fp64) or 4 (fp32) neighbors per block, threads over neighbors x elements |
| u_j symmetry halves memory | levels stored and computed on half elements only; the other elements are read through precomputed source recipes (`snap_optim_tables.h`): no division, no branch in the inner loops |
| dU recomputed and fused with the force contraction | same, one block per (atom, group of G neighbors), contraction as each element is computed |
| dU split per direction (occupancy) | option `split_directions` (default: true in HIP builds, false otherwise): one block per (atom, group, direction), ~6 KB of shared memory instead of ~14 KB, u recomputed 3 times |
| Atom index fastest (coalescing) | option `y_atom_parallel` (default: true on GPU): Utot stored `[u][atom]`, Y computed one atom per thread, all threads on the same term (one load of the term's indices and coefficient per wavefront), no shared memory |
| Work per block | option `pairs_per_block` (2, 4, 8; 2J = 8 only): neighbors processed together in the U and force recursions |
| AoSoA / coalesced Y computation | Y as a sparse bilinear program of Utot: all betas, Clebsch-Gordan products, multiplicities and normalisation folded into one coefficient per (Y, U1, U2) term at initialisation, duplicate terms merged (2J=8: 31902 terms), chunks of 32 terms stored slot-major for coalesced table reads |
| Energy from the bispectrum | Euler's identity on the cubic polynomial: E = E0 + 2/3 sum_h w_h Re(Y_h conj(Utot_h)), no bispectrum pass |

## Validation (2026-12-02, local CUDA build)

Tungsten SNAP + ZBL of the LAMMPS-KOKKOS benchmark (`Benchmarking/exastamp_lammps_bench`), LAMMPS initial state,
20 steps: total, kinetic and potential energy, temperature, pressure and stress identical to `snap_force_fp64` at
every printed digit, on the CPU (1 and 4 MPI ranks) and on the GPU. fp32 variant: energies within 1e-9 relative of
the fp64 ones (`snap_force_fp32`: 2e-7).

## Performance (16,000 W atoms, ms per call)

| | snap_force_fp64 / fp32 | snap_force_optim / fp32 |
|---|---|---|
| CPU, 14 threads, fp64 | 206 | 145 (x1.42) |
| laptop GPU (RTX PRO 1000 Blackwell), fp32, step without energy | 24.2 | 31.0 (U+Y 12.1, forces 18.8) |
| same, step with energy (reference adds a 16.4 ms bispectrum pass) | 40.6 | ~31 |

This laptop GPU has 1/64-rate fp64 (both versions are flop-bound there in fp64) and caches register spills in L1,
which favours the reference's fully unrolled per-atom code. The target is MI250X fp64, where the reference is
spill-bound (93% of its memory instructions, see Latest_results_adastra/roofline): to be measured.

## MI250X (Adastra, fp64, one GCD, 2026-12-02, fused force kernel)

Identical results to `snap_force_fp64` after 200 steps. Kernel time per step: 64K atoms 128.8 ms vs 193.1 (x1.50),
1M atoms x2.00, 500 atoms x26 (the reference's ~43 ms fixed cost is gone); throughput flat at 0.50 Matom-step/s
from 16K atoms. LAMMPS (Frontier GCD, 64K): 55.8 ms, so 0.43x LAMMPS (reference: 0.29x). Split (rocprofv3,
64K): forces 84.4 ms, U+Y 49.0 ms. The force kernel runs at ~1% of the fp64 peak: its ~14 KB of shared memory
allow 4 one-wavefront blocks per compute unit, hence the per-direction split (to be measured: benchmark cases
`snap_optim` and `snap_optim_fused`). On an NVIDIA GPU the split is 1.9x slower (occupancy not limited there).

## Variant sweep (2026-12-02, local RTX laptop GPU, fp64, 16K atoms, ms per call)

All 12 combinations of `pairs_per_block` x `split_directions` x `y_atom_parallel` give results identical to
`snap_force_fp64`. Here: best 4 neighbors per block, fused force kernel (162 ms vs 193 with the defaults); atom-parallel
Y ~1% faster. This GPU is fp64-throughput bound: the MI250X choice comes from `Benchmarking/exastamp_lammps_bench/snap_optim_sweep.sh`.

## Next optimisations

- Y: several atoms per block so that the term tables are read once for all of them (the table read dominates).
- Forces: occupancy (shared memory: ~14 KB per block), number of neighbors per block (G) to tune on MI250X.
- Per-direction split of dU (paper) if registers or shared memory limit occupancy on MI250X.

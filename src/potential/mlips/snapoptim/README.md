# snap_force_optim: staged, GPU-oriented SNAP force kernel

Same physics, inputs and outputs as `snap_force_fp64` (exaNBody `md/snap`): forces, per-atom energies (when the
thermodynamic state is requested) and virials, ghost forces accumulated (symmetric scheme, use with
`config_update_symmetric_forces.msp`). `snap_force_optim_fp32` runs the recursions and contractions in single
precision (geometry and force accumulation stay in double), like `snap_force_fp32`.

```yaml
compute_force:
  - snap_force_optim:
      parameters: { param: "W.snapparam", coef: "W.snapcoeff" }
      zbl: { r1: 4.0 ang, rc: 4.8 ang }     # optional
```

`zbl` adds the ZBL repulsion of `zbl_multi_force` (same function, double precision, same `r1` and `rc` for all species
pairs) from the positions and neighbor list already prepared for SNAP: no second pack, list and unpack. Remove
`zbl_multi_force` from `compute_force` then, or ZBL is counted twice; keep it (without `zbl`) if the species pairs need
different `r1` or `rc`. The neighbor list covers the larger of the two cutoffs, each kernel keeps the pairs inside its own.

With `zbl_in_force: true` (needs `force_lane_block`, at most 2 particle types) no ZBL kernel is launched: the force
kernel computes the ZBL term of each pair of the SNAP pair list from the pair geometry it already reads, with the
constants of the pair of types from a table (`snap_optim_zbl_pair.h`, `snap_optim_zbl_force.h`); the neighbors inside
the ZBL cutoff but outside the SNAP cutoff are taken by the pair list kernel.

Supported: linear SNAP (`quadraticflag 0`), 2J = 2, 4, 6, 8, one or several species without `chemflag`, no inner
switching function, at most 256 neighbors per atom. Anything else stops with a message pointing to
`snap_force_fp64`. Build: `EXASTAMP_MLIP_SNAPOPTIM_BUILD` (default: same as `EXASTAMP_MLIP_SNAP_BUILD`), needs
exaNBody's `mdSnap` contrib. Only the force/energy computation is new: exaNBody's neighbor lists are used as they
are, decoded once per rebuild into a transposed fixed-width index list.

## Design

After Gayatri et al. (arXiv:2011.12875), adapted to the onika execution model (`block_parallel_for`, one block = one wavefront):

| Paper | Here |
|---|---|
| Adjoint refactorisation: Y = dE/dU, no Z or dB storage | same; Y only on the half elements |
| Separate kernels per stage | pack / (index list) / U+Y(+E) / forces / unpack (`snap_optim_kernels.h`); with `y_atoms_per_block`: pair list / U / Y(+E) / forces |
| U recursion in shared memory, threads over the elements of a level | same, G = 2 (fp64) or 8 (fp32) neighbors per block, threads over neighbors x elements; recursion recipes packed (one 32-bit source pair + one vector load of the 4 multipliers per element), levels stored as complex pairs |
| Ui per (atom, neighbor) with atomic accumulation | with `y_atoms_per_block`: one block per (atom, group of G neighbors), level sums over the G neighbors added atomically to the atom's half-element accumulator; self term and the other half of Utot completed in the Y kernel |
| u_j symmetry halves memory | levels stored and computed on half elements only; the other elements are read through precomputed source recipes (`snap_optim_tables.h`): no division, no branch in the inner loops |
| dU recomputed and fused with the force contraction | same, one block per (atom, group of G neighbors), contraction as each element is computed. GPU: one level buffer instead of two, level j computed into registers then stored after a barrier (half the shared memory, twice the resident blocks); Y stored premultiplied by the contraction weights |
| Row-by-row fused dU | option `force_rows` (GPU, default false): 2J+1 lanes per neighbor (lane = column ma, 7 neighbors per MI250X wavefront), columns mb in the outer loop and levels j inside, so element (j,ma,mb) only needs row mb of level j-1 (or row mb-1 of level 2mb-1, kept from the previous column); rows kept in registers and exchanged between lanes by shuffles: no u/du shared memory, no barrier in the recursion; Y of the atom staged in shared memory; same recipes, so the same arithmetic per element. Laptop fp32 64K (128-thread blocks): force 46.3 -> 41.0 ms; but MI250X fp64 64K: 91-98 vs 57.5 ms per call for the whole SNAP (`snap_sweep_20261203_153304`; fp64 shuffles are 2 lane permutes each, 16 per element, and at most 9 of 9-lane groups busy per step), hence off |
| dU split per direction (occupancy) | option `split_directions` (default false): one block per (atom, group, direction), ~6 KB of shared memory instead of ~14 KB, u recomputed 3 times |
| Atom index fastest (coalescing) | option `y_atom_parallel` (with `y_atoms_per_block: 0`; then default true on GPU): Utot stored `[u][atom]`, Y computed one atom per thread, all threads on the same term (one load of the term's indices and coefficient per wavefront), no shared memory |
| Work per block | option `pairs_per_block` (2, 4, 8; 2J = 8 only; default 8 in fp32, 2 in fp64 except 4 on AMD Instinct MI355X, where 4 is measured faster; 4 is slower than 2 on MI300A): neighbors processed together in the U and force recursions; option `force_block_size` (64 or 128 GPU threads per block of the force kernel, default 64) |
| Several atoms per Y computation | option `y_atoms_per_block` (2, 3, 4, or 8 in fp32; default on GPU 2 in fp64, 4 in fp32; 0 = off on CPU): Utot of 4 atoms in shared memory, each term of the program read once per block for the 4 atoms (term table traffic / 4) |
| AoSoA / coalesced Y computation | Y as a sparse bilinear program of Utot: all betas, Clebsch-Gordan products, multiplicities and normalisation folded into one coefficient per (Y, U1, U2) term at initialisation, duplicate terms merged (2J=8: 31902 terms), chunks of 32 terms stored slot-major for coalesced table reads |
| Energy from the bispectrum | Euler's identity on the cubic polynomial: E = E0 + 2/3 sum_h w_h Re(Y_h conj(Utot_h)), no bispectrum pass |

## Validation (2026-12-02, local CUDA build)

Tungsten SNAP + ZBL (`data/benchmarks/snap_W`), 20 steps: total, kinetic and potential energy, temperature, pressure and stress identical to `snap_force_fp64` at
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
from 16K atoms. Split (rocprofv3,
64K): forces 84.4 ms, U+Y 49.0 ms. The force kernel runs at ~1% of the fp64 peak: its ~14 KB of shared memory
allow 4 one-wavefront blocks per compute unit, hence the per-direction split (to be measured: benchmark cases
`snap_optim` and `snap_optim_fused`). On an NVIDIA GPU the split is 1.9x slower (occupancy not limited there).

## Variant sweep (2026-12-02, local RTX laptop GPU, fp64, 16K atoms, ms per call)

All 12 combinations of `pairs_per_block` x `split_directions` x `y_atom_parallel` give results identical to
`snap_force_fp64`. Here: best 4 neighbors per block, fused force kernel (162 ms vs 193 with the defaults); atom-parallel
Y ~1% faster. This GPU is fp64-throughput bound: the MI250X choice comes from the sweep below.

## fp32 (2026-12-03, laptop RTX PRO 1000 Blackwell)

W SNAP + ZBL, 200 steps, SNAP in float with accumulation in double. ms per step at 64K atoms (16K in parentheses):

| | total | SNAP | per kernel |
|---|---|---|---|
| `snap_force_fp32` | 131.6 (29.9) | 109.4 (24.5) | |
| `snap_force_optim_fp32`, 2026-12-02 defaults | 161.8 (38.3) | 139.5 (32.1) | force 75.8, U+Y 50.6 (G=8) |
| `snap_force_optim_fp32`, 2026-12-03 defaults | 108 (25.1) | 85.6 (19.6) | force 53.6, Y 21.2, U 13.0, pair list 2.7 |

The rest of the total is mostly ZBL: `zbl_multi_force` is fp64 only (21.7 ms here, 1/64-rate fp64; a few
`exp`/`pow` per pair, negligible on MI250X). Steps from 139.5 ms: staged single-buffer force kernel (-17 ms), U per
neighbor group + Y for 4 atoms per block (-25 ms), pairs_per_block 8 in fp32, packed recipes and premultiplied Y
(a few %). Without GPU counters (profiling restricted to admin on this machine), the force kernel is latency
bound: ~2000 SM cycles per pair against ~165 of issued instructions.

## MI250X sweep (Adastra, fp64, one GCD, 64K W atoms, 2026-12-03, ms per call)

All 22 variants: thermo at step 200
identical to `snap_force_fp64` at every printed digit.

| | split | fused, force block 64 | fused, force block 128 |
|---|---|---|---|
| G=2, Y one atom per thread (previous HIP default) | 185.9 | 158.4 | |
| G=2, Y one atom per block | 108.6 | 82.6 | 83.5 |
| G=2, Y 4 atoms per block | 97.5 | **71.8** | 72.6 |
| G=4, Y 4 atoms per block | 90.7 | 75.7 | 71.8 |
| G=8, Y 4 atoms per block | 131.9 | 167.7 | |

Best 71.8 ms: x2.65 vs `snap_force_fp64` (190.5), x1.77 vs the 2026-12-02 version (127.2). The single-buffer fused force kernel now beats the per-direction split on AMD
too. Defaults since then, all precisions: fused force kernel, Y 4 atoms per block on GPU, force blocks of 64
threads; G = 2 in fp64, 8 in fp32.

rocprofv3 kernel trace with these defaults (median per step): force
40.8 ms (128 VGPR, 8.7 KB LDS, 52 B scratch), Y 16.0 (28.6 KB LDS), U 13.7, pair list 0.5; ZBL 2.3. Since then:
the force sums reuse the du buffer on the GPU (8.7 -> ~5.6 KB of LDS per block), and `y_atoms_per_block: 2`
(14.8 KB of LDS in fp64) is available. Measured (all 8 variants identical thermo):

| fused | force block 64 | force block 128 |
|---|---|---|
| G=2, Y 2 atoms per block | **58.3** | 61.3 |
| G=2, Y 4 atoms per block | 61.0 | 63.7 |
| G=4, Y 2 atoms per block | 63.9 | 60.8 |
| G=4, Y 4 atoms per block | 66.7 | 63.7 |

Best 58.3 ms: x3.27 vs `snap_force_fp64` (190.5). New default: `y_atoms_per_block` 2 in fp64
on GPU (4 in fp32).

## MI355X (Lux, gfx950, ROCm 7.2.4, fp64, one GPU, in-SNAP ZBL input, 2026-12-22, ms per step)

| Options (on top of the defaults) | 64K | 256K | 1.024M |
|---|---|---|---|
| defaults (fused forward-mode force kernel) | 9.70 | | 141.4 |
| `force_adjoint: true` | 7.83 | 29.6 | 113.3 |
| + `u_columns: 12` | 7.21 | 26.6 | 101.6 |
| + `u_columns: 12`, `y_shared_products: true` | 7.24 | 25.4 | 96.7 |
| `force_adjoint: true`, `y_shared_products: true` | 7.91 | 28.3 | 108.7 |

Potential energy at steps 0 / 100 / 200 identical to 9 decimals in all rows. `u_columns` (6: 7.27, 12: 7.21,
24: 7.79 at 64K): one thread per (neighbor, column mb) keeps one row of each level in registers, so the U
recursion has no barrier and no recipe table; the elements of the thread's own row go to shared memory once, then
are summed over the neighbors of the block. `y_shared_products` computes each product Utot[u1]*Utot[u2] once per
atom and adds it to up to 5 targets (14637 products for 31902 terms at 2J = 8); it gains 4.5 % from 256K atoms
and nothing at 64K, so it stays off by default (`y_shared_slots` 16 and 48 are slower than 32). Rejected here:
`y_block_size: 64` (9.07) and 256 (no change), `y_atoms_per_block: 4` (8.32), fused force with `u_columns` (8.99).

## GH200 (CUDA 13.1, fp64, one GPU, lane kernels, `y_atoms_per_block: 2`, 2026-12-26, ms per step)

The order of the shared-product tables of the Y kernel is chosen when they are built (`snap_optim_tables.h`), the kernel is the same:
`spread_shared_reads` orders the products of a chunk so that the threads of a warp read different banks of the shared memory, and
`spread_shared_adds` deals the chunks and orders their targets so that few threads add to the same element together.
`y_shared_spread: false` goes back to the increasing order.

| Time of `snap_force_optim` | 64K | 256K | 2.048M |
|---|---|---|---|
| tables in increasing order, `y_shared_slots: 32` | 6.82 | 26.3 | 206.3 |
| `spread_shared_reads` | 6.52 | 25.1 | 197.1 |
| `spread_shared_reads`, `y_shared_slots: 48` | 6.22 | 24.2 | 190.7 |
| both | 6.04 | 23.1 | |
| both, `y_shared_slots: 48` | 5.85 | 22.4 | 176.1 |

Energies identical within rounding. 24, 40 and 64 slots are slower than 48 (23.7, 23.3 and 24.5 at 256K). The default stays 32, the best value
on MI355X, where these tables have not been measured yet: the timings above for MI355X were made with the tables in increasing order
(`y_shared_spread: false`). AMD GPUs have groups of 64 threads, not 32, and gain less: 4 % on MI300A (144 to 138 ms per step with 2.048M
atoms), 3 % on MI250.

## Next optimisations

- MI250X profile of the new kernel set (rocprofv3 kernel split, then counters) to see which of force / U / Y now
  dominates. The split force kernel does not have the single-buffer staging (no longer the default).
- Forces (53.6 ms in fp32 on the laptop GPU): fewer, wider pairs in flight (register use 159 at G = 8), or a
  row-by-row recursion (one row per level in shared memory, warp-synchronous).
- Y (21 ms): shared-memory bank conflicts of the random Utot reads, 8 atoms per block in fp32 (occupancy
  limited by 28 KB of shared memory).

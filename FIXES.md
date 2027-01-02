# mi355x-fixes-rebased: fixes and improvements for AMD Instinct MI355X (Lux)

Branch `mi355x-fixes-rebased` in three repositories. It carries branch
`mi355x-fixes` onto the upstream branches of 2026-12:

| Repo | Upstream base | Commits on top | Head |
|------|---------------|----------------|------|
| onika | gpu-launch-split 7b31bb0 (on unified-memory 79708be) | 16 | 99c2491 |
| exaNBody | v2.2.0 | 7 | 25c533a |
| exaStamp | snap-device-memory 37f8aabf | 8 + this file | see `git log` |

The old exaNBody base 7d340e5 is not v2.2.0: the two diverge at a93942ac
(2 commits on the old side, 27 on the v2.2.0 side).
Nothing here has been pushed. The first section describes the rebase; the
sections after "History" are the text of FIXES.md on `mi355x-fixes`
(exaStamp 9402ef5e) and keep its commit hashes and measurements.

## Rebase: what became of fixes 1 to 27

Status per fix: kept (new commit), replaced by an upstream commit, or folded.
No fix was dropped.

| # | Old commit | Now | Notes |
|---|-----------|-----|-------|
| 1 | onika 406ecd0 | replaced by upstream onika 5cbc784 (+ b8b4953) | 2^32 thread launch split |
| 2 | onika 5fbf514 | replaced by upstream onika 7b31bb0 | plugins.db written by one rank |
| 3 | onika d218a10 | kept, onika 5e461bf | page-locked host allocation macros |
| 4 | onika 0c626c0 | kept, onika a50c493 | host-resident managed blocks |
| 5 | exaNBody 95f51af | kept, exaNBody 168738b | page-locked ghost staging buffer |
| 6 | exaNBody eb6afe1 | kept, exaNBody efa8c57 | particle count in host memory |
| 7 | exaNBody 9451829 | kept, exaNBody 2bf11ed | single-launch ghost update |
| 8 | exaStamp 2963fb2a | replaced by upstream exaStamp 7483f3ad (EllBuffer) | the zero fill of new buffers and the wait after it are ours: 46bb5b83, 62c4d5ec |
| 9 | exaStamp f7328503 + 517c1339 | kept, exaStamp c6cbd053 + e4430be7 | species table scanned once, mass cached |
| 10 | exaStamp 6018525e + f4d39899 | replaced by upstream exaStamp 38153f18 | thermo state on the GPU |
| 11 | exaStamp e2f9b429 | replaced by upstream exaStamp a90a48c1 | slot `zbl: { r1, rc }`; the `fp32` key of our slot is gone |
| 12 | exaStamp 9e9b47b0 | kept, folded in exaStamp 46bb5b83 | pairs_per_block 4 on MI355X |
| 13 | exaStamp 8a46f830 | kept, exaStamp 0f0ed2e8 | first launches in first_iteration |
| 14 | onika 5c88db1 | kept, onika 7a1236e | pooled host-resident arenas |
| 15 | onika 77390d7 | kept, onika 6ceb7cb + 1c83e07 | device mirror |
| 16 | exaNBody c84137f + d27e570 | kept, exaNBody 205abae + faf0bb5 + 4005e67 | kernels on the mirror, device copy of the neighbour streams |
| 17 | exaStamp 64103f79 + db7134ac + 828bebf6 | mirror use and particle offsets kept, folded in 46bb5b83; device copies of tables and owned list replaced by upstream 7483f3ad; thermo part replaced by upstream 38153f18 | |
| 18 | onika 9ced37b + 869eaa4 | kept, onika e1865d7 + ebabbcb | mirror check mode guard |
| 19 | onika 733bbb8 | kept, onika bab311a | packed mirror blocks |
| 20 | exaStamp 1e1b8916 + 5d4dc8be + 627fccdf + fb5670e9 | kept, folded in 46bb5b83 | force_adjoint, u_columns, y_shared_products |
| 21 | onika 733bbb8..85eec52 | kept, onika e5fb574, 5e3847c, f511a69, 5584af4, 9a8effc, 8e47bf1, 0b55e14, 99c2491 | mirror hardening |
| 22 | exaStamp e860236b + f20694ea + 53453eb0 + 2baabdaa | kept, folded in 46bb5b83 | u_lanes, u_lane_geom, SNAP_OPTIM_REPEAT |
| 23 | exaStamp 998ded8c + 2993f0b0 + bac08c9f + cbd45197 | kept, folded in 46bb5b83 | force_lanes, force_lane_geom, force_lane_buffer, force_lane_block, y_term_batch |
| 24 | exaStamp a8fedbbe + 9aa3f769 | kept, folded in 46bb5b83 | shared-product Y per number of targets |
| 25 | exaStamp b70f4d41 + a1d8c8fd; exaNBody 7c48288 | kept, exaStamp 9597dd43 + da1149ce; exaNBody 25c533a | update_force_from_ghost, ghost timers |
| 26 | exaStamp f0db4f3 | kept, folded in 46bb5b83 | y_atoms_per_block 3 |
| 27 | exaStamp f6ca7d9 + doc | kept, folded in 46bb5b83 | zbl_in_force |

Fixes 12, 17, 20, 22, 23, 24, 26 and 27 are one commit (46bb5b83): upstream
rewrote the same regions of snap_force_optim.cu, snap_optim_kernels.h and
snap_optim_tables.h, and replaying 20 commits one by one would have meant 20
conflict resolutions of the same code. The option names and defaults are
unchanged.

New commits of the rebase:

| Commit | Problem | Evidence |
|--------|---------|----------|
| exaStamp cd5e3972 | Upstream defect. The xyz readers fill the cells with the default (malloc) allocator; migrate_cell_particles_prealloc parked that storage and gave it to the cells of the new grid, so GPU kernels received pageable host memory: "illegal memory access" at HSA_XNACK=0, page-fault path at HSA_XNACK=1. Storage is now parked only if it comes from the grid allocator. The lattice generator (upstream data/benchmarks) is not affected. | Upstream head with our xyz input at XNACK=0: abort (job 502572); rebased: exit 0, reference PE (502583, 502667). |
| exaStamp 62c4d5ec | Defect of the rebase (46bb5b83). A new device buffer was zeroed with hipMemset without waiting for it, while the kernels run on another stream. With buffers above about 4 GB (lanes options at 1.024M atoms per rank) the first SNAP call was wrong: step-0 PE inf, P nan with zbl_in_force, wrong step-0 pressure without; later steps correct. The wait after the memset of mi355x-fixes is restored. | 1.024M x1, steps 0/1/2: PE and P equal to s11 and to the default kernels for E3Z, E3 without zbl_in_force, and E3Z without warm-up (job 502637). |

### Where both sides had the same feature

| Feature | Taken | Reason |
|---------|-------|--------|
| SNAP work buffers | upstream EllBuffer | same placement (hipMalloc); our zero fill and wait kept on top, the lanes kernels need them |
| SNAP tables and owned list on the device | upstream kernel_view(on_gpu) / device_block | equivalent; extended with our adjoint and shared-product tables |
| ZBL in SNAP, separate kernel | upstream SnapOptimZblParams / SnapOptimZblFunctor | same function and input syntax; identical PE |
| ZBL in the force kernel (zbl_in_force) | ours | no upstream equivalent; needed by the best option set |
| Neighbour index list rebuild trigger | both: upstream slot chunk_neighbors_build_id and our GridChunkNeighbors::m_build_id | either changes: rebuild |
| Thermo state | upstream thermo_reduce.h | ours dropped. Costs 20-28 ms per thermo call at 1.024M against 3-4 ms on mi355x-fixes (job 502637); not visible at 2 thermo calls per 200 steps |
| Launch split, plugins.db | upstream | more general |
| Ghost comm lists, storage kept across rebuilds | upstream | no equivalent on our side; our single-launch ghost update and staging buffer run on top |
| Particle arrays for kernels | ours: device mirror, grid->kernel_cells(bool), particle count in host memory | upstream has no equivalent for discrete GPUs (unified memory mode is for APUs) |
| Lane kernels and their options | ours | no upstream equivalent |

### Verification of the rebased branches

Job 502667, Lux node lux233, one job, HSA_XNACK=0 for exaStamp
(set in the run script), in-SNAP ZBL, 200 steps, xyz initial state of the
LAMMPS benchmark. ms/step = md_loop / 200. E3Z = u_lanes, u_lane_geom,
force_lanes, force_lane_geom, force_lane_block, y_shared_products,
y_atoms_per_block 3, zbl_in_force. Two runs where two numbers are given.

| Build | 64k x1 | 64k x8 | 1.024M x1 | 1.024M per rank x8 |
|-------|--------|--------|-----------|--------------------|
| rebased, E3Z | 2.85 / 2.84 | 3.55 / 3.55 | 38.5 / 38.5 | 40.7 / 40.6 |
| rebased, E3Z, HSA_XNACK=1 | 3.06 | 3.79 | 41.7 | 44.2 |
| rebased, default options | 8.84 / 8.79 | 9.73 / 9.70 | 134.6 / 134.7 | 137.4 / 137.3 |
| mi355x-fixes (stack s11), E3Z | 2.84 / 2.84 | 3.54 / 3.53 | 38.2 / 38.4 | 40.6 / 40.6 |
| upstream heads, default, HSA_XNACK=1 | 14.7 | 16.7 | 179.4 | 186.6 |
| upstream heads, default, stock migrate_cell_particles, HSA_XNACK=0 | 12.0 | 13.8 | 173.4 | 178.3 |
| LAMMPS-KOKKOS | 10.44 | 11.19 | 163.2 | 170.8 |

PE at steps 0 / 100 / 200 is equal to the references in all printed digits in
every exaStamp row: 64k x1 -11.028324610 / -10.936056095 / -10.997411560;
64k x8 -11.028324610 / -10.936064540 / -10.997493098; 1.024M x1 -11.028324610
/ -10.936074729 / -10.997480939; 1.024M x8 -11.028324610 / -10.936076322 /
-10.997493088. LAMMPS agrees in its 8 printed digits. The upstream heads
abort at HSA_XNACK=0 with this input (see cd5e3972), hence the two upstream
rows. first_iteration of the upstream heads: 1.06 / 2.0 / 8.9 / 13.9 s at
XNACK=1 and 1.6 / 1.9 / 21.2 / 23.1 s with the stock migrate; rebased E3Z:
0.20 / 0.37 / 0.59 / 1.9 s.

Upstream benchmark input data/benchmarks/snap_W/snap_W_64K.msp with
options/rebuild_every20.msp, 1 GPU, (md_loop of 200 steps - md_loop of 20
steps) / 180: rebased E3Z 3.24 ms/step, rebased default 9.20, upstream heads
118.3 (XNACK=0) and 177.3 (XNACK=1). PE at step 0 -11.028324610 in all.
With this input the trajectory is not the same in every run: PE at step 200
is -10.997145830 in most runs and differs in the 6th decimal in some (job
502689: upstream heads XNACK=1 1 of 3, XNACK=0 0 of 3; rebased default 0 of 4,
E3Z 1 of 4, stock lists 3 of 4, mirror off 1 of 4), with the same total and
initial kinetic energy. It occurs on the unmodified upstream heads and with
every variant, and not with the xyz input. The lattice operator fills the
cells from several threads and init_temperature_new draws the velocities per
cell in atom order, so the order of the atoms in a cell decides which atom
gets which velocity; that this is the cause has not been checked by a run.

Not tested on the rebased branches: the acceptance harness and the mirror
check / guard runs of mi355x-fixes, the eight non-SNAP potentials, runs longer
than 200 steps, unified memory mode (APU), CUDA, more than one species, fp32.

# History: FIXES.md of mi355x-fixes (exaStamp 9402ef5e)

Branch `mi355x-fixes` in three repositories, on top of the pinned commits
exaStamp 602d7ef0, onika 4c06340, exaNBody 7d340e5. One fix per commit; each
commit message has the measurements and job ids. Nothing here has been pushed.

All measurements: Lux (OLCF), 1 node, MI355X, ROCm 7.2.4, fp64, tungsten SNAP
(2J = 8) + ZBL benchmark, LAMMPS initial state, verlet NVE. "x8" = 8 ranks on
8 GPUs. Reference energy at step 0: PE -11.028324610 eV/atom, T 800.001 K.
Status: verified = results checked against the reference and timing measured;
timing only = no result check of its own; untested = not run.
Reporting convention: from fix 20 on, the in-SNAP ZBL overlay input only
(earlier sections also show the stock input); results with the a/4 lattice
shift are side notes only.

## Fixes

| # | Repo | Commit | Problem | Evidence | Status |
|---|------|--------|---------|----------|--------|
| 1 | onika | 406ecd0 | A 1D GPU launch of 2^32 threads or more wrapped silently: above 2,314,098 atoms per GPU the SNAP kernels skipped atoms and gave wrong energies with no message. Launches are now split below 2^31 threads; unsplittable oversized launches abort. | Step-0 PE at 2,316,800 / 2,560,000 / 4,096,000 atoms on one GPU: -1.79 / -2.67 / -5.80 before, -11.028324610 after (job 499535); T(100) at 4.096M 302.7 -> 86.384 K, LAMMPS 86.38 (499600). 64k and 1.024M results and step time unchanged. | verified (abort paths, CUDA and multi-rank above the limit untested) |
| 2 | onika | 5fbf514 | Every MPI rank scanned the plugins and wrote plugins.db. Now rank 0 only. | 8 x 64k: plugins.db 764,032 -> 95,585 bytes, scan 3.4 -> 1.3-2.1 s, step-0 PE identical (measured on branch mi355x-hang, commit 6e3e72c). | verified |
| 3 | onika | d218a10 | Adds ONIKA_CU_MALLOC_HOST / ONIKA_CU_FREE_HOST (page-locked host memory), needed by fix 6. | Part of the ghost series, see fix 6. | verified with fix 6 |
| 4 | onika | 0c626c0 | Managed memory blocks migrated between host and GPU; small domains (4 ranks x 8k atoms) hung. Blocks now stay host-resident (hipMemAdviseSetPreferredLocation); opt out with ONIKA_HIP_MANAGED_MIGRATION=1. Requires fix 9. | Hang: 3 of 11 runs without; with the advice not observed in 25/25 (4 ranks), 9/9 (2 ranks), 3/3 (8 ranks) (measured on mi355x-setup, commit d108257). Step time on this branch: SLOWER than migration, see "Integrated build" below. | verified for the hang; step-time cost measured |
| 5 | exaNBody | 95f51af | Ghost update staged through pageable memory. Page-locked host staging buffer for GPU runs. | Ghost series (mi355x-ghost 0b0e5c4), energies identical; timing see fix 7. | verified |
| 6 | exaNBody | eb6afe1 | Host code read the managed cell offset array that GPU kernels also read (host page fault plus GPU fault in the next kernel). Particle count kept in host memory. | First SNAP per-cell kernel 0.38-0.42 -> 0.02 ms; 8 x 64k median step 14.76 -> 12.33 ms (mi355x-ghost 8a2b91e). | verified |
| 7 | exaNBody | 9451829 | One pack and one unpack launch per ghost partner. Option batch_partners (default true): one launch for all partners; reverse unpack serialised per owned cell. | Energies identical at 64k x1/x4/x8, 128k x8; step time within noise on the stock lattice (64k x8 11.930 -> 11.905 ms), 1.3-1.7% with a shifted lattice (jobs 499700, 499729; mi355x-ghost d7f7765). This branch, 64k x8, true vs false: energies identical, 15.5 vs 16.0 ms/step (stock input), 12.66 vs 12.73 (overlay), one run each (499917). | verified (gpu_buffer_pack false with batching and more than 7 partners untested) |
| 8 | exaStamp | 2963fb2a | snap_force_optim work arrays were managed memory: the first SNAP call took 11 s at 64k and 151 s at 1.024M. Now device memory on GPU. | 1.024M: first_iteration 169.8 -> 19.6 s, first SNAP call 150.9 -> 0.21 s, PE/T identical (mi355x-setup 602a393e). This branch: first_iteration 0.52-0.55 s at 64k, 5.2 s at 1.024M (499917). | verified |
| 9 | exaStamp | f7328503 + 517c1339 | Pair potentials and force_to_accel read the managed species table on every call. Scanned once / mass cached. The two commits go together. | 64k x1 11.33 -> 10.85 ms/step, 64k x8 12.46 -> 11.76, ZBL 0.755 -> 0.494 ms at 64k, energies identical (job 499667; mi355x-ghost 0e105f93, 063bb708). | verified |
| 10 | exaStamp | 6018525e + f4d39899 | thermo_state read managed arrays from many OpenMP threads: livelock at 16 threads. Staged from one thread, then reduced on the GPU. | 4k / 64k / 1.024M x1 and 512k x8 with thermo in the loop; 64k loop 2.69-2.74 s vs 2.67-2.87 s without thermo (mi355x-thermo 3f481808, 5484f24e). All runs of job 499917 use the stock thermo input at 16 threads (also thermo every 20 steps): no hang, energies equal to the reference. | verified |
| 11 | exaStamp | e2f9b429 | With fix 4, zbl_multi_force gathers neighbor positions from host-resident arrays (136 ms per call at 1.024M). Optional slot `zbl: { r1, rc }` of snap_force_optim evaluates ZBL from the packed positions; opt-in, the input must drop zbl_multi_force. | This branch (499917), ms/step stock -> overlay input: 64k x1 14.5 -> 11.5, 1.024M x1 289 -> 155, 64k x8 15.5 -> 12.7; PE/T/P identical in all printed digits at 1 and 8 ranks, also at 2.56M atoms. (mi355x-zbl 8194b352, job 499801.) | verified (at most 8 atom types; needs the species slot) |
| 12 | exaStamp | 9e9b47b0 | pairs_per_block default 2 in fp64 is not the best choice on MI355X. Default 4 when the device name contains "MI355X" (fp64, 2J = 8); every other device unchanged. | Before integration (499601, 499712, 499753): 64k 12.15 -> 10.5 ms/step, 1.024M 168.5 -> 144.5, results identical. This branch (499917), 4 vs 2: stock input 64k 14.5 vs 15.7, 1.024M 289 vs 313, 64k x8 15.5 vs 17.2; overlay input 64k 11.5 vs 13.1, 1.024M 155 vs 180, 64k x8 12.7 vs 14.3; energies identical. | verified on MI355X. MI300A: 4 measured slower than 2, hence the device gate; other devices, fp32 untested |
| 13 | exaStamp | 8a46f830 | One-off first launches (force kernels without energy, displacement check) fell inside md_loop. Now run in first_iteration (config; disable with `warmup_first_launches: nop`). | On the pinned build (499662): md_loop 200 steps 13.4 -> 11.8 ms/step at 64k, 173.8 -> 167.1 at 1.024M; total wall time not reduced, only moved. On this branch with fixes 4 and 8 the first launches are cheap and the warm-up is neutral: 64k 14.5 vs 14.3 ms/step with vs without, 1.024M 289 vs 291; overlay 11.5 vs 11.6, 155 vs 155.5 (499917). It costs 24 ms (64k) / 0.3-0.44 s (1.024M); with ONIKA_HIP_MANAGED_MIGRATION=1 it takes 0.12-0.45 s at 64k and 1.3-1.7 s at 1.024M out of md_loop. Results identical. | verified; benefit only where first launches are expensive |
| 14 | onika | 5c88db1 | Host-resident placement per block (fix 4) is now one of three modes of ONIKA_HIP_MANAGED_PLACEMENT. New default `pool`: managed blocks are carved from host-resident 256 MB arenas, no migration, no prefetch. `host` (fix 4 behaviour) and `migration` remain as options. | Time loop equal to host mode, faster first_iteration, far better than both with neighbour rebuilds, no small-domain hang in 10/10; numbers in "Managed memory placement" below (job 500057; table in the commit message). | verified (runs longer than 200 steps and memory growth untested) |
| 15 | onika | 77390d7 | With pool placement (fix 14) every time-loop kernel works on host-resident memory. Device mirror: mirrored pool arenas each have a hipMalloc buffer of the same size; kernels get device addresses, host code host addresses; whole-arena hipMemcpy when the valid side changes. Default on with pool placement; ONIKA_HIP_DEVICE_MIRROR=0 restores fix 14 behaviour. | With 16 and 17: step time equal to page migration, see "Device mirror" below (jobs 501223, 501239). | verified (see limitations in "Device mirror") |
| 16 | exaNBody | c84137f + d27e570 | Grid kernels and ghost pack/unpack use a device image of the cells table pointing into the mirror; pair kernels walk a device memory copy of the neighbour streams. | update_force_energy_from_ghost 186 -> 18 ms per 200 steps at 64k (501168); zbl_multi_force 616 -> 69.5 ms per 200 steps at 64k, 26020 -> 803 at 1.024M (501223). Energies identical. | verified |
| 17 | exaStamp | 64103f79 + db7134ac + 828bebf6 | snap_force_optim kernels use the mirror and device memory copies of the SNAP tables, owned-cell list and particle offsets; the thermo GPU reduction takes the cells read-only (no copy back per thermo call). | 64k x1 overlay 11.3 -> 9.0 ms/step, stock 14.3 -> 9.1 (501223, 501239). Energies identical. | verified |
| 18 | onika | 9ced37b + 869eaa4 | Device mirror check mode (ONIKA_HIP_DEVICE_MIRROR_CHECK=1) makes the stale host side inaccessible (mprotect) while the device side is newer; a host access without host_read()/host_write() aborts with address, block and backtrace, reported once. Opt out with ONIKA_HIP_DEVICE_MIRROR_GUARD=0. | Fires on a deliberate bypass (jobs 501420, 501405; check mode alone missed it: exit 0 with wrong thermo); silent on SNAP in-SNAP ZBL 64k x1 / x8 with rebuilds and dumps (501418) and on eight non-SNAP potentials (501391, 501419). |
| 19 | onika | 733bbb8 | Blocks of the mirrored pool are packed at 64-byte instead of page granularity (ONIKA_HIP_DEVICE_MIRROR_BLOCK_BYTES=4096 restores pages). Cuts the bytes copied on every host/device transition. | lj symmetric (host-only force operator) 2098 -> 1589 ms per 100 steps (mirror off 1635); SNAP unchanged (501439 / 501440, 12/12 PASS each); mirrored volume -5.6% at 64k, -4.4% at 1.024M. |
| 20 | exaStamp | 1e1b8916 + 5d4dc8be + 627fccdf + fb5670e9 | snap_force_optim opt-in kernels, defaults unchanged: `force_adjoint: true` (reverse-mode force), `u_columns: 12` (column U), `y_shared_products: true` (shared-product Y), with their tables in the device copy. | In-SNAP ZBL, mirror on, NVE ms/step, 64k x1 / 64k x8 / 1.024M x1 / 1.024M x8: mirror only 9.02 / 9.98 / 137 / -; adjoint 7.10 / 8.0 / 108.2 / 110.5; + u_columns 6.31 / 7.11 / 95.1 / 97.2; + y_shared_products 6.06 / 6.84 / 89.3 / 92.1 (jobs 501304, 501384, 501489). PE equal to the references; per-atom dx/dv vs the original kernel at its own run-to-run level (501424); check + guard clean. MI300A: adjoint 11-13% (job f3sVtPzrmKXV). |
| 21 | onika | 733bbb8..85eec52 (8 commits; main ones 6bea9cb, cec5a48, 85eec52) | Device mirror hardening. Arenas are hipMallocManaged only (mmap arena, pre-fault and huge-page switches removed); arena copies follow HSA_XNACK (0 or unset: direct; 1: the first 4 uploads go through a 4 MB page-locked buffer); check mode now compares after every upload and download (before cec5a48 a SNAP run made 0 compares); periodic resync check and corruption test hooks. | 10 of 10 unit corruption cases and 5 of 5 in-application corruption runs abort; SNAP check runs make 2 compares per rank, 0 mismatches, guard on (jobs 501929, 502059); acceptance harness h9. Details in "Device mirror at onika 85eec52". | verified (limit: an error on the device side while it is the only valid side cannot be detected) |
| 22 | exaStamp | e860236b + f20694ea + 53453eb0 + 2baabdaa | snap_force_optim opt-in U kernel with one thread per (atom, group of rows): `u_lanes`, with the pair geometry stored by the pair list kernel: `u_lane_geom`. `SNAP_OPTIM_REPEAT` timing diagnostic. Defaults unchanged. | Used in rows A to E' of "Stack table" below; PE equal to the references. | verified (single species) |
| 23 | exaStamp | 998ded8c + 2993f0b0 + bac08c9f + cbd45197 | Opt-in force kernel with one thread per (atom, group of rows): `force_lanes`, `force_lane_geom`, `force_lane_buffer`, `force_lane_block` (the 7 groups of rows of 64 atoms in one block of 448 threads; new file snap_force_optim_block.cu); `y_term_batch: N` selects a compile-time kernel instance. 998ded8c alone made existing configurations 5-6% slower (run-time branch in the Y kernel); bac08c9f removes that. | Stack s9 (cbd4519, job 501929), 64k x1 / 64k x8 / 1.024M x1 / 1.024M per rank x8: control 5.44 / 6.22 / 77.4 / 80.5, block + shared products 3.49 / 4.21 / 44.5 / 46.8; PE equal to the references, check + guard clean. Device memory at 1.024M: control 9.9 GB, force_lane_buffer 28 GB, force_lane_block 14.0 GB. | verified (single species) |
| 24 | exaStamp | a8fedbbe + 9aa3f769 | Shared-product Y program with the chunk code instantiated per number of targets (1 to 5); the pair list kernel stores the force_lanes geometry (template flag). | "Stack table" below (s10, job 502059): best row 3.05 / 3.75 / 39.7 / 41.6. PE identical to 9 decimals. Position / velocity deviation against the parent after 200 steps (64k): 4.3e-14 / 9.4e-13, equal to the deviation between two runs of one binary; the GPU path is not bitwise reproducible run to run (source not located), so an unchanged summation order rests on the source, not on a measurement (job 502048). | verified (the loop for blocks with atoms of different species is not exercised: single-species input only) |
| 25 | exaStamp + exaNBody | b70f4d41 + a1d8c8fd; exaNBody 7c48288 | Opt-in operator `update_force_from_ghost` (ghost update of forces only), selected with `compute_force_epilog: [update_force_from_ghost, force_to_accel]`; `EXANB_GHOST_UPDATE_TIMERS` host wall time per ghost section. | Best row + operator (502059): 64k x8 3.67 against 3.75 ms/step, 1.024M per rank x8 41.5 against 41.6; PE identical; first_iteration at 64k x8 449 against 318 ms. | verified. Valid only if no force operator writes per-atom energies on ghost atoms; documented, not enforced |
| 26 | exaStamp | f0db4f3 (= 32aa8d9 of mi355x-yfs) | `y_atoms_per_block` accepts 3 (opt-in; default stays 2 in fp64, 4 in fp32; no kernel code changed). | Stack s11 (job 502125), best row 2 -> 3 atoms: 3.05 -> 2.99 / 3.78 -> 3.68 / 39.2 -> 37.9 / 41.9 -> 40.4; PE identical; deviation at run-to-run level (502080). 4 atoms: slower (3.18). MI300A: 4 atoms 22% slower than 2; 3 not run there. | verified on MI355X (blocks with atoms of different species and fp32 with 3 atoms untested) |
| 27 | exaStamp | f6ca7d9 (= e1cefed / 7b17ddf of mi355x-uz) + doc commit | Opt-in `zbl_in_force`: with `zbl` and `force_lane_block` the ZBL term of each SNAP pair is added in the force kernel and the pairs between the SNAP and ZBL cutoffs in the pair list kernel; the ZBL kernel is not launched. Fatal without zbl, without force_lane_block, with fp32 ZBL or more than 2 particle types. | Stack s11, on top of 3 atoms: 2.99 -> 2.84 / 3.68 -> 3.54 / 37.9 -> 37.9 / 40.4 -> 40.3. PE identical to 9 decimals; per-atom forces at steps 10 and 20 (64k) differ in the last printed digit on 0.2-0.4% of atoms (502099). Why the 1.5 ms ZBL kernel saved at 1.024M does not show in the step time is not explained. | verified, single species. Not tested: 2 particle types, virial field, triclinic cell. The option keeps its own copy of the pair list geometry code (snap_optim_zbl.h): changes to the pair list functor must be made in both |

Dropped: a reported ZBL slowdown with 16 host threads could not be reproduced
on the pinned build (0.92-1.08 ms at 1 to 16 threads, jobs 499663, 499668); the
real host cost was the species-table read removed by fix 9.

## Integrated build (fixes 1 to 13; fix 14 was added later, see next section)

Build job 499916 (onika 0c626c0, exaNBody 9451829, exaStamp 8a46f830; this
file was added afterwards and changes no code), verification job 499917, 200
steps, 16 OpenMP threads per rank, stock thermo input. NVE_scheme ms/step, two
runs where two numbers are given.

| Case | pinned build | fixes 1, 12, 13 only | stock input, default | stock input, MIGRATION=1 | overlay input, default | overlay input, MIGRATION=1 |
|------|------|------|------|------|------|------|
| 64k x1 | 13.3 | 10.3 | 14.5 / 14.4 | 9.4 | 11.5 / 11.6 | 9.1 |
| 1.024M x1 | 173 | 143.4 | 289.4 / 289.5 | 140.3 | 154.7 / 156.1 | 136.5 |
| 64k x8 | not measured here | not measured | 15.5 / 15.5 | 10.3 | 12.6 / 12.7 | 10.3 |

(Columns 2 and 3 were measured with thermo printed at the first and last step
only, jobs 499535, 499753; MIGRATION=1 columns are single runs.)

- Results: PE, T, P identical in all printed digits in every run of 499917
  (stock and overlay input, pairs_per_block 4 and 2, batch_partners true and
  false, advice and migration, warm-up on and off). 64k and 1.024M traces at
  steps 0, 1, 20, ..., 200 equal the traces of the earlier builds; 64k x8:
  step 0 -11.028324610, step 100 -10.936064540, step 200 -10.997493098.
- Above 2^32 threads per launch: 2,560,000 atoms on one GPU, step-0 PE
  -11.028324610 (stock and overlay); 4,096,000 atoms, -11.028324610 (stock).
- first_iteration: 0.52-0.55 s at 64k, 5.2 s at 1.024M (pinned build: about
  12 s and 170 s).
- Known cost (this build, host mode of fix 4): the step is slower than with
  ONIKA_HIP_MANAGED_MIGRATION=1 in every case measured here, and with the
  stock input it is slower than the pinned build (ZBL 3 ms per call at 64k,
  137 ms at 1.024M; SNAP 9.7 vs 8.6 ms at 64k). The overlay input removes the
  ZBL part only. The pool default of fix 14 has the same step time as host
  mode; why migration is still not the default is in the next section.
  ONIKA_HIP_MANAGED_MIGRATION=1 remains a synonym of
  ONIKA_HIP_MANAGED_PLACEMENT=migration.
- Overlay input: (local benchmark tree) dev/inputs/
  input_snap_W_zbl_overlay.msp (copy of the benchmark input with the
  compute_force block changed; the pinned benchmark input is untouched). The
  runs above set the same compute_force block through an override file.

## Managed memory placement (fix 14, onika 5c88db1)

Default ONIKA_HIP_MANAGED_PLACEMENT=pool. Matching install:
exastamp_snap/dev/install_place/install_final.tar; measurements of job 500057
(not re-run for this file; the full table is in the commit message of 5c88db1).
ms/step at 64k x1 / 64k x8 / 1.024M x1, 200-step benchmark:

| Mode | stock input | overlay input |
|------|------|------|
| pool (default) | 14.25 / 15.33 / 274.6 | 11.27 / 12.46 / 153.6 |
| host | equal to pool | equal to pool |
| migration | 9.30 / 10.23 / 142.0 | 8.97 / 9.90 / 137.5 |

- Migration is faster in the 200-step benchmark but collapses when neighbour
  lists are rebuilt. Forced rebuilds, overlay input, ms/step at 64k / 1.024M:
  pool 11.98 / 162.8, host 20.72 / 260.2, migration 265.9 / 781-1132; one
  migration run at 64k stalled. Migration is also the mode in which the
  small-domain hang occurs.
- first_iteration with pool: 0.2-0.5 s at 64k, 1.3-1.5 s at 1.024M.
- Small-domain hang, 8k atoms per rank: without placement 3 hangs in 11 runs at
  4 ranks; integrated build with host mode 10/10 runs complete (series 13,
  V130-V139); pool build 10/10 (series 14, V140-V149: 4 ranks 4/4, 8 ranks
  4/4, 2 ranks 2/2).
- Stack: ROCm 7.2.4, amdgpu 7.1.3.31500000, kernel 5.14.0-687.75.1.el9_8.

## Device mirror (fixes 15 to 17, branch mi355x-devmem)

Branch `mi355x-devmem` on top of mi355x-fixes: onika 77390d7, exaNBody
d27e570, exaStamp 828bebf6 plus this file. Build tree:
exastamp_snap/dev/install_devmem/tree_b4.tar (untars to /tmp/snapr_devmem,
prefix /tmp/snapr_devmem/install; onika 1521e34 adds
ONIKA_HIP_DEVICE_MIRROR_VERBOSE as a second name for _STATS).

The particle arrays of the grid are allocated from mirrored pool arenas. A
GPU launch gets a device image of the cells table whose pointers are shifted
to the device side; host code keeps the host addresses. One state per process
(host newer / synced / device newer); non const Grid::cells() declares a host
write, const cells() a host read, Grid::kernel_cells(gpu, write) a device
use. A copy of the used arena extents (hipMemcpy) happens only when the side
that is about to be used is stale. No page migration, no hipMemPrefetchAsync,
no per-block UVM call. Read-only side data of the kernels (neighbour streams,
SNAP tables, owned-cell list, particle offsets) is copied to plain device
memory and refreshed when its source changes.

Switches: ONIKA_HIP_DEVICE_MIRROR=0 (off, exactly the pool behaviour of
fix 14); ONIKA_HIP_DEVICE_MIRROR_CHECK=1 (when the state leaves "synced" by a
write the two sides are compared and the run aborts on a difference; a side
that becomes stale is filled with NaN; device images are compared with their
host source at every reuse; 64k x1 overlay 9.3 against 9.0 ms/step, stock
10.5 against 9.1);
ONIKA_HIP_DEVICE_MIRROR_STATS=1 (copies, volume, time at exit);
ONIKA_HIP_DEVICE_MIRROR_TRACE=N (backtrace of N copies).

NVE ms/step, 200 steps, 16 threads per rank, two runs (jobs 501223 on lux004
and 501239 on lux081); "off" = ONIKA_HIP_DEVICE_MIRROR=0 in the same jobs;
migration from job 500057 (not re-run):

| Case | stock: mirror | off | migration | overlay: mirror | off | migration |
|------|------|------|------|------|------|------|
| 64k x1 | 9.09, 9.10 | 14.32, 14.27 | 9.30 | 8.99, 9.08 | 11.34, 11.42 | 8.97 |
| 64k x8 | 10.11, 10.07 | 15.07, 15.40 | 10.23 | 9.86, 9.92 | 12.38, 12.48 | 9.90 |
| 1.024M x1 | 140.1, 138.8 | 284.5, 269.5 | 142.0 | 137.6, 136.4 | 155.7, 154.5 | 137.5 |

- PE/T/P at steps 0/100/200 identical to mi355x-fixes in every run (64k x1,
  64k x8, 1.024M; stock and overlay input; mirror on, off and CHECK=1; stock
  thermo at 16 threads; thermo with gpu_reduction: false).
- Forced neighbour rebuilds (rcut_inc 0.3 ang, 64k x1): stock 9.74, 9.74
  ms/step, overlay 9.67, 9.78; 3 uploads and 3 downloads of 46 MB per run
  (47 ms and 10 ms in total). Same energies, also with CHECK=1.
- Copies in a run without rebuild: one upload and one download per rank
  (41 MB at 64k, 578 MB at 1.024M).
- first_iteration, mirror / off: 64k x1 overlay 0.217, 0.216 / 0.202, 0.203 s;
  stock 0.245-0.260 / 0.210, 0.212 s; 64k x8 stock 0.556, 0.599 / 0.627,
  0.500 s, overlay 0.443, 0.441 / 0.421, 0.437 s; 1.024M stock 1.593, 1.607 /
  1.507, 1.493 s, overlay 1.400, 1.419 / 1.336, 1.359 s. The first upload is
  slower than later ones (222 ms for 578 MB against 2.5 ms per 46 MB later),
  hence 5-6% more at 1.024M.
- Strong scaling, 1.024M atoms on 8 ranks (128k per rank), job 501254
  (lux154), mirror (two runs) / off: stock 19.31, 19.26 / 54.9 ms/step
  (zbl_multi_force 0.70 / 31.3), overlay 18.91, 18.95 / 22.7. first_iteration
  stock 0.864, 0.807 / 0.737 s, overlay 0.703, 0.780 / 0.719 s.
- Acceptance harness exastamp_snap/dev/accept, job 501294 (lux030): 22 runs,
  all PASS, no flag. Includes forced rebuilds at 64k x8 (11.4 against 13.7
  ms/step with the mirror off) and 1.024M (145.2 against 163.3), and 2000
  steps at 64k x8 overlay: 9.91 against 12.34 ms/step, same PE at step 2000,
  host RSS and GPU memory flat from step 200 to 1900 (GPU 1977 against 1719
  MB per card).
- Node dependence: 64k x8 overlay gave 11.2-11.3 ms/step on lux327 (job
  501185) and 9.86-10.0 on lux004, lux080, lux081; per-rank SNAP time differs
  by up to 10% between GPUs of a node.
- Limitations: device memory use of the particle arrays doubles the footprint
  of the mirrored arenas (host + device); the state is per process, so any
  host write to particle data between kernels costs a full download and
  upload (seen only at rebuilds, dumps and host thermo here); operators that
  were not run in this benchmark (other potentials, other integrators, I/O)
  go through Grid::cells() and are therefore correct by construction but
  their copy counts are unmeasured; runs longer than 2000 steps, CUDA devices
  and multi-rank runs below 32k atoms per rank untested; migration was not
  re-measured on the same nodes.

## Stack table (fixes 1 to 25; build s10, job 502059, lux392)

exaStamp a1d8c8f, exaNBody 7c48288, onika 85eec52; install
exastamp_snap/dev/install_stack (install_s10.tar / tree_s10.tar). In-SNAP ZBL
input only, mirror on, HSA_XNACK=0 unless stated, 200 steps, 16 threads per
rank. NVE ms/step, mean of two runs. Rows A to E' use u_lanes + u_lane_geom.
"1.024M x8" is 1.024M atoms per rank on 8 GPUs (160^3 cells, 8.19M atoms).

| Row | 64k x1 | 64k x8 | 1.024M x1 | 1.024M x8 |
|-----|------|------|------|------|
| default, no options | 8.94 | 9.78 | 135.1 | 137.6 |
| A force_adjoint + y_shared_products | 5.07 | 5.75 | 74.0 | 76.1 |
| B force_lanes + force_lane_geom + y_shared_products | 4.46 | 5.12 | 59.5 | 61.7 |
| E B with force_lane_block, y_term_batch 8 instead of shared products | 3.55 | 4.31 | 47.9 | 49.9 |
| E' B + force_lane_block (best) | 3.05 | 3.75 | 39.7 | 41.6 |
| E' with HSA_XNACK=1 | 3.17 | 3.88 | 41.6 | 43.7 |
| A with HSA_XNACK=1 | 5.32 | 5.99 | 78.2 | 80.6 |
| E' with CHECK=1 (guard on) | 3.45 | 4.80 | 40.6 | 42.9 |

- LAMMPS-KOKKOS on the same machine: 10.42 ms/step at 64k x1, 11.06 at
  64k x8.
- PE at steps 0/100/200 equal to the references in every run. Check mode:
  2 compares per rank on every rank, 0 mismatches.
- Device memory at 1.024M x1: A 9.9 GB, E' 14.0 GB per card.
- first_iteration E', XNACK=0 / XNACK=1: 0.17 / 0.22-0.35 s (64k x1), 0.32 /
  0.36 (64k x8), 0.58 / 1.08 (1.024M x1), 1.71 / 2.2 (1.024M x8).
- Run convention: HSA_XNACK=0 set by the run script; the benchmark package
  profile (HSA_XNACK=1) is not edited. Numbers in the sections above this
  one were measured with HSA_XNACK=1.
- The 8-GPU excess over one GPU (about 0.7 ms at 64k per rank) is load
  imbalance of the RCB cuts (60899 to 67301 atoms per rank) and host-staged
  MPI copies.
- Measured and rejected: y_term_batch together with shared products, Y
  blocks of 256 or 512 threads, 1 or 4 atoms per Y block, an atom-parallel
  Y kernel (reads of the U totals from global memory are 4 times slower),
  interleaved or 16-bit index streams, removal of the zero padding, a
  64-thread launch bound, GPU-aware MPI (UCX aborts), UCX thresholds.
- Not in this build: af60f78 (per-rank SNAP_OPTIM_TIMERS; conflicts); fixes
  26 and 27 (next table).

## Stack table s11 (fixes 26 and 27; job 502125, lux323)

exaStamp f6ca7d9, exaNBody 7c48288, onika 85eec52; install_s11.tar. Same
conditions as the table above. E' is the best row of that table.

| Row | 64k x1 | 64k x8 | 1.024M x1 | 1.024M x8 |
|-----|------|------|------|------|
| A control | 5.06 | 5.79 | 72.9 | 76.6 |
| E' | 3.05 | 3.78 | 39.2 | 41.9 |
| E3 = E' + y_atoms_per_block: 3 | 2.99 | 3.68 | 37.9 | 40.4 |
| E3Z = E3 + zbl_in_force (best) | 2.84 | 3.54 | 37.9 | 40.3 |
| E3 with HSA_XNACK=1 | 3.16 | 3.87 | 41.2 | 43.4 |
| E3Z with HSA_XNACK=1 | 3.02 | 3.74 | 40.8 | 43.4 |
| E3Z with CHECK=1 (guard on, one run) | 3.23 | 4.06 | 38.9 | 41.4 |

- PE equal to the references in all 62 runs; check mode 2 compares per rank,
  0 mismatches. The s10 install on the same node reproduces rows E' and A.
- Device memory at 1.024M: 14.0 GB per card for E', E3 and E3Z.
- The LAMMPS node-health runs of jobs 502059 and 502125 did not start (run
  script defect, fixed afterwards); node health for these two jobs rests on
  the energies and the same-node control rows.
- MI300A (Tuolumne, same branch at fix 25, job f3sa723pvfqH, HSA_XNACK=0),
  64k x1 / 64k per rank x4 / 1.024M x1 / 1.024M per rank x4: default 16.56 /
  17.10 / 259.2 / 265.2; A 10.59 / 11.03 / 158.7 / 163.3; E' 5.77 / 6.13 /
  77.3 / 80.7; LAMMPS-KOKKOS 22.13 at 64k x1 in the same job. PE equal to
  the references. Fixes 26 and 27 not run on MI300A.

## Device mirror at onika 85eec52 (fix 21)

Supersedes the switch list and the check-mode description of the section
"Device mirror (fixes 15 to 17)" above.

### What it is

The grid cell allocator (particle arrays) is the only mirrored allocator (`exaNBody grid.h`,
`m_cell_allocator->set_device_mirrored(...)`). Its host arenas are `hipMallocManaged` memory; every arena has a
`hipMalloc` device buffer of the same size, so the device address of a block is its host address plus a per arena
constant. Host code always uses host addresses. Kernels that go through `grid.kernel_cells(gpu_exec)` get device
addresses and never touch host memory.

One state drives the copies: HOST_NEWER (only the host side is valid), SYNCED, DEVICE_NEWER (only the device side
is valid). `host_write()` before host code modifies mirrored memory, `host_read()` before it reads it,
`device_acquire(write)` before a kernel is given device addresses. Copies are synchronous and happen only when the
state requires one. A SNAP run does one upload at the first force computation and one download at exit.

### Switches (environment, read once at start)

| Variable | Default | Effect |
|---|---|---|
| `ONIKA_HIP_DEVICE_MIRROR` | on | `0` disables the mirror: the state never leaves HOST_NEWER, kernels use the managed host arenas |
| `ONIKA_HIP_DEVICE_MIRROR_STATS` (or `_VERBOSE`) | off | `1` prints copies, volumes, times, memory and the copy mode at exit |
| `ONIKA_HIP_DEVICE_MIRROR_CHECK` | off | `1` turns the compares on (see below) |
| `ONIKA_HIP_DEVICE_MIRROR_GUARD` | on with CHECK | `0` keeps the compares without the host page protection |
| `ONIKA_HIP_DEVICE_MIRROR_CHECK_RESYNC` | 0 | `N`: with CHECK, every N-th device write acquisition forces a download and a new upload |
| `ONIKA_HIP_DEVICE_MIRROR_STAGE_UPLOADS` | follows HSA_XNACK | `N`: arena copies go through the page-locked buffer for the first N uploads, then direct; `0` = always through the buffer |
| `ONIKA_HIP_DEVICE_MIRROR_STAGE_MB` | 4 | size of the page-locked buffer; `0` makes every copy direct |
| `ONIKA_HIP_DEVICE_MIRROR_LIVE_ONLY` | on | `0` copies the whole used part of every arena and keeps device memory of arenas without live blocks |
| `ONIKA_HIP_DEVICE_MIRROR_BLOCK_BYTES` | 64 | block granularity; `4096` gives page granular blocks |
| `ONIKA_HIP_DEVICE_MIRROR_FIRST_ARENA_MB` | 64 | size of the first arena (arenas double up to `ONIKA_HIP_MANAGED_ARENA_MB`, 256) |
| `ONIKA_HIP_DEVICE_MIRROR_TRACE`, `_TRACE_SKIP` | 0 | backtrace for N copies after skipping some |
| `ONIKA_HIP_DEVICE_MIRROR_TEST_WHOLE_UPLOADS` | 0 | test hook for `tests/device_mirror_release.cu` |
| `ONIKA_HIP_DEVICE_MIRROR_TEST_CORRUPT` | none | test hook: `uN` flips one bit of the device side after upload N, `dN` one bit of the host side after download N |

Removed in 6bea9cb and 85eec52: the mmap arena option, the pre-fault switch and the huge-page switch. Arenas are
managed memory only.

### Copy mode follows HSA_XNACK

`HSA_XNACK` is read at init. With `HSA_XNACK` 0 or not set, arena copies are direct between host and device
memory. With `HSA_XNACK=1` the first direct copy of a managed range costs about 1 ms per MB (462 MB first upload on
MI355X: 209 ms direct, 41 ms through the buffer, 27 ms direct with XNACK=0), so the first 4 uploads go through a
4 MB page-locked buffer and later ones are direct. DeviceBuffer uploads and the check compares always use the
buffer. The stats line prints the mode, for example
`arenas direct (HSA_XNACK off, 104 direct)` or
`arenas through a 4 MB page-locked buffer for 4 uploads then direct (HSA_XNACK=1, 0 direct)`.

HSA_XNACK=0 is the standard run setting on Lux and Tuolumne.

### Check mode

`ONIKA_HIP_DEVICE_MIRROR_CHECK=1` compares the two sides byte for byte and aborts on a difference
(`onika device mirror check FAILED (upload|download|host write) : block #.. : N of M bytes differ, first at offset ..`):

- after every upload,
- after every download, the one made at exit included,
- at exit if the state is SYNCED,
- each time the state leaves SYNCED.

Each time one side becomes stale it is filled with a NaN pattern. While the device side is the only valid one, the
host pages of the mirrored blocks are made inaccessible (mprotect), so host code that touches them without
`host_read()` / `host_write()` stops on a SIGSEGV reported with the address and a backtrace
(`ONIKA_HIP_DEVICE_MIRROR_GUARD=0` turns this part off).

`ONIKA_HIP_DEVICE_MIRROR_CHECK_RESYNC=N`: every N-th `device_acquire(true)` made while the device side is the
valid one downloads, poisons the device side, uploads again and compares. This is the periodic check: a plain
compare is not possible in that state because the host side is stale by design. Results must not change. Cost with
N=7 on MI355X: 1M atoms 1 rank 33 s against 20 s, 8M atoms 8 ranks 47 s against 30 s for 100 steps.

The stats line `onika device mirror checks` gives the number of compares by kind, MB, ms and resyncs. Before
cec5a48 the only compare was the one on leaving SYNCED, which a SNAP run never reaches, hence "0 checks".

Documented limit: an error on the device side made while the device side is the only valid one cannot be seen by a
compare, because there is nothing valid to compare it with. The check covers the copies, and changes made to
either side while both were valid.

Evidence (onika 85eec52, MI355X): 10 of 10 unit corruption cases and 5 of 5 in-application corruption runs abort
with rc=134; SNAP acceptance check runs report 2 or 6 compares per rank; the other potentials 2 to 233.

### Which kernels use host arena memory in place

Safe under XNACK=0 because all kernel-visible blocks are hipMallocManaged or device memory; not safe by
construction. A plain host allocation (malloc, mmap) for the arenas would only work once every site below uses
device addresses or a device buffer.

Use device addresses when the mirror is on:

- `compute_cell_particle_pairs.h:179-180`, `compute_cell_particles.h:174-175, 211-212, 257-258`,
  `reduce_cell_particles.h:204-205`, through `grid.kernel_cells(gpu_exec)` / `kernel_cells_accessor`
- neighbor streams through `GridChunkNeighbors::device_data()` (DeviceBuffer)
- `grid_update_ghosts.h:152` when `gpu_cells` is true
- `snap_force_optim.cu:293` (cells) and `:180` (coefficients, DeviceBuffer)
- `particle_displ_over.cu`, through reduce_cell_particles

Host pointers handed to kernels in place:

- `grid.h:361-362`: `vector_data(m_cell_particle_offset)` inside `kernel_cells_accessor`
- `kernel_cells()` falls back to host `cells()` when `device_cells()` is null (mirror off, or allocator not mirrored)
- `grid_update_ghosts.h` with `create_cell_particles` (ghost creation at init and at each rebuild): host cells
- `update_ghost_functors.h:236`, `update_from_ghost_functors.h:221`: `vector_data(m_sends[i].m_particle_i)` index
  tables; send / receive buffers when not allocated on the device; `grid_cell_values->data().data()`
- `particle_displ_over.cu:51`: `vector_data(m_backup_data[cell])`
- `reduce_grid_cell_values.h`, `average_neighbors.cu:159` (`grid->cells_accessor()`),
  `fluid_friction.h:145-147` (`grid->cells()`)
- exaStamp: `ttm/ionic_electronic_heat_transfer.cu:259` (`grid->cells()`), `ttm_laplacian.h`, `ttm_te_update.h`,
  `rebo_params.h`
- potential parameter tables captured in functors (CudaMMVector, managed pool); not enumerated per potential

Host only, no kernel launch: `compute_pair_multimat.h`, `gaussian_noise.h`, `uniform_noise.h`,
`backup_r_lt_move_data.cpp`, `simulation_stats.cpp`, LCHBOP, deepmd.

The list comes from code reading. The supporting runs: SNAP acceptance set and the non-SNAP potentials pass with
XNACK=0, mirror on and off; check + guard passes, so no kernel or host code touches a host arena in place while the
device side is the valid one. The in-place accesses above happen in the HOST_NEWER and SYNCED states. Non-managed
arenas with XNACK=0 were not tested (a GPU fault can reset the node).

### HSA_XNACK and managed memory (reading, not checked against the ROCm sources)

With XNACK=1, managed (SVM) ranges are mapped for the GPU lazily, through retry faults at the first GPU side access,
including copies made by the runtime from a managed range. With XNACK=0 they are made accessible up front. The
managed arenas are therefore what makes the XNACK setting visible in the mirror timings; the device buffers are not
affected.

### MTP, PACE and POD regression inputs

`mtp`, `pace` and `pod` abort at start with `Unable to add operator 'mtp_init' to batch | Factory was unable to
create operator 'mtp_init'` (same for `pace_init`, `pod_init`), rc=134, in every mirror mode. The pinned baseline
install aborts the same way on the same inputs (job 501852). Cause: these plugins are not built
(`EXASTAMP_MLIP_MTP_BUILD`, `EXASTAMP_MLIP_PACE_BUILD`, `EXASTAMP_MLIP_POD_BUILD` are OFF in the build
configuration; the installed MLIP plugins are Deepmd, Snap, SnapLegacy, SnapOptim). Not related to the mirror.

## Known limitations (no code change)

- The pool never returns arenas, its free lists do not coalesce, and blocks
  are rounded to 4 KB pages. Runs longer than 200 steps and memory growth are
  untested.
- The warm-up commit (fix 13) is neutral on this build.

- gpu_buffer_pack: false (host pack path) is unusable on a discrete GPU with
  managed cell memory: 200-step loop 33.7 s at 4k and 181.8 s at 64k with one
  thread (67-78 times the GPU pack default 0.43 / 2.72 s); with 16 threads it
  livelocks (killed after 4 min). Job 499689, build 5484f24. A fix needs a host
  shadow copy or explicit device-to-host copies of the ghost fields in exaNBody.
- Other host OpenMP loops that read managed objects from many threads are
  listed in exastamp_snap/attrib/managed_host_loops.txt (98 entries, from
  source reading only, untested). Highest risk: exaNBody
  src/mpi/update_ghosts_comm_scheme.cpp:160/275/396/453, chunk_neighbors_execute.h:100,
  exaStamp simulation_thermodynamic_state_rigidmol.cpp:98, check_temperature.cpp:87.
- Multi-rank runs below 32k atoms per rank were not run on this branch
  (nodes were lost with such runs on earlier builds).

## Tried, not sufficient (not in this branch)

- exaNBody mi355x-nbhstage 5e98190 / 6680be9 (host staging of the neighbor
  comm scheme): comm-scheme build 5-50 times cheaper, but the 4 x 8k run still
  hung and a node was lost on run 4.
- Explicit hipMemPrefetchAsync of the managed blocks to the device: reaches
  the migration step time (137 ms/step at 1.024M) but loses kernel updates
  when the host faults pages of a prefetched range back while a kernel runs:
  12/12 and 7/7 variants of a stand-alone reproducer corrupt, and the
  application gives a wrong, run-dependent step-0 PE. Rejected; kept only on
  the side branch mi355x-placement-prefetch-wip. Reproducer and README:
  exastamp_snap/rocm714/place/ (uvm_arena.cpp, README_uvm_arena.md).

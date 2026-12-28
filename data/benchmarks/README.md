# Benchmarks

Ready-to-use inputs of the performance tests. One folder per potential, `options/` holds small files to add on the
command line, after the input file, to change one setting.

`adastra/`: 8 potentials (LJ, SW, EAM, MEAM, REBO, ReaxFF, UO2, SNAP) with the fastest settings on MI300A and MI250X, job script and reference times.

## SNAP W + ZBL (`snap_W`)

Physics of the LAMMPS-KOKKOS SNAP benchmark: BCC tungsten at 800 K, SNAP 2J = 8 + ZBL, NVE, dt = 0.5 fs, 200 steps.
Potential: Wood and Thompson, arXiv:1702.07042 (`W_2940_2017_2`, file distributed with LAMMPS).
Needs an exaStamp with the option `zbl` of `snap_force_optim`, and exaNBody's `mdSnap` contrib.

| input | atoms | |
|---|---|---|
| `snap_W_64K.msp` | 64,000 | 1 GPU |
| `snap_W_256K.msp` | 256,000 | 4 GPUs, 64K atoms each |
| `snap_W_512K.msp` | 512,000 | 8 GPUs, 64K atoms each |
| `in.snap_W` | any | matching LAMMPS input |

Run from the `snap_W` folder (the potential files are searched in the current folder), one MPI process per GPU:

```bash
cd snap_W
exaStamp snap_W_64K.msp                                               # 1 GPU
exaStamp snap_W_64K.msp ../options/rebuild_every20.msp                # neighbor lists rebuilt every 20 steps
srun -n 8 <one GPU per task> exaStamp snap_W_512K.msp ../options/rebuild_every20.msp
```

LAMMPS-KOKKOS, same system (sizes: see the first line of each input file):

```bash
lmp -k on g 1 -sf kk -pk kokkos neigh half newton on neigh/transpose on comm device gpu/aware on \
    -v x 20 -v y 40 -v z 40 -v every20 1 -in in.snap_W
```

### Options

| file | effect |
|---|---|
| `rebuild_every20.msp` | rebuild every 20 steps instead of when an atom has moved by half the skin (used for the timings below) |
| `steps_20.msp` | short run, to remove the start-up from the timings |
| `snap_lanes.msp` | SNAP lane kernels, ZBL in the force kernel (GPU, 2J = 8, fp64): same results |
| `separate_zbl.msp` | ZBL in its own operator, as before the option `zbl`: same results, slower |
| `ell_lists.msp`, `chunk_lists.msp` | kind of neighbor lists, both written on the GPU |
| `meam_reference_kernel.msp` | MEAM: `meam_alloy_force` instead of `meam_alloy_force_opt`, same physics |
| `gpu_aware_mpi.msp` | several GPUs: MPI reads GPU memory directly. Needs a GPU-aware MPI (Cray: `MPICH_GPU_SUPPORT_ENABLED=1`) |
| `small_migration_buffer.msp` | several GPUs: smaller send buffers at rebuilds, for small homogeneous systems |
| `no_load_balancing.msp` | several GPUs: partition at the start only, for homogeneous systems |

### Environment on AMD GPUs

Set `HSA_XNACK=0`, and on MI250X also `HSA_ENABLE_SDMA=0` (against hangs in GPU copies). Nothing else is needed: exaStamp
chooses the memory mode from the GPU.

### GPU memory mode

`configuration.onika.gpu_memory` in an input file, or `--onika-gpu_memory <mode>` at the end of the command line. It says where the
memory shared by the CPU and the GPU lives. The mode in use is printed at start-up: `GPU memory: mirror (auto, <name of the GPU>)`.

| mode | what it does | GPUs | `HSA_XNACK` (AMD) |
|---|---|---|---|
| `auto` | default of exaStamp: `pool` on GH200 and MI300A, `mirror` on MI250X and MI355X, `standard` on A100 and other NVIDIA GPUs | all | 0 |
| `standard` | one managed allocation per array, pages move between CPU and GPU on demand: the behavior before this option | all, not advised on MI355X | 1 |
| `pool` | arrays grouped in large managed blocks | all | 0 |
| `mirror` | `pool`, plus a copy of the particles in GPU memory | AMD | 0 |
| `unified` | ordinary CPU memory, used directly by the GPU | APU: MI300A | 1 |

A mode that the GPU cannot use stops the run, with a message that says what to change.

### What to expect

Energies per atom: potential energy -11.028324610 eV at step 0; total energy constant within 1e-5 eV during the run.
The atoms are not always created in the same order by several threads, so the velocities, and the last digits of the
other energies, can change from run to run: use `OMP_NUM_THREADS=1` to compare two runs digit by digit.

Time per step: `(md_loop of the 200-step run - md_loop of the run with steps_20.msp) / 180`, `md_loop` being in ms in the
profile printed at the end of a run. With `rebuild_every20.msp`, 64K atoms per GPU, ROCm 7.2.0, CINES Adastra, 2026-12-23:

| ms/step | 1 GPU | full node | full node, all multi-GPU options |
|---|---|---|---|
| MI300A, unified memory | 17.6 | 20.0 (4 GPUs) | 18.1 |
| MI250X, `HSA_XNACK=0` | 60.3 | 64.7 (8 GPUs) | 62.8 |

All multi-GPU options: `gpu_aware_mpi.msp`, `small_migration_buffer.msp`, `no_load_balancing.msp`.

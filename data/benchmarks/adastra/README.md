# Benchmarks on CINES Adastra (MI300A, MI250X)

Inputs of our performance tests, with the fastest settings found on each machine: 8 potentials, one GPU and one full node.
The physics is the same on both machines, only the cells of the grid differ.

| folder | potential | system | atoms per GPU |
|---|---|---|---:|
| `lj_Ar` | Lennard-Jones, 2.5 sigma | FCC, T* = 1.44 (LAMMPS `in.lj`) | 221,184 |
| `sw_Si` | Stillinger-Weber | diamond Si, 1000 K | 262,144 |
| `eam_Cu` | EAM, two passes | FCC Cu, 1600 K (LAMMPS `in.eam`) | 221,184 |
| `meam_Ni` | MEAM, `meam_alloy_force_opt` | FCC Ni, 300 K | 262,144 |
| `rebo_CH` | REBO | crystalline polyethylene, 300 K | 221,184 |
| `reaxff_HNS` | ReaxFF, charges equilibrated to 1e-6 | HNS crystal, 300 K (LAMMPS `in.reaxff.hns`) | 116,736 |
| `uo2_EAM_PPPM` | EAM + Coulomb with PPPM | UO2, 2000 K | 196,608 |
| `snap_W` | SNAP 2J = 8 + ZBL, lane kernels | BCC W, 800 K | 64,000 |

Inputs: `<potential>_<machine>_<GPUs>gpu.msp`. Settings common to all sizes: `<potential>_common.msp`.

## Run

```bash
export EXASTAMP=<install>/bin/exaStamp
sbatch --account=<project> --constraint=MI300 --ntasks-per-node=4 --cpus-per-task=24 --gpus-per-node=4 job.sh mi300a          # everything, one node
sbatch --account=<project> --constraint=MI250 --ntasks-per-node=8 --cpus-per-task=8 --gpus-per-node=8 job.sh mi250x sw_Si     # one potential
```

`job.sh` calls `bench.sh`, which makes one input of any size, runs it for 20 steps, then for the long run, and prints

    time per step = (md_loop of the long run - md_loop of the 20-step run) / difference of steps

so that the start-up does not count. The result is printed only if the energy of step 0 is the reference, the total energy
is conserved and no atom is lost. Neighbor lists are rebuilt every 20 steps, as in LAMMPS with `neigh_modify every 20 delay 0 check no`.

Other sizes: `./make_input.py mi300a sw_Si 2M`. Saturation: 1 GPU, growing size. Weak scaling: same number of atoms per GPU. Strong scaling: same system.

By hand, add the option files of the timings, and copy the potential files (`data/potentials`, `../snap_W`) into the current folder if the
installed exaStamp does not have them:

```bash
O=../options; srun -n 4 --gpus-per-task=1 --gpu-bind=closest $EXASTAMP sw_Si/sw_Si_mi300a_4gpu.msp \
  $O/rebuild_every20.msp $O/no_load_balancing.msp $O/small_migration_buffer.msp $O/gpu_aware_mpi.msp
```

## Settings

- **Memory**: `gpu_memory: auto`, the default, is the best choice: `pool` on MI300A, `mirror` on MI250X. With `HSA_XNACK=0`.
- **MPI**: GPU-aware on several GPUs, `../options/gpu_aware_mpi.msp` and `MPICH_GPU_SUPPORT_ENABLED=1`.
- **MI250X**: `HSA_ENABLE_SDMA=0`, against hangs in GPU copies.
- **Neighbor lists**: ELL lists written on the GPU, chunk lists for SNAP. MEAM: ELL since 2027-01-01, 5 % faster than chunk lists on MI300A and
  17 % on MI250 (262K atoms, 1 GPU).
- **Cells of the grid** (`--cells` of `make_input.py`), fastest on a full node:

| | LJ | SW | EAM | MEAM | REBO | ReaxFF | UO2 | SNAP |
|---|---|---|---|---|---|---|---|---|
| MI300A | n | n | b | n | b | b | b | n |
| MI250X | b | n | n | h | h | h | h | n |

EAM on MI300A: `n` and `b` are close at 221K atoms per GPU, `n` is faster on smaller systems.

The kernels start one group of GPU threads per cell, so compare two machines or two versions with the same cells only. Too small is much worse
than too large. ms/step on 1 GPU with the inputs of this folder (`lj_Ar` 1.77M atoms, `sw_Si` 2.1M atoms), memory `pool` on MI300A and `mirror` on MI250, ROCm 7.14, median of
4 runs, 2027-01-01, MI300A and MI250 of another machine than Adastra:

| | lists | LJ, 5.7 Å | LJ, 11.4 Å | LJ, 22.9 Å | SW, 5.4 Å | SW, 10.9 Å | SW, 21.7 Å |
|---|---|---:|---:|---:|---:|---:|---:|
| MI300A | ELL | 17.1 | 3.00 | 2.15 | 6.66 | 3.43 | 3.09 |
| MI300A | chunk | 19.3 | 3.86 | 2.95 | 7.63 | 3.88 | 3.73 |
| MI250 (one chip) | ELL | 42.5 | 10.7 | 8.15 | 39.7 | 15.9 | 13.9 |
| MI250 (one chip) | chunk | 54.0 | 23.8 | 26.5 | 50.3 | 27.9 | 26.3 |

## Reference times

2026-12-28, ms/step, sizes of the first table, mean of 2 runs (SNAP: median). MEAM: with chunk lists.

| | MI300A, 1 GPU | MI300A, 4 GPUs | MI250X, 1 GPU | MI250X, 8 GPUs |
|---|---:|---:|---:|---:|
| LJ | 0.47 | 0.60 | 1.33 | 1.63 |
| SW | 0.79 | 1.04 | 2.26 | 3.49 |
| EAM | 1.45 | 1.74 | 5.14 | 6.34 |
| MEAM | 2.97 | 3.48 | 10.6 | 12.9 |
| REBO | 1.73 | 2.13 | 5.89 | 7.55 |
| ReaxFF | 23.7 | 30.3 | 86.9 | 103.4 |
| UO2 | 12.4 | 17.0 | 35.1 | 48.0 |
| SNAP | 6.09 | 6.36 | 17.2 | 18.3 |

A "GPU" of MI250X is one of the two chips of a card: 8 per node.

Known problem: UO2 can hang on 32 GPUs or more, not always. Cause unknown.

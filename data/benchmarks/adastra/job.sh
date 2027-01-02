#!/bin/bash
# All the benchmarks of this folder on one node of Adastra: 1 GPU, then all the GPUs of the node with GPU-aware MPI. Submit from this folder:
#   MI300A: sbatch --account=<project> --constraint=MI300 --ntasks-per-node=4 --cpus-per-task=24 --gpus-per-node=4 job.sh mi300a [force fields]
#   MI250X: sbatch --account=<project> --constraint=MI250 --ntasks-per-node=8 --cpus-per-task=8  --gpus-per-node=8 job.sh mi250x [force fields]
# Set EXASTAMP to the path of the program first. Results: bench_runs/<job>/results.txt
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --threads-per-core=1
#SBATCH --time=01:00:00
#SBATCH --job-name=exastamp_bench
M=${1:-}; shift; H=${SLURM_SUBMIT_DIR:?submit with sbatch}
case $M in
  mi300a) G=4; export OMP_NUM_THREADS=24;;
  mi250x) G=8; export OMP_NUM_THREADS=8 HSA_ENABLE_SDMA=0;;      # SDMA=0: against hangs in GPU copies
  *) echo "usage: see the head of the script"; exit 1;; esac
export OMP_PLACES=cores OMP_PROC_BIND=close HSA_XNACK=0 MPICH_GPU_SUPPORT_ENABLED=1 MPICH_OFI_NIC_POLICY=NUMA SLURM_EXPORT_ENV=ALL
R=$H/bench_runs/$SLURM_JOB_ID; mkdir -p "$R"
[ $# -gt 0 ] || set -- lj_Ar sw_Si eam_Cu meam_Ni rebo_CH reaxff_HNS uo2_EAM_PPPM snap_W
for f in "$@"; do
  case $f in lj_Ar|eam_Cu|rebo_CH) n=221184;; sw_Si|meam_Ni) n=262144;; reaxff_HNS) n=116736;; uo2_EAM_PPPM) n=196608;; snap_W) n=64000;; *) echo "unknown: $f"; continue;; esac
  for p in 1 $G; do
    o=(); [ $p = 1 ] || o=("$H/../options/gpu_aware_mpi.msp")
    export LAUNCH="timeout -k 10 300 srun --exact --nodes=1 --ntasks=$p --cpus-per-task=$OMP_NUM_THREADS --threads-per-core=1 --gpus-per-task=1 --gpu-bind=closest" DIR=$R/$f.$p
    echo "$p GPU: $(bash "$H/bench.sh" $M $f $((n*p)) "${o[@]}" 2>&1 | tail -1)" | tee -a "$R/results.txt"
  done
done

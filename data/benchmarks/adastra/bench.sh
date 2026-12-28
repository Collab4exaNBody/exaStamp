#!/bin/bash
# One benchmark: makes the input, runs 20 steps then the long run, prints the time per step without the start-up.
#   [variables] ./bench.sh mi250x|mi300a <force field> <atoms> [option files .msp] [options of make_input.py: --cells X] [options of exaStamp, last]
# e.g. on 8 GPUs:   LAUNCH="srun -n 8 --gpus-per-task=1 --gpu-bind=closest" ./bench.sh mi250x sw_Si 2M ../options/gpu_aware_mpi.msp
#      memory mode: ./bench.sh mi300a sw_Si 256K --onika-gpu_memory pool
# EXASTAMP: the program (default exaStamp)    LAUNCH: command that starts it, one MPI process per GPU (default: none)
# STEPS: steps of the long run, 20 + a multiple of 20 (default: that of the input)    DIR: folder of the runs (default ./bench_runs/<force field>_<machine>_<atoms>_<date>)
# Always used, from ../options: rebuild_every20.msp, no_load_balancing.msp and small_migration_buffer.msp.
set -u; H=$(cd "$(dirname "$0")" && pwd); [ $# -ge 3 ] || { sed -n '2,9p' "$0"; exit 1; }
M=$1; FF=$2; ATOMS=$3; shift 3; OPT=(); MAKE=(); APP=()
while [ $# -gt 0 ]; do case $1 in
  *.msp) OPT+=("$(readlink -f "$1")") || exit 1;;
  --cells) MAKE+=("$1" "$2"); shift;;
  *) APP=("$@"); break;; esac; shift; done
DIR=${DIR:-bench_runs/${FF}_${M}_${ATOMS}_$(date +%Y%m%d_%H%M%S)}; mkdir -p "$DIR" && cd "$DIR" || exit 1
python3 "$H/make_input.py" "$M" "$FF" "$ATOMS" ${MAKE[@]+"${MAKE[@]}"} -o input.msp > /dev/null || exit 1
# potential files named in the input: copied here, the current folder is searched first
for f in $(grep -v '^ *#' "$H/$FF/${FF}_common.msp" | grep -oE '"[^" ]+\.[^" ]+"' | tr -d '"'); do
  for d in "$H/$FF" "$H/../$FF" "$H/../../potentials"; do [ ! -f "$d/$f" ] || { cp "$d/$f" . && break; }; done
done
STEPS=${STEPS:-$(awk '$1=="max_iteration:" {print $2}' "$H/$FF/${FF}_common.msp")}
printf 'global:\n  max_iteration: %s\n  simulation_thermostate_screen_frequency: %s\n' $STEPS $STEPS > long.msp
O=$H/../options; cp "$O/steps_20.msp" short.msp
for r in short long; do
  ${LAUNCH:-} "${EXASTAMP:-exaStamp}" input.msp "$O/rebuild_every20.msp" "$O/no_load_balancing.msp" "$O/small_migration_buffer.msp" ${OPT[@]+"${OPT[@]}"} $r.msp ${APP[@]+"${APP[@]}"} > $r.log 2>&1 < /dev/null \
    || { echo "$FF $ATOMS: $r run failed, see $PWD/$r.log: $(grep -iE 'error|fatal|abort|memory' $r.log | head -1 | cut -c1-160)"; exit 1; }
done
python3 "$H/time_per_step.py" "$FF" short.log long.log

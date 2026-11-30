#!/bin/bash
#SBATCH --job-name=truthq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --open-mode=append
#SBATCH --output=/scratch/alpine/jaca8590/Julia/AVIDSyntheticData/%x_%A_%a.out
#SBATCH --error=/scratch/alpine/jaca8590/Julia/AVIDSyntheticData/%x_%A_%a.err

# One task of queue_truth.jl: CPUs/4 processes of 4 threads taking items from <JOB_DIR>/claims. Settings come
# from <JOB_DIR>/settings.env (written by submit_queue.sh); --qos, --array, --cpus-per-task, --mem and --time
# from submit_queue.sh. JOB_STEP=status or assemble runs one process. A preempted task is requeued by Slurm
# and releases its unfinished claims at start.
PKGDIR="/projects/jaca8590/Julia/AVID_Synthetic/AVIDSyntheticData"
JULIA="/projects/jaca8590/software/julia-1.10.10/bin/julia"
LOGS="/scratch/alpine/jaca8590/Julia/AVIDSyntheticData"
. "${JOB_DIR:?JOB_DIR not set}/settings.env"
export JULIA_DEPOT_PATH="/projects/jaca8590/Julia/Julia_depot/"
export JULIA_CPU_TARGET="generic;skylake-avx512,clone_all;znver2,clone_all"
export OPENBLAS_NUM_THREADS=1
ulimit -c 0
MEMGB=$(( ${SLURM_MEM_PER_NODE:-0} / 1024 ))
[ "$MEMGB" -gt 0 ] || MEMGB=150

if [ "${JOB_STEP:-run}" != run ]; then
    JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK $JULIA --project="$PKGDIR/scripts" --heap-size-hint=$(( MEMGB * 8 / 10 ))G \
        "$PKGDIR/scripts/queue_truth.jl"
    exit $?
fi

QJOB="${SLURM_ARRAY_JOB_ID:+${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}}"
QJOB="${QJOB:-$SLURM_JOB_ID}"
LEFT=""
for i in 1 2 3 4 5 6; do LEFT=$(squeue -h -j "$QJOB" -o %L 2>/dev/null | head -n1); [ -n "$LEFT" ] && break; sleep 10; done
if [ -n "$LEFT" ]; then
    export VAL_TARGET_HOURS=$(echo "$LEFT" | awk -F"[-:]" '{ if (NF == 4) h = 24*$1 + $2 + $3/60; else if (NF == 3) h = $1 + $2/60; else h = $1/60; t = h - 0.25; print (t < 0.25 ? 0.25 : t) }')
else
    END=$(scontrol show job "$QJOB" 2>/dev/null | grep -o 'EndTime=[^ ]*' | head -n1 | cut -d= -f2)
    export VAL_TARGET_HOURS=$(awk -v e="$(date -d "$END" +%s 2>/dev/null || echo 0)" -v n="$(date +%s)" 'BEGIN { t = (e - n)/3600 - 0.25; print (t < 0.25 ? 2 : t) }')
fi

export JULIA_NUM_THREADS=4 JOB_STEP=run
export CLAIM_JOBID="$QJOB"
PARTS=$(( SLURM_CPUS_PER_TASK / 4 ))
TASK="${VAL_PREFIX}${SLURM_ARRAY_TASK_ID}"
CLAIMS="$JOB_DIR/claims"
HINT=$(( MEMGB * 7 / 10 / PARTS ))
release() {
    [ -d "$CLAIMS" ] || return
    find "$CLAIMS" -mindepth 2 -maxdepth 2 -name "task_${TASK}p*" -printf '%h\n' |
        while read -r d; do [ -e "$d/done" ] || [ -e "$d/failed" ] || rm -rf "$d"; done
}
echo "truth queue task $TASK (restart ${SLURM_RESTART_COUNT:-0}): $PARTS processes × 4 threads, heap hint ${HINT}G each," \
     "target ${VAL_TARGET_HOURS} h (left: ${LEFT:-unknown}), job $CLAIM_JOBID on $SLURM_NODELIST at $(date)"
lscpu | grep "Model name"
grep -m1 -o avx512f /proc/cpuinfo || echo "no avx512f"
$JULIA -e 'println("Julia CPU_NAME=", Sys.CPU_NAME)'
release
pids=()
for i in $(seq 0 $((PARTS - 1))); do
    VAL_TASK="${TASK}p$i" $JULIA --project="$PKGDIR/scripts" --heap-size-hint=${HINT}G "$PKGDIR/scripts/queue_truth.jl" \
        >> "$LOGS/truthq_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}_p$i.log" 2>&1 &
    pids+=($!)
    sleep 2
done
nbad=0
for i in "${!pids[@]}"; do
    wait "${pids[$i]}" || { echo "process $i exited with status $? at $(date)"; nbad=$((nbad + 1)); }
done
release
echo "truth queue task $TASK finished at $(date): $nbad of $PARTS processes failed"
[ "$nbad" -eq 0 ]
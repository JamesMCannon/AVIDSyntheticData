#!/bin/bash
# Usage: ./submit_queue.sh <run name> [preemptable tasks, default 40] [CPUs per preemptable task, default 8]
set -euo pipefail
cd "$(dirname "$0")"
RUN=$1; NPRE=${2:-40}; CPRE=${3:-8}
export JOB_DIR=/projects/jaca8590/Julia/AVID_Synthetic/AVIDSyntheticData/runs/$RUN
mkdir -p "$JOB_DIR"
[ -e "$JOB_DIR/settings.env" ] || cat > "$JOB_DIR/settings.env" <<'EOF'
export RUNS="day1:none:AVID:false morning1:none:AVID:false night1:none:AVID:false day1:none:reducedAVID:false morning1:none:reducedAVID:false night1:none:reducedAVID:false day1:eppa:AVID:true day1:eppb:AVID:true day1:eppc:AVID:true day1:eppd:AVID:true"
export MINFLUX=0.0
export NEGRID_BACKGROUND=false
export ITEM_HOURS=0.5
export RESULTS_DIR=/projects/jaca8590/Julia/AVID_Synthetic/AVIDSyntheticData/scripts/results-v0.5
EOF

GPU=$(scontrol show node -o | awk '{for(i=1;i<=NF;i++) if($i~/^NodeName=bgpu-/) print substr($i,10)}' | paste -sd, -)
PREEMPTX="--exclude=bhpc-c5-u7-[19-23]${GPU:+,$GPU}"

pre=$(sbatch --parsable truth_precompile.sh)
lair=$(VAL_PREFIX=lair IDLE_MINUTES=600 sbatch --parsable --qos=blanca-lair --dependency=afterok:$pre \
       --array=0 --cpus-per-task=40 --mem=0 --time=4-00:00:00 --job-name=truthq_lair queue_task.sh)
gen=$(VAL_PREFIX=gen IDLE_MINUTES=20 sbatch --parsable --qos=preemptable --requeue $PREEMPTX \
      --dependency=afterok:$pre --array=0-$((NPRE - 1)) --cpus-per-task=$CPRE --mem=$((CPRE * 4))G \
      --time=08:00:00 --job-name=truthq_gen queue_task.sh)
asm=$(JOB_STEP=assemble sbatch --parsable --qos=preemptable --requeue $PREEMPTX \
      --dependency=afterany:$lair:$gen --cpus-per-task=4 --mem=32G --time=04:00:00 \
      --job-name=truthq_asm queue_task.sh)
echo "run $RUN: precompile=$pre lair=$lair gen=$gen assemble=$asm"
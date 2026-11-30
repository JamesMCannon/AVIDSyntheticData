#!/bin/bash
# Usage: [EXCL=<lair node>] ./submit_queue.sh <run name> [general-queue tasks, default 80] [CPUs per task, default 8]
# Submits precompile → lair worker + general-queue worker array → assembly on lair. Resubmitting an existing run
# name continues it: settings.env and finished claims are kept.
set -euo pipefail
cd "$(dirname "$0")"
RUN=$1; NPRE=${2:-80}; CPRE=${3:-8}
(( CPRE % 4 == 0 )) || { echo "CPUs per task must be a multiple of 4" >&2; exit 1; }

PKGDIR=/projects/jaca8590/Julia/AVID_Synthetic/AVIDSyntheticData
export JOB_DIR=$PKGDIR/runs/$RUN
mkdir -p "$JOB_DIR" /scratch/alpine/jaca8590/Julia/AVIDSyntheticData
[ -e "$JOB_DIR/settings.env" ] || cat > "$JOB_DIR/settings.env" <<EOF
export RUNS="day1:none:AVID:false morning1:none:AVID:false night1:none:AVID:false day1:none:reducedAVID:false morning1:none:reducedAVID:false night1:none:reducedAVID:false day1:eppa:AVID:true day1:eppb:AVID:true day1:eppc:AVID:true day1:eppd:AVID:true"
export MINFLUX=0.0
export NEGRID_BACKGROUND=false
export ITEM_HOURS=0.1
export RESULTS_DIR=$PKGDIR/scripts/results-v0.5
EOF
echo "settings for $RUN:"; cat "$JOB_DIR/settings.env"

LAIRX=${EXCL:+--exclude=$EXCL}
LAIR="--qos=blanca-lair --nodes=1 --ntasks-per-node=1 --cpus-per-task=40 --mem=0 $LAIRX"
GPU=$(scontrol show node -o | awk '{for(i=1;i<=NF;i++) if($i~/^NodeName=bgpu-/) print substr($i,10)}' | paste -sd, -)
PREEMPTX="--exclude=bhpc-c5-u7-[19-23]${GPU:+,$GPU}"
CONSTRAINT="cascadelake|skylake|5418y|gold5418y|6548y|epyc7713|epyc7713p|epyc9354"

pre=$(sbatch --parsable $LAIRX truth_precompile.sh)
lair=$(VAL_PREFIX=lair IDLE_MINUTES=600 sbatch --parsable $LAIR --dependency=afterok:$pre \
       --array=0 --time=12:00:00 --job-name=truthq_lair queue_task.sh)
gen=$(VAL_PREFIX=gen IDLE_MINUTES=20 sbatch --parsable --qos=preemptable --requeue $PREEMPTX \
      --constraint="$CONSTRAINT" --dependency=afterok:$pre --array=0-$((NPRE - 1)) \
      --cpus-per-task=$CPRE --mem=$((CPRE * 4))G --time=08:00:00 --job-name=truthq_gen queue_task.sh)
asm=$(JOB_STEP=assemble sbatch --parsable --qos=preemptable --requeue $PREEMPTX --dependency=afterany:$lair:$gen \
      --cpus-per-task=4 --mem=32G --time=04:00:00 --job-name=truthq_asm queue_task.sh)
echo "run $RUN: precompile=$pre lair=$lair gen=$gen assemble=$asm"
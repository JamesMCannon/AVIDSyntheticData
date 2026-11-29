#!/bin/bash
#SBATCH --job-name=truth_pre
#SBATCH --qos=blanca-lair
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=0
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/alpine/jaca8590/Julia/AVIDSyntheticData/%x_%A_%a.out
#SBATCH --error=/scratch/alpine/jaca8590/Julia/AVIDSyntheticData/%x_%A_%a.err

# Precompile the scripts environment for every Blanca CPU type, load-test it, initialize SpaceIndices,
# and, when JOB_DIR is set, plan that run's queue (validates RUNS and prints item counts). Every queue
# or truth array depends on this job with afterok. Rerun after any change to src/, the Manifest, the
# Julia version or JULIA_CPU_TARGET.
ulimit -c 0
export JULIA_DEPOT_PATH="/projects/jaca8590/Julia/Julia_depot/"
export JULIA_CPU_TARGET="generic;skylake-avx512,clone_all;znver2,clone_all"
export JULIA_NUM_PRECOMPILE_TASKS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=1

PKGDIR="/projects/jaca8590/Julia/AVID_Synthetic/AVIDSyntheticData"
JULIA="/projects/jaca8590/software/julia-1.10.10/bin/julia"

echo "Precompile job $SLURM_JOB_ID on $SLURM_NODELIST at $(date)"
lscpu | grep "Model name"

$JULIA --project="$PKGDIR/scripts" -e '
    using Pkg; Pkg.precompile()
    using AVIDSyntheticData, LongwaveModePropagator, LMPTools, EPPIonization, GeographicLib, JLD2, Serialization, Dates
    EPPIonization.SpaceIndices.init()
    p = chargeprofiles(55.0, -110.0, 0:110, DateTime(2025, 6, 1, 19))
    println("precompile, load test, SpaceIndices.init and chargeprofiles OK: profiles ", size(p))' ||
    { echo "precompile failed at $(date)"; exit 1; }

if [ -n "${JOB_DIR:-}" ]; then
    . "$JOB_DIR/settings.env"
    JOB_STEP=status JULIA_NUM_THREADS=1 $JULIA --project="$PKGDIR/scripts" "$PKGDIR/scripts/queue_truth.jl" ||
        { echo "queue plan failed at $(date)"; exit 1; }
fi

echo "Precompile job $SLURM_JOB_ID finished at $(date)"
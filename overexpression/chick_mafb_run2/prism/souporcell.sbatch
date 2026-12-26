#!/bin/bash
#SBATCH --job-name=souporcell_cmafb2
#SBATCH --partition=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=200gb
#SBATCH --time=12:00:00
#SBATCH -o logs/souporcell_%A_%a.out
#SBATCH -e logs/souporcell_%A_%a.err
# One array task per (library, k) pair. submit_souporcell.sh sets --array and
# exports JOBS, ROOT and PRISM_DIR; it also writes the jobs list this reads, so
# the mapping from task id to (library, k) is recorded rather than recomputed.
#
# Resources are the finch run's (48 cores, 200 GB, 12 h), which are known to
# work. These BAMs are 2.5-4 GB against the finch run's larger ones, so the
# memory is likely generous -- leave it until a run reports otherwise, since a
# task killed at hour 8 for want of RAM costs far more than the over-request.
#
# No --mail-user here on purpose: this file is in a shared repo. Add
# `--mail-type=FAIL,END --mail-user=...` on the sbatch command line if wanted.
set -euo pipefail

date; hostname; pwd

read -r LIB K < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$JOBS")
[ -n "${LIB:-}" ] && [ -n "${K:-}" ] || { echo "no job at line $((SLURM_ARRAY_TASK_ID + 1)) of $JOBS" >&2; exit 1; }

echo "array task $SLURM_ARRAY_TASK_ID -> library $LIB, k $K"
ROOT="$ROOT" THREADS="$SLURM_CPUS_PER_TASK" bash "$PRISM_DIR/run_souporcell.sh" "$LIB" "$K"

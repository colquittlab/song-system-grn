#!/usr/bin/env bash
# Submit souporcell for every library at every k, as one array job. Run ON PRISM.
#
#   DRY_RUN=1 ./submit_souporcell.sh      # print the job list and the sbatch line
#   ./submit_souporcell.sh                # submit
#   K_LIST="6" ./submit_souporcell.sh     # k = 6 only
#   LIBS="B1 B2" ./submit_souporcell.sh   # a subset, e.g. to re-run two failures
#
# Why more than one k. k = 6 is the dissection fact -- six birds pooled per arm
# -- and it is the expected answer. But k is also the one souporcell parameter
# that cannot be checked before the fact, and the previous MAFB-OE run
# (260413_finch_mafb) ran every library at both 5 and 6 and chose afterwards,
# per arm. Each k is its own directory, so they do not collide, and submitting
# them together costs one queue wait instead of three. Running 5 and 7 is how
# you tell "k = 6 is right" from "k = 6 is what we asked for": at k = 7 the
# extra cluster should match nothing in the other libraries, and at k = 5 two
# birds should merge.
set -euo pipefail

PRISM_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
ROOT=${ROOT:-/private/groups/colquittlab/pipseq/261223_chicken_mafb}
BAMDIR=${BAMDIR:-$ROOT/souporcell_bam}
LIBS=${LIBS:-"B1 B2 B3 B4 M2 M3 M4"}
K_LIST=${K_LIST:-"5 6 7"}
SIF=${SIF:-/private/groups/colquittlab/singularity/souporcell_release.sif}

# Preflight here rather than in 21 array tasks that each queue, start and then
# fail on the same missing file.
[ -s "$SIF" ] || { echo "no souporcell image at $SIF (set SIF)" >&2; exit 1; }
ref=$(ls "$BAMDIR"/ref/*.fa 2>/dev/null | head -1)
[ -n "$ref" ] && [ -s "$ref.fai" ] || { echo "no indexed reference in $BAMDIR/ref -- run fetch_from_lark.sh" >&2; exit 1; }
bad=0
for l in $LIBS; do
  for f in "$BAMDIR/$l.sorted.bam" "$BAMDIR/$l.sorted.bam.bai" "$BAMDIR/barcodes/$l.barcodes.tsv"; do
    [ -s "$f" ] || { echo "missing: $f" >&2; bad=1; }
  done
done
[ "$bad" -eq 0 ] || { echo "incomplete inputs -- run fetch_from_lark.sh first" >&2; exit 1; }

# The jobs list is written to disk, not rebuilt in the sbatch script: it is the
# record of which array task was which (library, k), and it stays readable after
# the fact when a task id is all a log line gives you.
mkdir -p "$ROOT/logs"
JOBS=$ROOT/logs/souporcell_jobs.txt
: > "$JOBS"
n=0
for l in $LIBS; do
  for k in $K_LIST; do
    if [ -s "$ROOT/$l/souporcell_$k/cluster_genotypes.vcf" ]; then
      echo "skip  $l k=$k (already complete)"
      continue
    fi
    echo "$l $k" >> "$JOBS"
    n=$((n + 1))
  done
done

[ "$n" -gt 0 ] || { echo "nothing to do: every (library, k) already has a cluster_genotypes.vcf"; exit 0; }

echo
echo "$n tasks over $(echo "$LIBS" | wc -w) libraries x k in {$K_LIST}:"
nl -ba "$JOBS" | sed 's/^/  /'
echo
cd "$ROOT"
cmd=(sbatch --array=0-$((n - 1)) --export=ALL,JOBS="$JOBS",ROOT="$ROOT",PRISM_DIR="$PRISM_DIR" "$PRISM_DIR/souporcell.sbatch")
if [ -n "${DRY_RUN:-}" ]; then
  echo "[dry run] ${cmd[*]}"
  exit 0
fi
jid=$("${cmd[@]}" --parsable)
echo "submitted: $jid (tasks 0-$((n - 1)))"
echo "  squeue -u \$USER -j $jid"
echo "  then: bash $PRISM_DIR/push_to_lark.sh   # SOUPORCELL_K picks which k goes back"

#!/usr/bin/env bash
# Run this ON PRISM, after souporcell finishes. Sends the results back to lark.
#
# Lands them in the layout snrna/clustering/snrna_souporcell_clustering.qmd
# expects -- <library>/souporcell/ under the run root, one directory per
# library, no k suffix -- so that notebook's cross-library genotype matching
# can be reused rather than rewritten. That matching is what this split-pool
# design needs: the same birds recur across B1-B4 and across M2-M4.
#
#   bash push_to_lark.sh            # send
#   DRY_RUN=1 bash push_to_lark.sh  # show what would transfer
set -euo pipefail

SRC=${SRC:-/private/groups/colquittlab/pipseq/261223_chicken_mafb}
DST=${DST:-lark:/hdd/brad/pipseq/261223_chicken_mafb}
LIBS=${LIBS:-"B1 B2 B3 B4 M2 M3 M4"}

rclone listremotes | grep -qx 'lark:' || {
  echo "No rclone remote named 'lark' on this host." >&2; exit 1; }

# Check before sending, not after: a souporcell run that died partway still
# leaves a directory behind, and an empty clusters.tsv is not obvious on the
# far end.
missing=0
for l in $LIBS; do
  d=$SRC/$l/souporcell
  for f in clusters.tsv cluster_genotypes.vcf; do
    [ -s "$d/$f" ] || { echo "$l: $f missing or empty" >&2; missing=1; }
  done
  # k is a run parameter, not something to infer later: record it beside the
  # output so the notebook and any reader can see what was asked for.
  [ -f "$d/k.txt" ] || echo "${SOUPORCELL_K:-6}" > "$d/k.txt" 2>/dev/null || true
done
[ "$missing" -eq 0 ] || { echo "refusing to push an incomplete set" >&2; exit 1; }

for l in $LIBS; do
  echo "=== $l"
  # copy, never sync: sync would delete anything on lark not present here.
  rclone copy ${DRY_RUN:+--dry-run} -vP --checksum \
    "$SRC/$l/souporcell" "$DST/$l/souporcell"
done

[ -n "${DRY_RUN:-}" ] && exit 0
echo
echo "On lark, the per-library output is now at"
echo "  /hdd/brad/pipseq/261223_chicken_mafb/<lib>/souporcell/"
echo "Next: match genotype clusters across libraries within an arm, then write"
echo "  overexpression/chick_mafb_run2/souporcell_assignments.csv (tracked)."

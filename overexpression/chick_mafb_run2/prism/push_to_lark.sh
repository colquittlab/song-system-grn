#!/usr/bin/env bash
# Run this ON PRISM, after souporcell finishes. Sends the results back to lark.
#
# The output directory carries k as a suffix -- souporcell_6 for k = 6 -- which
# is the lab's existing convention (20240821_dev_full1 has <sample>/souporcell_6
# throughout). The suffix is kept on both ends, so a second run at another k
# lands beside the first instead of overwriting it, and nothing has to be
# renamed afterwards to tell the two apart.
#
# snrna/clustering/snrna_souporcell_clustering.qmd is written against a bare
# <library>/souporcell/ because that run had only one k; pointed at this run it
# needs the k-suffixed name (or a glob over souporcell_*). Its cross-library
# genotype matching is the part worth reusing: the same birds recur across
# B1-B4 and across M2-M4.
#
#   bash push_to_lark.sh                      # send, k = 6
#   SOUPORCELL_K=8 bash push_to_lark.sh       # send souporcell_8 instead
#   SOUPORCELL_DIR=souporcell bash ...        # an unsuffixed directory
#   DRY_RUN=1 bash push_to_lark.sh            # show what would transfer
set -euo pipefail

SRC=${SRC:-/private/groups/colquittlab/pipseq/261223_chicken_mafb}
DST=${DST:-lark:/hdd/brad/pipseq/261223_chicken_mafb}
LIBS=${LIBS:-"B1 B2 B3 B4 M2 M3 M4"}

# k = 6: six birds pooled per arm. A dissection fact -- do not infer it from the
# library count (4 B libraries, 3 M).
SOUPORCELL_K=${SOUPORCELL_K:-6}
SOUPORCELL_DIR=${SOUPORCELL_DIR:-souporcell_$SOUPORCELL_K}

rclone listremotes | grep -qx 'lark:' || {
  echo "No rclone remote named 'lark' on this host." >&2; exit 1; }

echo "pushing $SOUPORCELL_DIR/ (k = $SOUPORCELL_K) for: $LIBS"

# Check before sending, not after: a souporcell run that died partway still
# leaves a directory behind, and an empty clusters.tsv is not obvious on the
# far end.
missing=0
for l in $LIBS; do
  d=$SRC/$l/$SOUPORCELL_DIR
  [ -d "$d" ] || {
    echo "$l: $d does not exist" >&2
    # The most likely cause is a k mismatch, so say what is there instead of
    # only what is absent.
    found=$(cd "$SRC/$l" 2>/dev/null && echo souporcell* | grep -v '^souporcell\*$' || true)
    [ -n "$found" ] && echo "$l: found instead: $found (set SOUPORCELL_K or SOUPORCELL_DIR)" >&2
    missing=1; continue; }
  for f in clusters.tsv cluster_genotypes.vcf; do
    [ -s "$d/$f" ] || { echo "$l: $f missing or empty" >&2; missing=1; }
  done
  # k is also recorded inside the directory, not just in its name: a copied or
  # renamed directory loses the suffix, and this file travels with the data.
  [ -f "$d/k.txt" ] || echo "$SOUPORCELL_K" > "$d/k.txt" 2>/dev/null || true
done
[ "$missing" -eq 0 ] || { echo "refusing to push an incomplete set" >&2; exit 1; }

for l in $LIBS; do
  echo "=== $l"
  # copy, never sync: sync would delete anything on lark not present here.
  rclone copy ${DRY_RUN:+--dry-run} -vP --checksum \
    "$SRC/$l/$SOUPORCELL_DIR" "$DST/$l/$SOUPORCELL_DIR"
done

[ -n "${DRY_RUN:-}" ] && exit 0
echo
echo "On lark, the per-library output is now at"
echo "  /hdd/brad/pipseq/261223_chicken_mafb/<lib>/$SOUPORCELL_DIR/"
echo "Next: match genotype clusters across libraries within an arm, then write"
echo "  overexpression/chick_mafb_run2/souporcell_assignments.csv (tracked)."

#!/usr/bin/env bash
# Run this ON PRISM. Pulls the run 2 souporcell inputs from lark.
#
# Follows the lab's existing prism convention (see
# grn/ra-arco-hvc-nc/cisTarget/prism/README.md): prism reaches lark through an
# rclone sftp remote named `lark`, and lab data lives under
# /private/groups/colquittlab.
#
#   bash fetch_from_lark.sh            # copy
#   DRY_RUN=1 bash fetch_from_lark.sh  # show what would transfer
set -euo pipefail

SRC=lark:/hdd/brad/pipseq/261223_chicken_mafb/souporcell_bam
DST=${DST:-/private/groups/colquittlab/pipseq/261223_chicken_mafb/souporcell_bam}

rclone listremotes | grep -qx 'lark:' || {
  echo "No rclone remote named 'lark' on this host. Configure it as sftp to lark," >&2
  echo "or set SRC to a remote you do have (rclone listremotes)." >&2
  exit 1; }

mkdir -p "$DST"

# --checksum, not the default size+mtime: an interrupted BAM can land at full
# length, and souporcell would then read a truncated file as if it were fine.
# -P so a 32 GB pull over sftp shows progress; --transfers 4 is kind to lark.
rclone copy ${DRY_RUN:+--dry-run} -vP --checksum --transfers 4 "$SRC" "$DST"

[ -n "${DRY_RUN:-}" ] && exit 0

echo "=== verifying ==="
cd "$DST"
n=0
for b in *.sorted.bam; do
  l=${b%%.sorted.bam}
  [ -s "$b.bai" ]                || { echo "$l: index missing"  >&2; exit 1; }
  [ -s "barcodes/$l.barcodes.tsv" ] || { echo "$l: barcodes missing" >&2; exit 1; }
  samtools quickcheck "$b"       || { echo "$l: BAM truncated"  >&2; exit 1; }
  n=$((n+1))
done
[ -s ref/*.fa.fai ] || { echo "reference .fai missing" >&2; exit 1; }
echo "OK: $n libraries, reference and barcodes present in $DST"

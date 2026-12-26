#!/usr/bin/env bash
# Run souporcell on ONE library at ONE k. Called by souporcell.sbatch, but it
# runs standalone too:
#
#   ./run_souporcell.sh B1 6
#
# Adapted from /hdd/brad/pipseq/260413_finch_mafb/run_souporcell.sh (the finch
# MAFB-OE run). Two deliberate differences from that script, both measured on
# these BAMs rather than assumed:
#
#  1. NO CB/UB RETAGGING. The finch script rebuilt each BAM to copy XB->CB and
#     RX->UB, because those DRAGEN BAMs carried the non-standard tags. These do
#     not: CB is already on 100% of reads and there is no XB and no RX. The
#     retag would rewrite 23 GB to add nothing.
#
#  2. --umi_tag UR, and that is NOT a rename of UB. DRAGEN wrote the UMI to UR,
#     and --scrna-umi-position 39_41 makes it 3 bp -- measured, and correct for
#     the library, not a misconfiguration: only 64 distinct values exist. If the
#     tag were literally named UB, souporcell would hand vartrix --umi and
#     dedupe on it, capping every cell x locus at 64 molecules and throwing away
#     most of the depth the genotype calls rest on. Passing UR keeps the counts
#     un-deduplicated. Do not "fix" this by copying UR into UB.
set -euo pipefail

LIB=${1:?usage: run_souporcell.sh <library> <k>}
K=${2:?usage: run_souporcell.sh <library> <k>}

ROOT=${ROOT:-/private/groups/colquittlab/pipseq/261223_chicken_mafb}
BAMDIR=${BAMDIR:-$ROOT/souporcell_bam}
SIF=${SIF:-/private/groups/colquittlab/singularity/souporcell_release.sif}
THREADS=${THREADS:-48}

BAM=$BAMDIR/$LIB.sorted.bam
BARCODES=$BAMDIR/barcodes/$LIB.barcodes.tsv
# One .fa in ref/, whatever it is called -- the name carries the addon contigs
# and will change between runs.
REF=$(ls "$BAMDIR"/ref/*.fa 2>/dev/null | head -1)
OUTDIR=$ROOT/$LIB/souporcell_$K

for f in "$BAM" "$BAM.bai" "$BARCODES" "$SIF"; do
  [ -s "$f" ] || { echo "missing: $f" >&2; exit 1; }
done
[ -n "$REF" ] && [ -s "$REF.fai" ] || { echo "missing reference or .fai in $BAMDIR/ref" >&2; exit 1; }

# Finishing twice costs 6-10 h of a 48-core node, so don't. clustering.done is
# souporcell's own marker; cluster_genotypes.vcf is what the analysis reads.
if [ -s "$OUTDIR/cluster_genotypes.vcf" ] && [ -f "$OUTDIR/clustering.done" ]; then
  echo "$LIB k=$K: already complete, skipping"; exit 0
fi

mkdir -p "$OUTDIR/logs"
echo "$K" > "$OUTDIR/k.txt"

echo "=== $LIB  k=$K"
echo "    bam       $BAM"
echo "    barcodes  $BARCODES ($(wc -l < "$BARCODES") cells)"
echo "    ref       $REF"
echo "    out       $OUTDIR"

singularity exec --bind /private/groups/colquittlab "$SIF" souporcell_pipeline.py \
  -i "$BAM" \
  -b "$BARCODES" \
  -f "$REF" \
  -t "$THREADS" \
  -o "$OUTDIR" \
  --umi_tag UR \
  -k "$K" 2>&1 | tee "$OUTDIR/output_$(date +%y%m%d_%H%M).log"

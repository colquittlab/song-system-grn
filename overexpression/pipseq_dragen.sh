#!/usr/bin/env bash
# PIPseq single-cell RNA on BaseSpace/DRAGEN: reference build -> upload -> align
# -> QC gate -> download -> BAM prep for souporcell.
#
# Everything run-specific lives in a conf file; this script is run-agnostic.
#
#   bash pipseq_dragen.sh <conf> refbuild        # combined FASTA + GTF (do this first)
#                                check           # gzip integrity + R1/R2 pairing
#                                upload          # one biosample per library
#                                launch          # DRAGEN Single Cell RNA
#                                status <id>     # one-line execution status
#                                qc <id>         # metrics only -- READ BEFORE the bulk pull
#                                download <id>   # matrices + BAMs
#                                sortbams        # re-sort + index for souporcell
#                                stage           # reference + barcodes beside the BAMs
#
# e.g. bash pipseq_dragen.sh chick_mafb_run2/run.conf qc 989133145
#
# --- Traps this script exists to avoid -------------------------------------
#
# GTF ORDER. DRAGEN requires a parent transcript to appear before the exon that
#   references it, for features carrying Benchling-style ID/Parent attributes.
#   Plasmid addon blocks typically have gene/transcript/exon on identical start
#   AND end coordinates, so any `sort -k4,4n -k5,5n` breaks the tie
#   lexicographically into exon,gene,transcript and the run aborts ~40 min in
#   with "Exon parent transcript rna-<name> not defined". Sort the organism GTF
#   only; append addon blocks in native order. refbuild does this and verifies.
#
# BAM INDEX. DRAGEN writes SO:coordinate but scatters unplaced reads instead of
#   grouping them at the end. `samtools index` refuses the file, and the shipped
#   .bai returns WRONG COUNTS for the trailing contigs -- which is exactly where
#   transgene contigs sit. Never trust a region query on a raw DRAGEN BAM; use
#   `sortbams`, or a full scan (`samtools view | awk '$3=="<contig>"'`).
#
# METRIC NAMES drift between DRAGEN versions (4.4's "SINGLE-CELL RNA ..."
#   sections became 4.6's "SCRNA ..."). A parser written for one version returns
#   an EMPTY column for the other with no error. Check section names against the
#   actual CSV before believing a blank.
#
# APP VERSIONS get retired, and a reference hash table is only valid for the
#   builder generation that made it (4.4.6002 -> v11, 4.5.4000 -> v12). If the
#   aligner version changes, the reference must be rebuilt, and results are not
#   bitwise comparable to the previous run.
#
# `bs` CLI: `bs upload file` and `bs api` do not exist; `bs upload dataset`
#   rejects _I1_/_I2_ filenames; `bs await appsession` has no -i flag; parse
#   status with `-F ExecutionStatus`, never an awk field (LongDescription
#   contains commas); `bs list files --dataset-id` returns nothing, use
#   `bs contents dataset -i`.
set -euo pipefail

CONF=${1:?usage: pipseq_dragen.sh <conf> <step> [args]}
[ -f "$CONF" ] || { echo "no such conf: $CONF" >&2; exit 1; }
# shellcheck source=/dev/null
source "$CONF"
shift

: "${RUN_NAME:?conf must set RUN_NAME}" "${FQ:?}" "${DATA_ROOT:?}" "${PROJECT:?}"
: "${APP:=DRAGEN Single Cell RNA}" "${APPVER:?conf must set APPVER}"
: "${BARCODE_POS:?}" "${UMI_POS:?}" "${LIBRARY_KIT:=pipseq-kit}" "${LIBTYPE:=SF}"
: "${TMPDIR:=/hdd/brad/tmp}"
export TMPDIR; mkdir -p "$TMPDIR"

CONF_DIR=$(cd "$(dirname "$CONF")" && pwd)
LOG=$CONF_DIR/logs; mkdir -p "$LOG"

mapfile -t SAMPLES < <(cd "$FQ" && ls ./*_R1_001.fastq.gz 2>/dev/null \
  | sed -E 's#^\./##; s/_S[0-9]+_L[0-9]+_R1_001.*//' | grep -v '^Undetermined' | sort -u)

# run one function per argument in parallel, bounded; fail if any child failed
par() { local f=$1 max=$2 rc=0; shift 2; for x in "$@"; do
          while [ "$(jobs -rp | wc -l)" -ge "$max" ]; do wait -n || rc=1; done; "$f" "$x" & done
        while [ -n "$(jobs -rp)" ]; do wait -n || rc=1; done; return $rc; }

check_one() { if gzip -t "$1" 2>/dev/null; then echo "OK   $(basename "$1")"
              else echo "BAD  $(basename "$1")"; return 1; fi; }
upload_one() { bs upload dataset --no-progress-bars -p "$PROJECT" --biosample-name="$1" \
                 "$FQ/$1"_S*_L*_R[12]_001.fastq.gz > "$LOG/upload_$1.log" 2>&1 \
               && echo "uploaded $1" || { echo "FAILED  $1 (see $LOG/upload_$1.log)"; tail -3 "$LOG/upload_$1.log"; return 1; }; }

STEP=${1:?usage: refbuild|check|upload|launch|status <id>|qc <id>|download <id>|sortbams|stage}

# Steps that read fastqs need them to exist; refbuild and the post-run steps do not.
case $STEP in
  check|upload|launch)
    [ ${#SAMPLES[@]} -gt 0 ] || { echo "no fastqs found in $FQ" >&2; exit 1; } ;;
esac

case $STEP in
  refbuild)
    : "${BASE_FA:?}" "${BASE_GTF:?}" "${OUT_FA:?}" "${OUT_GTF:?}"
    export LC_ALL=C
    cat "$BASE_FA" "${ADDON_FA[@]}" > "$OUT_FA"
    # Organism GTF: coordinate sort is fine, DRAGEN builds transcripts from
    # transcript_id there. Addon blocks: native order, see GTF ORDER above.
    sort -k1,1 -k4,4n -k5,5n "$BASE_GTF" > "$TMPDIR/organism.sorted.gtf"
    cat "$TMPDIR/organism.sorted.gtf" "${ADDON_GTF[@]}" > "$OUT_GTF"

    # Verify rather than trust: every Parent must already have been defined, and
    # every GTF contig must exist in the FASTA. Both failures abort DRAGEN only
    # after the reference build and ~40 min of alignment.
    awk -F'\t' '$9 ~ /ID "/ {
                  match($9, /ID "[^"]+"/); id = substr($9, RSTART+4, RLENGTH-5); seen[id] = 1; n++ }
                $9 ~ /Parent "/ {
                  match($9, /Parent "[^"]+"/); p = substr($9, RSTART+8, RLENGTH-9)
                  if (!(p in seen)) { print "ORDER ERROR line " NR ": Parent " p " not yet defined" > "/dev/stderr"; bad++ } }
                END { printf "%d ID-attributed features, %d ordering violations\n", n, bad+0
                      if (bad) exit 1 }' "$OUT_GTF"
    comm -23 <(cut -f1 "$OUT_GTF" | grep -v '^#' | sort -u) \
             <(grep '^>' "$OUT_FA" | sed 's/^>//; s/ .*//' | sort -u) > "$TMPDIR/missing.txt"
    [ -s "$TMPDIR/missing.txt" ] && { echo "GTF contigs absent from FASTA:" >&2; cat "$TMPDIR/missing.txt" >&2; exit 1; }
    echo "built $OUT_FA and $OUT_GTF"
    echo "upload both, build the reference, then set REF= and GTF= in $CONF" ;;

  check)
    for s in "${SAMPLES[@]}"; do
      [ "$(ls "$FQ/$s"_S*_R1_001.fastq.gz | wc -l)" = "$(ls "$FQ/$s"_S*_R2_001.fastq.gz | wc -l)" ] \
        || { echo "R1/R2 count mismatch for $s" >&2; exit 1; }
    done
    echo "samples (${#SAMPLES[@]}): ${SAMPLES[*]}"
    export -f check_one
    # Only the files that get uploaded: Undetermined is ~14 GB of pointless
    # decompression, and including it makes the OK count depend on whether the
    # core happened to deliver it.
    for s in "${SAMPLES[@]}"; do ls "$FQ/$s"_S*_L*_R[12]_001.fastq.gz; done \
      | xargs -P 4 -I{} bash -c 'check_one "$@"' _ {} ;;   # 4-way: NFS-bound

  upload) par upload_one 3 "${SAMPLES[@]}" ;;

  launch)
    : "${REF:?set REF after the reference build}" "${GTF:?set GTF after the reference build}"
    ids=(); for s in "${SAMPLES[@]}"; do ids+=("biosamples/$(bs get biosample -n "$s" --terse)"); done
    # input_type arrived in 4.6; without it the form rejects the launch as
    # having no samples.
    bs launch application -n "$APP" --app-version "$APPVER" -l "$RUN_NAME" \
      -o "app-session-name:$RUN_NAME" \
      -o project-id:"$PROJECT" \
      -o input_type:fastqs \
      -o "fastqs:$(IFS=,; echo "${ids[*]}")" \
      -o ICAPipelineParameter__reference:custom -o ref_tar:"$REF" -o annotation_file:"$GTF" \
      -o ICAPipelineParameter__output_format:BAM \
      -o ICAPipelineParameter__library_kit:"$LIBRARY_KIT" \
      -o ICAPipelineParameter__scrna_barcode_position:"$BARCODE_POS" \
      -o ICAPipelineParameter__scrna_umi_position:"$UMI_POS" \
      -o ICAPipelineParameter__barcode_read:read1 \
      -o ICAPipelineParameter__umi_source:barcode-read \
      -o ICAPipelineParameter__rna_library_type:"$LIBTYPE" \
      -o ICAPipelineParameter__single_cell_threshold:ratio \
      -o ICAPipelineParameter__samples_per_node:1 \
      -o ICAPipelineParameter__dragen_scratch_size:2TiB \
      -o demux-method:0 -o basespace-labs-disclaimer:Accepted \
      -f json | tee "$LOG/launch.json" ;;

  status)  # -F, not an awk field: LongDescription contains commas
    bs get appsession -i "${2:?appsession id}" -f csv -F ExecutionStatus | tail -1 ;;

  qc)   # ~30 MB: metrics + reports only, so mapping QC can be judged before the bulk pull
    mkdir -p "$DATA_ROOT/qc"
    bs download appsession -i "${2:?appsession id}" -o "$DATA_ROOT/qc" --no-progress-bars \
      --exclude '*' --include '*_metrics.csv' --include '*.metrics.json' \
      --include '*.bssh_metrics.json' --include '*scRNA_metrics.csv' \
      --include '*barcodeCounts.txt' --include 'report.html' ;;

  download)  # matrices + BAMs; BAMs are what souporcell needs
    mkdir -p "$DATA_ROOT/dragen"
    bs download appsession -i "${2:?appsession id}" -o "$DATA_ROOT/dragen" --no-progress-bars
    echo "verify checksums: the .md5sum files hold a bare hash, so md5sum -c will not read them" ;;

  sortbams)  # see BAM INDEX above; souporcell needs a genuinely indexable BAM
    SRC=$DATA_ROOT/dragen; DST=$DATA_ROOT/souporcell_bam; mkdir -p "$DST"
    for d in "$SRC"/*_ds*; do
      l=$(basename "$d"); l=${l%%_ds*}
      in=$d/$l.scRNA.bam; out=$DST/$l.sorted.bam
      [ -f "$in" ] || continue
      [ -f "$out.bai" ] && { echo "$l: already done"; continue; }
      echo "[$(date +%T)] $l sorting"
      samtools sort -@ "${THREADS:-8}" -m 2G -T "$TMPDIR/sort_$l" -o "$out" "$in"
      samtools index -@ "${THREADS:-8}" "$out"
      cb=$(samtools view "$out" | head -1000 | grep -c "CB:Z:" || true)
      echo "[$(date +%T)] $l done: $(du -h "$out" | cut -f1), CB in $cb/1000 reads"
    done ;;

  stage)  # souporcell also needs the exact reference it was aligned to, indexed,
          # plus per-library barcodes. Put them beside the BAMs so the transfer
          # to the HPC is one directory.
    : "${OUT_FA:?}"
    DST=$DATA_ROOT/souporcell_bam; mkdir -p "$DST/ref" "$DST/barcodes"
    cp -u "$OUT_FA" "$DST/ref/$(basename "$OUT_FA")"
    samtools faidx "$DST/ref/$(basename "$OUT_FA")"
    for d in "$DATA_ROOT"/dragen/*_ds*; do
      l=$(basename "$d"); l=${l%%_ds*}
      f=$d/$l.scRNA.filtered.barcodes.tsv.gz
      [ -f "$f" ] && zcat "$f" > "$DST/barcodes/$l.barcodes.tsv"
    done
    du -sh "$DST"/* ;;

  *) echo "unknown step: $STEP" >&2; exit 1 ;;
esac

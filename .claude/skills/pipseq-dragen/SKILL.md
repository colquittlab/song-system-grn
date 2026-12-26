---
name: pipseq-dragen
description: >
  Run or debug a PIPseq single-cell RNA experiment through BaseSpace/DRAGEN and
  on to genotype demultiplexing: building a custom reference with transgene or
  plasmid contigs, uploading fastqs with the bs CLI, launching DRAGEN Single
  Cell RNA, judging post-mapping QC, downloading results, and preparing BAMs for
  souporcell on the prism HPC. Use for PIPseq, DRAGEN, BaseSpace, `bs`,
  appsessions, scRNA metrics CSVs, transgene/plasmid detection in single-cell
  data, overexpression arm assignment, or souporcell.
---

# PIPseq / DRAGEN pipeline

The executable pipeline is `overexpression/pipseq_dragen.sh`, which is
run-agnostic and reads a per-run conf. `overexpression/chick_mafb_run2/run.conf`
is a worked example. **Start a new run by copying that conf, not by writing a
new script.**

```
bash overexpression/pipseq_dragen.sh <conf> refbuild | check | upload | launch |
                                            status <id> | qc <id> | download <id> |
                                            sortbams | stage
```

Run-specific values (samples, paths, BaseSpace IDs, chemistry, reference inputs)
belong in the conf. The procedure and the traps below do not change between runs.

## Order of work

1. `refbuild` — combined FASTA + GTF. Upload both to BaseSpace, run **DRAGEN
   Reference Builder**, then put the resulting `.tar.gz` file ID in `REF=` and
   the GTF file ID in `GTF=`.
2. `check` → `upload` → `launch`. Record the appsession ID in the conf.
3. `status <id>` to poll. A run that dies in the annotation parser does so
   ~40 min in, after reaching "Running" — reaching Running is not success.
4. **`qc <id>` and stop.** Present QC before pulling bulk data; this gate is a
   standing request from Brad, not an optimization.
5. `download <id>` → `sortbams` → `stage` → transfer to prism.

## Traps

These have each cost real time. They do not announce themselves.

**GTF ordering.** DRAGEN requires a parent transcript before the exon that
references it, for features with Benchling-style `ID`/`Parent` attributes.
Plasmid addon blocks usually have gene/transcript/exon on *identical start and
end*, so `sort -k4,4n -k5,5n` breaks the tie lexicographically into
`exon, gene, transcript` and the run aborts with "Exon parent transcript
rna-<name> not defined". Sort the organism GTF only; append addon blocks in
native order. `refbuild` does this and validates every `Parent` resolves to an
earlier `ID`. Ensembl lines are immune because DRAGEN builds transcripts from
`transcript_id` there — which is why 1.4M organism lines parse and 9 addon
lines kill the run.

**DRAGEN BAM indexes lie.** The BAMs declare `SO:coordinate` but scatter
unplaced reads instead of grouping them at the end. `samtools index` refuses
them outright, and the *shipped* `.bai` returns wrong counts for trailing
contigs — exactly where transgene contigs sit. A region query once returned
1 read where the truth was 180, which nearly produced a wrong arm call. Never
trust a region query on a raw DRAGEN BAM: run `sortbams`, or do a full scan
(`samtools view BAM | awk '$3=="<contig>"'`).

**Metric names drift between DRAGEN versions.** 4.4's `SINGLE-CELL RNA ...`
sections are 4.6's `SCRNA ...`, and several metrics were renamed or split
(`Filtered non-matching reads` became `Filtered intergenic reads` +
`Filtered unmapped reads`; `Median reads per passing cell` is gone). A parser
written for one version returns an **empty column** for the other with no error.
Check section names against the actual CSV before believing a blank.
`chick_mafb_run2_qc.R` normalises both vocabularies.

**App versions get retired.** A reference hash table is only valid for the
builder generation that made it (4.4.6002 → v11, 4.5.4000 → v12). If the
aligner version changes, rebuild the reference; results are then not bitwise
comparable to earlier runs.

**`bs` CLI.** `bs upload file` and `bs api` do not exist. `bs upload dataset`
rejects `_I1_`/`_I2_` filenames — upload `R[12]` only. `bs await appsession` has
no `-i` flag. Read status with `-F ExecutionStatus`, never an awk field:
`LongDescription` contains commas. `bs list files --dataset-id` returns nothing;
use `bs contents dataset -i`. Downloaded `.md5sum` files hold a bare hash with
no filename, so `md5sum -c` refuses them.

## Reference design for transgenes

Give the backbone **one** contig carrying a single copy of each shared element,
and put the transgene on its own contig. Verify they share no 31-mers before
building — then nothing multimaps between them, and the transgene contig acts
as a decoy keeping reads off the homologous endogenous locus.

Annotate to the **3' UTR, not the CDS**. These assays are 3'-biased; a CDS-only
plasmid annotation left 46% of plasmid reads unassigned in run 2. Derive the
boundary from where coverage actually stops.

## Reading the QC

- **Saturation ≥ ~0.9 means re-sequencing buys nothing.** Decide this before
  anyone proposes more depth.
- Median UMI/cell is the complexity measure that matters; compare against the
  previous run, not an absolute.
- A low barcode-match rate is **not** fixable by re-alignment. Diagnose it from
  the reads: anchor on barcode block 1, then ask whether later blocks are
  shifted (phasing), low-quality (sequencing), or replaced by something else
  (library artifact). See [[chick-mafb-run2-library-artifacts]] for a worked
  case where the answer was adapter-only and concatemer products from low cDNA
  input.
- Exon/intron split and mitochondrial fraction that separate cleanly by
  experimental group are a **batch** signal; treat downstream compositional
  differences between those groups as confounded.

## Calling transgene presence

Use **uniquely-mapped reads (MAPQ ≥ 30) on the transgene contig**, from a full
BAM scan. Do not use a k-mer scan of raw fastqs to decide this: at ~2% of a
library it is underpowered, and homology to the endogenous ortholog produces a
flat background in both arms that buried a real 100:0 signal and led to a wrong,
retracted call. The MAPQ filter is what removes that background — in run 2 the
control libraries had 0–17 transgene reads but **zero** at MAPQ ≥ 30.

## souporcell on prism

`sortbams` then `stage` assemble one directory with sorted BAMs + indexes, the
exact reference used for alignment (indexed), and per-library barcodes. The
reference matters: souporcell must genotype against the same FASTA DRAGEN
aligned to, and that file usually lives with the assembly, not with the data.

Transfer is **initiated from prism**, which reaches this machine through an
rclone remote named `lark`; lab data lives under `/private/groups/colquittlab`.
Use `--checksum`, not rclone's default size+mtime: an interrupted BAM lands at
full length and souporcell will read it as fine. Script:
`overexpression/chick_mafb_run2/prism/fetch_from_lark.sh`.

DRAGEN writes the full 28 bp corrected barcode to `CB` with no `-1` suffix,
matching its own `barcodes.tsv.gz` — no munging needed, unlike Cell Ranger.
No retagging pass from XB/RX is needed; that is a Cell Ranger step.

**The UMI is 3 bp, and that is the library, not a misconfiguration.** Anchoring
on barcode block 1, the molecule reads `[28 bp barcode] NNN ACG polyT`: three
bases at full entropy (1.99–2.00 bits, all 64 3-mers present), then a constant
ACG at 99% per base. `--scrna-umi-position 39_41` matches that exactly, there is
nothing longer to point at, and no re-run can widen it. Consequences:

- Pass souporcell `--umi_tag UR`; do NOT copy UR into a `UB` tag. souporcell
  forwards `--umi` to vartrix only when the tag is literally `UB`, and with 64
  UMI values that caps every cell × locus at 64 and distorts allele ratios.
  Counting reads is correct; `renamer.py` dedup stays safe, being position-aware.
- Genes with many molecules per cell are undercounted: ~1% loss at the ~2.8
  molecules/gene/cell these libraries average, ~13% at 20, ~37% at 64.
- **Sequencing saturation is inflated**, being 1 − molecules/counted-reads with
  the short UMI depressing the numerator. Do not conclude "more depth will not
  help" from saturation alone; confirm with a position-based duplicate rate.

**`-k` is the number of birds in the pool, not the number of libraries.** Where
a pool was split across several libraries, the same genotypes recur across that
arm's libraries, so souporcell clusters must be matched across libraries by
genotype before counting birds. Note this contradicts the general rule in
CLAUDE.md that souporcell `assignment` is not comparable across libraries —
that rule holds for independent dissections, not for a split pool. Get `k` from
whoever did the dissection; do not infer it from the library count. Run 2 is
k = 6.

### Where the output goes

Raw souporcell output goes in the **data tree, one directory per library**, as
`<run root>/<library>/souporcell_<k>/` — `souporcell_6` for run 2. The k suffix
is the lab's convention (`20240821_dev_full1` has `<sample>/souporcell_6`
throughout) and it is what lets a re-run at another k land beside the first
rather than overwrite it. Do not nest any of it under the `bs download`
directories: their `<lib>_ds.<hash>` names cannot be reconstructed by a
notebook.

One run predates the convention: `snrna/clustering/snrna_souporcell_clustering.qmd`
reads a bare `file.path(base_dir, sample, "souporcell")`, because that dataset
had a single k. Pointed at a k-suffixed run it needs the suffix or a glob over
`souporcell_*` — a small change, and worth making rather than renaming the
data, because that notebook's cross-library genotype matching is the part this
split-pool design needs.

Derived assignments go in the **repo, tracked**, beside the notebook that
writes them — `souporcell_assignments.csv`, as in
`snrna/clustering/snrna_souporcell_clustering/`. Small CSV summaries stay
tracked so numbers are checkable without re-running; `.qs2` intermediates
beside them are ignored by `*.qs2`.

Everything on prism is driven from `overexpression/<run>/prism/`, in order:
`fetch_from_lark.sh` pulls the inputs, `submit_souporcell.sh` runs one SLURM
array task per (library, k), `push_to_lark.sh` returns the results. Both
transfers use `rclone copy`, never `sync`, which would delete whatever the
other side has that this one does not.

**Submit several k in one array, not k alone.** k is the one souporcell
parameter that cannot be checked beforehand, and re-running means a second
queue wait on a 48-core node. The previous MAFB-OE run
(`/hdd/brad/pipseq/260413_finch_mafb`) ran every library at both 5 and 6 and
chose per arm afterwards; run 2 defaults to 5, 6, 7. The neighbours are what
distinguish "k is right" from "k is what we asked for": at k+1 the extra
cluster should match nothing in the other libraries, and at k−1 two birds
should merge.

VCF contig naming follows whatever reference the run used — UCSC `chr` names
here, where the snRNA runs were NCBI `NC_`/`NW_`. The notebook only compares
variant IDs between VCFs, so this does not break it, but those IDs will not
join onto anything differently named without translation.

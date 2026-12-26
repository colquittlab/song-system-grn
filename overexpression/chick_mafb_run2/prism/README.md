# souporcell for chick MAFB run 2, on prism

Genotype demultiplexing for the 7 libraries of `261223_chicken_mafb`. Both
transfers are initiated **from prism** — prism reaches lark through an rclone
sftp remote named `lark`, lark has no remote pointing back (see
`../../../grn/ra-arco-hvc-nc/cisTarget/prism/README.md` for the same
convention).

## Design

Six birds pooled per arm, nuclei split across that arm's libraries, so **k = 6**
and the same six birds recur across B1–B4 and, a different six, across M2–M4.
The libraries are not biological replicates. **The two arms share no birds**,
which makes every B×M cluster pair a different-bird comparison — 24 × 18 = 432
of them, a measured null for the same-bird threshold rather than an assumed one.

## Run

```
./fetch_from_lark.sh                 # BAMs, indexes, barcodes, reference (~23 GB)
DRY_RUN=1 ./submit_souporcell.sh     # check the job list
./submit_souporcell.sh               # 7 libraries x k in {5,6,7} = 21 array tasks
squeue -u $USER
SOUPORCELL_K=6 ./push_to_lark.sh     # send one k back
```

`submit_souporcell.sh` preflights every input before submitting, skips any
(library, k) that already has a `cluster_genotypes.vcf`, and writes its job
list to `$ROOT/logs/souporcell_jobs.txt` so a task id maps back to a library
and a k after the fact. `LIBS` and `K_LIST` override the defaults for a re-run.

## Layout

```
/private/groups/colquittlab/pipseq/261223_chicken_mafb/
    souporcell_bam/            <- fetch_from_lark.sh fills this
        <lib>.sorted.bam{,.bai}
        barcodes/<lib>.barcodes.tsv
        ref/Gallus_gallus.…chr_ppidnb2-mafb-nco.fa{,.fai}
    <lib>/souporcell_<k>/      <- souporcell writes here; push_to_lark.sh sends it
    logs/
```

The k suffix is the lab convention (`20240821_dev_full1`, `260413_finch_mafb`),
and it is why several k can run without colliding. `k.txt` is written inside
each directory too, since the suffix is lost the moment anything is renamed.

## Two things that differ from the finch run's script

`260413_finch_mafb/run_souporcell.sh` is the direct ancestor of
`run_souporcell.sh` here. Two deliberate departures, both measured on these
BAMs:

- **No CB/UB retagging.** That script rebuilt each BAM to copy `XB`→`CB` and
  `RX`→`UB`. These DRAGEN BAMs already carry `CB` on 100% of reads and have no
  `XB` and no `RX`, so the pass would rewrite 23 GB to add nothing.
- **`--umi_tag UR`, and not a rename to `UB`.** The UMI here is 3 bp — measured,
  and correct for the library. souporcell forwards `--umi` to vartrix only when
  the tag is literally `UB`, which with 64 possible UMI values would cap every
  cell × locus at 64 and distort allele ratios. Counting reads is the right
  choice; do not "fix" this by copying `UR` into `UB`.

## Then what

The matching across libraries is already written. The primitives live in
`~/ssd/rstudio/stable/R/souporcell_helpers.R` and `souporcell_qc.R`
(`cluster_pair_distances`, `bird_components`, `match_clusters`), and
`snrna/clustering/snrna_souporcell_clustering.qmd` is the pattern to follow —
it sources them rather than copying, and re-derives both `min_depth` and the
same-bird threshold instead of inheriting constants calibrated on finch RNA,
which do not transfer to a chicken reference at this depth.

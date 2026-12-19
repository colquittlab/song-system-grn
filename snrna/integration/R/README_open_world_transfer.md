# Reference mapping with a reject option

`open_world_transfer.R` — annotate a query against a reference when the query may
contain populations the reference does not have.

## The problem

Seurat's `TransferData` is a **closed-world classifier**. `prediction.score.*` is a
softmax over the reference's own labels, so it answers "which reference type is
nearest?" and never "is any of them right?". A query population with no counterpart
in the reference cannot score low — it is redistributed over the nearest types, with
high confidence. `prediction.score.max` is the wrong instrument for this, not a
badly tuned one.

This bites whenever the query is not a subset of the reference: a new dissection, a
different sex, a different age, a different assembly.

### What this looked like in practice

Female finch arcopallium (`MAFB_FEM_OE`) mapped against the male adult hybrid atlas.
22 de novo sub-clusters collapsed onto 3 reference labels at mean top-1 scores of
0.70–0.96, margins 0.47–0.92, and **not one** below a 0.25 margin.

Things that did *not* fix it:

| Tried | Result |
|---|---|
| `k.weight` 5 → 200 (40× range, anchors held fixed) | misassignment stable; cl22 never below 88% wrong |
| `reduction = "rpca"` | 6.3% of cells change, same 3 labels, correct type wins 0.0% |
| `reduction = "cca"` | 37.7% change, but hands `Glut-SATB2-1` to two clusters with **0%** SATB2 detection while withholding it from the one that is 79% SATB2+ |
| `prediction.score.max >= 0.5` gate | catches none of it — the worst cluster scores 0.70 |

The reason none of them work: a sub-cluster with no reference counterpart is
**anchor-starved**. One cluster of 152 cells took part in *zero* anchor pairs, against
a 28% background rate, and was still labeled at 0.70 confidence. Changing how many
anchors you average over cannot help when every available anchor points the same
wrong way, and changing the reduction only moves which wrong answer you get.

### Is there a drop-in alternative?

Not really — checked, not assumed. MetaNeighbor is the usual suggestion because AUROC
is bounded and 0.5 means chance. On this lab's own cross-species pilot
(`gg_glutonly_hybrid/metaneighbor/`), one-vs-rest AUROC gave **every** cluster
0.69–0.97, including 0.961 for the cluster already known to be isolated. One-vs-best
is much better (0.62–0.80, that cluster down to 0.677) but still nowhere near 0.5.

So no off-the-shelf score rejects reliably. What does work, measured below, is
**anchor support** — and it had to be measured, because the conjunction of criteria
that seemed more defensible turned out to be strictly worse.

## What this module does

Keeps Seurat transfer — it is fast and familiar — but refuses to let it define
analysis units.

1. **De novo clusters are the units.** Never `predicted.id`. An analysis unit must not
   be defined by the thing under test.
2. **Reciprocal scoring.** `S[a,b] = sqrt(F[a,b] · R[b,a])` — the reference must vote
   back. R port of `finch-integration-toolkit/reciprocal_score.py`, same `frac ×
   mean_score` convention as `song_nonsong_reciprocal_transfer_hybrid.qmd`, so scores
   stay comparable with the cross-species work.
3. **Anchor support.** Fraction of a cluster's cells in any anchor pair, plus the
   entropy of the reference labels those anchors hit. This is the criterion that
   catches the no-counterpart case, and it is not derivable from the scores.
4. **Marker back-check.** The proposed label's reference-specific markers must actually
   be expressed in the query cluster, above query background. Genes missing from the
   query assembly are counted, not silently failed, so a symbol mismatch is visible as
   low `n_markers_found` rather than masquerading as a bad match.
5. **An explicit `Unassigned` outcome**, with the failing criterion recorded, and those
   cells kept as their own unit rather than dropped. Near-misses come back
   `borderline` rather than silently passing.

Only (3) and the all-zero case gate by default. (2) and (4) are reported, because they
are informative, and can be switched on with `gate_on` — but see below.

## What was measured

Holding out whole families from the hybrid atlas (astro, PVALB, oligo, DACH2 — 4
held-out families, 165 held-in clusters), each criterion on its own:

| Criterion alone | Sensitivity | False reject |
|---|---|---|
| **anchor support** | **1.00** | **0.000** |
| reciprocity | 0.25 | 0.055 |
| marker check | 0.00 | 0.000 |
| conjunction (≥ 2 criteria) | 0.25 | 0.006 |

Held-out families sat at 0.032–0.140 anchor support; the lowest of the 165 held-in
clusters was 0.491 — complete separation with a 3.5× gap. Gating on anchor support
alone gives **sensitivity 1.00 at a 0.6% false-reject rate**.

Two results here are worth dwelling on, because both contradict what seemed obvious:

**Requiring two criteria made it much worse** (1.00 → 0.25). The first version of this
module demanded a conjunction, on the reasonable-sounding grounds that single criteria
are noisy. It destroyed a perfect detector.

**Reciprocity does not detect novelty.** Remove every astrocyte from the reference and
the astrocytes come back matched to `Micro` with a reciprocal score of 0.494 — higher
than most genuine matches in the real run. Reciprocity protects against *asymmetric*
attraction; it does nothing when the novel population and some reference type are each
other's nearest neighbor, which is the common case. Likewise the marker check scored
those orphaned astrocytes 4.4× enriched for microglial markers, because both are
non-neuronal relative to a mostly neuronal query. Neither is useless — they are good
descriptions of *how* a match is behaving — but neither is a novelty detector.

Four held-out families is a small calibration set. Treat the perfect separation as
encouraging, not as a precise error rate, and re-run `owt_calibrate()` on your own
reference.

## What it does on the motivating dataset

Female arcopallium (5,316 cells, 22 sub-clusters) against the male hybrid atlas, 1.6 min:

- **7 clusters rejected** (1,464 cells) and **1 borderline** (245 cells) — 32% of the subset
- `cl17` (CHODL+, 0 anchor pairs out of 152 cells under the original run) → `Unassigned`
- `cl10` (PROX1+ 83%) → `borderline`; this is the cluster the analyst had already
  independently relabeled `Glut-PROX1`, arrived at here from the diagnostics alone

It also *corrects* rather than only rejecting. Three clusters that plain transfer called
`Glut-CACNA1H-2/-4` at 0.66–0.90 confidence:

| Cluster | Marker evidence | Plain transfer | This module |
|---|---|---|---|
| `cl12` | GAD2+ in 57% | Glut-CACNA1H-4 | **GABA-MGE-LHX8** |
| `cl21` | astrocytic, marker score 5.78 | Glut-CACNA1H-2 | **Astro-1** |
| `cl19` | DACH2+ in 51% | Glut-CACNA1H-4 | **Glut-DACH2-3** |

Those three were identified independently from marker expression before this module
existed, and it recovers all three.

Full tables: `snrna/integration/results/open_world_transfer/`.

## Usage

```r
source("snrna/integration/R/open_world_transfer.R")

res <- owt_annotate(reference = atlas, query = obj,
                    ref_label_col = "celltype_hybrid")

res$clusters                                   # verdicts + diagnostics
obj$owt_label <- res$cell_labels[colnames(obj)]
```

`owt_annotate()` clusters the query itself unless you pass `query_cluster_col`.
`reverse = TRUE` (the default) costs a second `FindTransferAnchors` and is what makes
the score reciprocal — worth it.

### Calibrate on your own reference

Make the novel case on purpose: drop a reference family, map those cells as a query,
and see what the pipeline scores cells that are novel *by construction*.

```r
lab <- unique(na.omit(as.character(atlas$celltype_hybrid)))
fam <- list(astro = grep("^Astro",  lab, value = TRUE),
            pvalb = grep("^GABA-MGE-PVALB", lab, value = TRUE),
            oligo = grep("^(OPC|Oligo)", lab, value = TRUE))

cal <- owt_calibrate(atlas, "celltype_hybrid", labels = fam)
owt_calibration_report(cal)             # sensitivity / false-reject rate
```

**Hold out families, not single labels.** Dropping one of three sister subtypes leaves
a near-identical neighbor, and assigning to that neighbor is arguably correct — so
single-label holdouts measure subtype resolution, not novelty detection. Calibrating
that way on this atlas suggested cuts with a 49% false-reject rate.

**Thresholds are relative to the run's own median, not absolute,** and this matters: a
holdout query is built from reference cells and anchors far more readily than a real
query from another sex, batch or assembly. Held-in clusters in calibration sat at a
median 0.976 anchor support; the real cross-dataset run had a median of 0.212. An
absolute cut learned in one setting is meaningless in the other. A ratio to the run
median transfers.

## Reading the output

`res$clusters` has one row per query cluster:

| column | meaning |
|---|---|
| `proposed_label` | best reference label by reciprocal score |
| `recip_score` | `sqrt(F · R)` for that pair |
| `fwd_score` | one-directional score, for comparison — the inflated one |
| `anchor_support` | fraction of the cluster's cells in any anchor pair |
| `anchor_entropy` | spread of reference labels its anchors hit (low support + high entropy = anchored to nothing in particular) |
| `marker_score` | marker detection in-cluster ÷ query background; > 1 is enriched |
| `verdict` | `assigned`, `borderline` (within 2× of the cut), or `Unassigned` |
| `reason` | `anchor_starved`, `no_reciprocal_support`, `low_reciprocity`, `markers_absent` |

A large gap between `fwd_score` and `recip_score` is the tell that the one-directional
number was inflated.

## What it does not do

It does not name a population the reference lacks — nothing can. It marks it
`Unassigned-<cluster>` and keeps it intact so you can characterize it on its own
markers. In the motivating case those unassigned clusters are the interesting result:
tissue the reference atlas does not cover.

It also does not fix doublets. A cluster can be genuinely anchored to a reference type
*and* contaminated — in the motivating dataset one cluster sat at baseline anchor
support with its anchors pointing honestly at a glutamatergic type, while carrying
astrocytic transcripts. That is a doublet problem and needs a doublet fix.

## Dependencies

Seurat and Matrix only, deliberately — no project paths, no tidyverse — so it can move
to `finch-integration-toolkit/R/` unchanged.

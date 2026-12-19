## ---------------------------------------------------------------------------
## open_world_transfer.R -- reference mapping with a reject option.
##
## Seurat's TransferData is a CLOSED-WORLD classifier: prediction.score.* is a
## softmax over the reference's own labels, so a query population the reference
## does not contain cannot score low. It is redistributed over the nearest
## reference types, confidently. prediction.score.max does not detect this --
## it is the wrong instrument, not a badly tuned one.
##
## Observed in MAFB_FEM_OE (female finch arcopallium vs the male adult hybrid
## atlas): 22 de novo sub-clusters collapsed onto 3 reference labels at mean
## top-1 scores of 0.70-0.96. One sub-cluster (152 cells, CHODL/COCH) took part
## in ZERO anchor pairs and was still labeled Glut-CACNA1H-4 at 0.70. Neither
## k.weight (swept 5-200) nor the reduction (pcaproject / rpca / cca) fixes it;
## cca merely relocates the error, handing Glut-SATB2-1 to two clusters with 0%
## SATB2 detection while withholding it from the one that is 79% SATB2+.
##
## This module keeps label transfer but refuses to let it define analysis units:
##
##   1. de novo clusters are the units, never predicted.id
##   2. reciprocal scoring  -- the reference must vote back (lab convention,
##      an R port of finch-integration-toolkit/reciprocal_score.py)
##   3. anchor support      -- what fraction of a cluster's cells are anchored
##      at all; catches the no-counterpart case that scores cannot
##   4. marker back-check   -- the proposed label's reference-specific markers
##      must actually be expressed in the query cluster
##   5. an explicit Unassigned outcome, with the failing criterion recorded
##
## Thresholds are not guessed: owt_calibrate() holds reference types out one at
## a time and measures what a KNOWN-novel cluster scores in your own data.
##
## Dataset-agnostic and free of project dependencies (Seurat + Matrix only), so
## it can move to finch-integration-toolkit/R/ unchanged.
##
## Typical use:
##   source("open_world_transfer.R")
##   res <- owt_annotate(reference = atlas, query = obj,
##                       ref_label_col = "celltype_hybrid")
##   res$clusters          # per-cluster verdicts and diagnostics
##   query$owt_label <- res$cell_labels[colnames(query)]
## ---------------------------------------------------------------------------

suppressMessages({
  library(Seurat)
  library(Matrix)
})

## --- small helpers -----------------------------------------------------------

owt_msg <- function(...) message("[owt] ", ...)

## Seurat v5 objects can carry split layers; most matrix maths below needs one.
owt_counts <- function(obj, assay = "RNA") {
  a <- obj[[assay]]
  if (inherits(a, "Assay5") && length(SeuratObject::Layers(a, search = "counts")) > 1) {
    obj[[assay]] <- SeuratObject::JoinLayers(a)
  }
  SeuratObject::LayerData(obj, assay = assay, layer = "counts")
}

## Detection rate (fraction of cells with >= 1 count) per gene, over given cells.
owt_detect <- function(m, cells) {
  if (length(cells) == 0) return(setNames(rep(NA_real_, nrow(m)), rownames(m)))
  Matrix::rowMeans(m[, cells, drop = FALSE] > 0)
}

## --- 1. de novo clusters -----------------------------------------------------

#' Cluster the query independently of any transferred label.
#'
#' Analysis units must not be defined by the thing under test. If the query
#' already carries trustworthy de novo clusters, pass them instead.
owt_cluster_query <- function(query, resolution = 1.0, dims = 1:30,
                              reduction = NULL, graph_name = NULL) {
  if (is.null(reduction)) {
    reduction <- if ("harmony" %in% Seurat::Reductions(query)) "harmony" else "pca"
  }
  owt_msg("de novo clustering on reduction '", reduction, "', resolution ", resolution)
  query <- Seurat::FindNeighbors(query, reduction = reduction, dims = dims, verbose = FALSE)
  query <- Seurat::FindClusters(query, resolution = resolution, verbose = FALSE)
  query
}

## --- 2. cluster-level transfer matrix ----------------------------------------

#' frac * mean_score matrix, matching the lab's cross-species convention.
#'
#' M[a, b] = sum(prediction.score.b over cells of a assigned to b) / n_cells(a)
#'
#' frac enters once. A label that is never the argmax contributes 0 however much
#' soft probability it carried, so rows are sparse and sum to < 1. Same
#' definition as song_nonsong_reciprocal_transfer_hybrid.qmd and
#' finch-integration-toolkit/R/cca_transfer.R, so scores stay comparable.
owt_transfer_matrix <- function(pred, clusters) {
  stopifnot(!is.null(rownames(pred)))
  cells <- intersect(rownames(pred), names(clusters))
  if (length(cells) == 0) stop("no overlap between prediction rownames and cluster names")
  pred <- pred[cells, , drop = FALSE]
  cl   <- as.character(clusters[cells])

  score_cols <- grep("^prediction\\.score\\.", colnames(pred), value = TRUE)
  score_cols <- setdiff(score_cols, "prediction.score.max")
  labels     <- sub("^prediction\\.score\\.", "", score_cols)

  ## TransferData mangles non-syntactic label names into the column names, so
  ## match on predicted.id instead of trusting the mangled string.
  ids <- sort(unique(as.character(pred$predicted.id)))
  col_for <- vapply(ids, function(id) {
    hit <- which(labels == id)
    if (length(hit) == 1) return(score_cols[hit])
    hit <- which(make.names(labels) == make.names(id))
    if (length(hit) == 1) return(score_cols[hit])
    NA_character_
  }, character(1))

  ucl <- sort(unique(cl))
  M <- matrix(0, nrow = length(ucl), ncol = length(ids), dimnames = list(ucl, ids))
  for (a in ucl) {
    idx <- which(cl == a)
    n_a <- length(idx)
    pid <- as.character(pred$predicted.id[idx])
    for (b in unique(pid)) {
      sel <- idx[pid == b]
      sc  <- if (!is.na(col_for[[b]])) pred[[col_for[[b]]]][sel] else pred$prediction.score.max[sel]
      M[a, b] <- sum(sc, na.rm = TRUE) / n_a
    }
  }
  M
}

## --- 3. anchor support -------------------------------------------------------

#' What fraction of each query cluster's cells take part in any anchor pair.
#'
#' This is the diagnostic prediction.score.max cannot provide. A cluster with no
#' genuine counterpart in the reference is anchor-starved: its label is
#' interpolated from distant anchors belonging to other populations, and no
#' choice of k.weight repairs that. In the MAFB_FEM_OE case the no-counterpart
#' clusters sat at 0-5% anchor support against a 28% background.
#'
#' Also returns anchor_entropy: the normalized Shannon entropy of the reference
#' labels the cluster's anchors point to. Low support with high entropy means
#' "anchored to nothing in particular".
owt_anchor_support <- function(anchors, clusters, ref_labels) {
  am   <- as.data.frame(methods::slot(anchors, "anchors"))
  qc   <- sub("_query$",     "", methods::slot(anchors, "query.cells"))
  rc   <- sub("_reference$", "", methods::slot(anchors, "reference.cells"))

  qcl  <- clusters[qc]                       # cluster per query.cells position
  rlab <- ref_labels[rc]                     # label   per reference.cells position
  am$qcl  <- qcl[am$cell2]
  am$rlab <- rlab[am$cell1]

  ucl <- sort(unique(na.omit(as.character(clusters))))
  out <- data.frame(cluster = ucl, stringsAsFactors = FALSE)
  out$n_cells <- as.integer(table(factor(as.character(clusters), levels = ucl)))

  keep <- !is.na(am$qcl)
  out$n_anchor_cells <- vapply(ucl, function(a)
    length(unique(am$cell2[keep & am$qcl == a])), integer(1))
  out$anchor_support <- out$n_anchor_cells / out$n_cells

  out$anchor_entropy <- vapply(ucl, function(a) {
    l <- am$rlab[keep & am$qcl == a]
    l <- l[!is.na(l)]
    if (length(l) < 2) return(NA_real_)
    p <- table(l) / length(l)
    if (length(p) < 2) return(0)
    as.numeric(-sum(p * log(p)) / log(length(p)))
  }, numeric(1))

  out$anchor_top_ref <- vapply(ucl, function(a) {
    l <- am$rlab[keep & am$qcl == a]; l <- l[!is.na(l)]
    if (!length(l)) return(NA_character_)
    names(sort(table(l), decreasing = TRUE))[1]
  }, character(1))

  rownames(out) <- NULL
  out
}

## --- 4. reciprocal score -----------------------------------------------------

#' S[a, b] = sqrt(F[a, b] * R[b, a]) -- a pair scores only if both directions
#' nominate it. R port of finch-integration-toolkit/reciprocal_score.py.
owt_reciprocal <- function(F, R) {
  Rt <- matrix(0, nrow = nrow(F), ncol = ncol(F), dimnames = dimnames(F))
  ca <- intersect(rownames(F), colnames(R))
  cb <- intersect(colnames(F), rownames(R))
  if (length(ca) && length(cb)) Rt[ca, cb] <- t(R[cb, ca, drop = FALSE])
  sqrt(pmax(F, 0) * pmax(Rt, 0))
}

## --- 5. marker back-check ----------------------------------------------------

#' Reference-specific markers for each label, by detection-rate difference.
#'
#' Cheap by design (no FindAllMarkers): this runs inside a calibration loop.
owt_ref_markers <- function(reference, ref_label_col, n_markers = 25,
                            assay = "RNA", min_detect = 0.25) {
  m   <- owt_counts(reference, assay)
  lab <- as.character(reference@meta.data[[ref_label_col]])
  names(lab) <- colnames(reference)
  lab <- lab[!is.na(lab)]
  ulab <- sort(unique(lab))

  owt_msg("reference markers for ", length(ulab), " labels")
  det_all <- owt_detect(m, names(lab))
  lapply(setNames(ulab, ulab), function(b) {
    inb  <- names(lab)[lab == b]
    din  <- owt_detect(m, inb)
    ## detection outside b, recovered from the pooled rate without a second pass
    n_in <- length(inb); n_all <- length(lab)
    dout <- (det_all * n_all - din * n_in) / max(n_all - n_in, 1)
    d    <- din - dout
    d[din < min_detect] <- -Inf
    head(names(sort(d, decreasing = TRUE)), n_markers)
  })
}

#' Does query cluster `a` express the reference markers of its proposed label?
#'
#' marker_score = mean detection of the label's markers inside the cluster,
#' divided by their mean detection in the REST of the query. > 1 means the
#' cluster is specifically enriched for them.
#'
#' The background deliberately excludes the cluster itself. Using the whole
#' query as background fails on a homogeneous query: in a purely arcopallial
#' subset every arcopallial reference marker set scores ~1.2x for every cluster,
#' and the statistic stops discriminating. Excluding self makes it a specificity
#' ratio rather than an abundance one.
#'
#' Genes absent from the query assembly are dropped and counted, so a symbol
#' mismatch shows up as low n_markers_found rather than as a failed check.
owt_marker_check <- function(query, clusters, proposed, ref_markers, assay = "RNA") {
  m <- owt_counts(query, assay)

  ucl <- names(proposed)
  do.call(rbind, lapply(ucl, function(a) {
    b <- proposed[[a]]
    if (is.na(b) || is.null(ref_markers[[b]]))
      return(data.frame(cluster = a, marker_score = NA_real_, n_markers_found = 0L))
    g <- intersect(ref_markers[[b]], rownames(m))
    if (!length(g))
      return(data.frame(cluster = a, marker_score = NA_real_, n_markers_found = 0L))
    cells <- intersect(names(clusters)[clusters == a], colnames(m))
    rest  <- intersect(names(clusters)[clusters != a], colnames(m))
    if (!length(cells) || !length(rest))
      return(data.frame(cluster = a, marker_score = NA_real_, n_markers_found = length(g)))
    mg   <- m[g, , drop = FALSE]
    din  <- mean(owt_detect(mg, cells), na.rm = TRUE)
    dout <- mean(owt_detect(mg, rest),  na.rm = TRUE)
    data.frame(cluster = a,
               marker_score = if (dout > 0) din / dout else NA_real_,
               n_markers_found = length(g))
  }))
}

## --- 6. the pipeline ---------------------------------------------------------

#' Open-world reference mapping.
#'
#' @param reference,query Seurat objects, both with SCT (or both lognormalized).
#' @param ref_label_col   column in reference@meta.data holding the labels.
#' @param query_cluster_col de novo clusters; NULL clusters the query here.
#' @param thresholds named list; see owt_calibrate() for setting them from data.
#' @param reverse run the reverse transfer (reference as query). Costs a second
#'   FindTransferAnchors and is what makes the score reciprocal. Worth it.
#' @return list(clusters = per-cluster table, cell_labels = named vector,
#'   S/F/R = matrices, anchors = forward anchorset)
owt_annotate <- function(reference, query, ref_label_col,
                         query_cluster_col = NULL,
                         dims = 1:30, reduction = "pcaproject",
                         normalization.method = "SCT",
                         k.anchor = 5, k.score = 30, k.weight = 50,
                         resolution = 1.0,
                         n_markers = 25,
                         reverse = TRUE,
                         thresholds = owt_default_thresholds(),
                         features = NULL,
                         verbose = TRUE) {

  if (is.null(query_cluster_col)) {
    query <- owt_cluster_query(query, resolution = resolution, dims = dims)
    query_cluster_col <- "seurat_clusters"
  }
  clusters <- as.character(query@meta.data[[query_cluster_col]])
  names(clusters) <- colnames(query)

  ref_labels <- as.character(reference@meta.data[[ref_label_col]])
  names(ref_labels) <- colnames(reference)
  keep <- !is.na(ref_labels)
  if (!all(keep)) {
    reference  <- subset(reference, cells = colnames(reference)[keep])
    ref_labels <- ref_labels[keep]
  }

  if (is.null(features))
    features <- Seurat::SelectIntegrationFeatures(object.list = list(reference, query))

  ## forward: query <- reference
  owt_msg("forward transfer (query <- reference)")
  a_fwd <- Seurat::FindTransferAnchors(
    reference = reference, query = query, reduction = reduction,
    normalization.method = normalization.method, dims = dims,
    features = features, k.anchor = k.anchor, k.score = k.score, verbose = verbose)
  p_fwd <- Seurat::TransferData(
    anchorset = a_fwd, refdata = ref_labels, dims = dims,
    k.weight = k.weight, verbose = verbose)
  rownames(p_fwd) <- colnames(query)
  F <- owt_transfer_matrix(p_fwd, clusters)

  ## reverse: reference <- query, with the de novo clusters as the label set
  if (reverse) {
    owt_msg("reverse transfer (reference <- query)")
    a_rev <- Seurat::FindTransferAnchors(
      reference = query, query = reference, reduction = reduction,
      normalization.method = normalization.method, dims = dims,
      features = features, k.anchor = k.anchor, k.score = k.score, verbose = verbose)
    p_rev <- Seurat::TransferData(
      anchorset = a_rev, refdata = clusters, dims = dims,
      k.weight = k.weight, verbose = verbose)
    rownames(p_rev) <- colnames(reference)
    R <- owt_transfer_matrix(p_rev, ref_labels)
    S <- owt_reciprocal(F, R)
  } else {
    R <- NULL
    S <- F
  }

  ## diagnostics
  sup <- owt_anchor_support(a_fwd, clusters, ref_labels)
  wi       <- max.col(S, ties.method = "first")
  best_val <- S[cbind(seq_len(nrow(S)), wi)]
  best_lab <- colnames(S)[wi]
  ## An all-zero row means NO reference label got reciprocal support. max.col
  ## returns column 1 for such a row, which would silently label the cluster
  ## with whichever type sorts first -- a real bug seen on the motivating data,
  ## where six clusters came back "Astro-1" at recip_score exactly 0.
  best_lab[best_val <= 0] <- NA_character_
  names(best_lab) <- names(best_val) <- rownames(S)

  ## runner-up margin: how clearly the winner beats the next label
  margin <- vapply(rownames(S), function(a) {
    v <- sort(S[a, ], decreasing = TRUE)
    if (length(v) < 2) return(NA_real_)
    as.numeric(v[1] - v[2])
  }, numeric(1))

  mk  <- owt_ref_markers(reference, ref_label_col, n_markers = n_markers)
  mch <- owt_marker_check(query, clusters, best_lab, mk)

  tab <- merge(sup, data.frame(cluster = rownames(S),
                               proposed_label = best_lab,
                               recip_score = best_val,
                               recip_margin = margin,
                               fwd_score = F[cbind(seq_len(nrow(F)),
                                                   max.col(F, ties.method = "first"))],
                               stringsAsFactors = FALSE),
               by = "cluster", all = TRUE)
  tab <- merge(tab, mch, by = "cluster", all.x = TRUE)

  tab <- owt_verdict(tab, thresholds)

  cell_labels <- setNames(tab$label[match(clusters, tab$cluster)], names(clusters))

  tab <- tab[order(tab$verdict, -tab$recip_score), ]
  rownames(tab) <- NULL

  owt_msg(sum(tab$verdict == "Unassigned"), " of ", nrow(tab),
          " clusters rejected (", sum(cell_labels == paste0("Unassigned-", clusters)),
          " cells)")

  list(clusters = tab, cell_labels = cell_labels,
       S = S, F = F, R = R, anchors = a_fwd,
       predictions = p_fwd, thresholds = thresholds,
       query_clusters = clusters)
}

## --- 6b. verdict -------------------------------------------------------------

#' Turn the diagnostics into assigned / Unassigned, with reasons.
#'
#' Criteria are WITHIN-RUN RELATIVE, not absolute, with absolute floors only as
#' a backstop. This is the main lesson from calibration on the motivating data:
#' a cut learned by holding reference types out does NOT transfer to a real
#' query, because a holdout query is made of reference cells and anchors far
#' more readily than a query from another sex, batch or assembly. Absolute cuts
#' tuned that way rejected 49% of known-good clusters. Comparing each cluster to
#' the run's own distribution sidesteps the problem: the motivating failure
#' cases sat at 1-7% anchor support against a run median near 30%, which is an
#' outlier at any absolute scale.
#'
#' A cluster is rejected when it fails `n_fail_to_reject` criteria, or whenever
#' it has no reciprocal support at all (an all-zero row -- no reference label
#' was nominated in both directions, so there is nothing to assign).
#' ANCHOR SUPPORT IS THE DETECTOR. The other statistics are reported, and can
#' be made to gate via `gate_on`, but they do not detect novelty and must not be
#' required alongside it. Measured on family-level holdouts from the hybrid
#' atlas (4 held-out families, 165 held-in clusters):
#'
#'   criterion alone     sensitivity   false_reject
#'   anchor_support             1.00          0.000
#'   reciprocity               0.25          0.055
#'   marker check              0.00          0.000
#'   conjunction (>= 2)        0.25          0.006
#'
#' Held-out families sat at 0.032-0.140 anchor support; the lowest of 165
#' held-in clusters was 0.491 -- complete separation with a 3.5x gap. Demanding
#' two criteria turned a perfect detector into a 25% one, which is why the
#' conjunction default was removed. Four positives is a small calibration set:
#' treat the perfect separation as encouraging, not as a precise error rate.
owt_verdict <- function(tab, thresholds = owt_default_thresholds(),
                        gate_on = c("anchor", "no_recip")) {
  rel <- function(x, frac) {
    med <- stats::median(x, na.rm = TRUE)
    if (!is.finite(med) || med <= 0) return(NA_real_)
    frac * med
  }
  anchor_cut <- max(thresholds$anchor_support_floor,
                    rel(tab$anchor_support, thresholds$anchor_support_frac),
                    na.rm = TRUE)
  recip_cut  <- max(thresholds$recip_score_floor,
                    rel(tab$recip_score, thresholds$recip_score_frac),
                    na.rm = TRUE)
  tab$anchor_cut <- anchor_cut
  tab$recip_cut  <- recip_cut

  tab$no_recip    <- is.na(tab$proposed_label) | tab$recip_score <= 0
  tab$fail_anchor <- !is.na(tab$anchor_support) & tab$anchor_support < anchor_cut
  tab$fail_recip  <- !is.na(tab$recip_score)    & tab$recip_score    < recip_cut
  tab$fail_marker <- !is.na(tab$marker_score)   & tab$marker_score   < thresholds$marker_score

  gate <- rep(FALSE, nrow(tab))
  if ("anchor"   %in% gate_on) gate <- gate | tab$fail_anchor
  if ("no_recip" %in% gate_on) gate <- gate | tab$no_recip
  if ("recip"    %in% gate_on) gate <- gate | tab$fail_recip
  if ("marker"   %in% gate_on) gate <- gate | tab$fail_marker

  tab$reason <- vapply(seq_len(nrow(tab)), function(i) {
    nm <- character(0)
    if (isTRUE(tab$no_recip[i]))    nm <- c(nm, "no_reciprocal_support")
    if (isTRUE(tab$fail_anchor[i])) nm <- c(nm, "anchor_starved")
    if (isTRUE(tab$fail_recip[i]))  nm <- c(nm, "low_reciprocity")
    if (isTRUE(tab$fail_marker[i])) nm <- c(nm, "markers_absent")
    if (!length(nm)) "" else paste(nm, collapse = ",")
  }, character(1))

  ## Near-misses are shown, not silently passed: a cluster within
  ## borderline_mult of the cut is flagged for a look rather than trusted.
  near <- !gate & !is.na(tab$anchor_support) &
    tab$anchor_support < thresholds$borderline_mult * anchor_cut
  tab$verdict <- ifelse(gate, "Unassigned", ifelse(near, "borderline", "assigned"))
  tab$label   <- ifelse(tab$verdict == "Unassigned",
                        paste0("Unassigned-", tab$cluster), tab$proposed_label)
  tab
}

#' Defaults. The relative fraction is what matters; the floor is a backstop.
#' Check them on your own reference with owt_calibrate(), using family-level
#' holdouts -- see the caveat in owt_calibrate().
owt_default_thresholds <- function() {
  list(
    anchor_support_frac  = 0.25,   # < 1/4 of the run's median anchor support
    anchor_support_floor = 0.05,   # ... and never accept below 5% outright
    borderline_mult      = 2.0,    # within 2x of the cut: flag, do not trust
    recip_score_frac     = 0.25,   # reported, not gating by default
    recip_score_floor    = 0.02,
    marker_score         = 1.0
  )
}

## --- 7. calibration by holdout ----------------------------------------------

#' Set thresholds from your own data by making the novel case on purpose.
#'
#' Drop one reference label, map that label's own cells as a query, and record
#' what the pipeline scores them. Those cells are novel by construction, so
#' their scores are the null the thresholds must separate: a threshold is
#' defensible only if it rejects them while keeping held-in clusters.
#'
#' @param labels which reference labels to hold out. A character vector holds
#'   each label out on its own. A LIST of character vectors holds each group out
#'   together, which is the regime that matches a genuinely novel population:
#'   dropping one of three sister subtypes leaves a near-identical neighbor, and
#'   assigning to that neighbor is arguably correct, so single-label holdouts
#'   measure subtype resolution rather than novelty detection. To test novelty,
#'   hold out a whole family (e.g. list(all_astro, all_pvalb)).
#' @return data.frame, one row per holdout, with held_out = TRUE for the
#'   known-novel cluster. Pass to owt_suggest_thresholds().
owt_calibrate <- function(reference, ref_label_col, labels = NULL, n_labels = 6,
                          min_cells = 50, seed = 10, ...) {
  set.seed(seed)
  lab <- as.character(reference@meta.data[[ref_label_col]])
  names(lab) <- colnames(reference)
  lab <- lab[!is.na(lab)]
  sizes <- sort(table(lab))
  sizes <- sizes[sizes >= min_cells]
  if (is.null(labels)) {
    idx <- unique(round(seq(1, length(sizes), length.out = min(n_labels, length(sizes)))))
    labels <- names(sizes)[idx]
  }
  if (!is.list(labels)) labels <- as.list(labels)
  names(labels) <- vapply(labels, function(g)
    if (length(g) == 1) g else paste0(g[1], "+", length(g) - 1), character(1))
  owt_msg("calibrating on holdouts: ", paste(names(labels), collapse = ", "))

  do.call(rbind, lapply(names(labels), function(nm) {
    b      <- labels[[nm]]
    held   <- names(lab)[lab %in% b]
    kept   <- names(lab)[!lab %in% b]
    ref_i  <- subset(reference, cells = kept)
    qry_i  <- subset(reference, cells = c(held, sample(kept, min(length(kept), 3000))))
    ## true cluster identity is known here: use it directly, no de novo step.
    ## A grouped holdout collapses to ONE query cluster, so the held-out cells
    ## look like a single unfamiliar population rather than several.
    qry_i$owt_truth <- ifelse(colnames(qry_i) %in% held, paste0("HELDOUT_", nm),
                              lab[colnames(qry_i)])
    r <- try(owt_annotate(ref_i, qry_i, ref_label_col,
                          query_cluster_col = "owt_truth", ...), silent = TRUE)
    if (inherits(r, "try-error")) {
      owt_msg("holdout ", nm, " failed: ", as.character(r)); return(NULL)
    }
    out <- r$clusters
    out$holdout   <- nm
    out$held_out  <- out$cluster == paste0("HELDOUT_", nm)
    out
  }))
}

#' Express each statistic as a ratio to its own run's median.
#'
#' Absolute values are not comparable between a holdout run (query drawn from
#' the reference) and a real run (query from another dataset). Ratios to the
#' run's own median are, which is why the thresholds are relative.
owt_as_ratio <- function(cal, by = "holdout") {
  split_key <- cal[[by]]
  for (nm in c("recip_score", "anchor_support", "marker_score")) {
    med <- ave(cal[[nm]], split_key,
               FUN = function(x) stats::median(x, na.rm = TRUE))
    cal[[paste0(nm, "_ratio")]] <- ifelse(med > 0, cal[[nm]] / med, NA_real_)
  }
  cal
}

#' Suggest the relative fractions from calibration, by Youden's J on the ratios.
owt_suggest_thresholds <- function(cal) {
  cal <- owt_as_ratio(cal)
  cut_for <- function(x, novel) {
    ok <- !is.na(x) & is.finite(x)
    x <- x[ok]; novel <- novel[ok]
    if (!length(x) || all(novel) || !any(novel)) return(NA_real_)
    cand <- sort(unique(x))
    j <- vapply(cand, function(th) {
      pred <- x < th
      mean(pred[novel]) + mean(!pred[!novel]) - 1
    }, numeric(1))
    as.numeric(cand[which.max(j)])
  }
  th <- owt_default_thresholds()
  a <- cut_for(cal$anchor_support_ratio, cal$held_out)
  r <- cut_for(cal$recip_score_ratio,    cal$held_out)
  m <- cut_for(cal$marker_score,         cal$held_out)
  if (!is.na(a)) th$anchor_support_frac <- a
  if (!is.na(r)) th$recip_score_frac    <- r
  if (!is.na(m)) th$marker_score        <- m
  th
}

#' How well would these thresholds have done on the calibration data?
#'
#' Run the real verdict function per holdout run, so the relative cuts are
#' computed exactly as they would be in production.
#'
#' Read `false_reject` first. A high sensitivity bought at a high false-reject
#' rate is not a working detector, and on a reference whose types come in close
#' families it is the expected outcome: holding out one of three sister
#' subtypes is not the same problem as a population with no family member in
#' the reference at all. Hold out whole classes (`labels = `) if that is the
#' case you actually face.
owt_calibration_report <- function(cal, thresholds = owt_default_thresholds()) {
  parts <- lapply(split(cal, cal$holdout), function(d) owt_verdict(d, thresholds))
  v <- do.call(rbind, parts)
  rej <- v$verdict == "Unassigned"
  data.frame(
    n_heldout        = sum(v$held_out),
    n_heldin         = sum(!v$held_out),
    heldout_rejected = sum(rej & v$held_out),
    heldin_rejected  = sum(rej & !v$held_out),
    sensitivity      = mean(rej[v$held_out]),
    false_reject     = mean(rej[!v$held_out]))
}

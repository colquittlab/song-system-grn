## ---------------------------------------------------------------------------
## Post-mapping QC for chick MAFB OE run 2 (261223_chicken_mafb).
##
##   Rscript overexpression/chick_mafb_run2_qc.R [qc_dir]
##
## Reads DRAGEN single-cell metrics (the `qc` step of chick_mafb_run2_dragen.sh)
## and writes a per-library table plus figures, with run 1 as the baseline.
##
## Libraries are splits of one nuclei pool per arm, NOT replicates
## (overexpression/chick_mafb_run2/samples.csv), so this reports library-level
## technical QC only. Biological n comes from souporcell, downstream.
## ---------------------------------------------------------------------------

suppressMessages({
  library(tidyverse)
  library(here)
})
source(here::here("config/figure_theme.R"))

args    <- commandArgs(trailingOnly = TRUE)
qc_dir  <- if (length(args) >= 1) args[1] else "/hdd/brad/pipseq/261223_chicken_mafb/qc"
out_dir <- here::here("overexpression/chick_mafb_run2")
fig_dir <- file.path(out_dir, "output")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

## Run 1, same app version and settings, as the comparison point.
run1_dir <- "/hdd/brad/pipseq/260312_chicken_mafb_emx2/bGalGal1.mat.mafb_v2"

## --- Parsers ----------------------------------------------------------------
## DRAGEN metrics CSVs are headerless: section, read-group, metric, value, pct.

## Not every file carries the trailing percentage column, and a metric name can
## itself contain a comma, so split on a fixed number of fields rather than
## letting the reader infer a width.
read_dragen_csv <- function(path) {
  lines <- readr::read_lines(path, progress = FALSE)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0)
    return(tibble(section = character(), rg = character(), metric = character(),
                  value = numeric(), pct = numeric()))
  m <- stringr::str_split_fixed(lines, ",", 5)
  tibble(section = m[, 1], rg = m[, 2], metric = m[, 3],
         value = suppressWarnings(as.numeric(m[, 4])),
         pct   = suppressWarnings(as.numeric(m[, 5])))
}

## Collect every metrics file belonging to one library directory.
collect_library <- function(dir, library) {
  files <- list.files(dir, pattern = "_metrics\\.csv$|\\.scRNA_metrics\\.csv$",
                      full.names = TRUE)
  files <- files[!grepl("fastqc_metrics", files)]   # 200k rows, positional, not needed
  if (length(files) == 0) return(NULL)
  map_dfr(files, function(f) {
    read_dragen_csv(f) %>% mutate(file = basename(f))
  }) %>%
    filter(!grepl("PER RG", section)) %>%          # summary rows only
    normalise_names() %>%
    mutate(library = library, .before = 1)
}

## DRAGEN 4.6.2000 renamed the single-cell sections and several metrics relative
## to run 1's 4.4.6000. Without this the run 2 columns come back empty and the
## report quietly compares run 1 against nothing. Map both vocabularies onto the
## 4.4 names, which the `wanted` table below is written in.
##
## Two of these are NOT pure renames and the numbers are not interchangeable:
##   * 4.4 "Filtered non-matching reads" lumped intergenic and unmapped reads
##     together; 4.6 splits them into "Filtered intergenic reads" and
##     "Filtered unmapped reads". Only the intergenic half is carried over, so
##     run 2's "Non-genic %" is the smaller of the two definitions -- the
##     unmapped half is reported separately as "Unmapped (of barcoded) %".
##   * "Median reads per passing cell" is gone in 4.6 (only a mean survives),
##     so that row is run-1-only.
normalise_names <- function(df) {
  if (nrow(df) == 0) return(df)
  df %>%
    mutate(
      section = dplyr::recode(section,
        "SCRNA BARCODE READ METRICS"   = "SINGLE-CELL RNA BARCODE READ METRICS",
        "SCRNA ALIGNMENT METRICS"      = "SINGLE-CELL RNA READ MATCHING METRICS",
        "SCRNA MOLECULE COUNT METRICS" = "SINGLE-CELL RNA MOLECULE COUNT METRICS",
        "SCRNA CELL METRICS"           = "SINGLE-CELL RNA CELL METRICS",
        .default = section),
      metric = dplyr::case_when(
        metric == "Reads missing cellular or molecular barcodes" ~ "Reads missing barcodes",
        metric == "Filtered intergenic reads"                    ~ "Filtered non-matching reads",
        # "Mapped reads" exists in both the scRNA and the MAPPING sections and
        # means different things; only the scRNA one is a rename.
        metric == "Mapped reads" &
          section == "SINGLE-CELL RNA READ MATCHING METRICS"     ~ "Total mapped reads",
        TRUE                                                     ~ metric))
}

## A library's metrics may sit in <qc>/<Library>/ or <qc>/.../<Library>/
find_library_dirs <- function(root) {
  if (!dir.exists(root)) return(character(0))
  cand <- list.dirs(root, recursive = TRUE)
  keep <- cand[map_lgl(cand, ~ length(list.files(.x, pattern = "scRNA_metrics\\.csv$")) > 0)]
  ## `bs download` names each directory <Library>_ds.<hash>, so basename() alone
  ## yields "B1_ds.abe49..." and the samples.csv join silently misses every row.
  ## Take the library from the metrics filename instead, which is just "B1".
  nm <- map_chr(keep, function(d) {
    f <- list.files(d, pattern = "scRNA_metrics\\.csv$")[1]
    sub("\\.scRNA_metrics\\.csv$", "", f)
  })
  setNames(keep, nm)
}

gather_run <- function(root, run_label) {
  dirs <- find_library_dirs(root)
  if (length(dirs) == 0) {
    warning("no DRAGEN metrics found under ", root, call. = FALSE)
    return(tibble())
  }
  imap_dfr(dirs, ~ collect_library(.x, .y)) %>% mutate(run = run_label, .before = 1)
}

## --- The metrics worth looking at -------------------------------------------
## Named so the report reads in plain words; `as` says whether the useful number
## is the count or DRAGEN's own percentage/fraction.

wanted <- tribble(
  ~section,                               ~metric,                                              ~label,                      ~as,
  "SINGLE-CELL RNA BARCODE READ METRICS", "Total input reads",                                  "Input reads",               "value",
  "SINGLE-CELL RNA BARCODE READ METRICS", "Total barcoded reads",                               "Barcoded reads %",          "pct",
  "SINGLE-CELL RNA BARCODE READ METRICS", "Reads with non-matching barcodes",                   "Non-matching barcode %",    "pct",
  "SINGLE-CELL RNA READ MATCHING METRICS","Unique exon matching reads",                         "Exonic %",                  "pct",
  "SINGLE-CELL RNA READ MATCHING METRICS","Unique intron matching reads",                       "Intronic %",                "pct",
  "SINGLE-CELL RNA READ MATCHING METRICS","Filtered antisense reads",                           "Antisense %",               "pct",
  "SINGLE-CELL RNA READ MATCHING METRICS","Filtered non-matching reads",                        "Intergenic %",              "pct",
  # 4.6 only: the half of 4.4's "Filtered non-matching reads" that is unmapped
  # rather than intergenic. Run 1 has no equivalent, so this row is run-2-only.
  "SINGLE-CELL RNA READ MATCHING METRICS","Filtered unmapped reads",                            "Unmapped of barcoded %",    "pct",
  "SINGLE-CELL RNA READ MATCHING METRICS","Filtered low MAPQ reads",                            "Low MAPQ %",                "pct",
  "SINGLE-CELL RNA READ MATCHING METRICS","Mitochondrial reads",                                "Mitochondrial %",           "pct",
  "SINGLE-CELL RNA MOLECULE COUNT METRICS","Total molecules",                                   "Total molecules",           "value",
  "SINGLE-CELL RNA MOLECULE COUNT METRICS","Sequencing saturation",                             "Saturation",                "value",
  "SINGLE-CELL RNA CELL METRICS",         "Total unique barcodes",                              "Unique barcodes",           "value",
  "SINGLE-CELL RNA CELL METRICS",         "Passing cells",                                      "Passing cells",             "value",
  "SINGLE-CELL RNA CELL METRICS",         "Fraction of reads in passing cells",                 "Reads in cells",            "value",
  "SINGLE-CELL RNA CELL METRICS",         "Median reads per passing cell",                      "Median reads/cell",         "value",
  "SINGLE-CELL RNA CELL METRICS",         "Median molecules per passing cell",                  "Median UMI/cell",           "value",
  "SINGLE-CELL RNA CELL METRICS",         "Median genes per passing cell",                      "Median genes/cell",         "value",
  "SINGLE-CELL RNA CELL METRICS",         "Total genes detected",                               "Genes detected",            "value",
  "MAPPING/ALIGNING SUMMARY",             "Mapped reads",                                       "Mapped %",                  "pct",
  "MAPPING/ALIGNING SUMMARY",             "Unmapped reads",                                     "Unmapped %",                "pct",
  "MAPPING/ALIGNING SUMMARY",             "Soft-clipped bases",                                 "Soft-clipped %",            "pct",
  "MAPPING/ALIGNING SUMMARY",             "Q30 bases",                                          "Q30 %",                     "pct",
  "TRIMMER STATISTICS",                   "Total trimmed bases",                                "Trimmed bases %",           "pct"
)

tidy_run <- function(raw) {
  if (nrow(raw) == 0) return(tibble())
  raw %>%
    inner_join(wanted, by = c("section", "metric")) %>%
    mutate(number = if_else(as == "pct", pct, value)) %>%
    # a metric can appear in more than one file (metrics.json mirror); take the first
    group_by(run, library, label) %>%
    summarise(number = first(na.omit(number)), .groups = "drop")
}

## --- Build ------------------------------------------------------------------

run2 <- tidy_run(gather_run(qc_dir,   "run2"))
run1 <- tidy_run(gather_run(run1_dir, "run1"))

if (nrow(run2) == 0) {
  stop("No run 2 metrics under '", qc_dir, "'. Run the pipeline's `qc` step first.")
}

samples <- readr::read_csv(file.path(out_dir, "samples.csv"), show_col_types = FALSE)

qc <- bind_rows(run2, run1) %>%
  left_join(samples %>% select(library, arm, construct), by = "library") %>%
  mutate(arm = if_else(is.na(arm), "run1", arm))

## Wide table, libraries as columns, in the order the report should read.
## unique(): a smoke test can point qc_dir at the run 1 directory, which would
## otherwise put the same library in the order twice and make factor() fail.
lib_order <- unique(c(sort(unique(run2$library)), sort(unique(run1$library))))
wide <- qc %>%
  mutate(library = factor(library, levels = lib_order)) %>%
  select(library, label, number) %>%
  # one value per cell: a library name shared between the runs would otherwise
  # silently pivot into a list-column
  distinct(library, label, .keep_all = TRUE) %>%
  pivot_wider(names_from = library, values_from = number) %>%
  mutate(label = factor(label, levels = wanted$label)) %>%
  arrange(label)

readr::write_csv(wide, file.path(out_dir, "qc_metrics.csv"))
readr::write_csv(qc,   file.path(out_dir, "qc_metrics_long.csv"))

## --- Flags ------------------------------------------------------------------
## Thresholds are run 1's own values, so "worse than last time" is the test
## rather than a vendor number that means little for PIPseq nuclei.

baseline <- qc %>% filter(run == "run1") %>%
  group_by(label) %>% summarise(run1 = median(number, na.rm = TRUE), .groups = "drop")

flags <- qc %>% filter(run == "run2") %>%
  left_join(baseline, by = "label") %>%
  filter(!is.na(run1), run1 != 0) %>%
  mutate(ratio = number / run1,
         worse = case_when(
           label %in% c("Median genes/cell", "Median UMI/cell", "Passing cells",
                        "Exonic %", "Mapped %", "Barcoded reads %",
                        "Reads in cells", "Genes detected") ~ ratio < 0.7,
           label %in% c("Unmapped %", "Non-genic %", "Mitochondrial %",
                        "Non-matching barcode %", "Soft-clipped %",
                        "Trimmed bases %") ~ ratio > 1.5,
           TRUE ~ FALSE)) %>%
  filter(worse) %>%
  arrange(label, library)

readr::write_csv(flags %>% select(library, arm, label, number, run1, ratio),
                 file.path(out_dir, "qc_flags.csv"))

## --- Figures ----------------------------------------------------------------

fig_check_font()

plot_metric <- function(labels, title, ylab) {
  d <- qc %>% filter(label %in% labels, run == "run2") %>%
    mutate(label = factor(label, levels = labels))
  if (nrow(d) == 0) return(invisible(NULL))
  ref <- baseline %>% filter(label %in% labels) %>%
    mutate(label = factor(label, levels = labels))
  p <- ggplot(d, aes(library, number, fill = arm)) +
    geom_col(width = 0.7) +
    geom_hline(data = ref, aes(yintercept = run1),
               linetype = "dashed", linewidth = 0.3, color = FIG_INK_MUTED) +
    facet_wrap(~ label, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = setNames(FIG_PAL[1:2], sort(unique(d$arm)))) +
    scale_y_continuous(expand = fig_expand()) +
    labs(title = title, x = NULL, y = ylab, fill = NULL) +
    theme_fig()
  fig_save(p, file.path(fig_dir, paste0("qc_", gsub("[^a-z]+", "_", tolower(title)))),
           width = 1.1 * length(labels) + 1.2, height = 2)
  invisible(p)
}

plot_metric(c("Barcoded reads %", "Mapped %", "Exonic %", "Intronic %"),
            "mapping rates", "% of reads")
plot_metric(c("Passing cells", "Median UMI/cell", "Median genes/cell", "Saturation"),
            "cell yield", "value")
plot_metric(c("Mitochondrial %", "Non-genic %", "Soft-clipped %", "Trimmed bases %"),
            "degradation indicators", "% ")

## --- Console summary --------------------------------------------------------

cat("\n=== Run 2 post-mapping QC (dashed line in figures = run 1 median) ===\n\n")
print(as.data.frame(wide), row.names = FALSE, digits = 4)

cat("\n=== Flagged vs run 1 (>30% worse, or >50% higher for bad-is-high) ===\n\n")
if (nrow(flags) == 0) {
  cat("none\n")
} else {
  print(flags %>% select(library, arm, label, run2 = number, run1, ratio) %>%
          as.data.frame(), row.names = FALSE, digits = 3)
}

cat("\nWrote:\n",
    "  ", file.path(out_dir, "qc_metrics.csv"), "\n",
    "  ", file.path(out_dir, "qc_flags.csv"), "\n",
    "  ", fig_dir, "/qc_*.pdf|png\n", sep = "")

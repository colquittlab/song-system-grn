# open_world_transfer validation outputs

The code lives in `finch-integration-toolkit/R/open_world_transfer.R` (this repo holds
only the results). Load it via:

```r
source(here::here("snrna/integration/R/toolkit_paths.R"))
source_toolkit_r("open_world_transfer.R")
```

| File | What it is |
|---|---|
| `criterion_performance.csv` | Sensitivity and false-reject rate of each rejection criterion on its own, over the family holdouts. Anchor support: 1.00 / 0.000. Reciprocity: 0.25 / 0.055. Marker check: 0.00 / 0.000. Conjunction of ≥2: 0.25 / 0.006 — strictly worse than anchor support alone, which is why gating is on anchor support by default. |
| `family_holdout_calibration.csv` | Per-cluster diagnostics for each family-level holdout from the hybrid atlas (astro, PVALB, oligo, DACH2 held out whole; 4 held-out families, 165 held-in clusters). `held_out = TRUE` marks the known-novel cluster. |
| `mafb_fem_oe_arco_verdicts.csv` | The real run: the female MAFB_FEM_OE arcopallial subset (5,316 cells, 22 sub-clusters) against the male hybrid atlas. 7 clusters rejected, 1 borderline. |

## Reproducing

Reference: `snrna/naming/hybrid_division_naming/obj_hybrid_labels.qs2`, labels
`celltype_hybrid`. Query: `obj_arco.qs2` from the MAFB_FEM_OE analysis, with the
analyst's own de novo sub-clusters passed as `query_cluster_col` (the pipeline will
cluster the query itself if that is omitted). Defaults otherwise; the real run takes
about 1.6 min, the four holdouts about 20 min.

Both objects are outside this repo and are read-only inputs — nothing here writes back
to them.

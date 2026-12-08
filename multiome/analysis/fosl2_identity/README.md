# Is FOSL2 in C1H-RA an activity readout or part of the cell-type program?

FOSL2 (a delayed, sustained AP-1 gene) and NFIA are the MAFB inputs in RA with the best-supported oscine-derived binding sites. FOSL2 is
high in song neurons, which could simply reflect their activity. Three tests (run on lark):

| Test | Question | Script | Data |
|---|---|---|---|
| 1 | Is FOSL2 still higher in C1H-RA than C1H-1 in females, which do not sing? Does MAFB overexpression induce FOSL2 / AP-1 (matched genome)? | `test1_female_vs_male_c1hra.R` | male multiome Seurat object; female AAV control vs MAFB-OE snRNA-seq (**set `FEMALE_*` in `common.R`**) |
| 2 | Does FOSL2 in C1H-RA track rapid immediate-early genes, and is it still RA-enriched among cells with low IEG scores? | `test2_fosl2_vs_ieg.R` | male multiome Seurat object |
| 3 | Is AP-1 motif accessibility (chromVAR) higher in C1H-RA than C1H-1 within low-IEG cells? | `test3_ap1_chromvar_low_ieg.R` | `multiome/archr/chromvar_hybrid/proj_glut_sub` (ArchR, chromVAR cached) |

Outputs go to `output/` (not tracked; `FOSL2_OUT` to change). Reading the results:

- **Activity readout:** FOSL2 correlates with the IEG score within C1H-RA; the RA vs C1H-1 difference collapses in the lowest IEG quartile;
  it is absent or reduced in control females; AP-1 accessibility follows the IEG score.
- **Cell-type program:** FOSL2 and AP-1 accessibility remain higher in C1H-RA in low-IEG cells and in non-singing females; MAFB
  overexpression induces FOSL2 / AP-1 genes in glutamatergic neurons.

Comparisons between datasets (test 1) use within-dataset C1H-RA / C1H-1 ratios per bird, not absolute expression, because chemistry and
batch differ. The IEG score excludes FOSL2. IEG genes absent from the lonStrDom2 annotation are reported and skipped.

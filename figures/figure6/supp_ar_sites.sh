#!/usr/bin/env bash
# Supplementary: the four AR sites with a stem / near-stem gain in the MAFB-domain DARs (overlapping AR matrices as one site), in the
# panel G layout, and panel F-style zoom-ins of the two RA DARs not shown in panel F.
#   AR_12946574  shared DAR chr20:12,945,940-12,947,066 (#2)  ARE-full  stem       (= panel G)
#   AR_12732763  shared DAR chr20:12,732,176-12,733,103       ARE-full  near-stem  (panel F zoom 1)
#   AR_12878025  RA DAR chr20:12,877,260-12,878,244 (#2)      ARE-full  within oscines (JASPAR AR, chr20:12,878,021-12,878,036: near-stem)
#   AR_12985217  RA DAR chr20:12,984,789-12,985,435           ARE-full  near-stem
# Zoom-ins: i = chr20:12,877,260-12,878,244 (both lobes), ii = chr20:12,984,789-12,985,435; 300-bp flanks as in panels_CF_5zooms.sh.
#   bash figures/figure6/supp_ar_sites.sh
source "$(dirname "$0")/common.sh"
d=$(mktemp -d)
while IFS='|' read -r name label motif coords cls show; do
  (cd "$MAF_DATA" && "$PY_ALN" "$LOCI/maf_switch/plot_site_alignment.py" "$label" "$motif" --aln 363 --coords "$coords" --cls "$cls" \
     --maf data/lobes_gap_pvalb1.maf --paper 143 --row-mm 2.18 --flank 8 --compact ${show:+--show "$show"} --outdir "$d" --out "$name")
  for e in pdf svg png; do put "$d/$name.$e" "supp_${name}_alignment.$e"; done
done <<'SITES'
AR_12946574|chr20:12,946,375-12,946,665|full|chr20:12946574-12946585|shared|Ptilonorhynchus_violaceus=Climacteris_rufus
AR_12732763|chr20:12,732,176-12,733,103|full|chr20:12732763-12732774|shared|
AR_12878025|chr20:12,877,260-12,878,244|full|chr20:12878025-12878036|RA|
AR_12985217|chr20:12,984,789-12,985,435|full|chr20:12985217-12985228|RA|
SITES
rm -rf "$d"
(cd "$LOCI" && ZOOMS="i=RA:chr20:12877260-12878244#1+RA:chr20:12877260-12878244#2;ii=RA:chr20:12984789-12985435" FLANK=${FLANK:-300} \
   ZOOM_OUT=zoom_panels_ar_supp_pvalb1 WIDTH_IN=${WIDTH_IN:-2.8} "$PY" zoom_panels.py)
for e in pdf svg png; do put "$RESULTS/ucsc/zoom_panels_ar_supp_pvalb1.$e" "supp_AR_zooms.$e"; done

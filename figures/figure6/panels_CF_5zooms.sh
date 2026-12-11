#!/usr/bin/env bash
# Trial layout of Figure 6 panels C and F with five zoom-ins: panel F's four plus the RA DAR with the NFI oscine-stem gain
# (chr20:12,819,998-12,820,721), numbered in genome order:
#   1 shared 12.73 Mb (NFI stem gain) | 2 RA 12.82 Mb (NFI stem gain) | 3 shared 12.95 Mb (panel G site) | 4 RA 13.15 Mb (AP-1) | 5 PVALB-1 13.28 Mb
# Writes panel_C_mafb_domain_overview_5zooms.{pdf,svg} and panel_F_element_zooms_5.{pdf,svg,png}; the four-zoom panels are untouched.
#   bash figures/figure6/panels_CF_5zooms.sh            (FLANK=bp of flank per zoom, default 300)
source "$(dirname "$0")/common.sh"
export ZOOMS="1=both:chr20:12732176-12733103;2=RA:chr20:12819998-12820721;3=both:chr20:12945940-12947066#1+both:chr20:12945940-12947066#2+both:chr20:12945940-12947066#3;4=RA:chr20:13145504-13146244;5=G4:chr20:13280622-13281104"
export FLANK=${FLANK:-300}
(cd "$LOCI" && ZOOM_OUT=zoom_panels5_pvalb1 "$PY" zoom_panels.py)
for e in pdf svg png; do put "$RESULTS/ucsc/zoom_panels5_pvalb1.$e" "panel_F_element_zooms_5.$e"; done
(cd "$LOCI" && OVERVIEW_OUT=mafb_domain_overview_5zooms_pvalb1 "$PY" ucsc_dar_batch.py overview zooms)
for e in pdf svg; do put "$RESULTS/ucsc/mafb_domain_overview_5zooms_pvalb1.$e" "panel_C_mafb_domain_overview_5zooms.$e"; done

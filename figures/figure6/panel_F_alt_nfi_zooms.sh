#!/usr/bin/env bash
# Figure 6, panel F layout for the two RA DARs with NFI site gains (alignments: panel_G_fosl2_nfia_alignments.sh, NFIA_RA_*):
#   i   RA DAR chr20:12,819,998-12,820,721   NFI chr20:12,820,164, oscine-stem gain
#   ii  RA DAR chr20:12,594,669-12,594,890   NFI chr20:12,594,746, gained in the Corvides + Passerida ancestor (same DAR: E-box stem gain)
# Same tracks, scales, family labels and bold/red rules as panel F (zoom_panels.py); width scaled to keep panel F's per-zoom width.
#   bash figures/figure6/panel_F_alt_nfi_zooms.sh
source "$(dirname "$0")/common.sh"
(cd "$LOCI" && ZOOMS="i=RA:chr20:12819998-12820721;ii=RA:chr20:12594669-12594890" ZOOM_OUT=zoom_panels_nfi_pvalb1 \
   WIDTH_IN=${WIDTH_IN:-2.8} "$PY" zoom_panels.py)
for e in pdf svg png; do put "$RESULTS/ucsc/zoom_panels_nfi_pvalb1.$e" "panel_F_alt_nfi_zooms.$e"; done

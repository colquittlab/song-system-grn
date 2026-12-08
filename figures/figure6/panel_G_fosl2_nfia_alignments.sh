#!/usr/bin/env bash
# Figure 6, panel G layout for the FOSL2 (AP-1) and NFIA sites of element 3 (RA DAR chr20:13,145,504-13,146,244) across the 363-bird
# alignment: FOSL2 chr20:13,146,090-13,146,097 (near-stem gain; also matches JASPAR FOSL2 MA0478.2 and FOS::JUN MA0099.4) and NFIA
# chr20:13,145,581-13,145,590. Same settings as panel_G_are_site_alignment.sh (143 mm, compact).
#   bash figures/figure6/panel_G_fosl2_nfia_alignments.sh
source "$(dirname "$0")/common.sh"
d=$(mktemp -d)
for spec in "FOSL2 chr20:13146090-13146097" "NFIA chr20:13145581-13145590"; do
  set -- $spec
  (cd "$MAF_DATA" && "$PY_ALN" "$LOCI/maf_switch/plot_site_alignment.py" "chr20:13,145,504-13,146,244" "$1" --aln 363 \
     --coords "$2" --cls RA --maf data/lobes_gap_pvalb1.maf --paper 143 --row-mm 2.18 --flank 8 --compact --outdir "$d" --out "$1")
  for e in pdf svg png; do put "$d/$1.$e" "panel_G_alt_$1_alignment.$e"; done
done
rm -rf "$d"

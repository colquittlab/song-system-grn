#!/usr/bin/env bash
# Figure 6, panel G layout for further regulator sites across the 363-bird alignment (same settings as panel_G_are_site_alignment.sh: 143 mm,
# compact):
#   FOSL2       element 3 (RA DAR chr20:13,145,504-13,146,244): chr20:13,146,090-13,146,097, near-stem gain (Corvides + Passerida ancestor);
#               also matches JASPAR FOSL2 MA0478.2 and FOS::JUN MA0099.4
#   NFIA        element 3: chr20:13,145,581-13,145,590, passerine-age (present in suboscines; "inherited")
#   NFIA_zoom1  element 1 (shared DAR chr20:12,732,176-12,733,103): chr20:12,732,801-12,732,810, stem gain
#   NFIA_RA_12820164  RA DAR chr20:12,819,998-12,820,721: chr20:12,820,164-12,820,173, stem gain
#   NFIA_RA_12594746  RA DAR chr20:12,594,669-12,594,890: chr20:12,594,746-12,594,755, near-stem gain
#   bash figures/figure6/panel_G_fosl2_nfia_alignments.sh
source "$(dirname "$0")/common.sh"
d=$(mktemp -d)
while IFS='|' read -r name label motif coords cls; do
  (cd "$MAF_DATA" && "$PY_ALN" "$LOCI/maf_switch/plot_site_alignment.py" "$label" "$motif" --aln 363 --coords "$coords" --cls "$cls" \
     --maf data/lobes_gap_pvalb1.maf --paper 143 --row-mm 2.18 --flank 8 --compact --outdir "$d" --out "$name")
  for e in pdf svg png; do put "$d/$name.$e" "panel_G_alt_${name}_alignment.$e"; done
done <<'SITES'
FOSL2|chr20:13,145,504-13,146,244|FOSL2|chr20:13146090-13146097|RA
NFIA|chr20:13,145,504-13,146,244|NFIA|chr20:13145581-13145590|RA
NFIA_zoom1|chr20:12,732,176-12,733,103|NFIA|chr20:12732801-12732810|shared
NFIA_RA_12820164|chr20:12,819,998-12,820,721|NFIA|chr20:12820164-12820173|RA
NFIA_RA_12594746|chr20:12,594,669-12,594,890|NFIA|chr20:12594746-12594755|RA
SITES
rm -rf "$d"

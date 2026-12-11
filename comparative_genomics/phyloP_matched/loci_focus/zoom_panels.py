#!/usr/bin/env python
"""Zoom-in panel of MAFB-domain elements, laid out as the original submission's figure: zoom-ins side by side, small
accessibility tracks, each element in a grey band running through every track, the regulator motif hits in the element
listed below it in a regular grid (by position, filled column by column; not drawn at their coordinates), then
oscine and whole-tree phyloP.

Tracks are the lab hub's bigWigs, as in ucsc_dar_batch.py: accessibility (insertion, 10-bp bins, 20-bp smoothing) for
RA, C1H-1, PVALB-1, LGE-1 on a shared fixed axis (0-ACC_MAX, default 30) and per-base phyloP (oscine subtree, -3..3;
all 363, -4..6), each drawn as the mean per display bin.
Motifs: every regulator hit in the element from the curated-lobe scan (results/mafb_domain/element_motif_gain.tsv: the
12 SCENIC+ regulators, ARE-full, JASPAR AR) plus ARE-half (element_ar_sites.tsv, FIMO p < 1e-4); overlapping hits with
the same binding-site family are listed once. Hits are labelled by family (FAMILY: AR/GR, AP-1, NFI, KLF/SP, E-box,
SOX, HD, TALE), since each SCENIC+ matrix is a family-level motif. Bold: the site's gain is placed on the oscine stem or the
near-stem backbone (tiers363; coverage floor met); red: bold and the hit's SCENIC+ factor a MAFB input in C1H-RA
(RA_INPUTS). Hits in BOX are boxed.

    python zoom_panels.py                       # ZOOMS below -> results/ucsc/zoom_panels.{pdf,svg,png}
Overlapping hits of the AR matrices (ARE-full, ARE-half, JASPAR / SCENIC+ AR) are listed once.
"""
import math, os, re
import numpy as np, pandas as pd, pyBigWig
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                            "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

R = "/private/warm-archive/colquittlab/assembly/cactus/avian363/phyloP_matched/loci_focus/results"
BASE = "https://colquitt-track-hub.pbsci.ucsc.edu/lonStrDom2/GCF_005870125.1"
W = f"{BASE}/scATAC/motor-pathway/wigs/insertion_bin10-smooth20"
ACC = [("Glut-RA", "#e31a1c", "RA"), ("Glut-Arco-1", "#fb9a99", "C1H-1"),
       ("GABA-3", "#4393c3", "PVALB-1"), ("GABA-1-1", "#92c5de", "LGE-1")]
PHY = [(f"{BASE}/comparative/subtree222_perbase_lsd2.bw", "#3f6b45", "#9a7b24", (-3, 3), "phyloP\noscine"),
       (f"{BASE}/comparative/wholetree_perbase_lsd2.bw", "#2166ac", "#b2182b", (-4, 6), "phyloP\navian")]
ACC_MAX = float(os.environ.get("ACC_MAX", "30"))
CHROM = "chr20"
# (label, [elements highlighted]); the window is the elements' span +/- FLANK
ZOOMS = [("1", ["both:chr20:12732176-12733103"]),        # shared; NFIA stem gain
         ("2", ["both:chr20:12945940-12947066#1", "both:chr20:12945940-12947066#2", "both:chr20:12945940-12947066#3"]),  # site of panel G
         ("3", ["RA:chr20:13145504-13146244"]),          # RA; FOSL2 / AP-1 near-stem gain and NFIA (alignments: figure6 panel_G_fosl2_nfia)
         ("4", ["G4:chr20:13280622-13281104"])]          # PVALB-1, strong avian (+5.17)
# ZOOMS="label=element[+element...];label=element" replaces the list above (e.g. the NFI zooms of figure6/panel_F_alt_nfi_zooms.sh)
if os.environ.get("ZOOMS"):
    ZOOMS = [(z.split("=", 1)[0], z.split("=", 1)[1].split("+")) for z in os.environ["ZOOMS"].split(";")]
BOX = set()                                             # motif hits (0-based start) to box, e.g. {12946573} for the panel G site
FLANK = int(os.environ.get("FLANK", "400"))
LAB = {"full": "AR", "half": "AR", "jaspar": "AR", "AR": "AR"}      # every androgen-receptor matrix under one label
# MAFB inputs predicted in C1H-RA (SCENIC+ RA eRegulons; STAT1 and KLF15 left out, as in Fig. 6B): their gained sites are red
RA_INPUTS = {"AR", "KLF12", "NFIA", "FOSL2"}
STEM_TIERS = {"stem", "near-stem"}                  # bold: gain placed on the oscine stem or the near-stem backbone
# binding-site family of each SCENIC+ matrix (its consensus; any member of the family can bind it)
FAMILY = {"AR": "AR/GR",         # AGAACAnnnTGTTCT steroid-receptor element (AR, GR, MR, PR); ARE-full, ARE-half, JASPAR AR
          "FOSL2": "AP-1", "MAF": "AP-1",   # TGA(C/G)TCA; the SCENIC+ MAF matrix is a JUN ChIP motif
          "NFIA": "NFI",         # TGGCA half-site (NFIA, NFIB, NFIX)
          "KLF12": "KLF/SP",     # CCCGCCC GC box
          "TCF12": "E-box",      # CAGCTG bHLH
          "SOX6": "SOX",         # AACAAT
          "ARX": "HD", "SATB1": "HD",   # TAATTA homeodomain (the SATB1 matrix is a homeodomain dimer)
          "MEIS2": "TALE"}       # TGACAG (MEIS, PKNOX)
# regulators not drawn: STAT1 is a MAFB input only through a composite AP-1/STAT1 motif (stat1_composite_check.py; dropped from Fig. 6B)
DROP_TF = set(filter(None, os.environ.get("DROP_TF", "STAT1,LIN28B").split(",")))
RED, INK, INK3, BAND = "#d7191c", "#171b22", "#6b7380", "#e6e6e6"
WIDTH_IN = float(os.environ.get("WIDTH_IN", "5.0"))
H_ACC, H_PHY, GAP = .15, .28, .03                # inches
FS, ROW_PT, COL_IN, MAXROWS, LEAD_PT, GAP_IN = 5.0, 6.0, .27, 6, 3.0, .03    # motif grid: font pt, row pitch pt, column width in, max rows per column
NBIN = 500


def motifs(elements):
    """-> {element: [(label, start, red, bold)]} sorted by position, labelled by binding-site family (FAMILY): each SCENIC+
    matrix is a family-level motif (e.g. the ARX and SATB1 matrices are TAATTA homeodomain sites, the MAF matrix an AP-1
    site), so overlapping hits of one family are listed once. bold: the site's gain is placed on the oscine stem or the
    near-stem backbone (tiers363); red: bold and the hit's SCENIC+ factor is a MAFB input in C1H-RA (RA_INPUTS)."""
    g = pd.read_csv(f"{R}/mafb_domain/element_motif_gain.tsv", sep="\t")
    h = pd.read_csv(f"{R}/mafb_domain/element_ar_sites.tsv", sep="\t")
    h = h[h.motif == "half"]
    out = {}
    for el in elements:
        rows = []
        for r in g[(g.element == el) & ~g.motif.isin(DROP_TF)].itertuples():
            tf = LAB.get(r.motif, r.motif); b = bool(r.floor_ok and r.tier in STEM_TIERS)
            rows.append((FAMILY.get(tf, tf), r.start, r.end, b, b and tf in RA_INPUTS))
        rows += [(FAMILY["AR"], r.start, r.end, False, False) for r in h[h.element == el].itertuples()]   # ARE-half (FIMO; not placed)
        rows.sort(key=lambda x: (x[1], x[0]))
        keep = []
        for lab, s, e, b, red in rows:
            dup = next((k for k in keep if k[0] == lab and s < k[2] and e > k[1]), None)
            if dup:                                    # one entry per overlapping family
                keep[keep.index(dup)] = (lab, min(dup[1], s), max(dup[2], e), dup[3] or b, dup[4] or red)
            else:
                keep.append((lab, s, e, b, red))
        out[el] = [(lab, s, red, b) for lab, s, e, b, red in keep]
    return out


def ext(el, T):
    r = T.loc[el]; return int(r.ext_start), int(r.ext_end)


def binned(url, a, b, n):
    v = pyBigWig.open(url).stats(CHROM, a, b, type="mean", nBins=n)
    return np.array([np.nan if x is None else x for x in v], float)


def windows():
    """-> [(label, start, end)] of the zoom-in windows (0-based, half-open), as drawn by main()"""
    T = pd.read_csv(f"{R}/mafb_domain/element_threshold_classes.tsv", sep="\t").set_index("element")
    out = []
    for lab, els in ZOOMS:
        sp = [ext(e, T) for e in els]
        out.append((lab, min(s for s, _ in sp) - FLANK, max(e for _, e in sp) + FLANK))
    return out


def main():
    T = pd.read_csv(f"{R}/mafb_domain/element_threshold_classes.tsv", sep="\t").set_index("element")
    M = motifs([e for _, els in ZOOMS for e in els])
    shape = lambda n: (math.ceil(n / MAXROWS), math.ceil(n / math.ceil(n / MAXROWS)))   # (columns, rows), rows balanced
    nrows = max(shape(len(v))[1] for v in M.values() if v)
    h_grid = (nrows * ROW_PT + LEAD_PT + 4) / 72
    tracks = [("acc", i) for i in range(len(ACC))] + [("grid", 0)] + [("phy", i) for i in range(len(PHY))]
    hts = [H_ACC] * len(ACC) + [h_grid] + [H_PHY] * len(PHY)
    top_in, bot_in, left_in, right_in, gap_x = .3, .22, .52, .03, .1
    # footnote, wrapped to the figure width (~31 characters per inch at its size); the bottom margin grows with it
    import textwrap
    foot = ["binding sites in each element by family, listed by position (not to scale; overlapping hits of a family listed once)",
            "bold: site gained at or near the base of the oscine radiation;  red: such a site of a MAFB input in C1H-RA"]
    foot = "\n".join(textwrap.fill(l, int((WIDTH_IN - left_in) * 31)) for l in foot)
    bot_in += (foot.count("\n") - 1) * (FS - .5) * 1.2 / 72
    H = top_in + sum(hts) + GAP * (len(hts) - 1) + bot_in
    fig = plt.figure(figsize=(WIDTH_IN, H))
    pw = (WIDTH_IN - left_in - right_in - gap_x * (len(ZOOMS) - 1)) / len(ZOOMS)
    for z, (lab, els) in enumerate(ZOOMS):
        spans = [ext(e, T) for e in els]
        a = min(s for s, _ in spans) - FLANK; b = max(e for _, e in spans) + FLANK
        x0 = left_in + z * (pw + gap_x)
        acc = [binned(f"{W}/{f}-insertion-bin10-smooth20.bw", a, b, NBIN) for f, _, _ in ACC]
        phy = [binned(u, a, b, NBIN) for u, *_ in PHY]
        xs = np.linspace(a, b, NBIN + 1)
        y = H - top_in
        axes = []
        for (kind, i), ht in zip(tracks, hts):
            y -= ht
            ax = fig.add_axes([x0 / WIDTH_IN, y / H, pw / WIDTH_IN, ht / H]); axes.append((kind, i, ax))
            y -= GAP
            ax.set_xlim(a, b); ax.axis("off")
            for s, e in spans:
                ax.add_patch(Rectangle((s, -1e3), e - s, 2e3, color=BAND, lw=0, zorder=0))
            if kind == "acc":
                v = np.clip(np.nan_to_num(acc[i]), 0, ACC_MAX)
                ax.stairs(v, xs, fill=True, color=ACC[i][1], lw=0, zorder=2)
                ax.set_ylim(0, ACC_MAX)
                ax.axhline(0, color=ACC[i][1], lw=.3, zorder=2)
            elif kind == "phy":
                url, cp, cn, (lo, hi), name = PHY[i]
                v = np.clip(np.nan_to_num(phy[i]), lo, hi)
                ax.stairs(np.maximum(v, 0), xs, fill=True, color=cp, lw=0, zorder=2)
                ax.stairs(np.minimum(v, 0), xs, fill=True, color=cn, lw=0, zorder=2)
                ax.set_ylim(lo, hi); ax.axhline(0, color="#9aa0a6", lw=.3, zorder=1)
            else:                                     # motif grid under each element, centred under its band
                ax.set_ylim(0, 1)
                bx = ax.get_position(); px_per_bp = pw / (b - a)
                # each grid centred under its band; where neighbouring grids would touch, the run of touching grids is spread
                # apart symmetrically (GAP_IN between them) and kept inside the panel -- no leader lines
                G = []
                for (s, e), el in zip(spans, els):
                    if not M[el]: continue
                    ncol, nr = shape(len(M[el])); wbp = ncol * COL_IN / px_per_bp
                    G.append([(s + e) / 2 - wbp / 2, wbp, el, nr, (s + e) / 2 - wbp / 2])
                gap = GAP_IN / px_per_bp
                for _ in range(len(G)):
                    for i in range(1, len(G)):
                        if G[i][0] < G[i - 1][0] + G[i - 1][1] + gap:          # overlap: spread the pair about its midpoint
                            need = G[i - 1][0] + G[i - 1][1] + gap - G[i][0]
                            G[i - 1][0] -= need / 2; G[i][0] += need / 2
                for g_ in G:
                    g_[0] = min(max(g_[0], a), b - g_[1])
                for left, wbp, el, nr, _ in G:
                    ms = M[el]
                    lead = LEAD_PT / 72 / h_grid             # small top margin above the rows
                    for k, (name, pos, red, bold) in enumerate(ms):
                        c, r = divmod(k, nr)
                        ax.text(left + (c + .5) * COL_IN / px_per_bp, 1 - lead - (r + .5) * ROW_PT / 72 / h_grid, name,
                                ha="center", va="center", fontsize=FS, color=RED if red else INK,
                                fontweight="bold" if bold else "normal", zorder=3,
                                bbox=dict(boxstyle="square,pad=0.18", fc="none", ec=INK, lw=.5) if pos in BOX else None)
        # header: zoom label and a scale bar
        ax0 = axes[0][2]
        sb = 1000 if b - a >= 3000 else 500 if b - a >= 1600 else 250
        ax0.plot([a + (b - a) * .02, a + (b - a) * .02 + sb], [ACC_MAX * 1.55] * 2, color=INK, lw=.6, clip_on=False)
        ax0.text(a + (b - a) * .02 + sb / 2, ACC_MAX * 1.62, f"{sb // 1000} kb" if sb >= 1000 else f"{sb} bp",
                 ha="center", va="bottom", fontsize=FS, color=INK, clip_on=False)
        ax0.text((a + b) / 2, ACC_MAX * 1.62, lab, ha="center", va="bottom", fontsize=7, fontweight="bold", color=INK,
                 clip_on=False)
        print(f"  zoom-in {lab}: {CHROM}:{a + 1:,}-{b:,}")
        if z == 0:                                    # track names and y limits, left of the first zoom-in
            for kind, i, ax in axes:
                if kind == "grid": continue
                if kind == "acc": name, (lo, hi) = ACC[i][2], (0, ACC_MAX)
                else: name, (lo, hi) = PHY[i][4], PHY[i][3]
                ax.text(-.11, .5, name, transform=ax.transAxes, ha="right", va="center", fontsize=FS + .5, color=INK,
                        linespacing=.95)
                for v_, va in ((hi, "top"), (lo, "bottom")):
                    ax.text(-.015, (v_ - lo) / (hi - lo), f"{v_:g}", transform=ax.transAxes, ha="right", va=va,
                            fontsize=FS - .8, color=INK3)
    fig.text(left_in / WIDTH_IN, .03 / H, foot, fontsize=FS - .5, color=INK3, va="bottom", linespacing=1.2)
    os.makedirs(f"{R}/ucsc", exist_ok=True)
    stem = f"{R}/ucsc/" + os.environ.get("ZOOM_OUT", "zoom_panels_pvalb1")   # PVALB-2 version: results/ucsc_pvalb2/zoom_panels
    for ext_ in ("pdf", "svg", "png"):
        fig.savefig(f"{stem}.{ext_}", dpi=400)
    print(f"  wrote {stem}.pdf / .svg / .png  ({WIDTH_IN:g} x {H:.2f} in)")
    for el, v in M.items():
        print(f"    {el}: " + ", ".join(f"{n}{'*' if b else ''}" for n, _, _, b in v))


if __name__ == "__main__":
    main()

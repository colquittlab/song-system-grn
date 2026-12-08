#!/usr/bin/env python
"""Are the SCENIC+ "STAT1" sites STAT1 sites? The motif SCENIC+ attached to the STAT1 eRegulon (tfdimers__MD00230) is a predicted AP-1/STAT1
composite (TRANSFAC AP-1 site + STAT1 half-site), directly annotated to STAT1 and to every AP-1 factor (FOS, FOSB, FOSL1, FOSL2, JUN, JUNB, JUND).
This rescans the curated MAFB-domain elements (element_threshold_classes.tsv) with canonical matrices from JASPAR 2024 CORE --
  STAT1_GAS   MA0137.4 STAT1 (the GAS element, TTCnnnGAA)
  FOSL2       MA0478.2 FOSL2 (AP-1, TGAnTCA)
  FOS_JUN     MA0099.4 FOS::JUN
-- with the presence call, gain and avian363 placement of lobe_site_gain.py (lobe_gain_null.call_site), and reports (1) for each composite "STAT1"
site with a stem / near-stem gain in an RA DAR, which canonical hits overlap it and their own placement; (2) per matrix and DAR class, how many sites
are gained at or near the oscine stem.

    cd maf_switch && LOBE_MAF=data/lobes_gap_pvalb1.maf python stat1_composite_check.py
Writes results/mafb_domain/stat1_composite_check_sites.tsv.
"""
import os, sys
import numpy as np, pandas as pd, pysam
sys.path.insert(0, "."); sys.path.insert(0, "..")
import presence as PR
import lobe_gain_null as N
from recount_cov import PC, thresh

R = "/private/warm-archive/colquittlab/assembly/cactus/avian363/phyloP_matched/loci_focus/results/mafb_domain"
J = "/private/home/bcolquit/group/motifs/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt"
PICK = {"MA0137.4": "STAT1_GAS", "MA0478.2": "FOSL2", "MA0099.4": "FOS_JUN"}
if os.environ.get("PICK"):                            # e.g. PICK=MA0742.2:KLF12_JASPAR (writes ..._<labels>.tsv)
    PICK = dict(x.split(":") for x in os.environ["PICK"].split(","))
TAG = "" if not os.environ.get("PICK") else "_" + "_".join(PICK.values())
MAF = os.environ.get("LOBE_MAF", "data/lobes_gap_pvalb1.maf")


def jaspar(path):
    out, name, rows = {}, None, []
    for l in open(path):
        if l.startswith(">"):
            if name and rows: out[name] = np.array(rows).T
            name = l[1:].split()[0]; rows = []
        elif "[" in l:
            rows.append([float(x) for x in l.split("[")[1].split("]")[0].split()])
    if name and rows: out[name] = np.array(rows).T
    return out


def lo_of(p):
    p = p / p.sum(1, keepdims=True)
    return np.log2((p + PC) / (1 + 4 * PC) / .25)


def main():
    P = jaspar(J); N.MT = {lab: ("canonical", lab, lo_of(P[mid])) for mid, lab in PICK.items()}
    N.TH = {k: thresh(v[2]) for k, v in N.MT.items()}
    el = pd.read_csv(f"{R}/element_threshold_classes.tsv", sep="\t")
    fa = pysam.FastaFile(N.FA); jobs = []
    for r in el.itertuples(index=False):
        seq = fa.fetch(r.chrom, r.ext_start, r.ext_end).upper()
        dok = bool(r.osc_depth_min50 >= .8 and r.nonosc_depth_min50 >= .8)
        for k, (_, _, lo) in N.MT.items():
            for i, sc in N.scan(seq, lo, N.TH[k]):
                jobs.append((k, r.ext_start + i, r.ext_start + i + len(lo), "canonical", k, r.element, r.cls, dok, round(float(sc), 3)))
    N.B = PR.load(MAF)
    rows = [N.call_site(j) for j in jobs]
    cols = ["matrix", "start", "end", "set", "parent", "element", "cls", "depth_ok", "score", "n_osc", "n_out", "p_osc", "p_out", "tier",
            "stem_state", "g_stem", "g_back", "g_rest", "g_off", "bl_stem", "bl_back", "bl_rest", "bl_off"]
    d = pd.DataFrame(rows, columns=cols)
    d["floor_ok"] = (d.n_osc >= N.FLOOR_OSC) & (d.n_out >= N.FLOOR_OUT)
    d["gain"] = d.p_osc / d.n_osc.where(d.n_osc > 0) - d.p_out / d.n_out.where(d.n_out > 0)
    d["sn"] = d.floor_ok & d.tier.isin(["stem", "near-stem"])
    d.drop(columns=[c for c in cols if c.startswith(("g_", "bl_"))] + ["set", "parent"]).to_csv(
        f"{R}/stat1_composite_check_sites{TAG}.tsv", sep="\t", index=False, float_format="%.4g")
    print(f"  thresholds: " + ", ".join(f"{k} {v:.2f}" for k, v in N.TH.items()))
    # (1) the composite "STAT1" sites with stem / near-stem gains in RA DARs
    g = pd.read_csv(f"{R}/element_motif_gain.tsv", sep="\t")
    ref = os.environ.get("REF_MOTIF", "STAT1")         # the SCENIC+ matrix whose stem / near-stem RA sites are checked
    comp = g[g.floor_ok & (g.motif == ref) & (g.cls == "RA") & g.tier.isin(["stem", "near-stem"])].sort_values("start")
    print(f"\n  (1) SCENIC+ '{ref}' sites with a stem / near-stem gain in RA DARs: {len(comp)}")
    for c in comp.itertuples():
        print(f"    chr20:{c.start + 1:,}-{c.end:,}  {c.tier:9s} gain {c.gain:+.2f} ({c.p_osc}/{c.n_osc} oscines, {c.p_out}/{c.n_out} non-oscines)")
        ov = d[(d.start < c.end + 2) & (d.end > c.start - 2)]
        if ov.empty: print("      no hit of the canonical matrices overlaps it")
        for o in ov.itertuples():
            print(f"      {o.matrix:9s} chr20:{o.start + 1:,}-{o.end:,} score {o.score:5.2f}  {o.tier:9s} gain {o.gain:+.2f} "
                  f"({o.p_osc}/{o.n_osc}, {o.p_out}/{o.n_out})")
    # (2) per matrix and DAR class
    print("\n  (2) canonical sites gained at or near the oscine stem / sites tested, by DAR class (all elements | depth >= 0.8)")
    for k in N.MT:
        x = d[(d.matrix == k) & d.floor_ok]
        cells = []
        for cl in ("RA", "G4", "both"):
            y = x[x.cls == cl]; z = y[y.depth_ok]
            cells.append(f"{int(y.sn.sum())}/{len(y)} | {int(z.sn.sum())}/{len(z)}")
        print(f"    {k:9s} RA {cells[0]:>13s}   PVALB-1 {cells[1]:>13s}   shared {cells[2]:>13s}")
    print(f"\n  wrote {R}/stat1_composite_check_sites{TAG}.tsv")


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""Homeodomain sites in the curated MAFB-domain lobes with factor-specific JASPAR 2024 matrices (EMX2, BARX2 and the
other TAAT-binding factors expressed in the arcopallium), scanned and called exactly as lobe_gain_null.py calls the
SCENIC+ regulators (99.99th-percentile threshold, presence.py projection, 40 / 60 floors, tiers363 placement), with
NSHUF column shuffles of each matrix as its own null.

    cd maf_switch && LOBE_MAF=data/lobes_gap_pvalb1.maf python hd_jaspar_scan.py   # -> results/mafb_domain/hd_jaspar_sites.tsv.gz
"""
import os, sys
import numpy as np
os.environ.setdefault("OUTF", "/private/warm-archive/colquittlab/assembly/cactus/avian363/phyloP_matched/loci_focus/results/mafb_domain/hd_jaspar_sites.tsv.gz")
os.environ.setdefault("LOBE_MAF", "data/lobes_gap_pvalb1.maf")
import lobe_gain_null as L

JASPAR = "/private/home/bcolquit/group/motifs/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt"
IDS = {"MA0886.2": "EMX2", "MA0612.3": "EMX1", "MA1471.2": "BARX2", "MA0875.2": "BARX1", "MA0874.2": "ARX",
       "MA0700.3": "LHX2", "MA0701.3": "LHX9", "MA1476.3": "DLX5"}


def jaspar():
    out, cur, rows = {}, None, []
    for l in open(JASPAR):
        if l.startswith(">"):
            if cur in IDS: out[IDS[cur]] = np.array(rows).T
            cur, rows = l[1:].split()[0], []
        elif l.strip():
            rows.append([float(x) for x in l.split("[")[1].split("]")[0].split()])
    if cur in IDS: out[IDS[cur]] = np.array(rows).T
    return out


def matrices():
    M = {}
    for k, p in jaspar().items():
        lo = L.lo_of(p); M[k] = ("regulator", k, lo)
        rng = np.random.default_rng(sum(map(ord, k)))
        for i in range(L.NSHUF):
            M[f"{k}~shuf{i:02d}"] = ("shuffled", k, lo[rng.permutation(len(lo))])
    return M


L.matrices = matrices
if __name__ == "__main__":
    L.run_scan()

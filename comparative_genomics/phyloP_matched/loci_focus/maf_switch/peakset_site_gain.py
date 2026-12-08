#!/usr/bin/env python
"""Oscine gain of regulator motif sites in genome-wide peak sets: are RA DARs special places for the MAFB inputs to be gained?

The motif nulls (lobe_gain_null.py) hold the DNA fixed and vary the motif. This holds the motifs fixed (the 12 SCENIC+ regulators of MAFB and the AR
references) and varies the DNA: the same scan, presence call, gain and avian363 placement (lobe_site_gain.py / tiers363.py) in random samples of
ArchR peaks (fixed 500 bp) from
  RA_up      RA > C1H-1         C1H1_up   C1H-1 > RA          PV1_up   PVALB-1 > LGE-1
  HVCra_up   D2-HVCra > D2-1    HVCx_up   D2-HVCx > D2-4      SST1_up  SST-1 > LGE-1
  nonDA      RA vs C1H-1 FDR > 0.5 and |log2FC| < 0.25, differential in no contrast, and open in RA (overlaps a Glut-RA SnapATAC2 peak)
DARs: ArchR getMarkerFeatures FDR <= 0.01 and |log2FC| >= 0.6 (the paper's definition). N peaks per set (seeded), genome-wide; a peak drawn into
several sets is scanned once and counted in each.

    python peakset_site_gain.py select          # results/peaksets/peaks.tsv, windows.bed (peaks +/- 100 bp, merged)
    python peakset_site_gain.py extract         # hal2maf in NJOB parallel chunks -> data/peaksets/chunk_<i>.maf
    python peakset_site_gain.py scan            # results/peaksets/sites.tsv.gz
    python peakset_site_gain.py report          # results/peaksets/summary.tsv and the printed comparison
"""
import collections, glob, os, subprocess, sys
import numpy as np, pandas as pd, pysam
from scipy import stats

sys.path.insert(0, "."); sys.path.insert(0, "..")
T = "/private/warm-archive/colquittlab/assembly/tracks_lark"
F = "/private/warm-archive/colquittlab/assembly/cactus/avian363/phyloP_matched/loci_focus"
OUT = f"{F}/results/peaksets"
MD = "data/peaksets"
FA = "/private/groups/colquittlab/assembly/lonStrDom2/GCF_005870125.1_lonStrDom2_genomic_ucsc_only.fna"
HAL = "/private/warm-archive/colquittlab/assembly/cactus/avian363/363-avian-2020_lsd.hal"
HAL2MAF = "/private/groups/colquittlab/opt/cactus-bin-v3.1.2/bin/hal2maf"
N = int(os.environ.get("NPEAK", "1500")); NJOB = int(os.environ.get("NJOB", "48")); NPROC = int(os.environ.get("NPROC", "48"))
PAD_W, FLOOR_OSC, FLOOR_OUT = 100, 40, 60
EREG = {"AR": "RA", "KLF12": "RA", "NFIA": "RA", "LIN28B": "RA", "STAT1": "RA", "FOSL2": "RA",
        "MAF": "GABA", "SOX6": "GABA", "TCF12": "GABA", "ARX": "GABA", "SATB1": "GABA", "MEIS2": "GABA",
        "full": "AR ref", "jaspar": "AR ref"}
DROP_TF = set(filter(None, os.environ.get("DROP_TF", "STAT1").split(",")))   # left out of the report; see lobe_site_gain.py
for _t in DROP_TF: EREG.pop(_t, None)
SETS = ["RA_up", "C1H1_up", "PV1_up", "HVCra_up", "HVCx_up", "SST1_up", "nonDA"]


def select():
    D = {k: pd.read_csv(f"{T}/panelE_inputs/dar_{k}.tsv", sep="\t") for k in ("ra", "pvalb1_lge1", "hvc_1", "hvc_2", "sst1_lge1")}
    b = D["ra"][["chrom", "start", "end"]].copy()
    for k, d in D.items():
        assert (d.start.values == b.start.values).all(); b[f"lfc_{k}"] = d.Log2FC.values; b[f"fdr_{k}"] = d.FDR.values
    b["start"] -= 1                                    # ArchR 1-based start -> BED
    up = lambda k: (b[f"fdr_{k}"] <= 0.01) & (b[f"lfc_{k}"] >= 0.6)
    dn = lambda k: (b[f"fdr_{k}"] <= 0.01) & (b[f"lfc_{k}"] <= -0.6)
    anyda = np.zeros(len(b), bool)
    for k in D: anyda |= up(k) | dn(k)
    sp = pd.read_csv(f"{T}/snapatac_peaks/Glut-RA.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    openra = np.zeros(len(b), bool)
    for c, g in b.groupby("chrom"):
        s = sp[sp.c == c].sort_values("s"); ss, ee = s.s.values, s.e.values
        i = np.searchsorted(ss, g.end.values)          # peaks starting before each end ...
        openra[g.index] = [(i_ > 0) and (ee[:i_] > st).any() for i_, st in zip(i, g.start.values)]
    M = {"RA_up": up("ra"), "C1H1_up": dn("ra"), "PV1_up": up("pvalb1_lge1"), "HVCra_up": up("hvc_1"), "HVCx_up": up("hvc_2"),
         "SST1_up": up("sst1_lge1"), "nonDA": (b.fdr_ra > 0.5) & (b.lfc_ra.abs() < 0.25) & ~anyda & openra}
    rng = np.random.default_rng(0); rows = []
    for k in SETS:
        idx = np.flatnonzero(M[k].values); pick = rng.choice(idx, min(N, len(idx)), replace=False)
        rows.append(b.loc[pick, ["chrom", "start", "end"]].assign(set=k))
        print(f"  {k:9s} {len(idx):6d} peaks, sampled {len(pick)}")
    P = pd.concat(rows); os.makedirs(OUT, exist_ok=True)
    P.to_csv(f"{OUT}/peaks.tsv", sep="\t", index=False)
    U = P.drop_duplicates(["chrom", "start", "end"]).copy(); U["s"] = (U.start - PAD_W).clip(lower=0); U["e"] = U.end + PAD_W
    U.sort_values(["chrom", "s"])[["chrom", "s", "e"]].to_csv(f"{OUT}/windows_unmerged.bed", sep="\t", header=False, index=False)
    subprocess.run(f"bedtools merge -i {OUT}/windows_unmerged.bed > {OUT}/windows.bed", shell=True, check=True)
    print(f"  {len(U)} distinct peaks; windows: {sum(1 for _ in open(f'{OUT}/windows.bed'))}")


def extract():
    os.makedirs(MD, exist_ok=True)
    W = pd.read_csv(f"{OUT}/windows.bed", sep="\t", header=None, names=["c", "s", "e"])
    chunks = np.array_split(np.arange(len(W)), NJOB); procs = []
    for i, ix in enumerate(chunks):
        bed = f"{MD}/chunk_{i:02d}.bed"; maf = f"{MD}/chunk_{i:02d}.maf"
        W.iloc[ix].to_csv(bed, sep="\t", header=False, index=False)
        if os.path.exists(maf) and os.path.getsize(maf) > 0 and os.path.exists(maf + ".done"): continue
        procs.append((i, subprocess.Popen(f"{HAL2MAF} --refGenome Lonchura_striata --refTargets {bed} --maxRefGap 100 {HAL} {maf} "
                                          f"> {maf}.log 2>&1 && touch {maf}.done", shell=True)))
    for i, p in procs:
        p.wait(); print(f"  chunk {i}: exit {p.returncode}", flush=True)


def _scan_chunk(i):
    import presence as PR
    from recount_cov import LO, TH, CODE
    from tiers363 import call, classify, OSC, OUT as OUTG, STEM
    bed = pd.read_csv(f"{MD}/chunk_{i:02d}.bed", sep="\t", header=None, names=["c", "s", "e"])
    B = PR.load(f"{MD}/chunk_{i:02d}.maf"); fa = pysam.FastaFile(FA)
    P = pd.read_csv(f"{OUT}/peaks.tsv", sep="\t").drop_duplicates(["chrom", "start", "end"])
    rows = []
    for w in bed.itertuples(index=False):
        pk = P[(P.chrom == w.c) & (P.start >= w.s) & (P.end <= w.e)]
        for r in pk.itertuples(index=False):
            seq = fa.fetch(r.chrom, r.start, r.end).upper()
            for k in EREG:
                lo = LO[k]; wd = len(lo); rc = lo[::-1, ::-1]
                a = CODE[np.frombuffer(seq.encode(), np.uint8)]
                if a.size < wd: continue
                sl = np.lib.stride_tricks.sliding_window_view(a, wd); ok = (sl < 4).all(1); s2 = np.where(sl < 4, sl, 0); ix = np.arange(wd)
                sc = np.where(ok, np.maximum(lo[ix, s2].sum(1), rc[ix, s2].sum(1)), -np.inf)
                hits = []
                for j in np.flatnonzero(sc >= TH[k]):
                    if hits and j < hits[-1][0] + wd:
                        if sc[j] > hits[-1][1]: hits[-1] = (j, sc[j])
                    else: hits.append((j, sc[j]))
                for j, _ in hits:
                    s = r.start + j; d = call(B, dict(s=s, e=s + wd, motif=k))
                    o = [g for g in OSC if d.get(g) is not None]; u = [g for g in OUTG if d.get(g) is not None]
                    c = classify(d)
                    rows.append((r.chrom, r.start, r.end, k, s, len(o), len(u), sum(d[g] for g in o), sum(d[g] for g in u), c["tier"],
                                 d.get(STEM)))
    return rows


def scan():
    import multiprocessing as mp
    with mp.Pool(min(NPROC, NJOB)) as pool:
        R = [x for rr in pool.imap_unordered(_scan_chunk, range(NJOB)) for x in rr]
    d = pd.DataFrame(R, columns=["chrom", "start", "end", "motif", "site", "n_osc", "n_out", "p_osc", "p_out", "tier", "stem_state"])
    d.to_csv(f"{OUT}/sites.tsv.gz", sep="\t", index=False)
    print(f"  {len(d)} sites in {d.drop_duplicates(['chrom', 'start']).shape[0]} peaks")


def report(nb=2000):
    P = pd.read_csv(f"{OUT}/peaks.tsv", sep="\t"); S = pd.read_csv(f"{OUT}/sites.tsv.gz", sep="\t")
    S = S[(S.n_osc >= FLOOR_OSC) & (S.n_out >= FLOOR_OUT)].copy()
    S["gain"] = S.p_osc / S.n_osc - S.p_out / S.n_out; S["cand"] = S.gain >= 0.5; S["sn"] = S.tier.isin(["stem", "near-stem"])
    S = S[~S.motif.isin(DROP_TF)].copy()
    S["ereg"] = S.motif.map(EREG); S["hicov"] = (S.n_osc >= 0.8 * 146) & (S.n_out >= 0.8 * 217)
    X = P.merge(S, on=["chrom", "start", "end"])     # sites counted in every set their peak was drawn into
    X["peak"] = X.chrom + ":" + X.start.astype(str)
    out = []
    for cov in ("all sites", "high coverage"):
        Y = X if cov == "all sites" else X[X.hicov]
        print(f"\n===== {cov} (sites with >= {'80% of each clade' if cov != 'all sites' else '40 oscine / 60 non-oscine genomes'} scored) =====")
        for eg in ("RA", "GABA", "AR ref"):
            Z = Y[Y.ereg == eg]
            print(f"\n  -- {eg} inputs: stem+near-stem / sites (%), candidate gain >= 0.5 (%), peaks")
            ref = Z[Z.set == "RA_up"]
            for k in SETS:
                z = Z[Z.set == k]
                if not len(z): continue
                # peak bootstrap of the difference from RA_up (peaks resampled within each set)
                def boot(col):
                    a = ref.groupby("peak")[col].agg(["sum", "count"]); b_ = z.groupby("peak")[col].agg(["sum", "count"])
                    rng = np.random.default_rng(0); ds = []
                    for _ in range(nb):
                        aa = a.iloc[rng.integers(0, len(a), len(a))]; bb = b_.iloc[rng.integers(0, len(b_), len(b_))]
                        ds.append(aa["sum"].sum() / aa["count"].sum() - bb["sum"].sum() / bb["count"].sum())
                    ds = np.array(ds); return min(1, 2 * min((ds <= 0).mean(), (ds >= 0).mean()) + 1 / nb)
                psn = boot("sn") if k != "RA_up" else np.nan; pc = boot("cand") if k != "RA_up" else np.nan
                print(f"    {k:9s} {int(z.sn.sum()):5d}/{len(z):5d} ({100 * z.sn.mean():4.1f}%)   cand {100 * z.cand.mean():4.1f}%   "
                      f"peaks {z.peak.nunique():5d}" + ("" if k == "RA_up" else f"   vs RA_up: p(stem+near) = {psn:.3g}, p(cand) = {pc:.3g}"))
                out.append(dict(coverage=cov, inputs=eg, set=k, sites=len(z), peaks=z.peak.nunique(), stem_near=int(z.sn.sum()),
                                stem_near_pct=100 * z.sn.mean(), cand_pct=100 * z.cand.mean(), p_vs_RA_stemnear=psn, p_vs_RA_cand=pc))
    pd.DataFrame(out).to_csv(f"{OUT}/summary.tsv", sep="\t", index=False, float_format="%.4g")
    print(f"\n  wrote {OUT}/summary.tsv")


if __name__ == "__main__":
    {"select": select, "extract": extract, "scan": scan, "report": report}[sys.argv[1]]()

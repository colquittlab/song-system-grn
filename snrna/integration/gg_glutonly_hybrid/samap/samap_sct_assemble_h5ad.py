"""Reassemble SCT-corrected h5ads for SAMap from R/sct_transform_export.R's mtx output +
the original per-species .obs metadata (cell order/identity unaffected by SCTransform;
gene set may have shrunk to SCTransform's own filter, which is fine -- SAMap works with
whatever genes are present in each object's X). `--subset` selects the same finch/chicken
combination as samap_sct_export_inputs.py."""
import argparse
from pathlib import Path

import anndata as ad
import pandas as pd
import scipy.io as sio
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # snrna/integration
from integration_paths import INTEGRATION_DIR

IN = INTEGRATION_DIR / "gg_glutonly_hybrid/samap/data"
GLUTONLY = INTEGRATION_DIR / "datasets/snrna-bf-adult_snrna-gg-adult-glutonly/data"

SUBSETS = {
    "base": [("finch", "bf_adult_glut_hybrid.h5ad"), ("chicken", "gg_adult_ex.h5ad")],
    "plusSATB2": [("finch_plusSATB2", "bf_adult_glut_hybrid_plusSATB2.h5ad"), ("chicken", "gg_adult_ex.h5ad")],
    "noMeso": [("finch", "bf_adult_glut_hybrid.h5ad"), ("chicken_noMeso", "gg_adult_ex_noMeso.h5ad")],
    "plusSATB2_noPre": [("finch_plusSATB2", "bf_adult_glut_hybrid_plusSATB2.h5ad"), ("chicken_noPre", "gg_adult_ex_noPre.h5ad")],
}


def assemble(name: str, orig_h5ad: Path):
    prefix = IN / f"{name}_sct"
    X = sio.mmread(str(prefix) + "_matrix.mtx").tocsr().T.tocsr()  # -> cells x genes
    genes = pd.read_csv(str(prefix) + "_genes.tsv", header=None)[0].values
    cells = pd.read_csv(str(prefix) + "_cells.tsv", header=None)[0].values

    orig = ad.read_h5ad(orig_h5ad, backed="r")
    obs = orig.obs.loc[cells].copy()
    assert list(cells) == list(obs.index), "cell order mismatch"

    out = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    out.var_names_make_unique()
    out_path = IN / f"{name}_sct.h5ad"
    out.write_h5ad(out_path, compression="gzip")
    print(f"{name}: {out.shape} -> {out_path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--subset", choices=list(SUBSETS), default="base")
    args = ap.parse_args()
    for name, orig in SUBSETS[args.subset]:
        assemble(name, GLUTONLY / orig)

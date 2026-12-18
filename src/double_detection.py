
import scanpy as sc
import numpy as np
import pandas as pd
import scipy.sparse as sp

from pyscdblfinder import ScDblFinder, sc_dbl_finder
from pydoubletfinder import DoubletFinder

import re


import doubletdetection

clf = doubletdetection.BoostClassifier(
    n_iters=10,
    clustering_algorithm="leiden",
    standard_scaling=True,
    pseudocount=0.1,
    n_jobs=1)

def run_doubletdetection(adata):

    fitted = clf.fit(adata.X)
    doublets = fitted.predict(p_thresh=1e-3, voter_thresh=0.5)
    doublet_score = clf.doublet_score()

    adata.obs["doublet"] = doublets
    adata.obs["doublet_score"] = doublet_score

    adata.uns['doublets_removed'] = adata.obs.doublet.sum()
    print(f"doublets_removed = {adata.uns['doublets_removed']}", flush=True)

    adata = adata[adata.obs.doublet == 0]

    return adata



def run_ScDblFinder(adata):
    sdf = ScDblFinder(adata, random_state=0)
    sdf.run(dbr=0.05)
    
    sample_id = adata.obs["Sample"].iloc[0]
    n = (adata.obs["scDblFinder_class"] == "doublet").sum()
    print(f"{sample_id} ScDblFinder: {n} ({n/adata.n_obs*100:.1f}%)")
    
    return adata


def run_DoubletFinder(adata):
    
    sdf_rate = (adata.obs["scDblFinder_class"] == "doublet").mean()
    nExp = round(sdf_rate * adata.n_obs)
    
    df = DoubletFinder(adata)
    df.param_sweep(PCs=10)
    df.summarize_sweep()
    df.find_pK()
    df.run(pN=0.25, nExp=nExp)
    
    df_col = [c for c in adata.obs.columns if c.startswith("DF.")][0]
    sample_id = adata.obs["Sample"].iloc[0]
    n = (adata.obs[df_col] == "Doublet").sum()
    print(f"{sample_id} DoubletFinder: {n} ({n/adata.n_obs*100:.1f}%)")
    
    return adata


def run_ScDblFinder_with_clusters(adata):
    
    sample_id = adata.obs["Sample"].iloc[0]
    
    adata_tmp = adata.copy()
    sc.pp.normalize_total(adata_tmp, target_sum=1e4)
    sc.pp.log1p(adata_tmp)
    sc.pp.highly_variable_genes(adata_tmp, n_top_genes=2000)
    sc.pp.scale(adata_tmp, max_value=10)
    sc.tl.pca(adata_tmp, svd_solver="arpack")
    sc.pp.neighbors(adata_tmp)
    sc.tl.leiden(adata_tmp, resolution=0.5, key_added="leiden_tmp")
    
    adata.obs["leiden_tmp"] = adata_tmp.obs["leiden_tmp"]
    clusters = adata_tmp.obs["leiden_tmp"].values
    
    raw_counts = adata.X
    if sp.issparse(raw_counts):
        counts = raw_counts.T.tocsc()
    else:
        counts = raw_counts.T
    
    result = sc_dbl_finder(
        counts,
        clusters=clusters,
        dbr=0.05,
        dims=20,
        include_pcs=19,
    )
    
    n_real = adata.n_obs
    adata.obs["scDblFinder_cluster_score"] = result.table["score"].values[:n_real]
    adata.obs["scDblFinder_cluster_class"] = result.table["class"].values[:n_real]
    
    n = (adata.obs["scDblFinder_cluster_class"] == "doublet").sum()
    print(f"{sample_id} ScDblFinder+klastry: {n} ({n/adata.n_obs*100:.1f}%)")
    
    return adata
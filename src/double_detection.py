
import scanpy as sc
import scipy.sparse as sp

from pyscdblfinder import sc_dbl_finder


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
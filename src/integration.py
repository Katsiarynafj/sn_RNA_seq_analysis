#integration
import harmonypy as hp
import scvi
import pyliger
import scipy.sparse as sp
import scanpy as sc
import numpy as np

def baseline_umap(ad):
    sc.pp.neighbors(ad, use_rep="X_pca", key_added="raw")
    sc.tl.umap(ad, neighbors_key="raw")
    ad.obsm["X_umap_raw"] = ad.obsm["X_umap"].copy()
    return ad

def get_raw_counts(adata, layer="counts"):
    if layer in adata.layers:
        out = adata.copy()
        out.X = out.layers[layer].copy()
        return out

    if adata.raw is not None:
        out = adata.raw.to_adata()
        out.obs = adata.obs.copy()
        return out

    return adata.copy()

def run_harmony(adata):
    data_mat = adata.obsm["X_pca"]
    meta_df = adata.obs[["Sample"]]

    ho = hp.run_harmony(data_mat, meta_df, vars_use=["Sample"])

    adata.obsm["X_pca_harmony"] = ho.Z_corr

    sc.pp.neighbors(adata, use_rep="X_pca_harmony", key_added="harmony")
    sc.tl.umap(adata, neighbors_key="harmony")
    adata.obsm["X_umap_harmony"] = adata.obsm["X_umap"].copy()

    return adata

def run_scanorama(adata):

    sc.external.pp.scanorama_integrate(
        adata, key="Sample", basis="X_pca", adjusted_basis="X_pca_scanorama"
    )

    sc.pp.neighbors(adata, use_rep="X_pca_scanorama", key_added="scanorama")
    sc.tl.umap(adata, neighbors_key="scanorama")
    adata.obsm["X_umap_scanorama"] = adata.obsm["X_umap"].copy()

    return adata


def run_scvi_fixed(adata, batch_key="Sample"):

    adata_scvi = get_raw_counts(adata)

    if sp.issparse(adata_scvi.X):
        adata_scvi.X.data = np.round(adata_scvi.X.data)
    else:
        adata_scvi.X = np.round(adata_scvi.X)

    scvi.model.SCVI.setup_anndata(adata_scvi, batch_key=batch_key)
    model = scvi.model.SCVI(adata_scvi, n_latent=30)

    model.train(max_epochs=200, early_stopping=True)

    latent = model.get_latent_representation()
    adata.obsm["X_scVI"] = latent

    tmp_ad = sc.AnnData(X=latent, obs=adata.obs)
    sc.pp.neighbors(tmp_ad, use_rep="X")
    sc.tl.umap(tmp_ad)

    adata.obsm["X_umap_scvi"] = tmp_ad.obsm["X_umap"].copy()
    return adata

def run_liger(adata, batch_key="Sample", layer="counts", k=30, lambda_=5.0):

    bdata = adata.copy()

    bdata = get_raw_counts(adata, layer=layer)

    batch_series = bdata.obs[batch_key]
    batch_cats = (
        batch_series.cat.categories
        if hasattr(batch_series, "cat")
        else sorted(batch_series.unique())
    )
    adata_list = [bdata[bdata.obs[batch_key] == b].copy() for b in batch_cats]

    for i, ad in enumerate(adata_list):
        ad.uns["sample_name"] = str(batch_cats[i])
        ad.uns["var_gene_idx"] = np.arange(bdata.n_vars)  # wymuś te same geny we wszystkich batchach

    print(f"  -> Liczba batchy: {len(adata_list)} ({', '.join(str(b) for b in batch_cats)})")

    liger_data = pyliger.create_liger(adata_list, remove_missing=False, make_sparse=False)
    liger_data.var_genes = bdata.var_names

    pyliger.normalize(liger_data)
    pyliger.scale_not_center(liger_data)
    pyliger.optimize_ALS(liger_data, k=k, value_lambda=lambda_)
    pyliger.quantile_norm(liger_data)

    n_factors = liger_data.adata_list[0].obsm["H_norm"].shape[1]
    embedding = np.zeros((adata.shape[0], n_factors))
    for i, b in enumerate(batch_cats):
        mask = (adata.obs[batch_key] == b).values
        embedding[mask] = liger_data.adata_list[i].obsm["H_norm"]

    adata.obsm["X_liger"] = embedding

    sc.pp.neighbors(adata, use_rep="X_liger", key_added="liger")
    sc.tl.umap(adata, neighbors_key="liger")
    adata.obsm["X_umap_liger"] = adata.obsm["X_umap"].copy()

    return adata





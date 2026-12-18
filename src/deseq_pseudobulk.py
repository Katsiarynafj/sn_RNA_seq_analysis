"""Pseudobulk differential expression, WKY vs WH (ScaleBio snRNA-seq, rat).

Functions used by the notebook `DEG_pseudobulk_final.ipynb`.
Counts: CellBender-corrected counts in `.X` of the integrated, QC-filtered objects.
"""
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests

REF, ALT = "Wistar_Han", "Wistar_Kyoto"
WH, WKY = ["2", "11", "12"], ["5", "6", "8"]
GROUP_COL = "predicted_subclass_merged"
LFC0 = np.log2(1.5)          # 1.5-fold threshold for the Wald test
MIN_CELLS = 10               # minimum nuclei per pseudobulk sample
N_PER_STRAIN = 3             # all three animals per strain required


# ---------------------------------------------------------------- utilities
def load_gene_symbols(map_path):
    """Ensembl ID -> symbol (BioMart, Ensembl 116). Reads the saved table; queries BioMart only if missing."""
    if os.path.exists(map_path):
        return pd.read_csv(map_path, sep="\t", index_col=0)["symbol"]
    from pybiomart import Dataset
    q = Dataset(name="rnorvegicus_gene_ensembl", host="http://www.ensembl.org").query(
        attributes=["ensembl_gene_id", "external_gene_name"])
    q.columns = ["ensembl_id", "symbol"]
    gmap = q.dropna().drop_duplicates("ensembl_id").set_index("ensembl_id")["symbol"]
    gmap.to_frame().to_csv(map_path, sep="\t")
    return gmap


def bh(df, pcol, padj_col):
    """Benjamini-Hochberg over all rows; only genes kept by independent filtering (padj not NaN)."""
    out = pd.Series(np.nan, index=df.index)
    m = df[padj_col].notna() & df[pcol].notna()
    out[m] = multipletests(df.loc[m, pcol], method="fdr_bh")[1]
    return out


# ---------------------------------------------------------------- pseudobulk
def make_pseudobulk(a, region, group_col=GROUP_COL, exclude=("Other", "Low-confidence"), min_cells=MIN_CELLS):
    """Sum counts per cell-type group x animal; round only the sums. Returns AnnData (pseudobulks x genes)."""
    obs = a.obs
    keep = ~obs[group_col].astype(str).isin(exclude).values
    grp = obs[group_col].astype(str).values[keep]
    ani = obs["Animal_Number"].astype(str).values[keep]
    keys = pd.Series(grp) + "|" + pd.Series(ani)
    codes, uniq = pd.factorize(keys)

    X = sp.csr_matrix(a.X[keep])
    ind = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    counts = np.rint((ind @ X).toarray()).astype(np.int64)

    species = obs.groupby("Animal_Number", observed=True)["Species"].first()
    species.index = species.index.astype(str)
    meta = pd.DataFrame([u.split("|") for u in uniq], columns=["cell_group", "Animal_Number"])
    meta["region"] = region
    meta["Species"] = meta["Animal_Number"].map(species).astype(str)
    meta["n_cells"] = np.bincount(codes)
    meta["total_counts"] = counts.sum(axis=1)
    meta["passes_min_cells"] = meta["n_cells"] >= min_cells
    meta.index = meta["region"] + "|" + meta["cell_group"] + "|" + meta["Animal_Number"]

    assert set(meta.loc[meta["Species"] == REF, "Animal_Number"]) <= set(WH)
    assert set(meta.loc[meta["Species"] == ALT, "Animal_Number"]) <= set(WKY)
    return ad.AnnData(X=counts, obs=meta, var=pd.DataFrame(index=a.var_names.copy()))


def whole_region_pseudobulk(a, region):
    """One pseudobulk per animal from all nuclei of a region."""
    a2 = a.copy()
    a2.obs[GROUP_COL] = "whole_region"
    return make_pseudobulk(a2, region, exclude=())


def testable_groups(p, n_per_strain=N_PER_STRAIN):
    """Cell-type groups with >= n_per_strain passing pseudobulks in each strain."""
    ok = (p.obs[p.obs["passes_min_cells"]].groupby(["cell_group", "Species"], observed=True).size()
          .unstack(fill_value=0).reindex(columns=[REF, ALT], fill_value=0))
    return sorted(ok.index[(ok >= n_per_strain).all(axis=1)])


# ---------------------------------------------------------------- differential expression
def filter_by_expr(counts, groups, min_count=10, min_total_count=15, large_n=10, min_prop=0.7):
    """edgeR::filterByExpr criteria. counts: samples x genes. Returns boolean gene mask."""
    lib = counts.sum(axis=1)
    cpm_cutoff = min_count / np.median(lib) * 1e6
    cpm = counts / lib[:, None] * 1e6
    min_n = pd.Series(groups).value_counts().min()
    if min_n > large_n:
        min_n = large_n + (min_n - large_n) * min_prop
    keep_cpm = (cpm >= cpm_cutoff).sum(axis=0) >= min_n - 1e-14
    keep_total = counts.sum(axis=0) >= min_total_count - 1e-14
    return keep_cpm & keep_total


def run_deseq(counts_df, meta, design, inference):
    """pyDESeq2 (default settings); WKY vs WH: standard Wald test and Wald test vs |log2FC| <= log2(1.5)."""
    dds = DeseqDataSet(counts=counts_df, metadata=meta, design=design,
                       refit_cooks=True, inference=inference, quiet=True)
    dds.deseq2()
    coef = f"Species[T.{ALT}]"
    assert coef in dds.obsm["design_matrix"].columns, dds.obsm["design_matrix"].columns.tolist()

    out = {}
    for name, kw in [("std", {}), ("thr", dict(lfc_null=LFC0, alt_hypothesis="greaterAbs"))]:
        ds = DeseqStats(dds, contrast=["Species", ALT, REF], inference=inference, quiet=True, **kw)
        ds.summary()
        out[name] = ds.results_df
    r = (out["std"][["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]]
         .join(out["thr"][["pvalue", "padj"]].rename(columns={"pvalue": "pvalue_thr", "padj": "padj_thr"})))
    r.index.name = "gene_id"
    return r.reset_index()


def de_one_group(p, region, group, inference, design="~ Species"):
    """Pseudobulk DE for one region x cell-type group (passing pseudobulks only)."""
    sub = p[(p.obs["cell_group"] == group) & p.obs["passes_min_cells"]]
    meta = sub.obs[["Animal_Number", "Species", "n_cells", "total_counts"]].copy()
    meta["Species"] = meta["Species"].astype(str)
    counts = np.asarray(sub.X)
    keep = filter_by_expr(counts, meta["Species"].values)
    counts_df = pd.DataFrame(counts[:, keep], index=meta.index, columns=sub.var_names[keep])
    r = run_deseq(counts_df, meta, design, inference)
    r.insert(0, "region", region)
    r.insert(1, "cell_group", group)
    r["n_WH"] = int((meta["Species"] == REF).sum())
    r["n_WKY"] = int((meta["Species"] == ALT).sum())
    r["min_nuclei_pb"] = int(meta["n_cells"].min())
    r["n_genes_tested"] = len(r)
    return r


def de_joint_regions(pbs, inference):
    """Supervisor's tissue-level model: whole-region pseudobulks of several regions, ~ region + Species."""
    genes = pbs[0].var_names
    for p in pbs[1:]:
        genes = genes.intersection(p.var_names)
    pj = ad.concat([p[:, genes] for p in pbs], join="inner")
    meta = pj.obs[["region", "Animal_Number", "Species", "n_cells", "total_counts"]].astype(
        {"region": str, "Species": str})
    counts = np.asarray(pj.X)
    keep = filter_by_expr(counts, meta["Species"].values)
    counts_df = pd.DataFrame(counts[:, keep], index=meta.index, columns=pj.var_names[keep])
    r = run_deseq(counts_df, meta, "~ region + Species", inference)
    return r, meta


# ---------------------------------------------------------------- regions and DRN
def shared_between_regions(res, groups, regions=("HIPO", "MPFC")):
    """Intersection-union test: p = max of the two threshold-test P-values, BH within group, same direction."""
    out = []
    for g in groups:
        a = res[(res["region"] == regions[0]) & (res["cell_group"] == g)][
            ["gene_id", "symbol", "log2FoldChange", "pvalue_thr"]]
        b = res[(res["region"] == regions[1]) & (res["cell_group"] == g)][
            ["gene_id", "log2FoldChange", "pvalue_thr"]]
        x = a.merge(b, on="gene_id", suffixes=(f"_{regions[0]}", f"_{regions[1]}")).dropna(
            subset=[f"pvalue_thr_{regions[0]}", f"pvalue_thr_{regions[1]}"])
        x["p_conj"] = x[[f"pvalue_thr_{regions[0]}", f"pvalue_thr_{regions[1]}"]].max(axis=1)
        x["padj_conj"] = multipletests(x["p_conj"], method="fdr_bh")[1]
        x["same_direction"] = (np.sign(x[f"log2FoldChange_{regions[0]}"])
                               == np.sign(x[f"log2FoldChange_{regions[1]}"]))
        x["shared_DEG"] = (x["padj_conj"] < 0.05) & x["same_direction"]
        x.insert(0, "cell_group", g)
        out.append(x)
    return pd.concat(out, ignore_index=True)



def lcpm_group(p, group):
    """log2(CPM + 1), animals x genes, passing pseudobulks of one cell-type group."""
    sub = p[(p.obs["cell_group"] == group) & p.obs["passes_min_cells"]]
    cnt = pd.DataFrame(np.asarray(sub.X), index=sub.obs["Animal_Number"].astype(str).values,
                       columns=sub.var_names)
    return np.log2(cnt.div(cnt.sum(axis=1), axis=0) * 1e6 + 1)

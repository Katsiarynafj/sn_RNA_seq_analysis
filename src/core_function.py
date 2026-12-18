import pandas as pd 
import scanpy as sc
import numpy as np

from cellbender.remove_background.downstream import anndata_from_h5
from scipy.stats import median_abs_deviation as mad
import re

KYOTO_ANIMALS_N = [5, 6, 8]
HAN_ANIMALS_N = [2, 11, 12]

br_parts = ["DRN",  "HIPO", "MPFC"]

# Local param
## PC paths
output_dir = "/home/kdubr/ScaleBio_data/outputMC/seurat_output"
clean_adata_dir = output_dir + "/clean_adata/3.5k_exp_cells_10k_droplets_included"


def create_anndata(path):

    sample_name = path.split("/")[-1]

    print(sample_name)

    adata = anndata_from_h5(path)

    br_part_match = re.search(r"^[A-Za-z]+", sample_name)
    br_part = br_part_match.group(0) if br_part_match else ""

    anim_num_str_match = re.search(r"[0-9]+", sample_name)
    anim_num_str = anim_num_str_match.group(0) if anim_num_str_match else ""
    anim_num_int = int(anim_num_str) if anim_num_str else 0

    print(br_part_match, br_part, anim_num_int)

    anim_spec = "Unknown"
    if anim_num_int in HAN_ANIMALS_N:
        anim_spec = "Wistar_Han"
    elif anim_num_int in KYOTO_ANIMALS_N:
        anim_spec = "Wistar_Kyoto"


    pretty_name = f"{anim_spec}_{br_part}_{anim_num_str}"

    print(pretty_name)

    dims_before_genes, dims_before_cells = adata.shape

    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)

    adata.obs["Species"] = anim_spec
    adata.obs["Brain_Part"] = br_part
    adata.obs["Animal_Number"] = anim_num_str
    adata.obs["Sex"] = "Male"
    adata.obs["Sample"] = pretty_name

    cell_prefix = f"{pretty_name}_"
    adata.obs_names = [cell_prefix + name for name in adata.obs_names]

    print(
        f"Loaded: {sample_name} | Strain: {anim_spec} | "
        f"Dims_before_threshold: {dims_before_genes} x {dims_before_cells}"
    )

    return adata

def mad_outlier(adata, metric, nmads, upper_only = False):
    M = adata.obs[metric]
    
    if not upper_only:
        return (M < np.median(M) - nmads * mad(M)) | (M > np.median(M) + nmads * mad(M))
    
    return (M > np.median(M) + nmads * mad(M))

def qc(adata):
        
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    adata.var["hb"] = adata.var_names.str.contains(("^HB[^(P)]"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["ribo", "hb"], inplace=True, percent_top=[20], log1p=True)

    remove = ['total_counts_ribo', 
          'log1p_total_counts_ribo', 'total_counts_hb', 'log1p_total_counts_hb']
    
    adata.obs = adata.obs[[x for x in adata.obs.columns if x not in remove]]

    n_before = adata.n_obs
    print(f" n_obs przed = {n_before}", flush=True)

    o1 = mad_outlier(adata, 'log1p_total_counts', 5)

    o2 = mad_outlier(adata, 'log1p_n_genes_by_counts', 5)

    o3 = mad_outlier(adata, 'pct_counts_in_top_20_genes', 5)

    bool_vector = o1 + o2 + o3

    adata = adata[~bool_vector]

    adata.uns['cells_removed'] = sum(bool_vector)
    print(f"cells_removed = {adata.uns['cells_removed']}", flush=True)
    
    return adata

LEVELS = {
    "MPFC": ("class_label", "subclass_label", "cluster_label"),
    "HIPO": ("class_label", "subclass_label", "cluster_label"),
    "DRN":  ("class", "subclass", "supertype"),
}

groups_df = pd.read_csv("subclass_groups.tsv", sep="\t")
GROUPS = {r: dict(zip(d["subclass"], d["subclass_merged"]))
          for r, d in groups_df.groupby("region")}


def annotation_data_load(mapping_data, br_part, threshold):
    lc, ls, _ = LEVELS[br_part]
    groups = GROUPS[br_part]
    rows = []

    for cell in mapping_data["results"]:
        sub = cell[ls]["assignment"]
        p_sub = cell[ls]["aggregate_probability"]
        if p_sub < threshold:
            merged = "Low-confidence"
        else:
            merged = groups.get(sub, "Other")

        rows.append({
            "cell_id": cell["cell_id"],
            "predicted_class": cell[lc]["assignment"],
            "class_probability": cell[lc]["aggregate_probability"],
            "predicted_subclass": sub,
            "subclass_probability": p_sub,
            "predicted_subclass_merged": merged,
        })
    return pd.DataFrame(rows)

def annotation_integration(br_part, adatas, mapping_data, threshold = 0.5):
    
    df_annotations_raw = annotation_data_load(mapping_data, br_part, threshold)
    annotated_adatas = []

    print(f"========================{br_part}========================")
    
    for i, adata in enumerate(adatas):
        
        adata = adata.copy()
        df_annotations = df_annotations_raw.copy()

        sample_id = adata.obs["Sample"].iloc[0]
        prefix = f"{sample_id}_"

        df_annotations["cell_id"] = (
            prefix + df_annotations["cell_id"].astype(str)
        )
        df_annotations.set_index("cell_id", inplace=True)

        cols_to_drop = [col for col in df_annotations.columns 
                        if col in adata.obs.columns]
        if cols_to_drop:
            adata.obs.drop(columns=cols_to_drop, inplace=True)

        adata.obs = adata.obs.join(df_annotations, how="left")

        total_cells        = len(adata)
        nan_count          = adata.obs["predicted_subclass"].isna().sum()
        successfully_mapped = total_cells - nan_count

        print(
            f"Sample {i} ({sample_id}): "
            f"Paired {successfully_mapped}/{total_cells} cells. "
            f"(Skipped/NaN: {nan_count})"
        )

        annotated_adatas.append(adata)

    return annotated_adatas

# snRNA-seq of the rat brain: Wistar Kyoto vs Wistar Han

Single-nucleus RNA-seq (ScaleBio) of three brain regions in Wistar Kyoto (WKY, depression model) and Wistar Han (WH, control) rats: ambient RNA removal, QC, doublet removal, cross-species cell-type annotation, integration, pseudobulk differential expression, and cell–cell communication analysis.

## Study design

| | |
|---|---|
| Regions | Dorsal raphe nucleus (DRN), hippocampus (HIPO), medial prefrontal cortex (mPFC) |
| Animals | WH: 2, 11, 12 · WKY: 5, 6, 8 (all male) |
| DRN | 3 animals only (1 WKY), so the region is described but not used for strain comparison |
| Technology | ScaleBio snRNA-seq, STARsolo alignment (mRatBN7.2) |

## Pipeline

Run the notebooks in `notebooks/` in numerical order.

| Step | Notebook | What it does | Main output |
|---|---|---|---|
| 01 | `01_cellbender.ipynb` | Raw STARsolo matrices → CellBender `remove-background` | `*_denoised_filtered.h5` |
| 02a | `02a_reference_mPFC_Yao2021.ipynb` | MapMyCells reference from Yao et al. 2021 (PL-ILA-ORB) | precomputed stats, markers |
| 02b | `02b_reference_HIPO_Yao2021.ipynb` | MapMyCells reference from Yao et al. 2021 (HIP + PAR-POST-PRE-SUB-ProS) | precomputed stats, markers |
| 02c | `02c_reference_DRN_Huang2019_merge.R` | Merges the Huang et al. 2019 Seurat objects, exports counts and metadata | `.mtx`, genes, metadata |
| 03a/b | `03a_mapping_HIPO.ipynb`, `03b_mapping_mPFC.ipynb` | Maps rat nuclei to the mouse references (rat→mouse via the MapMyCells gene mapper) | `*_mapped.json` |
| 03c | `03c_mapping_DRN_Huang2019.ipynb` | DRN reference (1:1 orthologs, Ensembl 116) and mapping | `DRN_mapped_to_Huang2019.json` |
| 04 | `04_qc_doublets_annotation.ipynb` | Per-sample QC (MAD outliers), scDblFinder, annotation transfer | `*_raw_annotated_scDblFinder_cluster.h5ad` |
| 05 | `05_integration_benchmark.ipynb` | Harmony, Scanorama, scVI and LIGER integration; scIB benchmark | `*_intergrated_scDblFinder_cluster.h5ad` |
| 06 | `06_celltype_composition.ipynb` | Cell-type composition per region and animal | tables |
| 07 | `07_DE_pseudobulk.ipynb` | Pseudobulk DE with pyDESeq2 (WKY vs WH), threshold test with \|log2FC\| > log2(1.5) | `DEG_results.csv.gz` |
| 08 | `08_CCC_liana.ipynb` | Ligand–receptor analysis of DE results (LIANA+, mouse consensus resource) | `lr_*.csv` |
| 09 | `09_figures_qc_celltypes.ipynb` | QC and cell-type figures | `figures/` |

## Repository structure

```
├── notebooks/          analysis notebooks (run in order)
├── src/
│   ├── paths.py            path registry (PathRegistry)
│   ├── core_function.py    sample loading, QC, annotation transfer
│   ├── double_detection.py doublet detection
│   ├── integration.py      integration methods
│   └── deseq_pseudobulk.py pseudobulk DE
├── paths.json          local paths (edit for your machine)
├── subclass_groups.tsv subclass → merged cell-type group, per region
└── environment.yml
```

## Setup

```bash
conda env create -f environment.yml
conda activate snrnaseq
```

Data and results are not in the repository (`data/` is git-ignored). Point the path registry at your local directories:

```python
from src.paths import PathRegistry
reg = PathRegistry("paths.json")
reg.set_root("clean", "/path/to/clean_adata")
reg.set_root("output", "/path/to/output")
```

## Methods in brief

- **Ambient RNA:** CellBender (expected cells 3,500; 10,000 droplets included).
- **QC:** ≥ 200 genes per nucleus; 5-MAD outliers on log total counts, log genes and top-20-gene percentage, computed per sample.
- **Doublets:** scDblFinder with cluster information (5% expected doublet rate).
- **Annotation:** MapMyCells hierarchical correlation mapping. mPFC and HIPO were mapped to Yao et al. 2021 and DRN to Huang et al. 2019. Subclasses are merged into groups (`subclass_groups.tsv`). Nuclei with subclass probability < 0.5 are labelled `Low-confidence` and excluded from DE.
- **Integration:** scVI used for visualisation; the method was chosen with scIB metrics.
- **DE:** counts summed per region × cell-type group × animal (≥ 20 nuclei), edgeR-style expression filter, pyDESeq2 `~ Species`, WH as reference. DEG = FDR < 5% in the Wald test against |log2FC| ≤ log2(1.5).
- **CCC:** LIANA+ `df_to_lr`. An interaction counts as relevant if both partners are expressed in ≥ 10% of nuclei and at least one partner is a DEG.

## References

- Fleming et al. 2023, *Nat Methods* (CellBender)
- Yao et al. 2021, *Cell* (mouse cortex and hippocampus taxonomy)
- Huang et al. 2019, *eLife* (mouse DRN)
- Allen Institute, MapMyCells / `cell_type_mapper`
- Muzellec et al. 2023, *Bioinformatics* (pyDESeq2)
- Dimitrov et al. 2024, *Nat Cell Biol* (LIANA+)

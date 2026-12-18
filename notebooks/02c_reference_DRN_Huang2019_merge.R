library(Seurat)
library(Matrix)

d <- "~/ScaleBio_data/outputMC/sn_RNA_seq_analysis/data/DRN/"
ref_files <- list.files(d, pattern = "\\.rds$")
ref_names <- sub("\\.rds$", "", ref_files)

ref_list <- lapply(setNames(ref_files, ref_names), function(f) {
  o <- UpdateSeuratObject(readRDS(file.path(d, f)))
  o$source_file <- sub("\\.rds$", "", f)
  o
})

ref_merged <- merge(ref_list[[1]], y = ref_list[-1], add.cell.ids = ref_names)
if (inherits(ref_merged[["RNA"]], "Assay5")) ref_merged <- JoinLayers(ref_merged)

counts <- GetAssayData(ref_merged, assay = "RNA", layer = "counts")
meta   <- ref_merged@meta.data[colnames(counts), ]

cat("Wymiary:", dim(counts), "| integer:", all(counts@x == round(counts@x)),
    "| meta OK:", identical(rownames(meta), colnames(counts)), "\n")
print(table(meta$Curated_cellTypeLabels, meta$source_file))

writeMM(counts, file.path(d, "DRN_reference_counts.mtx"))
write.csv(data.frame(gene = rownames(counts)), file.path(d, "DRN_reference_genes.csv"), row.names = FALSE)
write.csv(meta, file.path(d, "DRN_reference_metadata.csv"))
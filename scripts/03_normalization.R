
#' Normalization RNA
DefaultAssay(combined_qc) <- "RNA"

combined_qc <- SCTransform(
  combined_qc,
  verbose = TRUE
)

saveRDS(
  combined_qc,
  "data/processed/ms_citeseq_sctransformed.rds"
)

combined_qc <- readRDS(
  "data/processed/ms_citeseq_sctransformed.rds"
)
Assays(combined_qc)

#' Normalize and Scale ADT
DefaultAssay(combined_qc) <- "ADT"

combined_qc <- NormalizeData(
  combined_qc,
  normalization.method = "CLR"
)

combined_qc <- ScaleData(
  combined_qc
)

#' RNA PCA 
DefaultAssay(combined_qc) <- "SCT"
combined_qc <- RunPCA(
  combined_qc,
  verbose = FALSE
)
combined_qc@reductions

#' ADT PCA 
DefaultAssay(combined_qc) <- "ADT"
VariableFeatures(combined_qc) <- rownames(
  combined_qc[["ADT"]]
)

combined_qc <- RunPCA(
  combined_qc,
  reduction.name = "apca",
  assay = "ADT"
)
names(combined_qc@reductions)

saveRDS(
  combined_qc,
  "data/processed/ms_citeseq_pca.rds"
)

#' reload the obj
setwd("D:/Bioinformatics_Projects/MS-CITEseq-Immune-Profiling")
combined_qc <- readRDS(
  "data/processed/ms_citeseq_pca.rds"
)

names(combined_qc@reductions)

sessionInfo()















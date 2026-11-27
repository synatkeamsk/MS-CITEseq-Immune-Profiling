library(Seurat)

combined <- readRDS(
  "data/processed/ms_citeseq_raw.rds"
)

#' Calculate Mitochondrial Percentage
combined[["percent.mt"]] <- PercentageFeatureSet(
  combined,
  pattern = "^MT-"
)
head(combined@meta.data)

#' QC plot 
VlnPlot(
  combined,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt"
  ),
  ncol = 3
)
summary(combined$nFeature_RNA)
summary(combined$percent.mt)
quantile(
  combined$percent.mt,
  probs = c(
    0.5,
    0.75,
    0.90,
    0.95,
    0.99
  )
)

#' qc 
combined_qc <- subset(
combined,
subset =
  nFeature_RNA > 200 &
  nFeature_RNA < 6000 &
  percent.mt < 25
)

saveRDS(
  combined_qc,
  "data/processed/ms_citeseq_filtered.rds"
)
 






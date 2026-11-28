
library(Seurat)
combined_qc <- readRDS(
  "data/processed/ms_citeseq_pca.rds"
)

combined_qc <- FindMultiModalNeighbors(
  combined_qc,
  reduction.list = list(
    "pca",
    "apca"
  ),
  dims.list = list(
    1:30,
    1:18
  )
)

#' Run umap 
combined_qc <- RunUMAP(
  combined_qc,
  nn.name = "weighted.nn",
  reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_"
)

#' Clustering
combined_qc <- FindClusters(
  combined_qc,
  graph.name = "wsnn",
  resolution = 0.1
)

saveRDS(
  combined_qc,
  "data/processed/ms_citeseq_wnn.rds"
)

#' Dimplot
DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  label = TRUE
)

png(
  "figures/UMAP/01_WNN_clusters.png",
  width = 2000,
  height = 1600,
  res = 200
)

DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  label = TRUE
)

dev.off()

#' Evaluate batch effect 
DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  group.by = "sample"
)

DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  group.by = "condition"
)

DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  label = TRUE
)

sessionInfo()

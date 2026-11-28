
# 05_clustering.R
library(Seurat)
library(ggplot2)

# Load PCA object
#

combined_qc <- readRDS(
  "data/processed/ms_citeseq_pca.rds"
)

# Weighted Nearest Neighbors (WNN)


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


# WNN UMAP

combined_qc <- RunUMAP(
  combined_qc,
  nn.name = "weighted.nn",
  reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_"
)

# Clustering

combined_qc <- FindClusters(
  combined_qc,
  graph.name = "wsnn",
  resolution = 0.5
)

# Cluster UMAP


cluster_plot <- DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  label = TRUE,
  repel = TRUE
)

cluster_plot

ggsave(
  "figures/UMAP/01_cluster_umap.png",
  cluster_plot,
  width = 10,
  height = 8
)

# Sample Distribution

sample_plot <- DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  group.by = "sample"
)

sample_plot

ggsave(
  "figures/UMAP/02_sample_umap.png",
  sample_plot,
  width = 10,
  height = 8
)

# Condition Distribution
condition_plot <- DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  group.by = "condition"
)

condition_plot

ggsave(
  "figures/UMAP/03_condition_umap.png",
  condition_plot,
  width = 10,
  height = 8
)

# Cluster Statistics
write.csv(
  as.data.frame(
    table(Idents(combined_qc))
  ),
  "results/cluster_sizes.csv",
  row.names = FALSE
)

# Save Object

saveRDS(
  combined_qc,
  "data/processed/ms_citeseq_clustered.rds"
)

sessionInfo()

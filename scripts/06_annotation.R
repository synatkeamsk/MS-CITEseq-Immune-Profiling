library(dplyr)

#' RNA
DefaultAssay(combined_qc) <- "SCT"

combined_qc <- PrepSCTFindMarkers(
  combined_qc
)

rna_markers <- FindAllMarkers(
  combined_qc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

rna_markers_sorted <- rna_markers %>%
  arrange(cluster, desc(avg_log2FC))

write.csv(
  rna_markers_sorted,
  "results/cluster_RNA_markers_sorted.csv",
  row.names = FALSE
)


#' ADT 
DefaultAssay(combined_qc) <- "ADT"

adt_markers <- FindAllMarkers(
  combined_qc,
  only.pos = TRUE
)

write.csv(
  adt_markers,
  "results/cluster_ADT_markers.csv",
  row.names = FALSE
)

#' Feature plot 
DefaultAssay(combined_qc) <- "SCT"

FeaturePlot(
  combined_qc,
  reduction = "wnn.umap",
  features = c(
    "CD3D"))

FeaturePlot(
  combined_qc,
  reduction = "wnn.umap",
  features = c(
    "CD8A"))


FeaturePlot(
  combined_qc,
  reduction = "wnn.umap",
  features = c(
    "CD4"))

#' Dotplot 
ms_annotation_markers <- c(
  
  # CD4 T cells
  "CD3D",
  "IL7R",
  "LTB",
  "CD4",
  
  # CD8 T cells
  "CD8A",
  "CCL5",
  "GZMK",
  
  # NK cells
  "NKG7",
  "GNLY",
  "PRF1",
  
  # B cells
  "MS4A1",
  "CD79A",
  "CD74",
  
  # Plasma cells
  "MZB1",
  "IGHG1",
  
  # Monocytes
  "LYZ",
  "FCN1",
  "CTSS",
  
  # Macrophages
  "C1QA",
  "C1QB",
  "APOE",
  
  # Conventional DC
  "FCER1A",
  "CLEC10A",
  "HLA-DRA",
  
  # pDC
  "GZMB",
  "IRF7",
  "JCHAIN",
  
  # Neutrophils
  "S100A8",
  "S100A9",
  "FCGR3B"
)

DefaultAssay(combined_qc) <- "SCT"

DotPlot(
  combined_qc,
  features = ms_annotation_markers
) +
  RotatedAxis()

#' Annotation 
celltype_annotations <- c(
  "0" = "Stem-like CD4",
  "1" = "Stem-like CD8",
  "2" = "TfH",
  "3" = "NK",
  "4" = "Recently activated CD4",
  "5" = "Naive B",
  "6" = "Mature CD23+ B cells",
  "7" = "CD56dim CD16+ NK cells",
  "8" = "Activated cytotoxic CD8 T cells",
  "9" = "Antigen presenting B cell",
  "10" = "FCER1A+ DC",
  "11" = "Megarkaryocyte",
  "12" = "CD4 Tcm",
  "13" = "TCL1A+ Naive B"
)


levels(Idents(combined_qc))
cluster_ids <- as.character(
  Idents(combined_qc)
)

celltype_vector <- unname(
  celltype_annotations[cluster_ids]
)

combined_qc$celltype <- celltype_vector
head(
  combined_qc@meta.data[, c("seurat_clusters", "celltype")]
)

Idents(combined_qc) <- "celltype"

#' plot
DimPlot(
  combined_qc,
  reduction = "wnn.umap",
  group.by = "celltype",
  label = TRUE,
  repel = TRUE
)

saveRDS(
  combined_qc,
  "data/processed/ms_citeseq_annotated.rds"
)

#' cluster frequency 
cluster_freq <- prop.table(
  table(Idents(combined_qc))
) * 100

cluster_freq_df <- data.frame(
  Cluster = names(cluster_freq),
  Frequency = as.numeric(cluster_freq)
)

cluster_freq_df

write.csv(
  cluster_freq_df,
  "results/cluster_frequency_overall.csv",
  row.names = FALSE
)

cluster_freq

#' cluster frequency per sample 
Idents(combined_qc) <- "celltype"

celltype_freq <- prop.table(
  table(
    combined_qc$sample,
    combined_qc$celltype
  ),
  margin = 1
) * 100



celltype_freq_df <- as.data.frame(
  celltype_freq
)

colnames(celltype_freq_df) <- c(
  "Sample",
  "CellType",
  "Frequency"
)


head(celltype_freq_df)

write.csv(
  celltype_freq_df,
  "results/celltype_frequency.csv",
  row.names = FALSE
)

#' Compared MS vs Healthy
celltype_condition_freq <- prop.table(
  table(
    combined_qc$condition,
    combined_qc$celltype
  ),
  margin = 1
) * 100

celltype_condition_freq


library(ggplot2)

ggplot(
  celltype_freq_df,
  aes(
    x = CellType,
    y = Frequency,
    fill = Sample
  )
) +
  geom_bar(
    stat = "identity",
    position = "stack"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )


sessionInfo()






#' Differential protein experssion
tfh <- subset(
  combined_qc,
  subset = celltype == "TfH"
)
DefaultAssay(tfh) <- "ADT"

Idents(tfh) <- "condition"

adt_tfh_deg <- FindMarkers(
  tfh,
  ident.1 = "MS",
  ident.2 = "Healthy",
  assay = "ADT",
  logfc.threshold = 0
)

adt_tfh_deg <- adt_tfh_deg[
  order(
    adt_tfh_deg$avg_log2FC,
    decreasing = TRUE
  ),
]

write.csv(
  adt_tfh_deg,
  "results/TfH_ADT_MS_vs_Healthy.csv"
)

#' volcano 
library(ggplot2)

adt_tfh_deg$protein <- rownames(
  adt_tfh_deg
)

ggplot(
  adt_tfh_deg,
  aes(
    x = avg_log2FC,
    y = -log10(p_val_adj)
  )
) +
  geom_point(
    alpha = 0.7
  ) +
  theme_bw() +
  labs(
    title = "TfH Protein Expression: MS vs Healthy",
    x = "Log2 Fold Change",
    y = "-log10 Adjusted P-value"
  )

#' Protein heatmap 
adt_lineage <- c(
  "CD3",
  "CD4.1",
  "CD8",
  "CD19.1",
  "CD20",
  "CD14.1",
  "CD1c",
  "CD56"
)

adt_memory <- c(
  "CD45RA",
  "CD45RO",
  "CD62L",
  "CD197",
  "CD27.1",
  "CD127"
)

adt_activation <- c(
  "CD25",
  "CD69.1",
  "CD39",
  "CD154",
  "CD279",
  "CD278",
  "CD223",
  "CD366",
  "TIGIT.1"
)

adt_markers <- c(
  # lineage
  "CD3",
  "CD4.1",
  "CD8",
  "CD19.1",
  "CD20",
  "CD14.1",
  "CD1c",
  "CD56",
  
  # memory
  "CD45RA",
  "CD45RO",
  "CD62L",
  "CD197",
  "CD27.1",
  "CD127",
  
  # activation
  "CD25",
  "CD69.1",
  "CD39",
  "CD154",
  "CD279",
  "CD278",
  "CD223",
  "CD366",
  "TIGIT.1"
)

DefaultAssay(combined_qc) <- "ADT"

Idents(combined_qc) <- "celltype"

DotPlot(
  combined_qc,
  features = adt_markers
) +
  RotatedAxis()

ggsave(
  "figures/multimodal/ADT_dotplot_celltypes.png",
  width = 14,
  height = 7
)

#' Protein heatmap 
DefaultAssay(combined_qc) <- "ADT"

DoHeatmap(
  combined_qc,
  features = adt_markers,
  group.by = "celltype",
  size = 4
)

pdf(
  "figures/multimodal/ADT_heatmap_celltypes.pdf",
  width = 12,
  height = 8
)

DoHeatmap(
  combined_qc,
  features = adt_markers,
  group.by = "celltype",
  size = 4
)

dev.off()

#' Focus on Tfh
tfh_proteins <- c(
  "CXCR5.1",
  "CD278",
  "CD279",
  "CD45RO",
  "CD4.1",
  "CD3",
  "CD39",
  "CD223",
  "CD366",
  "TIGIT.1"
)

VlnPlot(
  combined_qc,
  features = tfh_proteins,
  group.by = "condition"
)

DotPlot(
  combined_qc,
  features = tfh_proteins,
  group.by = "celltype"
) +
  RotatedAxis()

sessionInfo()







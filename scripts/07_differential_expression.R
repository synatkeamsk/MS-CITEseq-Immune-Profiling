#' Differential gene expression in Tfh cluster 

tfh <- subset(
  combined_qc,
  subset = celltype == "TfH"
)
Idents(tfh) <- "condition"
DefaultAssay(tfh) <- "SCT"

tfh <- PrepSCTFindMarkers(tfh)

deg_tfh <- FindMarkers(
  tfh,
  ident.1 = "MS",
  ident.2 = "Healthy",
  logfc.threshold = 0.25,
  min.pct = 0.10
)

deg_tfh <- deg_tfh[
  order(deg_tfh$avg_log2FC, decreasing = TRUE),
]

write.csv(
  deg_tfh,
  "results/DEG_TfH_MS_vs_Healthy.csv"
)



sessionInfo()





#' volcano 
deg_tfh$gene <- rownames(deg_tfh)

#' volcano plot 
library(ggplot2)

ggplot(
  deg_tfh,
  aes(
    x = avg_log2FC,
    y = -log10(p_val_adj)
  )
) +
  geom_point(
    alpha = 0.6,
    size = 1
  ) +
  theme_bw() +
  labs(
    title = "TfH Cells: MS vs Healthy",
    x = "Average Log2 Fold Change",
    y = "-log10 Adjusted P-value"
  )

#' publication style volcano 
library(dplyr)

deg_tfh <- deg_tfh %>%
  mutate(
    significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Up in MS",
      p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Up in Healthy",
      TRUE ~ "Not Significant"
    )
  )

ggplot(
  deg_tfh,
  aes(
    x = avg_log2FC,
    y = -log10(p_val_adj),
    color = significance
  )
) +
  geom_point(
    alpha = 0.7,
    size = 1.5
  ) +
  scale_color_manual(
    values = c(
      "Up in MS" = "red",
      "Up in Healthy" = "blue",
      "Not Significant" = "grey"
    )
  ) +
  theme_bw() +
  labs(
    title = "TfH: MS vs Healthy",
    x = "Log2 Fold Change",
    y = "-log10 Adjusted P-value"
  )

#' Add label 
library(ggrepel)

top_genes <- deg_tfh %>%
  filter(
    p_val_adj < 0.05
  ) %>%
  arrange(
    desc(abs(avg_log2FC))
  ) %>%
  head(20)

ggplot(
  deg_tfh,
  aes(
    x = avg_log2FC,
    y = -log10(p_val_adj),
    color = significance
  )
) +
  geom_point(
    alpha = 0.7,
    size = 1.5
  ) +
  geom_text_repel(
    data = top_genes,
    aes(label = gene),
    size = 3
  ) +
  scale_color_manual(
    values = c(
      "Up in MS" = "red",
      "Up in Healthy" = "blue",
      "Not Significant" = "grey"
    )
  ) +
  theme_bw() +
  labs(
    title = "TfH Cells: MS vs Healthy",
    x = "Log2 Fold Change",
    y = "-log10 Adjusted P-value"
  )

ggsave(
  "figures/DEG/TfH_MS_vs_Healthy_Volcano.png",
  width = 10,
  height = 8,
  dpi = 300
)

sessionInfo()

require(tidyverse)
require(Seurat)
install.packages(
  "hdf5r",
  repos = "https://cloud.r-project.org",
  type = "binary"
)
library(hdf5r)

#' Create metadata
metadata <- data.frame(
  sample = c(
    "Healthy_1",
    "Healthy_2",
    "Healthy_3",
    "Healthy_4",
    "MS_1",
    "MS_2",
    "MS_3",
    "MS_4",
    "MS_5",
    "MS_6",
    "MS_7",
    "MS_8",
    "MS_9",
    "MS_10",
    "MS_11",
    "MS_12"
  ),
  condition = c(
    rep("Healthy", 4),
    rep("MS", 12)
  )
)

#' write metadata
setwd("D:/Bioinformatics_Projects/MS-CITEseq-Immune-Profiling")
write.csv(
  metadata,
  "metadata/sample_metadata.csv",
  row.names = FALSE
)

#' load data 
files <- list.files(
  "data/CITEseq_Data",
  pattern = "\\.h5$",
  full.names = TRUE
)

length(files)
basename(files)
test <- Read10X_h5(files[1])

names(test)






























library(tidyverse)
library(Seurat)
library(dplyr)
library(stringr)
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

#' analysis 
metadata <- read.csv(
  "metadata/sample_metadata.csv",
  stringsAsFactors = FALSE
)

data_dir <- "data/CITEseq_Data"

files <- list.files(
  path = data_dir,
  pattern = "\\.h5$",
  full.names = TRUE
)

sample_list <- list()

for(file in files){
  
  sample_name <- basename(file)
  
  sample_name <- sub(
    "_filtered_feature_bc_matrix.h5",
    "",
    sample_name
  )
  
  data <- Read10X_h5(file)
  
  obj <- CreateSeuratObject(
    counts = data$`Gene Expression`,
    project = sample_name
  )
  
  obj[["ADT"]] <- CreateAssayObject(
    counts = data$`Antibody Capture`
  )
  
  obj$sample <- sample_name
  
  obj$condition <- ifelse(
    grepl("^Healthy", sample_name),
    "Healthy",
    "MS"
  )
  
  sample_list[[sample_name]] <- obj
  
  cat(
    "Loaded:",
    sample_name,
    "\n"
  )
}
length(sample_list)

#'check metadata
table(
  sapply(
    sample_list,
    function(x) unique(x$condition)
  )
)

#'combined 
combined <- merge(
  x = sample_list[[1]],
  y = sample_list[-1],
  add.cell.ids = names(sample_list),
  project = "MS_CITEseq"
)
combined

saveRDS(
  combined,
  "data/processed/ms_citeseq_raw.rds"
)

sessionInfo()
 



















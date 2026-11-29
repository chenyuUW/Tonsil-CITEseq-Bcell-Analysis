# 21_AICDA_positive_initial_PCA.R
# Purpose: Initial RNA PCA and loading QC
# Source: AICDA+ cells 聚类(1).R; original lines 1–128; adapted lines 1–130.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
az_lib <- "~/R/azimuth_lib"
.libPaths(unique(c(az_lib, .libPaths())))

library(Seurat)
library(ggplot2)
library(patchwork)
library(clustree)
library(dplyr)

# 读取已经提取好的 AICDA+ cells
aicda.pos <- readRDS(
  "checkpoints/Bcell_AICDA_positive.rds"
)

dim(aicda.pos)
table(aicda.pos$az_predicted.celltype.l1)
table(aicda.pos$patient)

DefaultAssay(aicda.pos) <- "RNA"

# 重新标准化
aicda.pos <- NormalizeData(
  aicda.pos,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# AICDA+ subset 内重新找 HVGs
aicda.pos <- FindVariableFeatures(
  aicda.pos,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)

# AICDA 不参与内部 PCA
aicda.features <- setdiff(
  VariableFeatures(aicda.pos),
  "AICDA"
)

aicda.pos <- ScaleData(
  aicda.pos,
  features = aicda.features,
  verbose = FALSE
)

aicda.pos <- RunPCA(
  aicda.pos,
  features = aicda.features,
  npcs = 30,
  reduction.name = "pca.AICDA",
  reduction.key = "APC_",
  verbose = FALSE
)

ElbowPlot(
  aicda.pos,
  reduction = "pca.AICDA",
  ndims = 30
)
VizDimLoadings(
  aicda.pos,
  dims = 1:8,
  nfeatures = 15,
  reduction = "pca.AICDA"
)

# 提取 PCA loading matrix
pca_loadings <- Loadings(
  aicda.pos,
  reduction = "pca.AICDA"
)

# 先确认
class(pca_loadings)
dim(pca_loadings)
colnames(pca_loadings)
for (pc in 1:8) {
  
  x <- pca_loadings[, pc]
  
  pos <- head(
    sort(x[x > 0], decreasing = TRUE),
    15
  )
  
  neg <- head(
    sort(x[x < 0], decreasing = FALSE),
    15
  )
  
  cat("\n==============================\n")
  cat("APC_", pc, "\n", sep = "")
  cat("==============================\n")
  
  cat("\nPositive:\n")
  print(pos)
  
  cat("\nNegative:\n")
  print(neg)
}

#计算PCA解释率
# 提取 PCA standard deviation
pc_sd <- aicda.pos[["pca.AICDA"]]@stdev

# 每个 PC 的方差
pc_var <- pc_sd^2

# 每个 PC 占目前 30 个 PC 总方差的比例
pc_percent <- 100 * pc_var / sum(pc_var)

# 累积解释率
pc_cumulative <- cumsum(pc_percent)

pca_variance <- data.frame(
  PC = paste0("APC_", seq_along(pc_sd)),
  Explained_Percent = pc_percent,
  Cumulative_Percent = pc_cumulative
)

print(
  pca_variance[1:15, ],
  digits = 3,
  row.names = FALSE
)

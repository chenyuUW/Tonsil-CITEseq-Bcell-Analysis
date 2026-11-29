# 16_Azimuth_reference_mapping.R
# Purpose: Run reference mapping and save predictions
# Source: AUTO(1).R; original lines 1–144; adapted lines 1–146.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
# ============================================================
# Dutto B-cell Reference Annotation
# Reference: Massoni-Badosa 2024 Human Tonsil Atlas
# Environment: Seurat 5.5.0 / Azimuth 0.5.1
# ============================================================

# 1. R environment
az_lib <- "~/R/azimuth_lib"
.libPaths(c(az_lib, .libPaths()))

library(Seurat)
library(Azimuth)
library(dplyr)
library(ggplot2)

# Verify versions
packageVersion("Seurat")
packageVersion("SeuratObject")
packageVersion("Azimuth")


# ============================================================
# 2. Load existing B-cell query
# ============================================================
b.all <- readRDS(
  "checkpoints/Bcell_19clusters_final.rds"
)

b.query <- readRDS(
  "data/reference/Dutto_B_query.rds"
)

dim(b.query)
Assays(b.query)
dim(b.all)
Assays(b.all)

# ============================================================
# 3. Check local Azimuth reference
# ============================================================

ref_dir <- "data/reference/Azimuth_Tonsil_v2"

file.exists(
  file.path(ref_dir, "ref.Rds")
)

file.exists(
  file.path(ref_dir, "idx.annoy")
)



## 确认 Human Tonsil v2 模型已经下载
az_lib <- "~/R/azimuth_lib"
.libPaths(c(az_lib, .libPaths()))

library(Seurat)
library(Azimuth)
library(ggplot2)

ref_dir <- "data/reference/Azimuth_Tonsil_v2"

ref_files <- file.path(
  ref_dir,
  c("ref.Rds", "idx.annoy")
)

data.frame(
  file = basename(ref_files),
  exists = file.exists(ref_files),
  size_MB = round(file.info(ref_files)$size / 1e6, 1)
)

## 运行正式的 Azimuth mapping
# ============================================================
# Azimuth reference mapping
# Human Tonsil Atlas v2
# ============================================================

stopifnot(
  all(file.exists(ref_files)),
  all(file.info(ref_files)$size > 200e6)
)

# 读取已经准备好的轻量 Query
b.query <- readRDS(
  "data/reference/Dutto_B_query.rds"
)

DefaultAssay(b.query) <- "RNA"

dim(b.query)

set.seed(1234)

# 正式进行自动注释
b.az <- RunAzimuth(
  query = b.query,
  reference = ref_dir,
  assay = "RNA",
  annotation.levels = c(
    "celltype.l1",
    "celltype.l2"
  ),
  umap.name = "ref.umap",
  do.adt = FALSE
)

# 运行成功后检查--查看自动注释结果
sort(table(b.az$predicted.celltype.l1),
     decreasing = TRUE)

sort(table(b.az$predicted.celltype.l2),
     decreasing = TRUE)


# 提取 Azimuth 注释和预测分数
pred_cols <- grep(
  "^(predicted\\.|prediction\\.score\\.|mapping\\.score)",
  colnames(b.az@meta.data),
  value = TRUE
)

print(pred_cols)

pred <- b.az@meta.data[
  , pred_cols, drop = FALSE
]

colnames(pred) <- paste0("az_", colnames(pred))

stopifnot(
  nrow(pred) == 28718,
  "az_predicted.celltype.l1" %in% colnames(pred),
  "az_predicted.celltype.l2" %in% colnames(pred)
)

saveRDS(
  pred,
  "data/reference/Dutto_B_Azimuth_predictions.rds"
)



# 19_integrate_Azimuth_predictions.R
# Purpose: Strict cell ID matching and annotation checkpoint
# Source: 03_AICDA_after_Azimuth(1).R; original lines 1–81; adapted lines 1–83.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
## 03_AICDA_after_Azimuth.R
# ============================================================
# Load annotated B-cell data and analyze AICDA
# ============================================================

az_lib <- "~/R/azimuth_lib"
.libPaths(unique(c(az_lib, .libPaths())))

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

# ============================================================
# 1. Load original B-cell object
# ============================================================

b.all <- readRDS(
  "checkpoints/Bcell_19clusters_final.rds"
)

# 已经跑好的 Azimuth annotation
pred <- readRDS(
  "data/reference/Dutto_B_Azimuth_predictions.rds"
)

# ============================================================
# 2. Check cell IDs
# ============================================================

stopifnot(
  setequal(colnames(b.all), rownames(pred))
)

# 调整 prediction 顺序和 b.all 完全一致
pred <- pred[
  colnames(b.all),
  ,
  drop = FALSE
]

stopifnot(
  identical(colnames(b.all), rownames(pred))
)

# ============================================================
# 3. Add Azimuth annotation
# ============================================================

b.all <- AddMetaData(
  b.all,
  metadata = pred
)

# 确认 annotation 已经进去
grep(
  "^az_predicted",
  colnames(b.all@meta.data),
  value = TRUE
)

sort(
  table(b.all$az_predicted.celltype.l1),
  decreasing = TRUE
)

sort(
  table(b.all$az_predicted.celltype.l2),
  decreasing = TRUE
)
# ============================================================
# 4. SAVE annotated B-cell object
# ============================================================

saveRDS(
  b.all,
  "checkpoints/Bcell_19clusters_Azimuth_annotated.rds",
  compress = FALSE
)



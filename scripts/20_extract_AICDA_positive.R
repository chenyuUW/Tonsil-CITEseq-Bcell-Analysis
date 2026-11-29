# 20_extract_AICDA_positive.R
# Purpose: Raw UMI >= 1 selection and summaries
# Source: extract_AICDA_positive.R; original lines 1–173; adapted lines 1–175.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
# 04_extract_AICDA_positive.R
# Extract AICDA+ cells from atlas-annotated B-cell object
# 1. Environment
az_lib <- "~/R/azimuth_lib"
.libPaths(unique(c(az_lib, .libPaths())))

library(Seurat)
library(dplyr)
library(ggplot2)

# ============================================================
# 2. Load annotated B-cell object
# ============================================================

b.all <- readRDS(
  "checkpoints/Bcell_19clusters_Azimuth_annotated.rds"
)
dim(b.all)
Assays(b.all)

# 确认 annotation 被写入
grep(
  "^az_predicted",
  colnames(b.all@meta.data),
  value = TRUE
)
# 确认 AICDA 在 RNA assay 中；条件为 TRUE：什么都不输出，继续运行。
stopifnot(
  "AICDA" %in% rownames(b.all[["RNA"]])
)

# ============================================================
# 3. Extract raw AICDA UMI
# ============================================================

DefaultAssay(b.all) <- "RNA"

aicda_counts <- GetAssayData(
  b.all,
  assay = "RNA",
  layer = "counts"
)

b.all$AICDA_UMI <- as.numeric(
  aicda_counts[
    "AICDA",
    colnames(b.all)
  ]
)

# 明确定义：
# AICDA+ = raw UMI >= 1
b.all$AICDA_status <- ifelse(
  b.all$AICDA_UMI >= 1,
  "AICDA+",
  "AICDA-"
)

table(b.all$AICDA_status)
prop.table(table(b.all$AICDA_status))

# ============================================================
# 4. Extract AICDA+ cells 找出 AICDA+ 细胞
# ============================================================

aicda.pos.cells <- colnames(b.all)[
  b.all$AICDA_UMI >= 1
]

length(aicda.pos.cells)

aicda.pos <- subset(
  b.all,
  cells = aicda.pos.cells
)

dim(aicda.pos)

# ============================================================
# 5. Check annotation composition of AICDA+ cells
# ============================================================

# L1
sort(
  table(
    aicda.pos$az_predicted.celltype.l1
  ),
  decreasing = TRUE
)

# L2
sort(
  table(
    aicda.pos$az_predicted.celltype.l2
  ),
  decreasing = TRUE
)

# donor
sort(
  table(
    aicda.pos$patient
  ),
  decreasing = TRUE
)

# condition
table(
  aicda.pos$condition
)


# ============================================================
# 6. More useful: percentage AICDA+ within each L1 state
# ============================================================

aicda_l1_summary <- b.all@meta.data %>%
  group_by(
    az_predicted.celltype.l1
  ) %>%
  summarise(
    Cells = n(),
    AICDA_Pos = sum(AICDA_UMI >= 1),
    Percent_AICDA_Pos =
      100 * AICDA_Pos / Cells,
    .groups = "drop"
  ) %>%
  arrange(
    desc(Percent_AICDA_Pos)
  )

print(
  aicda_l1_summary,
  n = Inf
)


# ============================================================
# 7. Same for L2
# ============================================================

aicda_l2_summary <- b.all@meta.data %>%
  group_by(
    az_predicted.celltype.l2
  ) %>%
  summarise(
    Cells = n(),
    AICDA_Pos = sum(AICDA_UMI >= 1),
    Percent_AICDA_Pos =
      100 * AICDA_Pos / Cells,
    mean_AICDA_UMI =
      mean(AICDA_UMI),
    .groups = "drop"
  ) %>%
  arrange(
    desc(Percent_AICDA_Pos)
  )

print(
  aicda_l2_summary,
  n = Inf
)

# ============================================================
# 8. Save AICDA+ object
# ============================================================

saveRDS(
  aicda.pos,
  "checkpoints/Bcell_AICDA_positive.rds",
  compress = FALSE
)


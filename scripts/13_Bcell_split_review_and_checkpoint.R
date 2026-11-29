# 13_Bcell_split_review_and_checkpoint.R
# Purpose: Parent-child marker/donor comparisons and checkpoint
# Source: 2nd test(1).R; original lines 2566–3059; adapted lines 2571–3064.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# 自动列出 1.0 → 1.2 哪些 parent 被拆成了哪些 child，以及每条 branch 有多少细胞
parent_col <- "wsnn.B_res.1"
child_col  <- "wsnn.B_res.1.2"
c(parent_col, child_col) %in% colnames(b.all@meta.data)
meta <- b.all@meta.data
parent_vec <- as.character(meta[[parent_col]])
child_vec  <- as.character(meta[[child_col]])

# 建立 parent × child 交叉表
tab <- table(
  parent = parent_vec,
  child = child_vec
)

tab
split_table <- as.data.frame(tab)

colnames(split_table) <- c(
  "parent",
  "child",
  "n"
)

# 去掉不存在的 branch
split_table <- split_table[
  split_table$n > 0,
]

#计算比例
split_table$parent_total <- ave(
  split_table$n,
  split_table$parent,
  FUN = sum
)

split_table$prop_of_parent <- (
  split_table$n /
    split_table$parent_total
)

split_table$child_total <- ave(
  split_table$n,
  split_table$child,
  FUN = sum
)

split_table$prop_of_child <- (
  split_table$n /
    split_table$child_total
)

split_table <- split_table[
  order(
    as.numeric(split_table$parent),
    -split_table$prop_of_parent
  ),
]

split_table

## 0 =  0 + 15 + 3
## 11 = 16 + 20
## 15 = 19 + 21
# 完整逻辑 clean split + distinct marker biology + not donor-specific
# ============================================================
# Compare one parent -> two child clusters
# res 1.0 -> res 1.2
# ============================================================

compare_split <- function(
    object,
    parent_id,
    child1,
    child2,
    parent_col = "wsnn.B_res.1",
    child_col  = "wsnn.B_res.1.2"
) {
  
  # ----------------------------------------------------------
  # 1. 只提取该 parent 内的细胞
  # ----------------------------------------------------------
  
  cells_parent <- rownames(object@meta.data)[
    as.character(object@meta.data[[parent_col]]) ==
      as.character(parent_id)
  ]
  
  sub <- subset(
    object,
    cells = cells_parent
  )
  
  cat("\n====================================\n")
  cat(
    "Parent", parent_id,
    "-> Children", child1, "and", child2, "\n"
  )
  cat("====================================\n\n")
  
  # 看 parent 内部在 child resolution 下的组成
  print(
    table(sub@meta.data[[child_col]])
  )
  
  
  # ----------------------------------------------------------
  # 2. 只保留我们要比较的两个 child
  # ----------------------------------------------------------
  
  cells_keep <- rownames(sub@meta.data)[
    as.character(sub@meta.data[[child_col]]) %in%
      as.character(c(child1, child2))
  ]
  
  sub <- subset(
    sub,
    cells = cells_keep
  )
  
  Idents(sub) <- child_col
  
  
  # ----------------------------------------------------------
  # 3. RNA marker comparison
  # ----------------------------------------------------------
  
  DefaultAssay(sub) <- "RNA"
  
  markers <- FindMarkers(
    sub,
    ident.1 = as.character(child1),
    ident.2 = as.character(child2),
    only.pos = FALSE,
    min.pct = 0.10,
    logfc.threshold = 0.25
  )
  
  # 加 gene name
  markers$gene <- rownames(markers)
  
  # AICDA 暂时不用于决定 resolution
  markers_qc <- markers[
    markers$gene != "AICDA",
  ]
  
  # child1 高表达
  child1_markers <- markers_qc[
    markers_qc$avg_log2FC > 0,
  ]
  
  child1_markers <- child1_markers[
    order(
      child1_markers$avg_log2FC,
      decreasing = TRUE
    ),
  ]
  
  # child2 高表达
  child2_markers <- markers_qc[
    markers_qc$avg_log2FC < 0,
  ]
  
  child2_markers <- child2_markers[
    order(
      child2_markers$avg_log2FC,
      decreasing = FALSE
    ),
  ]
  
  
  cat("\nTop markers for child", child1, "\n")
  print(
    head(
      child1_markers[
        ,
        c(
          "gene",
          "avg_log2FC",
          "pct.1",
          "pct.2",
          "p_val_adj"
        )
      ],
      20
    )
  )
  
  cat("\nTop markers for child", child2, "\n")
  print(
    head(
      child2_markers[
        ,
        c(
          "gene",
          "avg_log2FC",
          "pct.1",
          "pct.2",
          "p_val_adj"
        )
      ],
      20
    )
  )
  
  
  # ----------------------------------------------------------
  # 4. donor composition
  # ----------------------------------------------------------
  
  donor_table <- table(
    child = sub@meta.data[[child_col]],
    patient = sub$patient
  )
  
  cat("\nRaw donor counts:\n")
  print(donor_table)
  
  cat("\nDonor proportions within each child:\n")
  donor_prop <- prop.table(
    donor_table,
    margin = 1
  )
  
  print(
    round(donor_prop, 3)
  )
  
  
  # ----------------------------------------------------------
  # 5. 返回结果
  # ----------------------------------------------------------
  
  return(
    list(
      object = sub,
      markers_all = markers,
      child1_markers = child1_markers,
      child2_markers = child2_markers,
      donor_counts = donor_table,
      donor_prop = donor_prop
    )
  )
}

### 11 → 16 + 20
split_11 <- compare_split(
  object = b.all,
  parent_id = 11,
  child1 = 16,
  child2 = 20
)
### 15 → 19 + 21
split_15 <- compare_split(
  object = b.all,
  parent_id = 15,
  child1 = 19,
  child2 = 21
)
### 0 → 0 + 15
split_0 <- compare_split(
  object = b.all,
  parent_id = 0,
  child1 = 0,
  child2 = 15
)


# ============================================================
# Compare one parent -> two child clusters
# res 1.2 -> res 1.5
# ============================================================

compare_split <- function(
    object,
    parent_id,
    child1,
    child2,
    parent_col = "wsnn.B_res.1.2",
    child_col  = "wsnn.B_res.1.5"
) {
  
  # ----------------------------------------------------------
  # 1. 只提取该 parent 内的细胞
  # ----------------------------------------------------------
  
  cells_parent <- rownames(object@meta.data)[
    as.character(object@meta.data[[parent_col]]) ==
      as.character(parent_id)
  ]
  
  sub <- subset(
    object,
    cells = cells_parent
  )
  
  cat("\n====================================\n")
  cat(
    "Parent", parent_id,
    "-> Children", child1, "and", child2, "\n"
  )
  cat("====================================\n\n")
  
  # 看 parent 内部在 child resolution 下的组成
  print(
    table(sub@meta.data[[child_col]])
  )
  
  
  # ----------------------------------------------------------
  # 2. 只保留我们要比较的两个 child
  # ----------------------------------------------------------
  
  cells_keep <- rownames(sub@meta.data)[
    as.character(sub@meta.data[[child_col]]) %in%
      as.character(c(child1, child2))
  ]
  
  sub <- subset(
    sub,
    cells = cells_keep
  )
  
  Idents(sub) <- child_col
  
  
  # ----------------------------------------------------------
  # 3. RNA marker comparison
  # ----------------------------------------------------------
  
  DefaultAssay(sub) <- "RNA"
  
  markers <- FindMarkers(
    sub,
    ident.1 = as.character(child1),
    ident.2 = as.character(child2),
    only.pos = FALSE,
    min.pct = 0.10,
    logfc.threshold = 0.25
  )
  
  # 加 gene name
  markers$gene <- rownames(markers)
  
  # AICDA 暂时不用于决定 resolution
  markers_qc <- markers[
    markers$gene != "AICDA",
  ]
  
  # child1 高表达
  child1_markers <- markers_qc[
    markers_qc$avg_log2FC > 0,
  ]
  
  child1_markers <- child1_markers[
    order(
      child1_markers$avg_log2FC,
      decreasing = TRUE
    ),
  ]
  
  # child2 高表达
  child2_markers <- markers_qc[
    markers_qc$avg_log2FC < 0,
  ]
  
  child2_markers <- child2_markers[
    order(
      child2_markers$avg_log2FC,
      decreasing = FALSE
    ),
  ]
  
  
  cat("\nTop markers for child", child1, "\n")
  print(
    head(
      child1_markers[
        ,
        c(
          "gene",
          "avg_log2FC",
          "pct.1",
          "pct.2",
          "p_val_adj"
        )
      ],
      20
    )
  )
  
  cat("\nTop markers for child", child2, "\n")
  print(
    head(
      child2_markers[
        ,
        c(
          "gene",
          "avg_log2FC",
          "pct.1",
          "pct.2",
          "p_val_adj"
        )
      ],
      20
    )
  )
  
  
  # ----------------------------------------------------------
  # 4. donor composition
  # ----------------------------------------------------------
  
  donor_table <- table(
    child = sub@meta.data[[child_col]],
    patient = sub$patient
  )
  
  cat("\nRaw donor counts:\n")
  print(donor_table)
  
  cat("\nDonor proportions within each child:\n")
  donor_prop <- prop.table(
    donor_table,
    margin = 1
  )
  
  print(
    round(donor_prop, 3)
  )
  
  
  # ----------------------------------------------------------
  # 5. 返回结果
  # ----------------------------------------------------------
  
  return(
    list(
      object = sub,
      markers_all = markers,
      child1_markers = child1_markers,
      child2_markers = child2_markers,
      donor_counts = donor_table,
      donor_prop = donor_prop
    )
  )
}

object_sizes <- sapply(
  ls(envir = .GlobalEnv),
  function(x) {
    as.numeric(object.size(
      get(x, envir = .GlobalEnv)
    )) / 1024^3
  }
)

sort(object_sizes, decreasing = TRUE)

# ==================================================
# Save final B-cell subset
# Excluded original clusters: 36, 67, 73
# ==================================================

dir.create("checkpoints", showWarnings = FALSE)

# 再次确认三个异常 cluster 均未纳入
excluded <- c("36", "67", "73")

orig_clusters <- as.character(
  obj.all@meta.data[colnames(b.all), "seurat_clusters"]
)

stopifnot(
  !anyNA(orig_clusters),
  !any(orig_clusters %in% excluded)
)

# 保存当前完整 b.all
system.time(
  saveRDS(
    b.all,
    file = "checkpoints/Bcell_19clusters_final.rds",
    compress = FALSE
  )
)

# 验证文件存在并显示保存位置、大小
file_path <- normalizePath(
  "checkpoints/Bcell_19clusters_final.rds"
)

print(file_path)

file.info(file_path)$size / 1024^3

# 23_AICDA_positive_reclustering.R
# Purpose: RNA graph, resolution sweep and split review
# Source: AICDA+ cells 聚类(1).R; original lines 275–603; adapted lines 277–605.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

#######
aicda.pos.clean <- FindNeighbors(
  aicda.pos.clean,
  reduction = "pca.AICDA.clean",
  dims = 1:15
)

aicda.pos.clean <- RunUMAP(
  aicda.pos.clean,
  reduction = "pca.AICDA.clean",
  dims = 1:15,
  reduction.name = "umap.AICDA.clean",
  reduction.key = "AICDAcleanUMAP_",
  seed.use = 1234
)

# 扫一组比较低的 resolution
for (res in c(0.2, 0.4, 0.6, 0.8, 1.0)) {
  aicda.pos.clean <- FindClusters(
    aicda.pos.clean,
    resolution = res,
    algorithm = 3,
    random.seed = 1234
  )
}
grep(
  "_res\\.",
  colnames(aicda.pos.clean@meta.data),
  value = TRUE
)


res_cols <- c(
  "RNA_snn_res.0.2",
  "RNA_snn_res.0.4",
  "RNA_snn_res.0.6",
  "RNA_snn_res.0.8",
  "RNA_snn_res.1"
)

plots <- lapply(res_cols, function(x) {
  
  DimPlot(
    aicda.pos.clean,
    reduction = "umap.AICDA.clean",
    group.by = x,
    label = TRUE,
    repel = TRUE,
    pt.size = 0.6
  ) +
    ggtitle(x) +
    NoLegend()
})

wrap_plots(
  plots,
  ncol = 3
)

# 直接拿同一张 umap.AICDA.clean 按已有 metadata 上色。
p_l1 <- DimPlot(
  aicda.pos.clean,
  reduction = "umap.AICDA.clean",
  group.by = "az_predicted.celltype.l1",
  pt.size = 0.6
)

p_l2 <- DimPlot(
  aicda.pos.clean,
  reduction = "umap.AICDA.clean",
  group.by = "az_predicted.celltype.l2",
  pt.size = 0.6
)

p_patient <- DimPlot(
  aicda.pos.clean,
  reduction = "umap.AICDA.clean",
  group.by = "patient",
  pt.size = 0.6
)

p_global <- DimPlot(
  aicda.pos.clean,
  reduction = "umap.AICDA.clean",
  group.by = "global_cluster",
  pt.size = 0.6
)

(p_l1 + p_l2) / (p_patient + p_global)

## 验证是否完全切分
names(aicda.pos.clean@graphs)
library(igraph)

g <- graph_from_adjacency_matrix(
  as.matrix(aicda.pos.clean[["RNA_snn"]]),
  mode = "undirected",
  weighted = TRUE
)

comp <- components(g)

table(comp$membership)


## 先看 cluster 数量
sapply(
  c(
    "RNA_snn_res.0.2",
    "RNA_snn_res.0.4",
    "RNA_snn_res.0.6",
    "RNA_snn_res.0.8",
    "RNA_snn_res.1"
  ),
  function(x) {
    length(unique(aicda.pos.clean@meta.data[[x]]))
  }
)

## 每个 cluster 多大
lapply(
  c(
    "RNA_snn_res.0.4",
    "RNA_snn_res.0.6",
    "RNA_snn_res.0.8"
  ),
  function(x) {
    sort(
      table(aicda.pos.clean@meta.data[[x]]),
      decreasing = TRUE
    )
  }
)

## 做 clustree
meta_res <- aicda.pos.clean@meta.data[
  ,
  c(
    "RNA_snn_res.0.2",
    "RNA_snn_res.0.4",
    "RNA_snn_res.0.6",
    "RNA_snn_res.0.8",
    "RNA_snn_res.1"
  )
]

clustree(
  meta_res,
  prefix = "RNA_snn_res."
)

# 确认一下 0.4 和 0.6 到底有多一致
library(mclust)
adjustedRandIndex(
  as.character(aicda.pos.clean$RNA_snn_res.0.4),
  as.character(aicda.pos.clean$RNA_snn_res.0.6)
)
# ============================================================
# Compare one parent cluster split across two resolutions
# ============================================================

compare_split <- function(
    object,
    parent_id,
    child1,
    child2,
    parent_col,
    child_col
) {
  
  # 1. 取 parent 的细胞
  parent_cells <- rownames(object@meta.data)[
    as.character(object@meta.data[[parent_col]]) ==
      as.character(parent_id)
  ]
  
  sub <- subset(
    object,
    cells = parent_cells
  )
  
  # 2. 看 parent 到底怎么分
  cat("\n====================================\n")
  cat(
    "Parent", parent_id,
    "-> Children", child1, "and", child2, "\n"
  )
  cat("====================================\n\n")
  
  print(
    table(
      sub@meta.data[[child_col]]
    )
  )
  
  # 只保留我们要比较的两个 child
  keep_cells <- rownames(sub@meta.data)[
    as.character(sub@meta.data[[child_col]]) %in%
      as.character(c(child1, child2))
  ]
  
  sub <- subset(
    sub,
    cells = keep_cells
  )
  
  Idents(sub) <- child_col
  DefaultAssay(sub) <- "RNA"
  
  # 3. Marker comparison
  markers <- FindMarkers(
    sub,
    ident.1 = as.character(child1),
    ident.2 = as.character(child2),
    only.pos = FALSE,
    min.pct = 0.10,
    logfc.threshold = 0.25
  )
  
  markers$gene <- rownames(markers)
  
  # 兼容不同 Seurat 版本
  fc_col <- if ("avg_log2FC" %in% colnames(markers)) {
    "avg_log2FC"
  } else {
    "avg_logFC"
  }
  
  # child1 high
  child1_markers <- markers[
    markers[[fc_col]] > 0,
  ]
  
  child1_markers <- child1_markers[
    order(
      child1_markers[[fc_col]],
      decreasing = TRUE
    ),
  ]
  
  # child2 high
  child2_markers <- markers[
    markers[[fc_col]] < 0,
  ]
  
  child2_markers <- child2_markers[
    order(
      child2_markers[[fc_col]],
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
          fc_col,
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
          fc_col,
          "pct.1",
          "pct.2",
          "p_val_adj"
        )
      ],
      20
    )
  )
  
  # 4. donor composition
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
  
  invisible(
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
split_06_08 <- compare_split(
  object = aicda.pos.clean,
  parent_id = 3,
  child1 = 3,
  child2 = 5,
  parent_col = "RNA_snn_res.0.6",
  child_col  = "RNA_snn_res.0.8"
)



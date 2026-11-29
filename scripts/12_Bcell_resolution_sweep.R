# 12_Bcell_resolution_sweep.R
# Purpose: Clustering resolution comparisons
# Source: 2nd test(1).R; original lines 2468–2565; adapted lines 2473–2570.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

#重新聚类B细胞，尝试不同的分辨率 Resolution sweep
for (res in c(
  0.2,
  0.4,
  0.6,
  0.8,
  1.0,
  1.2,
  1.5,
  2.0,
  3.0
)) {
  
  b.all <- FindClusters(
    b.all,
    graph.name = "wsnn.B",
    algorithm = 3,
    resolution = res,
    random.seed = 1234,
    verbose = FALSE
  )
}

# 生成了哪些 clustering
grep(
  "wsnn.B_res",
  colnames(b.all@meta.data),
  value = TRUE
)

DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "wsnn.B_res.0.6",
  label = TRUE,
  repel = TRUE
)

DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "wsnn.B_res.1",
  label = TRUE,
  repel = TRUE
)

DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "wsnn.B_res.1.5",
  label = TRUE,
  repel = TRUE
)

# 绘制cluster分支图
clustree(
  b.all@meta.data,
  prefix = "wsnn.B_res."
)

## 比较cluster数量
sapply(
  c(
    "wsnn.B_res.0.8",
    "wsnn.B_res.1",
    "wsnn.B_res.1.2"
  ),
  function(x) {
    length(unique(b.all@meta.data[[x]]))
  }
)
p08 <- DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "wsnn.B_res.0.8",
  label = TRUE,
  repel = TRUE
) + ggtitle("Resolution 0.8")

p10 <- DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "wsnn.B_res.1",
  label = TRUE,
  repel = TRUE
) + ggtitle("Resolution 1.0")

p12 <- DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "wsnn.B_res.1.2",
  label = TRUE,
  repel = TRUE
) + ggtitle("Resolution 1.2")

p08 + p10 + p12

# 1-1.2后出现了大量新的亚群

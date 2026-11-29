# 25_AICDA_candidate_gene_visualization.R
# Purpose: Candidate gene plots, heatmap and cluster projection
# Source: AICDA+ cells 聚类(1).R; original lines 686–846; adapted lines 688–848.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# 验证 3、4、5、7 四群的特征是否真实
DefaultAssay(aicda.pos.clean) <- "RNA"

genes <- c(
  # B-cell identity
  "CD79A", "MS4A1", "CD19", "PAX5",
  
  # T-cell identity
  "CD3D", "CD3G",
  
  # GC B cells
  "BCL6", "AICDA",
  
  # Cluster 3
  "PLK1", "UBE2C",
  
  # Cluster 4
  "FCRL4", "ITGAX", "TNFRSF13B",
  
  # Cluster 5
  "MCM10", "MCM4", "UNG"
)

DotPlot(
  aicda.pos.clean,
  features = intersect(genes, rownames(aicda.pos.clean))
) + RotatedAxis()
table(Idents(aicda.pos.clean))


# 每个新 cluster 对应哪些原始 Azimuth 注释？
tab <- table(
  NewCluster = aicda.pos.clean$RNA_snn_res.0.6,
  OriginalType = aicda.pos.clean$az_predicted.celltype.l1
)

# 绝对数量
tab

# 每个新 cluster 的原始细胞类型组成
round(prop.table(tab, margin = 1) * 100, 1)


DefaultAssay(aicda.pos.clean) <- "RNA"

# 先确认数据里存在这些基因
genes <- c("AICDA", "APEX1", "APEX2", "UNG")

data.frame(
  Gene = genes,
  Present = genes %in% rownames(aicda.pos.clean)
)

# 只绘制存在的基因
genes_found <- intersect(
  genes,
  rownames(aicda.pos.clean)
)

# 在现有 AICDA+ UMAP 上投射表达
FeaturePlot(
  aicda.pos.clean,
  features = genes_found,
  reduction = "umap.AICDA.clean",
  order = TRUE,
  ncol = 2
)

# 比较不同 cluster 的表达分布
Idents(aicda.pos.clean) <- "RNA_snn_res.0.6"

DotPlot(
  aicda.pos.clean,
  features = genes_found
) + RotatedAxis()



# 当前采用 resolution = 0.6
Idents(aicda.pos.clean) <- "RNA_snn_res.0.6"
DefaultAssay(aicda.pos.clean) <- "RNA"

# 每个 cluster 选择 log2FC 最高的 10 个显著 marker
top10_06 <- markers_06_qc %>%
  group_by(cluster) %>%
  slice_max(
    order_by = .data[[fc_col]],
    n = 10,
    with_ties = FALSE
  ) %>%
  arrange(cluster, desc(.data[[fc_col]])) %>%
  ungroup()

# 合并为基因列表，去掉重复基因
top10_genes <- unique(top10_06$gene)

print(top10_06, n = Inf)
p_dot <- DotPlot(
  aicda.pos.clean,
  features = top10_genes,
  group.by = "RNA_snn_res.0.6",
  dot.scale = 5
) +
  RotatedAxis() +
  ggtitle("Top 10 markers of AICDA+ B-cell clusters")

print(p_dot)



aicda.pos.clean <- ScaleData(
  aicda.pos.clean,
  features = top10_genes,
  verbose = FALSE
)

p_heat <- DoHeatmap(
  aicda.pos.clean,
  features = top10_genes,
  group.by = "RNA_snn_res.0.6",
  size = 3,
  raster = TRUE
) +
  ggtitle("Top 10 markers of AICDA+ B-cell clusters")

print(p_heat)



# 1. 提取 AICDA+ Cluster 4
cluster4_cells <- colnames(aicda.pos.clean)[
  as.character(aicda.pos.clean$RNA_snn_res.0.6) == "4"
]

# 2. 匹配全部 B 细胞
bcell <- readRDS(
  "checkpoints/Bcell_19clusters_Azimuth_annotated.rds"
)
cluster4_matched <- intersect(
  cluster4_cells,
  colnames(bcell)
)

cat("Cluster 4:", length(cluster4_cells), "\n")
cat("Matched:", length(cluster4_matched), "\n")
Reductions(bcell)

# 3. 投射到全部 B 细胞的 UMAP
DimPlot(
  bcell,
  reduction = "wnn.umap.B",
  cells.highlight = list(
    "AICDA+ Cluster 4" = cluster4_matched
  ),
  cols = "grey85",
  cols.highlight = "#E64B35",
  pt.size = 0.2,
  sizes.highlight = 1,
  order = TRUE
) +
  ggtitle("AICDA+ Cluster 4 in Total B-cell UMAP")

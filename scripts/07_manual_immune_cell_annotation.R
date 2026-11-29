# 07_manual_immune_cell_annotation.R
# Purpose: Apply historical manual labels and visualize
# Source: 2nd test(1).R; original lines 1060–1377; adapted lines 1064–1381.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# ============================================================
# Final annotation: 79 clusters -> 13 major populations
# 将注释好的细胞进行总结

Idents(obj.all) <- "seurat_clusters"
# 现在 Seurat 会把每个细胞所属的 cluster，比如 0、1、2、...、78，当作这个细胞当前的身份。
cluster_to_major <- rep("Others", 79) # other重复79次，写入vector
names(cluster_to_major) <- as.character(0:78) # 给上述vector每一个位置打标签

# ----------------------------
# B cells
# ----------------------------
### c(0, 2, 9, 29, 31, 35, 76)建立了numeric vector，此时R 会认为：你要改第 1、第 3、第 4、第 5 个位置，as.character把数字 cluster ID 变成字符名字，让 R 按 names() 找，而不是按 vector 的位置找
cluster_to_major[as.character(c(
  0, 2, 9, 29, 31, 35, 76
))] <- "B_Naive"
cluster_to_major[as.character(c(
  7, 16, 19
))] <- "B_Mem"
cluster_to_major[as.character(c(
  15, 23, 39, 42, 55, 57, 61
))] <- "B_GC"
cluster_to_major[as.character(c(
  38, 66
))] <- "B_PB"
# ----------------------------
# Conventional T cells
# ----------------------------
cluster_to_major[as.character(c(
  1, 3, 4, 5, 6, 10, 11, 12, 14, 17,
  20, 21, 24, 25, 27, 28, 30, 32, 34,
  40, 45, 47, 49, 52, 54, 56, 59,
  62, 63, 65, 70, 72, 78
))] <- "CD4"
cluster_to_major[as.character(c(
  8, 13, 18, 22, 26, 46,
  58, 60, 64, 68, 69, 77
))] <- "CD8"
# ----------------------------
# Minor T / innate
# ----------------------------
cluster_to_major[as.character(c(
  41, 51
))] <- "CD3_GD"
cluster_to_major[as.character(c(
  53, 71
))] <- "CD3_DN"
cluster_to_major[as.character(c(
  43, 44
))] <- "NK"
cluster_to_major[as.character(c(
  33, 37
))] <- "ILC"
# ----------------------------
# Dendritic cells
# ----------------------------
cluster_to_major["48"] <- "cDC"

cluster_to_major[as.character(c(
  50, 74
))] <- "pDC"
# ----------------------------
# Others / excluded
# ----------------------------
cluster_to_major[as.character(c(
  36, 67, 73, 75
))] <- "Others"

# 检查
#这是统计这个 vector 里，每一种元素有多少个。
table(cluster_to_major)
length(cluster_to_major) #这是看这个 vector 一共有多少个元素。
setdiff(# 找 A 里面有、但 B 里面没有的东西
  as.character(0:78),
  names(cluster_to_major)
)

# 写进 obj.all
#obj.all$seurat_clusters 是 每一个细胞对应的 cluster 编号
#cluster_to_major["3"] 意思是 从vector中找到name为3的元素，将cluster对应的value即细胞类型写入major——celltype
obj.all$major_celltype <- cluster_to_major[
  as.character(obj.all$seurat_clusters)
]
table(obj.all$major_celltype)

# 固定显示顺序
celltype_order <- c(
  "B_Naive",
  "B_Mem",
  "B_GC",
  "B_PB",
  "CD4",
  "CD8",
  "CD3_GD",
  "CD3_DN",
  "NK",
  "ILC",
  "cDC",
  "pDC",
  "Others"
)
obj.all$major_celltype <- factor(
  obj.all$major_celltype,
  levels = celltype_order
)
# 固定显示颜色
celltype_colors <- c(
  
  # B-cell family: 蓝色系
  "B_Naive" = "#6BAED6",
  "B_Mem"   = "#3182BD",
  "B_GC"    = "#756BB1",
  "B_PB"    = "#08519C",
  # conventional T
  "CD4"     = "#E34A33",
  "CD8"     = "#31A354",
  # unconventional T
  "CD3_GD"  = "#DD1C77",
  "CD3_DN"  = "#7A0177",
  # innate
  "NK"      = "#5254A3",
  "ILC"     = "#1F9EA8",
  # DC
  "cDC"     = "#17BECF",
  "pDC"     = "#E377C2",
  # unresolved
  "Others"  = "#BDBDBD"
)

# 注释完毕的umap
p_umap_final <- DimPlot(
  obj.all,
  reduction = "wnn.umap",
  group.by = "major_celltype",
  cols = celltype_colors,
  label = TRUE,
  repel = TRUE,
  label.size = 5,
  pt.size = 0.18
) +
  labs(
    x = "wnnUMAP_1",
    y = "wnnUMAP_2"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 11),
    
    axis.title = element_text(
      size = 14,
      colour = "black"
    ),
    
    axis.text = element_text(
      size = 10,
      colour = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.8,
      colour = "black"
    )
  )

p_umap_final

# ============================================================
# Reproduce paper Fig.1C-like major population RNA DotPlot
DefaultAssay(obj.all) <- "RNA"

# Figure中的marker
major_markers <- c(
  "CD3E",
  "CD8A",
  "CD4",
  "ZBTB16",
  "ISG20",
  "CD19",
  "CD27",
  "CD38",
  "FCGR3A",
  "NCAM1",
  "ITGAX",
  "IRF8",
  "CLEC4C",
  "NCR2",
  "CD200R1",
  "RORC"
)

# ------------------------------------------------------------
# 先检查这些gene在不在你的RNA assay里
# ------------------------------------------------------------
# 取这个 RNA assay 的所有行名。对于 RNA 数据来说，行通常就是基因
major_markers %in% rownames(obj.all[["RNA"]])

# 如果有缺失，打印出来
setdiff(
  major_markers,
  rownames(obj.all[["RNA"]])
)
# 定义文献同款的细胞顺序
celltype_order <- c(
  "CD8",
  "CD4",
  "CD3_GD",
  "CD3_DN",
  "B_Naive",
  "B_Mem",
  "B_GC",
  "B_PB",
  "NK",
  "cDC",
  "pDC",
  "ILC",
  "Others"
)

obj.all$major_celltype <- factor(
  obj.all$major_celltype,
  levels = celltype_order
)

# 绘制
p_major_dot <- DotPlot(
  obj.all,
  features = major_markers,
  group.by = "major_celltype",
  assay = "RNA",
  dot.scale = 8,
  scale = TRUE
) +
  RotatedAxis() +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  labs(
    title = "Gene expression across immune cell populations",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(
      size = 20,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 14,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = 14,
      colour = "black"
    ),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )+ scale_y_discrete(
    limits = rev(celltype_order)
  )

p_major_dot

# 描边版本
p_major_dot2 <- ggplot(
  p_major_dot$data,
  aes(
    x = features.plot,
    y = id,
    size = pct.exp,
    fill = avg.exp.scaled
  )
) +
  geom_point(
    shape = 21,        # 支持 fill + outline
    colour = "black",  # 外圈黑线
    stroke = 0.5       # 外圈粗细，可调
  ) +
  scale_size(range = c(0, 8)) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0
  ) +
  scale_y_discrete(
    limits = rev(celltype_order)
  ) +
  labs(
    title = "Gene expression across immune cell populations",
    x = NULL,
    y = NULL,
    size = "Percent Expressed",
    fill = "Average Expression"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(size = 20),
    axis.text.x = element_text(
      size = 14,
      colour = "black",
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(
      size = 14,
      colour = "black"
    ),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12)
  )

p_major_dot2


# 05_mixed_cluster_quality_review.R
# Purpose: Lineage scores, mixed cluster QC
# Source: 2nd test(1).R; original lines 661–946; adapted lines 665–950.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

DefaultAssay(obj.all) <- "RNA"
Idents(obj.all) <- "seurat_clusters"

# 各 lineage 的 marker 集
B_genes   <- c("MS4A1", "CD79A", "CD74")
T_genes   <- c("CD3D", "CD3E", "TRAC")
CD4_genes <- c("CD4", "IL7R", "LTB")
CD8_genes <- c("CD8A", "CD8B", "NKG7")
GD_genes  <- c("TRDC", "TRGC1", "TRGC2")
NK_genes  <- c("NKG7", "GNLY", "PRF1", "KLRD1")
cDC_genes <- c("LYZ", "FCER1A", "CD1C")
pDC_genes <- c("GZMB", "JCHAIN", "IL3RA", "CLEC4C")

obj.all <- AddModuleScore(obj.all, features = list(B_genes),   name = "Bscore_")
obj.all <- AddModuleScore(obj.all, features = list(T_genes),   name = "Tscore_")
obj.all <- AddModuleScore(obj.all, features = list(CD4_genes), name = "CD4score_")
obj.all <- AddModuleScore(obj.all, features = list(CD8_genes), name = "CD8score_")
obj.all <- AddModuleScore(obj.all, features = list(GD_genes),  name = "GDscore_")
obj.all <- AddModuleScore(obj.all, features = list(NK_genes),  name = "NKscore_")
obj.all <- AddModuleScore(obj.all, features = list(cDC_genes), name = "cDCscore_")
obj.all <- AddModuleScore(obj.all, features = list(pDC_genes), name = "pDCscore_")
# mix——cluster的检查
suspect_clusters <- c("36", "59", "67", "73", "75")
# 阳性对照
ref_B   <- "29"   # 干净B
ref_CD4 <- "30"   # 干净CD4
ref_CD8 <- "60"   # 干净CD8
ref_GD  <- "51"   # 干净gamma-delta
ref_pDC <- "50"   # 干净pDC
ref_cDC <- "48"   # 干净cDC

clusters_to_keep <- c(
  "36", "59", "67", "73", "75",#检查对象
  "29", "30", "60", "51", "48", "50"#阳性对照对象
)

sub <- subset(obj.all, idents = clusters_to_keep)
Idents(sub) <- "seurat_clusters"
# B vs T
FeatureScatter(
  sub,
  feature1 = "Bscore_1",
  feature2 = "Tscore_1",
  group.by = "seurat_clusters"
)
# B vs CD4
FeatureScatter(
  sub,
  feature1 = "Bscore_1",
  feature2 = "CD4score_1",
  group.by = "seurat_clusters"
)
# B vs γδ
FeatureScatter(
  sub, 
  feature1 = "Bscore_1", 
  feature2 = "GDscore_1", 
  group.by = "seurat_clusters"
)
#B vs NK
FeatureScatter(
  sub, 
  feature1 = "Bscore_1", 
  feature2 = "NKscore_1", 
  group.by = "seurat_clusters"
)
# ncount和nRNA之间的区别，在参考群和怀疑群中
VlnPlot(
  obj.all,
  features = c("nFeature_RNA", "nCount_RNA"),
  group.by = "seurat_clusters",
  idents = c("36", "59", "67", "73", "75", "29", "30", "60", "51"),
  pt.size = 0
)# 36/67/73/75为异常群，59相对正常阳性对照不像是double

# ============================================================
# QC：全体细胞作为总体 violin
# 只高亮 cluster 36, 67, 73, 75
# ============================================================
library(ggplot2)
library(patchwork)
meta <- obj.all@meta.data
meta$cluster <- as.character(obj.all$seurat_clusters)
# 所有细胞放进同一个总体
meta$all_cells <- "All cells"
# 只取我们关心的4个 cluster
highlight_clusters <- c("36", "67", "73", "75")
meta.highlight <- subset(
  meta,
  cluster %in% highlight_clusters
)
# 固定legend顺序
meta.highlight$cluster <- factor(
  meta.highlight$cluster,
  levels = c("36", "67", "73", "75")
)
p.feature <- ggplot(
  meta,
  aes(x = all_cells, y = nFeature_RNA)
) +
  geom_violin(
    fill = "grey90",
    color = "black",
    trim = FALSE
  ) +
  
  # 这里只画36、67、73、75
  geom_jitter(
    data = meta.highlight,
    aes(color = cluster),
    width = 0.12,
    size = 0.9,
    alpha = 0.65
  ) +
  
  labs(
    title = "nFeature_RNA",
    x = NULL,
    y = "nFeature_RNA",
    color = "Cluster"
  ) +
  
  theme_bw(base_size = 14)
p.count <- ggplot(
  meta,
  aes(x = all_cells, y = nCount_RNA)
) +
  geom_violin(
    fill = "grey90",
    color = "black",
    trim = FALSE
  ) +
  
  # 同样只有四个cluster有点
  geom_jitter(
    data = meta.highlight,
    aes(color = cluster),
    width = 0.12,
    size = 0.9,
    alpha = 0.65
  ) +
  
  labs(
    title = "nCount_RNA",
    x = NULL,
    y = "nCount_RNA",
    color = "Cluster"
  ) +
  
  theme_bw(base_size = 14)
p.feature + p.count +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
### 这四个亚群 的 distribute全都是在小提琴图的上半极值点，怀疑为未查出的doublelet

# 最终验证
DefaultAssay(obj.all) <- "RNA"
Idents(obj.all) <- "seurat_clusters"
check_clusters <- c(
  "24", "33", "37", "43", "44", "59","36","67","73","75",
  "30",   # CD4 reference
  "60",   # CD8 reference
  "51"    # gamma-delta reference
)

check_markers <- c(
  # T lineage
  "CD3D", "CD3E", "TRAC",
  
  # CD4 / CD8
  "CD4", "CD8A", "CD8B",
  
  # gamma-delta
  "TRDC", "TRGC1", "TRGC2",
  
  # NK / cytotoxic
  "NKG7", "GNLY", "PRF1", "KLRD1",
  
  # ILC-like
  "IL7R", "KIT", "KLRB1", "NCR2", "RORC"
)

DotPlot(
  obj.all,
  features = check_markers,
  idents = check_clusters,
  group.by = "seurat_clusters",
  dot.scale = 8
) +
  RotatedAxis()

## Cluster 相对 确认
# 24	Unknown / Others	几乎没有形成完整的 T、γδ、NK 或 ILC program；CD4/IL7R只有很弱信号
# 59	CD4 T	CD3D/CD3E/TRAC 明确，CD4 有，CD8/γδ/cytotoxic program基本没有；还有一点 IL7R
# 33	ILC	CD3 program 很弱；IL7R + KIT + KLRB1 很突出，同时 NCR2/RORC 虽比例不高但相对增强，整体最像 ILC
# 37	Unknown（γδ/ILC-like）	TRDC 很强，但同时 IL7R/KIT/KLRB1 又很像 ILC；两套证据冲突，没必要硬猜
# 43	γδ T / CD3_GD	TRDC 很强，并且有 CD3E，同时 NKG7/GNLY/PRF1/KLRD1 是强 cytotoxic program；更像 cytotoxic γδ T，而不是普通 NK
# 44	γδ T / CD3_GD	和 43 基本一样：TRDC + CD3E 加很强的 NK/cytotoxic program


Idents(obj.all) <- "seurat_clusters"
clusters_keep <- c("29", "51", "67", "73")
cells_keep <- WhichCells(obj.all, idents = clusters_keep)
meta4 <- obj.all@meta.data[cells_keep, ]
meta4$cluster <- as.character(Idents(obj.all)[cells_keep])
# 只保留这几个分数和cluster
plot.df <- data.frame(
  cluster = meta4$cluster,
  Bscore  = meta4$Bscore_1,
  GDscore = meta4$GDscore_1,
  NKscore = meta4$NKscore_1
)
ggplot(plot.df, aes(x = Bscore, y = GDscore)) +
  geom_point(size = 0.8, alpha = 0.7) +
  facet_wrap(~ cluster, nrow = 2) +
  labs(
    title = "B score vs GD score: clusters 29, 51, 67, 73",
    x = "Bscore_1",
    y = "GDscore_1"
  ) +
  theme_bw()
ggplot(plot.df, aes(x = Bscore, y = NKscore)) +
  geom_point(size = 0.8, alpha = 0.7) +
  facet_wrap(~ cluster, nrow = 2) +
  labs(
    title = "B score vs NK/cytotoxic score: clusters 29, 51, 67, 73",
    x = "Bscore_1",
    y = "NKscore_1"
  ) +
  theme_bw()

### 将怀疑的亚群投射到UMAP上
# 1. 设 identity
Idents(obj.all) <- "seurat_clusters"
# 2. 你关心的 cluster
suspect_clusters <- c("24", "33", "36", "37", "43", "44", "59", "67", "73", "75")
# 3. 取 WNN UMAP 坐标
umap.df <- as.data.frame(Embeddings(obj.all, "wnn.umap"))
umap.df$cluster <- as.character(Idents(obj.all))
umap.df$cell <- rownames(umap.df)
# 4. 建立分组：suspect cluster 保留原编号，其余标成 Other
umap.df$plot_group <- ifelse(
  umap.df$cluster %in% suspect_clusters,
  umap.df$cluster,
  "Other"
)
# 5. 固定显示顺序
umap.df$plot_group <- factor(
  umap.df$plot_group,
  levels = c("Other", suspect_clusters)
)
ggplot(umap.df, aes(x = wnnUMAP_1, y = wnnUMAP_2)) +
  geom_point(
    data = subset(umap.df, plot_group == "Other"),
    color = "grey85",
    size = 0.3,
    alpha = 0.5
  ) +
  geom_point(
    data = subset(umap.df, plot_group != "Other"),
    aes(color = plot_group),
    size = 1.5,
    alpha = 0.95
  ) +
  theme_bw(base_size = 14) +
  labs(
    title = "Suspect clusters projected onto WNN UMAP",
    x = "wnnUMAP_1",
    y = "wnnUMAP_2",
    color = "Cluster"
  ) +
  coord_equal()

# Cluster	最终建议注释	置信度	判决依据
# 24	CD4	低–中	RNA 有弱但一致的 T/CD4 倾向；UMAP 位于主 T-cell 区域附近；没有更强的 B、NK、DC 或 γδ 证据。属于保守归入 CD4   直接给unkown也说得过去
# 33	ILC	中高	RNA 上 IL7R / KIT / KLRB1 明显，并有 NCR2 / RORC 支持；CD3 program 弱；UMAP 位于 innate arm 的末端位置，和作者 ILC 拓扑相符
# **37	ILC	中低	UMAP 紧邻 33，处于同一 innate terminal region；RNA 有明显 ILC-like program。虽然 TRDC 较强、存在冲突，因此低于 33 的置信度
# 43	NK	中高	RNA NKG7 / GNLY / PRF1 / KLRD1 强；ADT 有 CD56 支持；UMAP 位于 ILC 向主淋巴群连接的 NK-like bridge 区域
# 44	NK	中高	与 43 高度相似：强 cytotoxic/NK program，ADT CD56 支持，UMAP 与 43 相邻并位于同一 NK-like bridge
# 59	CD4	高	RNA CD3D / CD3E / TRAC + CD4 一致，CD8/γδ/cytotoxic program 不强；UMAP 也位于 T-cell 主区
# 36	Excluded_mixed	高	ADT 同时有 B 和 T signals；RNA 又表现 T-like；nFeature_RNA / nCount_RNA 整体偏高，且 marker identity 冲突，不适合作为正常 B/T 亚群保留
# 67	Excluded_mixed	高	ADT CD19 + IgD 很像 B，但同时 CD8 明显；RNA 有强 CD8-like/T-cell program；QC 整体偏高，支持 mixed/doublet-enriched
# 73	Excluded_mixed / Unknown	高	B、cytotoxic/innate signals 同时存在；单细胞分布非常散；QC 偏高；不同证据无法形成稳定单一 lineage
# 75	Unknown / Excluded	高	ADT 与 RNA 均缺乏完整、稳定的 lineage signature；QC 异常且分布散，无法可靠归入任何 major population



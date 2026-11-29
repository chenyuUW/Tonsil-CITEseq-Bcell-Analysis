# 04_global_lineage_marker_review.R
# Purpose: ADT/RNA markers and cluster expression export
# Source: 2nd test(1).R; original lines 365–660; adapted lines 369–664.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

## 群落前瞻
DefaultAssay(obj.all) <- "RNA"

FeaturePlot(
  obj.all,
  reduction = "wnn.umap",
  features = c(
    "CD3D",
    "CD4",
    "CD8A",
    "MS4A1",
    "NKG7",
    "LYZ"
  ),
  ncol = 3
)

DotPlot(
  obj.all,
  features = c(
    "CD3D", "CD4", "CD8A",
    "MS4A1", "CD79A",
    "NKG7",
    "LYZ", "FCER1A",
    "GZMB"
  )
) + RotatedAxis()

DefaultAssay(obj.all) <- "ADT"

FeaturePlot(
  obj.all,
  reduction = "wnn.umap",
  features = c(
    "Hu.CD3-UCHT1",
    "Hu.CD4-RPA.T4",
    "Hu.CD8",
    "Hu.CD19",
    "Hu.CD56",
    "Hu.CD11c"
  ),
  ncol = 3
)

# 模仿文章，以ADT为主的亚群注释
#主要依赖 ADT 表面蛋白 marker 来判断这些 cluster 属于哪类免疫细胞；
#对于 ADT 不够区分的群体，再用 RNA marker 做补充。最后把 79 个 cluster 手工映射成 13 个 major cell populations。
DefaultAssay(obj.all) <- "ADT" 
#把 obj.all 这个 Seurat 对象当前的“细胞身份标签（identity）”设置成 seurat_clusters 这一列。
Idents(obj.all) <- "seurat_clusters"
head(obj.all@meta.data)
#extended fig1 - 作者给出的表面marker列表
author_adt_markers <- c(
  # B cells
  "Hu.CD19",
  "Hu.IgD",
  "Hu.CD27",
  "Hu.CD38-HIT2",
  
  # T cells
  "Hu.CD3-UCHT1",
  "Hu.CD4-RPA.T4",
  "Hu.CD8",
  
  # pDC
  "Hu.CD123",
  
  # cDC
  "Hu.CD11c",
  
  # NK
  "Hu.CD56",
  
  # gamma-delta T
  "Hu.TCR.Vd2"
)

# 作者给出的 ADT marker 名字，哪些真的存在于你这个 Seurat 对象的 ADT assay 里
author_adt_markers %in% rownames(obj.all[["ADT"]])
author_adt_markers[
  author_adt_markers %in% rownames(obj.all[["ADT"]])
]
author_adt_markers[
  !author_adt_markers %in% rownames(obj.all[["ADT"]])
]


# 把 0–78 号 cluster 分成 4 批，画作者 ADT markers 的 DotPlot
#点的大小 = 有多少细胞表达这个 marker
#点的颜色 = 这些细胞所在 cluster 的平均表达量有多高
# 颜色真正表达的是：这个 cluster 对于“这个 marker”而言，相对于其他 cluster 是高还是低。
# 理想条件：正确 marker 大且蓝，同时互斥 lineage marker 小且灰。
# 比如真正漂亮的 CD8 cluster 应该是：CD3 大蓝 + CD8 大蓝 + CD4低 + CD19低。
DotPlot(
  obj.all,
  features = author_adt_markers,
  idents = as.character(0:19),
  group.by = "seurat_clusters",
  dot.scale = 6
) + RotatedAxis()

DotPlot(
  obj.all,
  features = author_adt_markers,
  idents = as.character(20:39),
  group.by = "seurat_clusters",
  dot.scale = 6
) + RotatedAxis()

DotPlot(
  obj.all,
  features = author_adt_markers,
  idents = as.character(40:59),
  group.by = "seurat_clusters",
  dot.scale = 6
) + RotatedAxis()

DotPlot(
  obj.all,
  features = author_adt_markers,
  idents = as.character(60:78),
  group.by = "seurat_clusters",
  dot.scale = 6
) + RotatedAxis()
# ==========================================================================================================================
#粗略分类：B / CD4 T / CD8 T / γδ T / 其他CD3⁺ T / NK-like / cDC-like / pDC-like / 暂时不知道
#B cell
#共同特点是 CD19明显，同时 CD3/CD4/CD8 不形成典型 T-cell pattern。
#IgD/CD27/CD38现在只作为辅助，不拿它们分 B 亚型。整体高信心
#0, 2, 7, 9, 15, 16, 19, 23, 29, 31, 35, 36, 38, 39, 42, 55, 57, 61, 66, 67, 76
#CD4 T
#基本模式是 CD3⁺ CD4⁺，CD8低。其中很多非常漂亮
#而10、11、28、59、70这种之后 RNA 复核
#1, 3, 4, 5, 6, 10, 11, 12, 14, 17, 20, 21, 25, 27, 28, 30, 32, 34, 40, 45, 47, 49, 52, 54, 56, 59, 62, 63, 65, 70, 72, 78
#CD8 T
#基本是 CD3⁺ CD8⁺，CD4低。8、13、22、58、77尤其干净。整体 高信心
#8, 13, 18, 22, 46, 58, 60, 64, 68, 77


#γδ T candidate
#CD3⁺，同时 TCRVδ2非常突出。这是 ADT 上目前最漂亮的 γδ T candidate
#51
#CD8 / γδ T 边界
#CD8特别高，但 TCRVδ2也特别高。不能仅凭 ADT决定是 conventional CD8 还是 CD8⁺ γδ T，必须看 TRDC/TRGC1/TRGC2
#26
#other CD3⁺ T / DN candidate
#有 T-cell/CD3 evidence，但 CD4、CD8都不形成清楚的 conventional pattern。53最像 CD3_DN；41、71需要 RNA 继续查
#41, 53, 71
#NK / ILC-like
#共同特点是 CD56高、CD3低。所以“innate lymphoid”方向很稳；但 ADT本身无法可靠区分 NK 和 ILC
#33, 37, 43, 44
#cDC-like
#CD11c非常突出，同时缺乏明确的 CD3/CD19 lineage pattern。ADT上很像 cDC，但最好 RNA 用 FCER1A/CD1C/LYZ确认
#48
#pDC-like
#CD123非常突出，同时 CD3/CD19不形成典型 T/B phenotype。50、74都很像 pDC
#50, 74
#暂不命名 / mixed
#ADT pattern 不够干净或者出现相互矛盾的 lineage signals。
#24, 69, 73, 75

# ============================================================
# 全部 0-78 cluster：RNA lineage validation summary
# ============================================================
DefaultAssay(obj.all) <- "RNA"
Idents(obj.all) <- "seurat_clusters"

rna_lineage_markers <- c(
  # T lineage
  "CD3D", "CD3E", "TRAC",
  "CD4", "CD8A", "CD8B",
  # gamma-delta T
  "TRDC", "TRGC1", "TRGC2",
  # B lineage
  "MS4A1", "CD79A", "CD74",
  # NK
  "NKG7", "GNLY", "PRF1", "KLRD1",
  # ILC
  "IL7R", "KIT", "KLRB1", "NCR2", "RORC",
  # cDC
  "LYZ", "FCER1A", "CD1C",
  # pDC
  "GZMB", "JCHAIN", "IL3RA", "CLEC4C"
)
# 平均表达
rna.avg <- AverageExpression(
  obj.all,
  assays = "RNA",
  features = rna_lineage_markers,
  group.by = "seurat_clusters",
  slot = "data"
)$RNA

rna.avg.df <- as.data.frame(t(rna.avg))
rna.avg.df$cluster <- rownames(rna.avg.df)

# 排成0-78
rna.avg.df$cluster_num <- as.numeric(rna.avg.df$cluster)
rna.avg.df <- rna.avg.df[
  order(rna.avg.df$cluster_num),
]
rna.avg.df$cluster_num <- NULL

write.csv(
  rna.avg.df,
  "results/all_clusters_RNA_lineage_validation.csv",
  row.names = FALSE
)

#上述ADT不确定亚群的检测
uncertain_clusters <- c(
  "10","11",
  "18",
  "24",
  "26","28",
  "33","37",
  "41","43","44",
  "46","48","50","51","53",
  "59","60","64","68",
  "69","70","71","73","74","75"
)
DefaultAssay(obj.all) <- "RNA"
Idents(obj.all) <- "seurat_clusters"

DotPlot(
  obj.all,
  features = c(
    # T
    "CD3D","CD3E","TRAC",
    "CD4","CD8A","CD8B",
    
    # gamma-delta
    "TRDC","TRGC1","TRGC2",
    
    # B
    "MS4A1","CD79A","CD74",
    
    # NK
    "NKG7","GNLY","PRF1","KLRD1",
    
    # ILC
    "IL7R","KIT","KLRB1","NCR2","RORC",
    
    # cDC
    "LYZ","FCER1A","CD1C",
    
    # pDC
    "GZMB","JCHAIN","IL3RA","CLEC4C"
  ),
  idents = uncertain_clusters,
  dot.scale = 8
) + RotatedAxis()

# 基本确定的大类
#B cell
# 0, 2, 7, 9, 15, 16, 19, 23, 29, 31, 35, 38, 39, 42, 55, 57, 61, 66, 76
# ADT 的 CD19 与 RNA 的 MS4A1/CD79A/CD74 一致。先只叫 B，不分 Naive/Mem/GC/PB
#CD4 T
# 1, 3, 4, 5, 6, 10, 11, 12, 14, 17, 20, 21, 25, 27, 28, 30, 32, 34, 40, 45, 47, 49, 52, 54, 56, 62, 63, 65, 72, 78
# ADT CD3/CD4 与 RNA CD3D/E/TRAC + CD4 基本一致
#CD8 T
# 8, 13, 18, 22, 26, 46, 58, 60, 64, 68, 77
# ADT + RNA CD8A/CD8B 支持。26 已从 CD8/γδ 边界改判为 CD8
#γδ T
# 51
# 最干净：ADT TCRVδ2+++，RNA 又有 TRDC/TRGC，可以锁定
#γδ T，较高信心
# 41
# 原来是 other T/DN candidate；RNA 出现明确 TRDC，现在更偏 γδ T
#CD3_DN
# 53, 71
# CD3/T-cell program 明确，但 CD4/CD8 都弱；暂时可以作为 DN broad label
#cDC
# 48
# ADT CD11c + RNA LYZ/FCER1A/CD1C，现在很稳
#pDC
# 50, 74
# CD123 + GZMB/JCHAIN/IL3RA/CLEC4C，非常漂亮

# ============================================================
#无法确定的亚群
#24	CD4-like	T/CD4 有，但整体信号偏弱
#33	γδ / ILC-like	TRDC 很明显，但 ILC markers 也非常明显
#37	γδ / innate-like	γδ证据强，但 innate phenotype 也强
#43	cytotoxic γδ-like	NK program 极强，同时有 TRDC/CD3
#44	cytotoxic γδ-like	NK program 极强，同时有 TRDC/CD3

#36	B/T mixed	B 和 CD4 T 两套完整 program 同时存在
#59	B/CD4 mixed	同样是 B + T，很像 doublet/混合 cluster
#67	B/CD8/NK mixed	三套信号撞在一起
#69	cytotoxic T	CD8 vs γδ 还需要解决
#70	ambiguous T	CD4/CD8 都有
#73	B/γδ-cytotoxic mixed	B program 极强，同时又有 TRDC/GNLY
#75	Unknown	到现在仍然没有一个完整、干净的 lineage program

#

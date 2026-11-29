# 09_exploratory_Bcell_selection_PCA.R
# Purpose: Candidate mixed clusters and PCA QC
# Source: 2nd test(1).R; original lines 1618–1980; adapted lines 1622–1984.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

## B细胞提取与重聚类
Assays(obj.all)
# 调出全部 ADT marker 名称
adt_markers <- rownames(obj.all[["ADT"]])
length(adt_markers)   # 应该大约 138
adt_markers
###candidate marker
#Naive / memory / switched-state 相关：IgD、IgM、CD27、CD21、CD22、CD24
#GC / activated 相关：CD38、CD95、CD69、CD71、CD83、CD86、HLA-DR、CD40
#activated/atypical-like B 相关：CD11c、CD39、CD21、CD27、CX3CR1
#PB/terminal differentiation 辅助：CD27、CD38、CD19、CD20
#另外还有 CD44、CD45RA/RO、CD62L、CD73、CD79b、CD81 等等

#先建立两个 B-cell 对象，而不是直接把 PB 永久删掉
## B_core = NBC + MBC + GC + activated B 等非 PB B cells
## 同时做B_all = B_core + PB/Plasma 做 sensitivity analysis
#PB 的 transcriptome 太特殊了。它们经常被 IGHG、IGHA、IGKC、JCHAIN、MZB1、SEC11C、XBP1 之类的分泌/免疫球蛋白程序占满。
### NBC + MBC + GC B + activated B + PB 全扔进去重新 PCA / neighbors / clustering，最大的 variation 很可能首先变成：“你是不是 plasmablast？”
## 在 B-cell subset 里从头重新计算所有 reduction。

## 先把 B cells 全部抓出来，暂时保留 PB
colnames(obj.all@meta.data)
table(obj.all$major_celltype)
table(
  obj.all$seurat_clusters[obj.all$major_celltype == "Others"]
)
other_ids <- c(36, 67, 73, 75)
DefaultAssay(obj.all) <- "ADT"

DotPlot(
  obj.all,
  features = c(
    "Hu.CD19",
    "Hu.CD20-2H7",
    "Hu.CD21",
    "Hu.CD22",
    "Hu.CD79b"
  ),
  idents = other_ids
) +
  RotatedAxis()
DefaultAssay(obj.all) <- "RNA"

DotPlot(
  obj.all,
  features = c(
    "CD79A",
    "MS4A1",
    "CD37",
    "CD74",
    "CD19"
  ),
  idents = other_ids
) +
  RotatedAxis()
Reductions(obj.all)
Idents(obj.all) <- "seurat_clusters"

cells_36 <- WhichCells(obj.all, idents = "36")
cells_67 <- WhichCells(obj.all, idents = "67")
cells_73 <- WhichCells(obj.all, idents = "73")

DimPlot(
  obj.all,
  reduction = "wnn.umap",
  cells.highlight = list(
    Cluster36 = cells_36,
    Cluster67 = cells_67,
    Cluster73 = cells_73
  ),
  cols.highlight = c(
    "Cluster36" = "red",
    "Cluster67" = "blue",
    "Cluster73" = "green"
  ),
  cols = "grey85",
  pt.size = 0.2
)
### 36,67,73,投射在原UMAP中投射到了GC_B和MEM&NAIVE中，因此纳入已被注释好的B细胞中

FeaturePlot(
  obj.all,
  features = c(
    "CD79A",
    "MS4A1",
    "NKG7",
    "GNLY"
  ),
  reduction = "wnn.umap",
  cells = WhichCells(obj.all, idents = "73"),
  ncol = 2
)
table(
  obj.all$major_celltype[obj.all$seurat_clusters == 73]
)
c73 <- subset(
  obj.all,
  subset = seurat_clusters == 73
)

table(c73$major_celltype)
DefaultAssay(c73) <- "RNA"

DotPlot(
  c73,
  features = c(
    "CD79A", "MS4A1", "CD19",
    "NKG7", "GNLY", "KLRD1",
    "TRAC", "CD3D"
  ),
  group.by = "major_celltype"
) +
  RotatedAxis()
DefaultAssay(c73) <- "ADT"

DotPlot(
  c73,
  features = c(
    "Hu.CD19",
    "Hu.CD20-2H7",
    "Hu.CD22",
    "Hu.CD79b",
    "Hu.CD56",
    "Hu.CD16",
    "Hu.CD94",
    "Hu.CD335"
  ),
  group.by = "major_celltype"
) +
  RotatedAxis()
aggregate(
  cbind(
    nCount_RNA,
    nFeature_RNA,
    nCount_ADT,
    nFeature_ADT
  ) ~ major_celltype,
  data = c73@meta.data,
  FUN = median
)


DefaultAssay(c73) <- "RNA"

rna_counts <- GetAssayData(
  c73,
  assay = "RNA",
  slot = "counts"
)

c73$B_RNA <- (
  rna_counts["MS4A1", ] > 0 |
    rna_counts["CD79A", ] > 0
)

c73$NK_RNA <- (
  rna_counts["GNLY", ] > 0 |
    rna_counts["NKG7", ] > 0
)

table(
  B_RNA = c73$B_RNA,
  NK_RNA = c73$NK_RNA
)

prop.table(
  table(
    B_RNA = c73$B_RNA,
    NK_RNA = c73$NK_RNA
  )
)
c73$RNA_state <- "Neither"

c73$RNA_state[c73$B_RNA & !c73$NK_RNA] <- "B_only"
c73$RNA_state[!c73$B_RNA & c73$NK_RNA] <- "NK_only"
c73$RNA_state[c73$B_RNA & c73$NK_RNA] <- "B_NK_double"

DimPlot(
  c73,
  reduction = "wnn.umap",
  group.by = "RNA_state",
  pt.size = 1
)

VlnPlot(
  obj.all,
  features = c("nCount_RNA", "nFeature_RNA"),
  idents = c("73", "36", "你的正常NKcluster"),
  ncol = 2,
  pt.size = 0.2
)
## 73亚群定性：B/γδ-cytotoxic mixed


#提取所有B潜在的B细胞，包括潜在的36/67亚群
b_clusters <- c(
  0, 2, 9, 29, 31, 35, 76,     # B_Naive
  7, 16, 19,                     # B_Mem
  15, 23, 39, 42, 55, 57, 61,   # B_GC
  38, 66,                        # B_PB
  36, 67                         # additional B-lineage
)

b_clusters <- sort(unique(b_clusters))

b_clusters
b.all <- subset(
  obj.all,
  subset = seurat_clusters %in% b_clusters
)

ncol(b.all)
table(b.all$seurat_clusters)
table(b.all$major_celltype)

# 在 B-cell subset 内重新做 RNA preprocessing
## 重新 NormalizeData → 重新 FindVariableFeatures → 得到 B-cell-specific HVGs → 从这些 HVGs 中排除 AICDA → ScaleData → PCA，并没有在全局分析里统一删 IG genes
DefaultAssay(b.all) <- "RNA"
### 从这里开始把新分析产生的 reduction / graph 全部改成带 .B 的名字，免得和原来全细胞对象里的 PCA/WNN 搞混
b.all <- NormalizeData(
  b.all,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

b.all <- FindVariableFeatures(
  b.all,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)

#把AICDA从用于OCA降维的PCA高边基因中剔除
pca_features <- setdiff(
  VariableFeatures(b.all),
  "AICDA"
)

b.all <- ScaleData(
  b.all,
  features = pca_features,
  verbose = FALSE
)

b.all <- RunPCA(
  b.all,
  features = pca_features,
  npcs = 50,
  reduction.name = "pca.B",
  reduction.key = "BPC_",
  verbose = FALSE
)

#确认 AICDA 的状态：
"AICDA" %in% VariableFeatures(b.all) #TRUE AICDA 的确是 B-cell-specific HVG，
"AICDA" %in% pca_features #FALSE  但没有参与 PCA / clustering。

## 重新统计 IG HVG
vf <- VariableFeatures(b.all)

ig_vf <- grep(
  "^IG[HKL]",
  vf,
  value = TRUE
)

length(ig_vf)
length(ig_vf) / length(vf)

ig_vf

ElbowPlot(
  b.all,
  reduction = "pca.B",
  ndims = 50
)
print(
  b.all[["pca.B"]],
  dims = 1:10,
  nfeatures = 20
)
VizDimLoadings(
  b.all,
  dims = 1:6,
  nfeatures = 20,
  reduction = "pca.B"
)

#再定量检查 IG 有没有“霸占 PCA”
pca_loadings <- Loadings(
  b.all,
  reduction = "pca.B"
)

pc_ig_check <- do.call(
  rbind,
  lapply(1:20, function(i) {
    
    top_genes <- names(
      sort(
        abs(pca_loadings[, i]),
        decreasing = TRUE
      )[1:20]
    )
    
    data.frame(
      PC = i,
      IG_n = sum(grepl("^IG[HKL]", top_genes)),
      top_genes = paste(top_genes, collapse = ", ")
    )
  })
)

pc_ig_check


pca_embed <- Embeddings(b.all, reduction = "pca.B")

b.all$BPC1  <- pca_embed[, "BPC_1"]
b.all$BPC2  <- pca_embed[, "BPC_2"]
b.all$BPC3  <- pca_embed[, "BPC_3"]
b.all$BPC10 <- pca_embed[, "BPC_10"]
b.all$BPC15 <- pca_embed[, "BPC_15"]
b.all$BPC16 <- pca_embed[, "BPC_16"]

pc_by_cluster <- b.all@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    n = n(),
    PC2  = median(BPC2),
    PC3  = median(BPC3),
    PC10 = median(BPC10),
    PC15 = median(BPC15),
    PC16 = median(BPC16),
    .groups = "drop"
  )

pc_by_cluster

VlnPlot(
  b.all,
  features = c(
    "BPC2",
    "BPC3",
    "BPC10",
    "BPC15",
    "BPC16"
  ),
  group.by = "seurat_clusters",
  pt.size = 0,
  ncol = 1
)
### 初始的 B-cell PCA 显示，部分主成分明显受到了非 B-lineage 转录程序的影响。
## PC2 的负向 loading 里有 CD3D, CD3E, CD2, BCL11B, CD247, CD3G, LAT, ITK, CD7, CD28, CD4，明显是 T-cell program。
## PC10、PC15、PC16 里出现了 CD8A, CD8B, NKG7, CCL5, GZMK, CTSW 等，明显偏 CD8/NK/cytotoxic program。
## PC3 属于中度危险，但不是“纯 T-cell PC”。它的主要负向结构其实是 proliferation/cell-cycle：MKI67, TOP2A, AURKB, TYMS, UBE2C, CCNA2, CDK1...，只是混进了 CD3D, CD3E, CD2, CD3G。所以它更像“cycling axis + T-cell contamination”，不能和 PC2 一样处理。
#还有一个我会留意但暂时不判死刑的是 PC19，因为出现了 CD1C, S100A4, ITGAX 等比较可疑的 lineage/state signal，不过这几个在某些 activated/atypical B-cell 状态里也可能出现，不能只凭这几个基因就说是污染。

# 进一步查看各原始 cluster 的 PC score 后发现，36 和 67 在这些非 B-lineage 相关 PC 上呈现明显的极端分布。
# 其中 36 主要偏向 PC2 的 T-cell program，而 67 在 PC2 以及 PC10/15/16 的 CD8/NK-associated program 上尤为突出。



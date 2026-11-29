# 10_primary_Bcell_selection_PCA.R
# Purpose: Select 19 original clusters and recalculate PCA
# Source: 2nd test(1).R; original lines 1981–2275; adapted lines 1985–2279.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Primary B-cell analysis
# 只使用原始 annotation 中确定的 B-cell clusters
b_clusters <- c(
  0, 2, 9, 29, 31, 35, 76,      # B_Naive
  7, 16, 19,                      # B_Mem
  15, 23, 39, 42, 55, 57, 61,    # B_GC
  38, 66                          # B_PB
)
b_clusters <- sort(unique(b_clusters))
# 提取 B cells
b.all <- subset(
  obj.all,
  subset = seurat_clusters %in% b_clusters
)
# 保存原始 global cluster，后面重新聚类时不丢
b.all$global_cluster <- b.all$seurat_clusters

ncol(b.all)
table(b.all$global_cluster)
table(b.all$major_celltype)

# RNA preprocessing within B-cell subset
DefaultAssay(b.all) <- "RNA"

b.all <- NormalizeData(
  b.all,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

# 重新寻找 B-cell-specific HVGs
b.all <- FindVariableFeatures(
  b.all,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)

# AICDA 保留在对象中，
# 但不允许参与 PCA / downstream clustering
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

# Check AICDA status
"AICDA" %in% VariableFeatures(b.all)
# ideally TRUE

"AICDA" %in% pca_features
# should be FALSE

# Check immunoglobulin genes among HVGs
vf <- VariableFeatures(b.all)

ig_vf <- grep(
  "^IG[HKL]",
  vf,
  value = TRUE
)

length(ig_vf)
length(ig_vf) / length(vf)
ig_vf

# PCA QC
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

# Quantify IG contribution to PCs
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

# 36/67 不是唯一的 non-B signal 来源。把它们删掉以后，CD8/NK contamination 明显减少，但 canonical B-cell pool 内部仍存在一个明显的 T-cell transcriptional component，主要表现为 PC3/PC4。
pca_embed <- Embeddings(b.all, reduction = "pca.B")

b.all$BPC3 <- pca_embed[, "BPC_3"]
b.all$BPC4 <- pca_embed[, "BPC_4"]
b.all$BPC6 <- pca_embed[, "BPC_6"]

library(dplyr)

pc_by_cluster <- b.all@meta.data %>%
  group_by(global_cluster) %>%
  summarise(
    n = n(),
    PC3 = median(BPC3),
    PC4 = median(BPC4),
    PC6 = median(BPC6),
    .groups = "drop"
  )

pc_by_cluster

## PC3 的 T signal 到底来自哪些细胞
# ============================================================
# Step 1. 保存 PC3 score
# ============================================================

pca_embed <- Embeddings(
  b.all,
  reduction = "pca.B"
)

b.all$BPC3 <- pca_embed[, "BPC_3"]


# ============================================================
# Step 2. 根据 PC3 positive loading 建一个 T-cell score
# 不用 AddModuleScore，直接计算这些基因的平均 normalized expression
# ============================================================

t_pc3_genes <- c(
  "FYB1",
  "CD3D",
  "CD3E",
  "CD2",
  "ICOS",
  "BCL11B",
  "IL32",
  "CD3G",
  "CD247",
  "IL7R",
  "CD7",
  "CD28",
  "LAT",
  "ITK",
  "TCF7",
  "THEMIS",
  "CD4",
  "GIMAP7",
  "PRKCH"
)

# 只保留对象中实际存在的基因
t_pc3_genes <- intersect(
  t_pc3_genes,
  rownames(b.all[["RNA"]])
)

t_pc3_genes


# normalized RNA matrix
rna_data <- GetAssayData(
  b.all,
  assay = "RNA",
  slot = "data"
)

# 每个细胞的 T-cell program score
b.all$T_PC3_score <- Matrix::colMeans(
  rna_data[t_pc3_genes, , drop = FALSE]
)

library(dplyr)

pc3_by_cluster <- b.all@meta.data %>%
  group_by(global_cluster) %>%
  summarise(
    n = n(),
    median_PC3 = median(BPC3),
    median_T_PC3_score = median(T_PC3_score),
    mean_T_PC3_score = mean(T_PC3_score),
    .groups = "drop"
  ) %>%
  arrange(desc(median_PC3))

pc3_by_cluster

FeatureScatter(
  b.all,
  feature1 = "BPC3",
  feature2 = "T_PC3_score"
)

cor(
  b.all$BPC3,
  b.all$T_PC3_score,
  method = "spearman"
)

pb_check <- subset(
  b.all,
  subset = global_cluster %in% c(38, 66)
)

VlnPlot(
  pb_check,
  features = c(
    "BPC3",
    "T_PC3_score"
  ),
  group.by = "global_cluster",
  pt.size = 0
)


DefaultAssay(pb_check) <- "RNA"

VlnPlot(
  pb_check,
  features = c(
    # T-cell markers
    "CD3D",
    "CD3E",
    "CD2",
    "CD247",
    
    # B / PB markers
    "CD79A",
    "MZB1",
    "PRDM1",
    "JCHAIN",
    "XBP1"
  ),
  group.by = "global_cluster",
  pt.size = 0,
  ncol = 3
)


c38_meta <- b.all@meta.data %>%
  dplyr::filter(global_cluster == 38)

cor(
  c38_meta$BPC3,
  c38_meta$T_PC3_score,
  method = "spearman"
)
c66_meta <- b.all@meta.data %>%
  dplyr::filter(global_cluster == 66)

cor(
  c66_meta$BPC3,
  c66_meta$T_PC3_score,
  method = "spearman"
)
## cluster 38 的高 PC3 很大程度来自它缺失 PC3 negative 端的 naïve/GC B-cell program，而不是因为它本身变成了 T-like cells。


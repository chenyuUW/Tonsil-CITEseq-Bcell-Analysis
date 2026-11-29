# 11_Bcell_Harmony_ADT_WNN.R
# Purpose: B-cell Harmony, ADT PCA and WNN
# Source: 2nd test(1).R; original lines 2276–2467; adapted lines 2280–2472.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# ============================================================
# Step 1. Harmony on B-cell RNA PCA
# ============================================================

library(harmony)

DefaultAssay(b.all) <- "RNA"

b.all <- RunHarmony(
  object = b.all,
  group.by.vars = "patient",
  reduction = "pca.B",
  reduction.save = "harmony.B",
  verbose = FALSE
)

# 确认新的 reduction 存在
Reductions(b.all)

#看 Harmony embedding 有没有明显异常
DimPlot(
  b.all,
  reduction = "harmony.B",
  group.by = "patient"
)

DimPlot(
  b.all,
  reduction = "harmony.B",
  group.by = "condition"
)
## harmony显示patient和condition正常混合

# Step 2. ADT preprocessing within B-cell subset
DefaultAssay(b.all) <- "ADT"

b.all <- NormalizeData(
  b.all,
  normalization.method = "CLR",
  margin = 2,
  verbose = FALSE
)

# 所有 ADT features 都保留
adt_features <- rownames(b.all[["ADT"]])

b.all <- ScaleData(
  b.all,
  features = adt_features,
  verbose = FALSE
)

b.all <- RunPCA(
  b.all,
  assay = "ADT",
  features = adt_features,
  npcs = 30,
  reduction.name = "apca.B",
  reduction.key = "BAPC_",
  verbose = FALSE
)

# 看看 ADT PCA：
ElbowPlot(
  b.all,
  reduction = "apca.B",
  ndims = 30
)

print(
  b.all[["apca.B"]],
  dims = 1:10,
  nfeatures = 15
)

rna_dims <- 1:25
adt_dims <- 1:15

#WNN：
b.all <- FindMultiModalNeighbors(
  b.all,
  reduction.list = list(
    "harmony.B",
    "apca.B"
  ),
  dims.list = list(
    rna_dims,
    adt_dims
  ),
  weighted.nn.name = "weighted.nn.B",
  knn.graph.name = "wknn.B",
  snn.graph.name = "wsnn.B",
  modality.weight.name = "RNA.weight.B"
)
#可视化展示
b.all <- RunUMAP(
  b.all,
  nn.name = "weighted.nn.B",
  reduction.name = "wnn.umap.B",
  reduction.key = "BwnnUMAP_",
  seed.use = 1234
)

DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "major_celltype",
  label = TRUE,
  repel = TRUE
)
DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "global_cluster",
  label = TRUE,
  repel = TRUE
)

DefaultAssay(b.all) <- "RNA"

FeaturePlot(
  b.all,
  features = "AICDA",
  reduction = "wnn.umap.B",
  order = TRUE,
  pt.size = 0.3,
  min.cutoff = "q5",
  max.cutoff = "q95"
)
p1 <- DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "major_celltype",
  label = TRUE,
  repel = TRUE
)

p2 <- FeaturePlot(
  b.all,
  features = "AICDA",
  reduction = "wnn.umap.B",
  order = TRUE,
  pt.size = 0.3
)

p1 + p2


#####定量
DefaultAssay(b.all) <- "RNA"

rna_data <- GetAssayData(
  b.all,
  assay = "RNA",
  slot = "data"
)

b.all$AICDA_expr <- rna_data["AICDA", ]
b.all$AICDA_pos  <- b.all$AICDA_expr > 0

library(dplyr)

aicda_old_annotation <- b.all@meta.data %>%
  group_by(major_celltype) %>%
  summarise(
    n = n(),
    AICDA_pos_n = sum(AICDA_pos),
    AICDA_pos_fraction = mean(AICDA_pos),
    mean_AICDA = mean(AICDA_expr),
    median_AICDA = median(AICDA_expr),
    .groups = "drop"
  )

aicda_old_annotation
VlnPlot(
  b.all,
  features = "AICDA",
  group.by = "major_celltype",
  pt.size = 0
)
DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "patient"
)
DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "condition"
)
# Historical interactive reload; intentionally disabled to preserve current b.all.
# load("checkpoints/SLO_analysis_complete.RData")


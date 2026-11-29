# 03_global_RNA_ADT_WNN.R
# Purpose: RNA/ADT PCA, Harmony, WNN, clustering and UMAP
# Source: 2nd test(1).R; original lines 234–364; adapted lines 238–368.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# RNA聚类
DefaultAssay(obj.all) <- "RNA"

obj.all <- NormalizeData(
  obj.all,
  normalization.method = "LogNormalize"
)

obj.all <- FindVariableFeatures(
  obj.all,
  selection.method = "vst"
)

obj.all <- ScaleData(
  obj.all
)

obj.all <- RunPCA(
  obj.all,
  npcs = 50
)
## 为何要进行harmony？
#DimPlot(
# obj.all,
#  reduction = "pca",
#  group.by = "patient"
#)
#DimPlot(
#  obj.all,
#  reduction = "pca",
#  group.by = "condition"
#)
#obj.all <- RunUMAP(
#  obj.all,
#  reduction = "pca",
#  dims = 1:30,
#  reduction.name = "pca.umap",
#  reduction.key = "PCAUMAP_"
#)
#DimPlot(
#  obj.all,
#  reduction = "pca.umap",
#  group.by = "patient"
#)
obj.all
obj.all[["pca"]]
ElbowPlot(obj.all, ndims = 50)

# Harmony算法消除批次效应
obj.all <- RunHarmony(
  object = obj.all,
  group.by.vars = "patient",
  reduction.use = "pca"
)
Reductions(obj.all)
names(obj.all@reductions)
obj.all[["harmony"]]
dim(Embeddings(obj.all, "harmony"))


# 蛋白marker部分
DefaultAssay(obj.all) <- "ADT"

obj.all <- NormalizeData(
  obj.all,
  normalization.method = "CLR",
  margin = 2
)

obj.all <- ScaleData(
  obj.all,
  features = rownames(obj.all[["ADT"]])
)

obj.all <- RunPCA(
  obj.all,
  assay = "ADT",
  features = rownames(obj.all[["ADT"]]),
  npcs = 30,
  reduction.name = "apca"
)


obj.all[["apca"]]

ncol(
  Embeddings(
    obj.all,
    reduction = "apca"
  )
)

# WNN
obj.all <- FindMultiModalNeighbors(
  obj.all,
  reduction.list = list("harmony", "apca"),
  dims.list = list(1:50, 1:30)
)
names(obj.all@graphs)
obj.all[["weighted.nn"]]

#聚类
obj.all <- FindClusters(
  obj.all,
  graph.name = "wsnn",
  algorithm = 3,
  resolution = 4
)
length(unique(obj.all$seurat_clusters))
table(obj.all$seurat_clusters)


obj.all <- RunUMAP(
  obj.all,
  nn.name = "weighted.nn",
  reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_",
  seed.use = 1234
)

DimPlot(
  obj.all,
  reduction = "wnn.umap",
  group.by = "seurat_clusters",
  label = TRUE,
  repel = TRUE
)





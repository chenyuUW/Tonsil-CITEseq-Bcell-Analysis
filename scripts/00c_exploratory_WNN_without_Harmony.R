# 00c_exploratory_WNN_without_Harmony.R
# Purpose: Historical WNN trial; not primary workflow
# Source: batch.R; original lines 537–767; adapted lines 539–769.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

base_dir <- "data/raw/CITEseq"

sample_info <- data.frame(
  sample = c("S03", "S05", "S06", "S16", "S17", "S22"),
  patient = c("D21-5", "D21-7", "D21-8", "T21-8", "T21-9", "T21-14"),
  condition = c("D21", "D21", "D21", "T21", "T21", "T21")
)

sample_info

## Y-linked gene list
library(EnsDb.Hsapiens.v86)

y.info <- genes(
  EnsDb.Hsapiens.v86,
  filter = SeqNameFilter("Y"),
  return.type = "DataFrame"
)

y.genes <- unique(y.info$gene_name)

y.genes <- y.genes[
  !is.na(y.genes) &
    y.genes != ""
]
length(y.genes)

head(y.genes, 30)


# 批量导入数据
process_sample <- function(sample_id, patient_id, condition_id) {
  
  message("Processing ", sample_id)
  
  # 1. 读入 10X 数据
  dat <- Read10X(
    data.dir = file.path(
      base_dir,
      paste0("CITEseq_", sample_id)
    )
  )
  
  # 2. 创建 RNA Seurat object
  obj <- CreateSeuratObject(
    counts = dat[["Gene Expression"]],
    project = sample_id
  )
  
  # 3. 加入 ADT assay
  obj[["ADT"]] <- CreateAssayObject(
    counts = dat[["Antibody Capture"]]
  )
  
  # 4. metadata
  obj$sample <- sample_id
  obj$patient <- patient_id
  obj$condition <- condition_id
  
  # 5. mitochondrial percentage
  obj[["percent.mt"]] <- PercentageFeatureSet(
    obj,
    pattern = "^MT-"
  )
  n_before <- ncol(obj)
  # 6. 原文 QC
  obj <- subset(
    obj,
    subset =
      nFeature_RNA >= 200 &
      nFeature_RNA <= 5000 &
      nCount_RNA >= 700 &
      nCount_RNA <= 30000 &
      percent.mt <= 25
  )
  #QC后细胞数量
  n_after <- ncol(obj)
  removed_pct <- round(
    (n_before - n_after) / n_before * 100,
    2
  )
  
  message(
    "Cells before QC: ", n_before,
    " | after QC: ", n_after,
    " | removed: ", n_before - n_after,
    " (", removed_pct, "%)"
  )
  # 7. 找出当前数据里实际存在的 Y chromosome genes
  y.present <- intersect(
    rownames(obj[["RNA"]]),
    y.genes
  )
  
  message(
    "Y-linked genes found: ",
    length(y.present)
  )
  
  print(sort(y.present))
  # 7. 删除 Y-linked genes
  rna.keep <- setdiff(
    rownames(obj[["RNA"]]),
    y.present
  )
  
  obj[["RNA"]] <- subset(
    obj[["RNA"]],
    features = rna.keep
  )
  
  return(obj)
}

packageVersion("Seurat")
packageVersion("SeuratObject")
remove.packages("Seurat")
remove.packages("SeuratObject")
.libPaths()
find.package("SeuratObject")
list.files("~/R/seurat4_lib", pattern = "Seurat")



# 根据 sample_info 的每一行，批量运行 process_sample()，生成每个样本的 Seurat object。
obj.list <- Map(
  process_sample,
  sample_info$sample,
  sample_info$patient,
  sample_info$condition
)

names(obj.list) <- sample_info$sample
names(obj.list)
sapply(obj.list, ncol)
sapply(
  obj.list,
  function(x) nrow(x[["RNA"]])
)
lapply(
  obj.list,
  function(x) head(x@meta.data[, c("sample", "patient", "condition")])
)


# 合并样本
obj.all <- merge(
  x = obj.list[["S03"]],
  y = list(
    obj.list[["S05"]],
    obj.list[["S06"]],
    obj.list[["S16"]],
    obj.list[["S17"]],
    obj.list[["S22"]]
  ),
  add.cell.ids = c(
    "S03", "S05", "S06",
    "S16", "S17", "S22"
  ),
  project = "SLO"
)

#RNA部分
DefaultAssay(obj.all) <- "RNA"

obj.all <- NormalizeData(obj.all)

obj.all <- FindVariableFeatures(
  obj.all,
  selection.method = "vst",
  nfeatures = 2000
)

obj.all <- ScaleData(
  obj.all,
  features = VariableFeatures(obj.all)
)

obj.all <- RunPCA(
  obj.all,
  features = VariableFeatures(obj.all),
  npcs = 50
)

# ADT部分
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
  features = rownames(obj.all[["ADT"]]),
  reduction.name = "apca",
  npcs = 30
)

# WNN
obj.all <- FindMultiModalNeighbors(
  obj.all,
  reduction.list = list("pca", "apca"),
  dims.list = list(1:50, 1:30)
)
obj.all <- FindClusters(
  obj.all,
  graph.name = "wsnn",
  algorithm = 3,
  resolution = 4
)

set.seed(0404)
obj.all <- RunUMAP(
  obj.all,
  nn.name = "weighted.nn",
  reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_",
  seed.use = 0404
)
DimPlot(
  obj.all,
  reduction = "wnn.umap",
  label = TRUE
)

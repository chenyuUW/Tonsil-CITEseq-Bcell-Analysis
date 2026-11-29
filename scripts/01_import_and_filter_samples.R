# 01_import_and_filter_samples.R
# Purpose: Import six RNA/ADT samples and primary QC
# Source: 2nd test(1).R; original lines 1–113; adapted lines 1–117.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
dir.create("results", showWarnings = FALSE)
dir.create("checkpoints", showWarnings = FALSE)
R.version.string
.libPaths()
.libPaths(c("~/R/seurat4_lib", .libPaths()))


packageVersion("Seurat")
packageVersion("SeuratObject")
library(harmony)
library(Seurat)
library(dplyr)
library(EnsDb.Hsapiens.v86)
library(ggplot2)
library(patchwork)
library(Matrix)
library(DESeq2)
library(clustree)
# 2. 设置数据路径
base_dir <- "data/raw/CITEseq"

#3. 样本信息
sample_info <- data.frame(
  sample = c("S03", "S05", "S06", "S16", "S17", "S22"),
  patient = c("D21-5", "D21-7", "D21-8", "T21-8", "T21-9", "T21-14"),
  condition = c("D21", "D21", "D21", "T21", "T21", "T21")
)

# 4. 定义单个样本的导入 + QC 函数
process_sample_qc <- function(sample_id, patient_id, condition_id) {
  
  message("Processing ", sample_id)
  
  # 1. 读入 Cell Ranger matrix
  # dat 中通常包含：
  # "Gene Expression" = RNA counts
  # "Antibody Capture" = ADT counts
  dat <- Read10X(
    data.dir = file.path(
      base_dir,
      paste0("CITEseq_", sample_id)
    )
  )
  # 用 RNA counts 创建 Seurat object
  obj <- CreateSeuratObject(
    counts = dat[["Gene Expression"]],
    project = sample_id
  )
  
  # 3. 加入 ADT assay
  obj[["ADT"]] <- CreateAssayObject(
    counts = dat[["Antibody Capture"]]
  )
  
  # 添加样本 metadata
  obj$sample <- sample_id
  obj$patient <- patient_id
  obj$condition <- condition_id
  
  # 5. 计算 mitochondrial percentage
  obj[["percent.mt"]] <- PercentageFeatureSet(
    obj,
    pattern = "^MT-"
  )
  
  # 6. QC 前细胞数
  n_before <- ncol(obj)
  
  # 7. 按论文 Methods 做 QC
  obj <- subset(
    obj,
    subset =
      nFeature_RNA >= 200 &
      nFeature_RNA <= 5000 &
      nCount_RNA >= 700 &
      nCount_RNA <= 30000 &
      percent.mt <= 25
  )
  
  # 8. QC 后细胞数
  n_after <- ncol(obj)
  
  # 在 console 中显示每个样本 QC 前后细胞数
  message(
    sample_id,
    ": before QC = ", n_before,
    " | after QC = ", n_after,
    " | removed = ", n_before - n_after
  )
  
  return(obj)
}

# 5. 对六个样本批量执行导入 + QC
# lapply(X, FUN) = 把 X 里的每一个元素依次拿出来，塞给 FUN 跑一遍
obj.list <- lapply(
  seq_len(nrow(sample_info)), #seq_len生成 1, 2, 3, ..., n，即为1：6，然后给虚拟函数跑
  function(i) {
    process_sample_qc( #给读取函数传入三个参数，sampleinfo表格的sample列，patient列，condition列的第1-6行
      sample_id = sample_info$sample[i],
      patient_id = sample_info$patient[i],
      condition_id = sample_info$condition[i]
    )
  }
)

# 给 list 中的每个 Seurat object 加上样本名称
names(obj.list) <- sample_info$sample
# 每个样本 QC 后剩余多少细胞
sapply(obj.list, ncol)
# 六个样本 QC 后总细胞数
sum(sapply(obj.list, ncol))


### 删除Y基因

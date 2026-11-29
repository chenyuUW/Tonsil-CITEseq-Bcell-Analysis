# 00b_QC_retention_by_sample.R
# Purpose: Per-sample QC retention
# Source: batch.R; original lines 400–536; adapted lines 402–538.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# ============================================================
# 0. Seurat v4 环境
# ============================================================

.libPaths(c("~/R/seurat4_lib", .libPaths()))
library(Seurat)

packageVersion("Seurat")
packageVersion("SeuratObject")


# ============================================================
# 1. 数据总目录
# 改成你现在真实的 CITEseq 文件夹路径
# ============================================================

base_dir <- "data/raw/CITEseq"


# ============================================================
# 2. 六个样本
# ============================================================

samples <- c("S03", "S05", "S06", "S16", "S17", "S22")


# ============================================================
# 3. 读入六个样本
# ============================================================

obj.list <- lapply(
  samples,
  function(s) {
    
    cat("Reading", s, "...\n")
    
    x <- Read10X(
      data.dir = file.path(base_dir, paste0("CITEseq_", s))
    )
    
    # 取 RNA
    obj <- CreateSeuratObject(
      counts = x[["Gene Expression"]],
      project = s,
      min.cells = 0,
      min.features = 0
    )
    
    # 加 mitochondrial percentage
    obj[["percent.mt"]] <- PercentageFeatureSet(
      obj,
      pattern = "^MT-"
    )
    
    return(obj)
  }
)

names(obj.list) <- samples


# ============================================================
# 4. QC 前细胞数
# ============================================================

before <- sapply(obj.list, ncol)

before


# ============================================================
# 5. 按作者 threshold 裁剪
# ============================================================

obj.list.qc <- lapply(
  obj.list,
  function(obj) {
    
    subset(
      obj,
      subset =
        nFeature_RNA > 200 &
        nFeature_RNA < 5000 &
        nCount_RNA > 700 &
        nCount_RNA < 30000 &
        percent.mt < 25
    )
  }
)

names(obj.list.qc) <- samples


# ============================================================
# 6. QC 后细胞数
# ============================================================

after <- sapply(obj.list.qc, ncol)

after


# ============================================================
# 7. 汇总
# ============================================================

qc.result <- data.frame(
  sample = samples,
  before = before,
  after = after
)

qc.result$removed <- qc.result$before - qc.result$after
qc.result$retained_percent <- round(
  qc.result$after / qc.result$before * 100,
  2
)

qc.result


# ============================================================
# 8. 总数
# ============================================================

cat("\nTotal before QC:", sum(before), "\n")
cat("Total after QC:", sum(after), "\n")
cat("Total removed:", sum(before) - sum(after), "\n")










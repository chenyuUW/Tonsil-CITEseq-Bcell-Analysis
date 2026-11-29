# 00a_QC_threshold_diagnostics.R
# Purpose: QC thresholds and sensitivity
# Source: batch.R; original lines 1–399; adapted lines 1–401.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
packageVersion("Seurat")
packageVersion("SeuratObject")

# Optional dependency setup: install.packages("Seurat")
library(dplyr)
library(Seurat)
library(patchwork)
# Optional dependency setup: install.packages("BiocManager")
# Optional dependency setup: BiocManager::install("AnnotationDbi")
# Optional dependency setup: BiocManager::install("org.Hs.eg.db")
# Optional dependency setup: BiocManager::install("EnsDb.Hsapiens.v86")
library(AnnotationDbi)
library(org.Hs.eg.db)

#qc诊断
## 读取6个样本
base_dir <- "data/raw/CITEseq"
dat.s03 <- Read10X(file.path(base_dir, "CITEseq_S03"))
dat.s05 <- Read10X(file.path(base_dir, "CITEseq_S05"))
dat.s06 <- Read10X(file.path(base_dir, "CITEseq_S06"))
dat.s16 <- Read10X(file.path(base_dir, "CITEseq_S16"))
dat.s17 <- Read10X(file.path(base_dir, "CITEseq_S17"))
dat.s22 <- Read10X(file.path(base_dir, "CITEseq_S22"))
# RNA 原始细胞数
c(
  S03 = ncol(dat.s03[["Gene Expression"]]),
  S05 = ncol(dat.s05[["Gene Expression"]]),
  S06 = ncol(dat.s06[["Gene Expression"]]),
  S16 = ncol(dat.s16[["Gene Expression"]]),
  S17 = ncol(dat.s17[["Gene Expression"]]),
  S22 = ncol(dat.s22[["Gene Expression"]])
)
# 六个样本的细胞总数
sum(
  ncol(dat.s03[["Gene Expression"]]),
  ncol(dat.s05[["Gene Expression"]]),
  ncol(dat.s06[["Gene Expression"]]),
  ncol(dat.s16[["Gene Expression"]]),
  ncol(dat.s17[["Gene Expression"]]),
  ncol(dat.s22[["Gene Expression"]])
)
#创建六个seurat object
obj.s03 <- CreateSeuratObject(dat.s03[["Gene Expression"]], project = "S03")
obj.s05 <- CreateSeuratObject(dat.s05[["Gene Expression"]], project = "S05")
obj.s06 <- CreateSeuratObject(dat.s06[["Gene Expression"]], project = "S06")
obj.s16 <- CreateSeuratObject(dat.s16[["Gene Expression"]], project = "S16")
obj.s17 <- CreateSeuratObject(dat.s17[["Gene Expression"]], project = "S17")
obj.s22 <- CreateSeuratObject(dat.s22[["Gene Expression"]], project = "S22")

c(
  S03 = ncol(obj.s03),
  S05 = ncol(obj.s05),
  S06 = ncol(obj.s06),
  S16 = ncol(obj.s16),
  S17 = ncol(obj.s17),
  S22 = ncol(obj.s22)
)

sum(
  ncol(obj.s03),
  ncol(obj.s05),
  ncol(obj.s06),
  ncol(obj.s16),
  ncol(obj.s17),
  ncol(obj.s22)
)

# 计算六个percent.mt
obj.s03[["percent.mt"]] <- PercentageFeatureSet(obj.s03, pattern = "^MT-")
obj.s05[["percent.mt"]] <- PercentageFeatureSet(obj.s05, pattern = "^MT-")
obj.s06[["percent.mt"]] <- PercentageFeatureSet(obj.s06, pattern = "^MT-")
obj.s16[["percent.mt"]] <- PercentageFeatureSet(obj.s16, pattern = "^MT-")
obj.s17[["percent.mt"]] <- PercentageFeatureSet(obj.s17, pattern = "^MT-")
obj.s22[["percent.mt"]] <- PercentageFeatureSet(obj.s22, pattern = "^MT-")

# 统计每条 QC 条件在六个样本里各删多少
qc_table <- data.frame(
  sample = c("S03","S05","S06","S16","S17","S22"),
  
  total = c(
    ncol(obj.s03), ncol(obj.s05), ncol(obj.s06),
    ncol(obj.s16), ncol(obj.s17), ncol(obj.s22)
  ),
  
  feature_low = c(
    sum(obj.s03$nFeature_RNA < 200),
    sum(obj.s05$nFeature_RNA < 200),
    sum(obj.s06$nFeature_RNA < 200),
    sum(obj.s16$nFeature_RNA < 200),
    sum(obj.s17$nFeature_RNA < 200),
    sum(obj.s22$nFeature_RNA < 200)
  ),
  
  feature_high = c(
    sum(obj.s03$nFeature_RNA > 5000),
    sum(obj.s05$nFeature_RNA > 5000),
    sum(obj.s06$nFeature_RNA > 5000),
    sum(obj.s16$nFeature_RNA > 5000),
    sum(obj.s17$nFeature_RNA > 5000),
    sum(obj.s22$nFeature_RNA > 5000)
  ),
  
  count_low = c(
    sum(obj.s03$nCount_RNA < 700),
    sum(obj.s05$nCount_RNA < 700),
    sum(obj.s06$nCount_RNA < 700),
    sum(obj.s16$nCount_RNA < 700),
    sum(obj.s17$nCount_RNA < 700),
    sum(obj.s22$nCount_RNA < 700)
  ),
  
  count_high = c(
    sum(obj.s03$nCount_RNA > 30000),
    sum(obj.s05$nCount_RNA > 30000),
    sum(obj.s06$nCount_RNA > 30000),
    sum(obj.s16$nCount_RNA > 30000),
    sum(obj.s17$nCount_RNA > 30000),
    sum(obj.s22$nCount_RNA > 30000)
  ),
  
  mt_high = c(
    sum(obj.s03$percent.mt > 25),
    sum(obj.s05$percent.mt > 25),
    sum(obj.s06$percent.mt > 25),
    sum(obj.s16$percent.mt > 25),
    sum(obj.s17$percent.mt > 25),
    sum(obj.s22$percent.mt > 25)
  )
)

qc_table
colSums(qc_table[, -1])



keep.s03 <- with(obj.s03@meta.data,
                 nFeature_RNA > 200 &
                   nFeature_RNA < 5000 &
                   nCount_RNA > 700 &
                   nCount_RNA < 30000 &
                   percent.mt < 25
)

keep.s05 <- with(obj.s05@meta.data,
                 nFeature_RNA > 200 &
                   nFeature_RNA < 5000 &
                   nCount_RNA > 700 &
                   nCount_RNA < 30000 &
                   percent.mt < 25
)

keep.s06 <- with(obj.s06@meta.data,
                 nFeature_RNA > 200 &
                   nFeature_RNA < 5000 &
                   nCount_RNA > 700 &
                   nCount_RNA < 30000 &
                   percent.mt < 25
)

keep.s16 <- with(obj.s16@meta.data,
                 nFeature_RNA > 200 &
                   nFeature_RNA < 5000 &
                   nCount_RNA > 700 &
                   nCount_RNA < 30000 &
                   percent.mt < 25
)

keep.s17 <- with(obj.s17@meta.data,
                 nFeature_RNA > 200 &
                   nFeature_RNA < 5000 &
                   nCount_RNA > 700 &
                   nCount_RNA < 30000 &
                   percent.mt < 25
)

keep.s22 <- with(obj.s22@meta.data,
                 nFeature_RNA > 200 &
                   nFeature_RNA < 5000 &
                   nCount_RNA > 700 &
                   nCount_RNA < 30000 &
                   percent.mt < 25
)

kept_table <- c(
  S03 = sum(keep.s03),
  S05 = sum(keep.s05),
  S06 = sum(keep.s06),
  S16 = sum(keep.s16),
  S17 = sum(keep.s17),
  S22 = sum(keep.s22)
)

kept_table
sum(kept_table)

qc_sensitivity <- function(obj) {
  
  md <- obj@meta.data
  
  full <- with(
    md,
    nFeature_RNA > 200 &
      nFeature_RNA < 5000 &
      nCount_RNA > 700 &
      nCount_RNA < 30000 &
      percent.mt < 25
  )
  
  no_feature_low <- with(
    md,
    nFeature_RNA < 5000 &
      nCount_RNA > 700 &
      nCount_RNA < 30000 &
      percent.mt < 25
  )
  
  no_feature_high <- with(
    md,
    nFeature_RNA > 200 &
      nCount_RNA > 700 &
      nCount_RNA < 30000 &
      percent.mt < 25
  )
  
  no_count_low <- with(
    md,
    nFeature_RNA > 200 &
      nFeature_RNA < 5000 &
      nCount_RNA < 30000 &
      percent.mt < 25
  )
  
  no_count_high <- with(
    md,
    nFeature_RNA > 200 &
      nFeature_RNA < 5000 &
      nCount_RNA > 700 &
      percent.mt < 25
  )
  
  no_mt <- with(
    md,
    nFeature_RNA > 200 &
      nFeature_RNA < 5000 &
      nCount_RNA > 700 &
      nCount_RNA < 30000
  )
  
  c(
    full = sum(full),
    no_feature_low = sum(no_feature_low),
    no_feature_high = sum(no_feature_high),
    no_count_low = sum(no_count_low),
    no_count_high = sum(no_count_high),
    no_mt = sum(no_mt)
  )
}
sens.s03 <- qc_sensitivity(obj.s03)
sens.s05 <- qc_sensitivity(obj.s05)
sens.s06 <- qc_sensitivity(obj.s06)
sens.s16 <- qc_sensitivity(obj.s16)
sens.s17 <- qc_sensitivity(obj.s17)
sens.s22 <- qc_sensitivity(obj.s22)

sens.total <-
  sens.s03 +
  sens.s05 +
  sens.s06 +
  sens.s16 +
  sens.s17 +
  sens.s22

sens.total

# 1. 把六个样本的 QC 信息合起来
qc_all <- rbind(
  data.frame(sample = "S03", cell = colnames(obj.s03), obj.s03@meta.data),
  data.frame(sample = "S05", cell = colnames(obj.s05), obj.s05@meta.data),
  data.frame(sample = "S06", cell = colnames(obj.s06), obj.s06@meta.data),
  data.frame(sample = "S16", cell = colnames(obj.s16), obj.s16@meta.data),
  data.frame(sample = "S17", cell = colnames(obj.s17), obj.s17@meta.data),
  data.frame(sample = "S22", cell = colnames(obj.s22), obj.s22@meta.data)
)

nrow(qc_all)

# 2. 给每个 cell 标记 QC failure
qc_all$fail_feature_low  <- qc_all$nFeature_RNA < 200
qc_all$fail_feature_high <- qc_all$nFeature_RNA > 5000

qc_all$fail_count_low    <- qc_all$nCount_RNA < 700
qc_all$fail_count_high   <- qc_all$nCount_RNA > 30000

qc_all$fail_mt           <- qc_all$percent.mt > 25


# 3. 最终是否通过论文 QC
qc_all$pass_qc <- !(
  qc_all$fail_feature_low |
    qc_all$fail_feature_high |
    qc_all$fail_count_low |
    qc_all$fail_count_high |
    qc_all$fail_mt
)

table(qc_all$pass_qc)

qc_all$fail_reason <- apply(
  qc_all[, c(
    "fail_feature_low",
    "fail_feature_high",
    "fail_count_low",
    "fail_count_high",
    "fail_mt"
  )],
  1,
  function(x) {
    
    reasons <- names(x)[x]
    
    if (length(reasons) == 0) {
      return("PASS")
    }
    
    paste(reasons, collapse = " + ")
  }
)
sort(
  table(qc_all$fail_reason),
  decreasing = TRUE
)





# 只保留 mt <= 25、低端 QC 合格的细胞
candidate <- qc_all[
  qc_all$nFeature_RNA >= 200 &
    qc_all$nCount_RNA >= 700 &
    qc_all$percent.mt <= 25,
]

# 看高端 QC 的二维组合
table(
  feature_high = candidate$nFeature_RNA > 5000,
  count_high   = candidate$nCount_RNA > 30000
)

candidate <- qc_all[
  qc_all$nFeature_RNA >= 200 &
    qc_all$nCount_RNA >= 700 &
    qc_all$percent.mt <= 25,
]
results <- data.frame()

for (feature_max in seq(5000, 10000, by = 100)) {
  
  for (count_max in seq(30000, 60000, by = 500)) {
    
    n_keep <- sum(
      candidate$nFeature_RNA <= feature_max &
        candidate$nCount_RNA <= count_max
    )
    
    results <- rbind(
      results,
      data.frame(
        feature_max = feature_max,
        count_max = count_max,
        n_cells = n_keep,
        difference = abs(n_keep - 92350)
      )
    )
  }
}

results[
  order(results$difference),
][1:20, ]


plot(
  candidate$nCount_RNA,
  candidate$nFeature_RNA,
  pch = 16,
  cex = 0.2,
  xlab = "nCount_RNA",
  ylab = "nFeature_RNA"
)

abline(v = 30000, lty = 2)
abline(h = 5000, lty = 2)

abline(v = 55000, lty = 3)
abline(h = 6100, lty = 3)




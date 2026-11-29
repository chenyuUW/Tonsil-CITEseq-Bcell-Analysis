# 08_GC_pseudobulk_and_AICDA.R
# Purpose: Donor DESeq2, GC AICDA and workspace save
# Source: 2nd test(1).R; original lines 1378–1617; adapted lines 1382–1621.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# ============================================================
## 研究B GC的ID 在不同patient 之间 是否有区别
#看看每个病人在四类 B 细胞里到底有多少细胞
table(
  obj.all$patient,
  obj.all$major_celltype
)[, c("B_Naive", "B_Mem", "B_GC", "B_PB")]

#做 B_GC 的 AICDA pseudobulk
library(Matrix)
library(DESeq2)
# ============================================================
# 1. 只取 B_GC  苏拉矩阵的行是基因；列是细胞
gc_cells <- colnames(obj.all)[
  obj.all$major_celltype == "B_GC"
]
length(gc_cells)

# raw RNA counts
# 从苏拉中提取row = gene；column = cell；value = raw UMI的基因 × 细胞 的 count matrix
rna_counts <- GetAssayData(
  obj.all,
  assay = "RNA",
  slot = "counts"
)
#从矩阵中提取所有行，列为gc——cell的新矩阵
gc_counts <- rna_counts[, gc_cells, drop = FALSE]
# 只取这些 GC B cells 对应的 metadata 行
# 得到一个行为patient，condition，major_celltype；列为cell_id
gc_meta <- obj.all@meta.data[gc_cells, ]
#看 patient 和 condition 的对应关系
table(gc_meta$patient, gc_meta$condition)

#每个 patient 做 pseudobulk‘

##对于每一个 patient：
## 找到这个 patient 的所有 GC B cell
## 把这些 cell 的每个 gene UMI 横向加起来
## 得到这个 patient 的 pseudobulk counts
##最后把 6 个 patient 拼成 6 列
patients <- unique(gc_meta$patient)
pb_counts <- sapply(
  patients,
  function(p) {
    
    cells_p <- rownames(gc_meta)[gc_meta$patient == p]
    
    Matrix::rowSums(
      gc_counts[, cells_p, drop = FALSE]
    )
  }
)

pb_counts <- as.matrix(pb_counts)
colnames(pb_counts) <- patients
dim(pb_counts)
pb_counts["AICDA", ]

# 给这 6 个 pseudobulk 样本建立 metadata
pb_meta <- data.frame(
  patient = patients,
  condition = sapply(
    patients,
    function(p) {
      unique(gc_meta$condition[gc_meta$patient == p])[1]
    }
  )
)
rownames(pb_meta) <- pb_meta$patient
pb_meta

#调整顺序
pb_meta$condition <- factor(
  pb_meta$condition,
  levels = c("D21", "T21")
)

#DESeq2 正式比较
# 这是我的表达矩阵，这是我的样本信息，我想研究 condition 对基因表达的影响。
dds <- DESeqDataSetFromMatrix(
  countData = round(pb_counts),
  colData = pb_meta,
  design = ~ condition
)

# 去掉极低表达基因
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
dds <- DESeq(dds)
dds
counts(dds)
#提取 T21 vs D21 结果——你前面已经把模型都算好了。现在我要看 condition 中 T21 vs D21 这个比较，把每个 gene 对应的比较结果整理出来给我。
res <- results(
  dds,
  contrast = c("condition", "T21", "D21") # condition 里面的 T21 对比 D21； 即为 T21 / D21；log2FoldChange > 0表示：T21 高于 D21
)

res <- as.data.frame(res)

res$gene <- rownames(res)
#把差异表达结果按照 p value 从小到大排序。
res <- res[
  order(res$pvalue),
]

# 从整个差异表达结果表里，把 AICDA 那一行拿出来，而且只看指定的几列。
res[
  res$gene == "AICDA",
  c(
    "gene",
    "baseMean",
    "log2FoldChange",
    "pvalue",
    "padj"
  )
]

#已经不是 raw counts，而是经过 DESeq2 的 sizeFactor normalization 之后的 counts。
norm_pb <- counts(
  dds,
  normalized = TRUE
)

aicda_plot_df <- data.frame(
  patient = colnames(norm_pb),
  AICDA = as.numeric(norm_pb["AICDA", ])
)

aicda_plot_df$condition <- pb_meta[
  aicda_plot_df$patient,
  "condition"
]

aicda_plot_df

ggplot(
  aicda_plot_df,
  aes(
    x = condition,
    y = log2(AICDA + 1)
  )
) +
  geom_point(
    size = 4,
    position = position_jitter(width = 0.06)
  ) +
  labs(
    x = NULL,
    y = "AICDA expression\nlog2(DESeq2-normalized counts + 1)",
    title = "AICDA expression in GC B cells"
  ) +
  theme_classic(base_size = 15)




## 原始UMI数量绘制
DefaultAssay(obj.all) <- "RNA"

# GC B cells
gc_cells <- colnames(obj.all)[
  obj.all$major_celltype == "B_GC"
]

# AICDA raw UMI counts 从 obj.all 的 RNA assay 的 raw counts 矩阵里，取 AICDA 这一行，并且只取 GC B cells 那些列。
aicda_raw <- GetAssayData(
  obj.all,
  assay = "RNA",
  slot = "counts"
)["AICDA", gc_cells]

# 做 dataframe
aicda_cell_df <- data.frame(
  cell = gc_cells,
  patient = obj.all$patient[gc_cells],
  condition = obj.all$condition[gc_cells],
  AICDA_UMI = as.numeric(aicda_raw)
)

# 固定 donor 顺序
aicda_cell_df$patient <- factor(
  aicda_cell_df$patient,
  levels = c(
    "D21-5", "D21-7", "D21-8",
    "T21-8", "T21-9", "T21-14"
  )
)
head(aicda_cell_df)

ggplot(
  aicda_cell_df,
  aes(
    x = patient,
    y = AICDA_UMI
  )
) +
  geom_jitter(
    width = 0.18,
    size = 0.6,
    alpha = 0.25
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.5,
    linewidth = 0.8
  ) +
  labs(
    x = "Donor",
    y = "AICDA raw UMI per GC B cell",
    title = "Single-cell AICDA expression in GC B cells"
  ) +
  theme_classic(base_size = 14)



data.frame(
  total_cells = nrow(aicda_cell_df),
  AICDA_zero_cells = sum(aicda_cell_df$AICDA_UMI == 0),
  AICDA_zero_percent = mean(aicda_cell_df$AICDA_UMI == 0) * 100,
  AICDA_positive_percent = mean(aicda_cell_df$AICDA_UMI > 0) * 100
)

aicda_zero_by_donor <- aicda_cell_df %>%
  group_by(patient, condition) %>%
  summarise(
    total_cells = n(),
    zero_cells = sum(AICDA_UMI == 0),
    positive_cells = sum(AICDA_UMI > 0),
    zero_percent = mean(AICDA_UMI == 0) * 100,
    positive_percent = mean(AICDA_UMI > 0) * 100,
    .groups = "drop"
  )

aicda_zero_by_donor

save.image(file = "checkpoints/SLO_analysis_complete.RData")




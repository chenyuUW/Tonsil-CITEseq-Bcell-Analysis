# 22_AICDA_positive_lineage_cleanup_PCA.R
# Purpose: Atlas-label exclusions and PCA
# Source: AICDA+ cells 聚类(1).R; original lines 129–274; adapted lines 131–276.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# 非B细胞洗涤
# Clean AICDA+ B-cell set
# Explicitly remove clear non-B + doublet-like cells
exclude_l1 <- c(
  "CD4 TCM",
  "CD4 TFH",
  "CD4 TREG",
  "CD8 T",
  "Cycling T",
  "preMBC/doublet"
)

aicda.pos$clean_status <- ifelse(
  aicda.pos$az_predicted.celltype.l1 %in% exclude_l1,
  "Exclude",
  "Keep"
)

table(aicda.pos$clean_status)

sort(
  table(
    aicda.pos$az_predicted.celltype.l1[
      aicda.pos$clean_status == "Exclude"
    ]
  ),
  decreasing = TRUE
)

#提取干净的B细胞亚群
aicda.pos.clean <- subset(
  aicda.pos,
  subset = clean_status == "Keep"
)

dim(aicda.pos.clean)

## 从头重跑 RNA preprocessing
DefaultAssay(aicda.pos.clean) <- "RNA"

aicda.pos.clean <- NormalizeData(
  aicda.pos.clean,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

aicda.pos.clean <- FindVariableFeatures(
  aicda.pos.clean,
  selection.method = "vst",
  nfeatures = 2000,
  verbose = FALSE
)

clean_features <- setdiff(
  VariableFeatures(aicda.pos.clean),
  "AICDA"
)

aicda.pos.clean <- ScaleData(
  aicda.pos.clean,
  features = clean_features,
  verbose = FALSE
)

aicda.pos.clean <- RunPCA(
  aicda.pos.clean,
  features = clean_features,
  npcs = 30,
  reduction.name = "pca.AICDA.clean",
  reduction.key = "CAPC_",
  verbose = FALSE
)
## 前 8 个 PC 的正负 loading
clean_loadings <- Loadings(
  aicda.pos.clean,
  reduction = "pca.AICDA.clean"
)

for (pc in 1:8) {
  
  x <- clean_loadings[, pc]
  
  pos <- head(
    sort(x[x > 0], decreasing = TRUE),
    15
  )
  
  neg <- head(
    sort(x[x < 0], decreasing = FALSE),
    15
  )
  
  cat("\n==============================\n")
  cat("CAPC_", pc, "\n", sep = "")
  cat("==============================\n")
  
  cat("\nPositive:\n")
  print(pos)
  
  cat("\nNegative:\n")
  print(neg)
}



clean_embed <- Embeddings(
  aicda.pos.clean,
  reduction = "pca.AICDA.clean"
)

aicda.pos.clean$CAPC7 <- clean_embed[, "CAPC_7"]
capc7_by_l1 <- aicda.pos.clean@meta.data %>%
  group_by(az_predicted.celltype.l1) %>%
  summarise(
    n = n(),
    median_CAPC7 = median(CAPC7),
    mean_CAPC7 = mean(CAPC7),
    .groups = "drop"
  ) %>%
  arrange(desc(median_CAPC7))

print(capc7_by_l1, n = Inf)
cutoff <- quantile(
  aicda.pos.clean$CAPC7,
  0.95
)

capc7_high_cells <- rownames(
  aicda.pos.clean@meta.data
)[
  aicda.pos.clean$CAPC7 >= cutoff
]

length(capc7_high_cells)

sort(
  table(
    aicda.pos.clean$az_predicted.celltype.l1[
      colnames(aicda.pos.clean) %in% capc7_high_cells
    ]
  ),
  decreasing = TRUE
)



# 14_stability_setup_and_subsample_function.R
# Purpose: Donor-stratified resampling and stability functions
# Source: boostrap_30times.R; original lines 1–316; adapted lines 1–318.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
gc()
library(Seurat)
library(harmony)
library(mclust)
library(Matrix)

b.all <- readRDS(
  "checkpoints/Bcell_19clusters_final.rds"
)
ncol(b.all)


# ============================================================
# B-cell clustering stability analysis
# 30 x 80% donor-stratified subsampling
# Seurat 4 / Harmony / WNN / SLM
# ============================================================


# ---------- 1. 参数 ----------

n_repeats <- 30
sample_fraction <- 0.8
resolutions <- c(0.8, 1.0, 1.2, 1.5)

res_cols <- c(
  "wsnn.B_res.0.8",
  "wsnn.B_res.1",
  "wsnn.B_res.1.2",
  "wsnn.B_res.1.5"
)

# 输出位置
out_dir <- "checkpoints/Bcell_stability"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

checkpoint_file <- file.path(
  out_dir, "stability_checkpoint.rds"
)

# ---------- 2. 检查原始对象 ----------

stopifnot(
  all(res_cols %in% colnames(b.all@meta.data)),
  all(c("RNA", "ADT") %in% names(b.all@assays)),
  "patient" %in% colnames(b.all@meta.data)
)

cells_by_patient <- split(
  colnames(b.all),
  b.all$patient
)

# ---------- 3. Jaccard 计算函数 ----------

calculate_jaccard <- function(original_labels, new_labels) {
  
  tab <- table(
    original = as.character(original_labels),
    new = as.character(new_labels)
  )
  
  intersection <- as.matrix(tab)
  
  union <- outer(
    rowSums(tab),
    colSums(tab),
    "+"
  ) - intersection
  
  jaccard <- intersection / union
  
  best_match <- max.col(
    jaccard,
    ties.method = "first"
  )
  
  data.frame(
    original_cluster = rownames(tab),
    n_retained = as.numeric(rowSums(tab)),
    best_jaccard = jaccard[
      cbind(seq_len(nrow(jaccard)), best_match)
    ],
    matched_cluster = colnames(tab)[best_match]
  )
}

# ---------- 4. 一次完整抽样分析 ----------

run_one_subsample <- function(run_id) {
  
  start_time <- Sys.time()
  
  message("\n==============================")
  message("Running replicate ", run_id, " / ", n_repeats)
  message("==============================")
  
  # 每轮不同抽样种子
  set.seed(20261011 + run_id)
  
  sampled_cells <- unlist(
    lapply(cells_by_patient, function(x) {
      sample(
        x,
        size = floor(length(x) * sample_fraction),
        replace = FALSE
      )
    }),
    use.names = FALSE
  )
  
  # 从 raw counts 重建对象
  rna_counts <- GetAssayData(
    b.all, assay = "RNA", slot = "counts"
  )[, sampled_cells, drop = FALSE]
  
  adt_counts <- GetAssayData(
    b.all, assay = "ADT", slot = "counts"
  )[, sampled_cells, drop = FALSE]
  
  meta_new <- b.all@meta.data[
    sampled_cells,
    c("sample", "patient", "condition"),
    drop = FALSE
  ]
  
  sub_obj <- CreateSeuratObject(
    counts = rna_counts,
    meta.data = meta_new,
    project = paste0("Bcell_sub_", run_id)
  )
  
  sub_obj[["ADT"]] <- CreateAssayObject(
    counts = adt_counts
  )
  
  rm(rna_counts, adt_counts, meta_new)
  gc(verbose = FALSE)
  
  # 固定后续算法随机性
  set.seed(1234)
  
  # ----- RNA -----
  
  DefaultAssay(sub_obj) <- "RNA"
  
  sub_obj <- NormalizeData(
    sub_obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
  sub_obj <- FindVariableFeatures(
    sub_obj,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )
  
  pca_features <- setdiff(
    VariableFeatures(sub_obj),
    "AICDA"
  )
  
  sub_obj <- ScaleData(
    sub_obj,
    features = pca_features,
    verbose = FALSE
  )
  
  sub_obj <- RunPCA(
    sub_obj,
    features = pca_features,
    npcs = 50,
    reduction.name = "pca.B",
    reduction.key = "BPC_",
    seed.use = 1234,
    verbose = FALSE
  )
  
  # ----- Harmony -----
  
  set.seed(1234)
  
  sub_obj <- RunHarmony(
    object = sub_obj,
    group.by.vars = "patient",
    reduction = "pca.B",
    reduction.save = "harmony.B",
    verbose = FALSE
  )
  
  # ----- ADT -----
  
  DefaultAssay(sub_obj) <- "ADT"
  
  sub_obj <- NormalizeData(
    sub_obj,
    normalization.method = "CLR",
    margin = 2,
    verbose = FALSE
  )
  
  adt_features <- rownames(sub_obj[["ADT"]])
  
  sub_obj <- ScaleData(
    sub_obj,
    features = adt_features,
    verbose = FALSE
  )
  
  sub_obj <- RunPCA(
    sub_obj,
    assay = "ADT",
    features = adt_features,
    npcs = 30,
    reduction.name = "apca.B",
    reduction.key = "BAPC_",
    seed.use = 1234,
    verbose = FALSE
  )
  
  # ----- WNN -----
  
  set.seed(1234)
  
  sub_obj <- FindMultiModalNeighbors(
    sub_obj,
    reduction.list = list("harmony.B", "apca.B"),
    dims.list = list(1:25, 1:15),
    weighted.nn.name = "weighted.nn.B",
    knn.graph.name = "wknn.B",
    snn.graph.name = "wsnn.B",
    modality.weight.name = "RNA.weight.B",
    verbose = FALSE
  )
  
  # ----- SLM clustering -----
  
  for (res in resolutions) {
    
    sub_obj <- FindClusters(
      sub_obj,
      graph.name = "wsnn.B",
      algorithm = 3,
      resolution = res,
      random.seed = 1234,
      verbose = FALSE
    )
  }
  
  # ----- Stability evaluation -----
  
  ari_list <- list()
  jaccard_list <- list()
  
  for (i in seq_along(res_cols)) {
    
    col <- res_cols[i]
    
    original <- as.character(
      b.all@meta.data[sampled_cells, col]
    )
    
    reclustered <- as.character(
      sub_obj@meta.data[sampled_cells, col]
    )
    
    ari_list[[i]] <- data.frame(
      run = run_id,
      resolution = resolutions[i],
      ARI = adjustedRandIndex(original, reclustered),
      original_clusters = length(unique(original)),
      subsample_clusters = length(unique(reclustered))
    )
    
    j <- calculate_jaccard(
      original,
      reclustered
    )
    
    j$run <- run_id
    j$resolution <- resolutions[i]
    
    jaccard_list[[i]] <- j
  }
  
  ari <- do.call(rbind, ari_list)
  jaccard <- do.call(rbind, jaccard_list)
  
  elapsed <- as.numeric(
    difftime(Sys.time(), start_time, units = "mins")
  )
  
  message(
    "Finished replicate ", run_id,
    " | elapsed: ", round(elapsed, 2), " min"
  )
  
  # 不返回完整 Seurat 对象
  rm(sub_obj)
  gc(verbose = FALSE)
  
  list(
    ari = ari,
    jaccard = jaccard,
    elapsed_minutes = elapsed
  )
}


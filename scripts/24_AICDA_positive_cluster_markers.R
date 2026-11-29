# 24_AICDA_positive_cluster_markers.R
# Purpose: Resolution 0.6 markers and checkpoint
# Source: AICDA+ cells 聚类(1).R; original lines 604–685; adapted lines 606–687.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# 确定使用
Idents(aicda.pos.clean) <- "RNA_snn_res.0.6"
# ============================================================
# AICDA+ B-cell clustering
# Working resolution = 0.6
# Top marker discovery
# ============================================================
DefaultAssay(aicda.pos.clean) <- "RNA"
table(Idents(aicda.pos.clean))
# ============================================================
# Find positive markers for every cluster
# ============================================================

markers_06 <- FindAllMarkers(
  aicda.pos.clean,
  only.pos = TRUE,
  min.pct = 0.10,
  logfc.threshold = 0.25
)

dim(markers_06)
head(markers_06)

markers_06_qc <- markers_06 %>%
  filter(
    gene != "AICDA",
    p_val_adj < 0.05
  )

fc_col <- if (
  "avg_log2FC" %in% colnames(markers_06_qc)
) {
  "avg_log2FC"
} else {
  "avg_logFC"
}

fc_col

top15_06 <- markers_06_qc %>%
  group_by(cluster) %>%
  arrange(
    desc(.data[[fc_col]]),
    .by_group = TRUE
  ) %>%
  slice_head(n = 15) %>%
  ungroup()

print(
  top15_06 %>%
    select(
      cluster,
      gene,
      all_of(fc_col),
      pct.1,
      pct.2,
      p_val_adj
    ),
  n = Inf
)


marker_summary_06 <- top15_06 %>%
  group_by(cluster) %>%
  summarise(
    Top_markers = paste(
      gene,
      collapse = ", "
    ),
    .groups = "drop"
  )

print(
  marker_summary_06,
  n = Inf
)
saveRDS(
  aicda.pos.clean,
  "checkpoints/AICDA_positive_clean_reclustered.rds",
  compress = FALSE
)


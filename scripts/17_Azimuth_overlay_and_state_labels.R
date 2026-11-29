# 17_Azimuth_overlay_and_state_labels.R
# Purpose: Overlay reference labels on original WNN
# Source: AUTO(1).R; original lines 145–352; adapted lines 147–354.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# 回到你原来的 WNN UMAP 出图
# 释放 Azimuth 映射对象
rm(b.az, b.query)
gc()

# 重新载入原始 B-cell 对象
b.all <- readRDS(
  "checkpoints/Bcell_19clusters_final.rds"
)

pred <- readRDS(
  "data/reference/Dutto_B_Azimuth_predictions.rds"
)

# 检查细胞 ID 对齐
stopifnot(
  all(colnames(b.all) %in% rownames(pred))
)

# 将注释写入原始对象
b.all <- AddMetaData(
  b.all,
  metadata = pred[colnames(b.all), , drop = FALSE]
)

# 第一版 UMAP，先使用 L1 标签
p <- DimPlot(
  b.all,
  reduction = "wnn.umap.B",
  group.by = "az_predicted.celltype.l1",
  pt.size = 0.15,
  label = FALSE
) +
  ggplot2::labs(
    title = "Atlas-based B-cell annotation",
    subtitle = "Dutto CITE-seq | Massoni-Badosa Human Tonsil Atlas v2",
    color = "Predicted cell type"
  ) +
  ggplot2::theme(
    legend.text = ggplot2::element_text(size = 8)
  )

print(p)

#######################
library(Seurat)
library(ggplot2)
library(patchwork)

DefaultAssay(b.all) <- "RNA"

# 1. 获取现有 B-cell WNN UMAP 坐标
umap <- Embeddings(b.all[["wnn.umap.B"]])

df <- data.frame(
  UMAP1 = umap[, 1],
  UMAP2 = umap[, 2],
  cell = rownames(umap)
)

# 2. 获取 Azimuth 预测标签
df$Atlas <- as.character(
  b.all@meta.data[df$cell, "az_predicted.celltype.l1"]
)

# 3. 获取 AICDA 的 RNA 表达
aicda <- FetchData(
  b.all,
  vars = "AICDA",
  cells = df$cell
)

df$AICDA <- aicda[df$cell, "AICDA"]

# 4. 合并部分标签，仅用于绘图
df$State <- "Other / uncertain"

df$State[df$Atlas == "B naive"] <- "Naive B"
df$State[df$Atlas == "B activated"] <- "Activated B"

df$State[df$Atlas %in% c(
  "B memory", "FCRL4/5+ B memory"
)] <- "Memory B"

df$State[df$Atlas == "DZ GCB"] <- "GC-DZ"
df$State[df$Atlas == "LZ GCB"] <- "GC-LZ"

df$State[df$Atlas %in% c(
  "DZtoLZ GCB transition",
  "LZtoDZ GCB transition"
)] <- "GC transition"

df$State[df$Atlas == "Cycling DZ GCB"] <- "GC cycling"

df$State[df$Atlas %in% c(
  "PB", "PC", "prePB"
)] <- "PB / PC"

# 5. 指定清晰、固定的配色
# 1. 新的高对比度配色
state_colors <- c(
  "Naive B" = "#E69F00",
  "Activated B" = "#C62828",
  "Memory B" = "#229954",
  "GC-DZ" = "#2453A6",
  "GC-LZ" = "#AD42B5",
  "GC transition" = "#12B7C6",
  "GC cycling" = "#79513A",
  "PB / PC" = "#EC407A",
  "Other / uncertain" = "#AAAAAA"
)

df$State <- factor(
  df$State,
  levels = names(state_colors)
)

# 让细胞数量少的群体最后绘制，减少遮挡
state_n <- table(df$State)

df_plot <- df[
  order(
    as.numeric(state_n[as.character(df$State)]),
    decreasing = TRUE
  ),
]

# 2. 左图：仅显示细胞身份，不叠加黑圈
p1 <- ggplot(
  df_plot,
  aes(UMAP1, UMAP2)
) +
  geom_point(
    aes(color = State),
    size = 0.32,
    alpha = 0.9
  ) +
  scale_color_manual(
    values = state_colors,
    drop = FALSE
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        size = 4,
        alpha = 1
      ),
      ncol = 1
    )
  ) +
  coord_equal() +
  labs(
    title = "Atlas-based B-cell annotation",
    color = "Cell state"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.title = element_text(
      size = 16, face = "bold"
    ),
    legend.text = element_text(size = 14),
    legend.key.height = grid::unit(0.65, "cm"),
    plot.title = element_text(
      size = 17, face = "bold"
    )
  )

# 3. 右图：只展示 AICDA
df_pos <- df[
  !is.na(df$AICDA) & df$AICDA > 0,
]

p2 <- ggplot(df, aes(UMAP1, UMAP2)) +
  geom_point(
    color = "grey85",
    size = 0.23
  ) +
  geom_point(
    data = df_pos,
    aes(color = AICDA),
    size = 0.65,
    alpha = 1
  ) +
  scale_color_viridis_c(
    option = "plasma",
    begin = 0.1,
    end = 0.95,
    name = "AICDA\nexpression"
  ) +
  coord_equal() +
  labs(
    title = "AICDA expression"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      size = 17, face = "bold"
    ),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12)
  )

# 4. 双图，保留相同 UMAP 坐标
p_final <- p1 + p2 +
  plot_layout(widths = c(1.35, 1))

print(p_final)


# 18_Azimuth_AICDA_thresholds_and_reference_QC.R
# Purpose: AICDA threshold summaries and reference feature checks
# Source: AUTO(1).R; original lines 353–471; adapted lines 355–473.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# 1. 计算每个细胞状态的 AICDA 检出比例
aicda_summary <- df %>%
  filter(!is.na(State), !is.na(AICDA)) %>%
  group_by(State) %>%
  summarise(
    Total = n(),
    AICDA_Pos = sum(AICDA > 0),
    Percent = 100 * AICDA_Pos / Total,
    .groups = "drop"
  )

print(aicda_summary)

# 2. 绘制水平柱状图
p_bar <- ggplot(
  aicda_summary,
  aes(
    x = reorder(State, Percent),
    y = Percent,
    fill = State
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(
      label = sprintf(
        "%.1f%% (%d/%d)",
        Percent, AICDA_Pos, Total
      )
    ),
    hjust = -0.1,
    size = 4
  ) +
  scale_fill_manual(
    values = state_colors,
    guide = "none"
  ) +
  scale_y_continuous(
    limits = c(
      0,
      max(5, max(aicda_summary$Percent) * 1.3)
    )
  ) +
  coord_flip() +
  labs(
    title = "AICDA detection across B-cell states",
    x = NULL,
    y = "AICDA detected cells (%)"
  ) +
  theme_classic(base_size = 14)

print(p_bar)

# 从原始 RNA counts 提取每个细胞的 AICDA UMI
aicda_counts <- GetAssayData(
  b.all,
  assay = "RNA",
  layer = "counts"
)["AICDA", df$cell]

df$AICDA_UMI <- as.numeric(aicda_counts)

# 比较不同 UMI 阈值的检出比例
aicda_qc <- df %>%
  filter(!is.na(State)) %>%
  group_by(State) %>%
  summarise(
    Cells = n(),
    UMI_1plus = sum(AICDA_UMI >= 1),
    UMI_2plus = sum(AICDA_UMI >= 2),
    UMI_3plus = sum(AICDA_UMI >= 3),
    pct_1plus = 100 * UMI_1plus / Cells,
    pct_2plus = 100 * UMI_2plus / Cells,
    pct_3plus = 100 * UMI_3plus / Cells,
    .groups = "drop"
  )

print(aicda_qc)


# 读取已经下载的预构建参考对象
ref.model <- readRDS(
  "data/reference/Azimuth_Tonsil_v2/ref.Rds"
)

# 查看用于映射的参考降维特征
mapping.genes <- rownames(
  Loadings(ref.model[["refDR"]])
)

# 检查 AICDA 是否在其中
"AICDA" %in% mapping.genes

# 查看特征总数
length(mapping.genes)

# 提取之前被合并的 864 个细胞
other <- df %>%
  filter(State == "Other / uncertain")

# 按原始 Azimuth L1 标签拆分
other_breakdown <- other %>%
  group_by(Atlas) %>%
  summarise(
    Cells = n(),
    AICDA_Pos = sum(AICDA > 0, na.rm = TRUE),
    AICDA_Percent = round(
      100 * AICDA_Pos / Cells, 2
    ),
    .groups = "drop"
  ) %>%
  mutate(
    Group_Percent = round(
      100 * Cells / nrow(other), 2
    )
  ) %>%
  arrange(desc(Cells))

print(other_breakdown, n = Inf)

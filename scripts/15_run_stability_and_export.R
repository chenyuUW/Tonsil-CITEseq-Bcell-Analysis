# 15_run_stability_and_export.R
# Purpose: Run/resume and export ARI/Jaccard
# Source: boostrap_30times.R; original lines 317–426; adapted lines 319–428.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# ---------- 5. Checkpoint / 恢复机制 ----------

if (file.exists(checkpoint_file)) {
  
  results <- readRDS(checkpoint_file)
  message("Loaded existing checkpoint.")
  
} else {
  
  results <- list()
}

completed <- as.integer(names(results))
completed <- completed[!is.na(completed)]

pending <- setdiff(
  seq_len(n_repeats),
  completed
)

message("Remaining replicates: ", length(pending))

# ---------- 6. 正式运行 ----------

for (i in pending) {
  
  result <- run_one_subsample(i)
  
  results[[as.character(i)]] <- result
  
  # 每完成一轮立即保存
  saveRDS(
    results,
    checkpoint_file
  )
  
  rm(result)
  gc(verbose = FALSE)
  
  message("Checkpoint saved: replicate ", i)
}

# ---------- 7. 合并全部结果 ----------

ari_all <- do.call(
  rbind,
  lapply(results, function(x) x$ari)
)

jaccard_all <- do.call(
  rbind,
  lapply(results, function(x) x$jaccard)
)

# ---------- 8. 统计汇总 ----------

ari_summary <- aggregate(
  ARI ~ resolution,
  data = ari_all,
  FUN = function(x) {
    c(
      mean = mean(x),
      sd = sd(x),
      median = median(x),
      min = min(x),
      max = max(x)
    )
  }
)

jaccard_by_run <- aggregate(
  best_jaccard ~ run + resolution,
  data = jaccard_all,
  FUN = median
)

jaccard_summary <- aggregate(
  best_jaccard ~ resolution,
  data = jaccard_by_run,
  FUN = function(x) {
    c(
      mean = mean(x),
      sd = sd(x),
      median = median(x)
    )
  }
)

print(ari_summary)
print(jaccard_summary)

# ---------- 9. 导出 CSV ----------

write.csv(
  ari_all,
  file.path(out_dir, "ARI_all_replicates.csv"),
  row.names = FALSE
)

write.csv(
  jaccard_all,
  file.path(out_dir, "Jaccard_all_clusters.csv"),
  row.names = FALSE
)

write.csv(
  jaccard_by_run,
  file.path(out_dir, "Jaccard_median_by_run.csv"),
  row.names = FALSE
)

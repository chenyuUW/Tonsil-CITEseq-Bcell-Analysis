# 91_optional_Bcell_checkpoint_loader.R
# Purpose: Convenience reader for existing checkpoint
# Source: Bcell_cluster.R; original lines 1–3; adapted lines 1–5.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
b.all <- readRDS(
  "checkpoints/Bcell_19clusters_final.rds"
)

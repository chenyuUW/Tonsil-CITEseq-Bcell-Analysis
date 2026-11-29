# 90_optional_FCS_sample_metadata_check.R
# Purpose: Local FCS metadata only; do not publish identifiers
# Source: IDextraction.R; original lines 1–59; adapted lines 1–62.
# Execute from repository root; see scripts/README.md.
# Sequential research block; may depend on prior in-memory objects.

# Working research script; run selected blocks interactively from repository root.
# Original analytical parameters retained; local paths adapted. Not rerun for this archive.
# Local metadata inspection only; do not publish tube names or identifier mappings.
# Optional dependency setup: BiocManager::install("flowCore")
library(flowCore)
library(dplyr)
fcs <- read.FCS(
  "data/raw/Flow Cytometry Dataset/Panel1_Tcell_unstim_S03.fcs",
  transformation = FALSE,
  truncate_max_range = FALSE
)
keyword(fcs)

library(flowCore)

flow_dir <- "data/raw/Flow Cytometry Dataset"

fcs_files <- list.files(
  flow_dir,
  pattern = "\\.fcs$",
  full.names = TRUE
)

mapping <- lapply(fcs_files, function(f) {
  
  ff <- read.FCS(
    f,
    transformation = FALSE,
    truncate_max_range = FALSE
  )
  
  kw <- keyword(ff)
  
  data.frame(
    file = basename(f),
    tube_name = ifelse(
      "TUBE NAME" %in% names(kw),
      kw[["TUBE NAME"]],
      NA
    )
  )
})

mapping <- dplyr::bind_rows(mapping)
head(mapping)
mapping$sample_code <- sub(
  ".*_(S\\d+)\\.fcs$",
  "\\1",
  mapping$file
)
sample_mapping <- mapping %>%
  dplyr::select(sample_code, tube_name) %>%
  dplyr::distinct() %>%
  dplyr::arrange(sample_code)

sample_mapping

sample_mapping %>%
  dplyr::filter(
    sample_code %in% c("S03", "S05", "S06", "S16", "S17", "S22")
  )


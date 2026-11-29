# Input data and execution

Download `CITEseq TCR BCR Dataset.zip` from [Zenodo 21799990](https://zenodo.org/records/21799990). The archive includes Cell Ranger RNA/ADT matrices and paired receptor outputs; only RNA and ADT matrices are used by the main workflow. Exact local file hashes have not been verified. Keep inputs outside Git tracking.

Expected layout (adjust if extracted folder structure differs):

```text
data/raw/CITEseq/
  CITEseq_S03/  CITEseq_S05/  CITEseq_S06/
  CITEseq_S16/  CITEseq_S17/  CITEseq_S22/
  # each: matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz
 data/reference/Azimuth_Tonsil_v2/
  ref.Rds
  idx.annoy
 data/reference/Dutto_B_query.rds
 checkpoints/
```

The first three samples are D21; the last three are T21. Original study sample labels are used for donor-level grouping. No raw FCS tube-name mappings are included.

Reference: [Human Tonsil Azimuth files](https://zenodo.org/records/10520081). Verify the exact version against the original analysis. The mapping script checks two files and requires a separately prepared RNA-only query checkpoint (the original query-preparation code was not supplied).

## Environments

- Original RNA/ADT WNN and stability workflow: Seurat 4, Harmony, Matrix, ggplot2, dplyr, patchwork, clustree, DESeq2, EnsDb.Hsapiens.v86, mclust; QC diagnostics also use AnnotationDbi and org.Hs.eg.db.
- Reference mapping: Seurat 5.5.0 / Azimuth 0.5.1 as recorded in the script, with a compatible SeuratObject version. The exact installed dependency versions should be captured with `sessionInfo()`.
- Optional FCS inspection: flowCore. Do not publish metadata that could identify participants.

Open R from the repository root and execute the numbered modules in their same-session groups in the order described in [scripts/README.md](../scripts/README.md). The scripts are research-stage working scripts, not a tested unattended pipeline. No R runtime was available during packaging. The historical `.RData` reload in the main script has been commented out to prevent replacement of in-memory objects; only enable it after checking the workspace contents. Keep the existing checkpoint safe and verify cluster labels before downstream selection.

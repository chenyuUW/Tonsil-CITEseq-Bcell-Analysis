# Script execution guide

The nine original working R scripts are now divided into smaller numbered modules. All path-adapted source lines are preserved in their original order within each source file, including parameters, exploratory branches, comments and checkpoints. The previous portability edits (relative data paths, commented package installations and disabled historical workspace reload) are retained. No statistical method is changed. See [source_map.csv](source_map.csv).

Start R from the repository root. Configure dependencies and library paths in the [data guide](../data/README.md); check installed versions. Modules within a group share in-memory objects: do not run each with a separate Rscript process. Run one `source()` call at a time and inspect outputs, especially before applying hard-coded manual annotations. `print.eval = TRUE` displays visible diagnostics and plots. The groups below are not an unattended workflow.

## 1. Optional preliminary QC

Run in a separate exploratory session. 00c is the historical WNN trial without Harmony, not the primary analysis. Run after 00a and 00b for loaded dependencies. Start a clean session before 01.

```r
source("scripts/00a_QC_threshold_diagnostics.R", print.eval = TRUE)
source("scripts/00b_QC_retention_by_sample.R", print.eval = TRUE)
source("scripts/00c_exploratory_WNN_without_Harmony.R", print.eval = TRUE)
```

## 2. Primary RNA/ADT workflow (same R session)

Use Seurat 4-compatible environment. Run in order, reviewing outputs. Before 07 verify historical 0–78 cluster identities against marker patterns; IDs alone are insufficient. 08 preserves the original full workspace save (potentially large). 09 is exploratory; 10 resets the primary B-cell subset from obj.all. Review hard-coded parent/child identities before 13. Output: checkpoints/Bcell_19clusters_final.rds (19 selected original clusters, not 19 new clusters).

```r
source("scripts/01_import_and_filter_samples.R", print.eval = TRUE)
source("scripts/02_remove_Y_genes_and_merge.R", print.eval = TRUE)
source("scripts/03_global_RNA_ADT_WNN.R", print.eval = TRUE)
source("scripts/04_global_lineage_marker_review.R", print.eval = TRUE)
source("scripts/05_mixed_cluster_quality_review.R", print.eval = TRUE)
source("scripts/06_Bcell_subtype_marker_review.R", print.eval = TRUE)
source("scripts/07_manual_immune_cell_annotation.R", print.eval = TRUE)
source("scripts/08_GC_pseudobulk_and_AICDA.R", print.eval = TRUE)
source("scripts/09_exploratory_Bcell_selection_PCA.R", print.eval = TRUE)
source("scripts/10_primary_Bcell_selection_PCA.R", print.eval = TRUE)
source("scripts/11_Bcell_Harmony_ADT_WNN.R", print.eval = TRUE)
source("scripts/12_Bcell_resolution_sweep.R", print.eval = TRUE)
source("scripts/13_Bcell_split_review_and_checkpoint.R", print.eval = TRUE)
```

## 3. Stability assessment (independent branch)

Use a clean compatible Seurat 4 session after 13. 30 donor-stratified 80% subsamples without replacement. Resume only checkpoints from the same inputs/settings. Not a prerequisite for Azimuth.

```r
source("scripts/14_stability_setup_and_subsample_function.R", print.eval = TRUE)
source("scripts/15_run_stability_and_export.R", print.eval = TRUE)
```

## 4. Reference mapping and extraction (new session)

Use Seurat 5/Azimuth-compatible environment. Supply the original data/reference/Dutto_B_query.rds and Human Tonsil Atlas v2 reference first; query construction is absent. 16–18 share a session; 19 performs strict integration independently with matching predictions and B-cell checkpoint. 20 saves Bcell_AICDA_positive.rds. The historical prediction-count assertion (28,718) is retained.

```r
source("scripts/16_Azimuth_reference_mapping.R", print.eval = TRUE)
source("scripts/17_Azimuth_overlay_and_state_labels.R", print.eval = TRUE)
source("scripts/18_Azimuth_AICDA_thresholds_and_reference_QC.R", print.eval = TRUE)
source("scripts/19_integrate_Azimuth_predictions.R", print.eval = TRUE)
source("scripts/20_extract_AICDA_positive.R", print.eval = TRUE)
```

## 5. AICDA-positive RNA-only reclustering (same compatible session)

21–25 share objects. 22 excludes specified atlas labels; CAPC7 upper-tail inspection is diagnostic. 23 compares resolutions; 24 selects 0.6 and saves AICDA_positive_clean_reclustered.rds. Review historical cluster IDs before split tests and projection in 25.

```r
source("scripts/21_AICDA_positive_initial_PCA.R", print.eval = TRUE)
source("scripts/22_AICDA_positive_lineage_cleanup_PCA.R", print.eval = TRUE)
source("scripts/23_AICDA_positive_reclustering.R", print.eval = TRUE)
source("scripts/24_AICDA_positive_cluster_markers.R", print.eval = TRUE)
source("scripts/25_AICDA_candidate_gene_visualization.R", print.eval = TRUE)
```

## 6. Other utilities

- `90_optional_FCS_sample_metadata_check.R`: local tube-name/sample-code inspection, not RNA/ADT analysis. Do not publish identifying metadata.
- `91_optional_Bcell_checkpoint_loader.R`: original three-line checkpoint reader.

## Source provenance

| Module | Original source | Original lines | Purpose |
|---|---|---:|---|
| `00a_QC_threshold_diagnostics.R` | `batch.R` | 1–399 | QC thresholds and sensitivity |
| `00b_QC_retention_by_sample.R` | `batch.R` | 400–536 | Per-sample QC retention |
| `00c_exploratory_WNN_without_Harmony.R` | `batch.R` | 537–767 | Historical WNN trial; not primary workflow |
| `01_import_and_filter_samples.R` | `2nd test(1).R` | 1–113 | Import six RNA/ADT samples and primary QC |
| `02_remove_Y_genes_and_merge.R` | `2nd test(1).R` | 114–233 | Y-linked gene removal and merge |
| `03_global_RNA_ADT_WNN.R` | `2nd test(1).R` | 234–364 | RNA/ADT PCA, Harmony, WNN, clustering and UMAP |
| `04_global_lineage_marker_review.R` | `2nd test(1).R` | 365–660 | ADT/RNA markers and cluster expression export |
| `05_mixed_cluster_quality_review.R` | `2nd test(1).R` | 661–946 | Lineage scores, mixed cluster QC |
| `06_Bcell_subtype_marker_review.R` | `2nd test(1).R` | 947–1059 | B-cell subtype marker inspection |
| `07_manual_immune_cell_annotation.R` | `2nd test(1).R` | 1060–1377 | Apply historical manual labels and visualize |
| `08_GC_pseudobulk_and_AICDA.R` | `2nd test(1).R` | 1378–1617 | Donor DESeq2, GC AICDA and workspace save |
| `09_exploratory_Bcell_selection_PCA.R` | `2nd test(1).R` | 1618–1980 | Candidate mixed clusters and PCA QC |
| `10_primary_Bcell_selection_PCA.R` | `2nd test(1).R` | 1981–2275 | Select 19 original clusters and recalculate PCA |
| `11_Bcell_Harmony_ADT_WNN.R` | `2nd test(1).R` | 2276–2467 | B-cell Harmony, ADT PCA and WNN |
| `12_Bcell_resolution_sweep.R` | `2nd test(1).R` | 2468–2565 | Clustering resolution comparisons |
| `13_Bcell_split_review_and_checkpoint.R` | `2nd test(1).R` | 2566–3059 | Parent-child marker/donor comparisons and checkpoint |
| `14_stability_setup_and_subsample_function.R` | `boostrap_30times.R` | 1–316 | Donor-stratified resampling and stability functions |
| `15_run_stability_and_export.R` | `boostrap_30times.R` | 317–426 | Run/resume and export ARI/Jaccard |
| `16_Azimuth_reference_mapping.R` | `AUTO(1).R` | 1–144 | Run reference mapping and save predictions |
| `17_Azimuth_overlay_and_state_labels.R` | `AUTO(1).R` | 145–352 | Overlay reference labels on original WNN |
| `18_Azimuth_AICDA_thresholds_and_reference_QC.R` | `AUTO(1).R` | 353–471 | AICDA threshold summaries and reference feature checks |
| `19_integrate_Azimuth_predictions.R` | `03_AICDA_after_Azimuth(1).R` | 1–81 | Strict cell ID matching and annotation checkpoint |
| `20_extract_AICDA_positive.R` | `extract_AICDA_positive.R` | 1–173 | Raw UMI >= 1 selection and summaries |
| `21_AICDA_positive_initial_PCA.R` | `AICDA+ cells 聚类(1).R` | 1–128 | Initial RNA PCA and loading QC |
| `22_AICDA_positive_lineage_cleanup_PCA.R` | `AICDA+ cells 聚类(1).R` | 129–274 | Atlas-label exclusions and PCA |
| `23_AICDA_positive_reclustering.R` | `AICDA+ cells 聚类(1).R` | 275–603 | RNA graph, resolution sweep and split review |
| `24_AICDA_positive_cluster_markers.R` | `AICDA+ cells 聚类(1).R` | 604–685 | Resolution 0.6 markers and checkpoint |
| `25_AICDA_candidate_gene_visualization.R` | `AICDA+ cells 聚类(1).R` | 686–846 | Candidate gene plots, heatmap and cluster projection |
| `90_optional_FCS_sample_metadata_check.R` | `IDextraction.R` | 1–59 | Local FCS metadata only; do not publish identifiers |
| `91_optional_Bcell_checkpoint_loader.R` | `Bcell_cluster.R` | 1–3 | Convenience reader for existing checkpoint |

## Static verification and limitations

The module bodies reconstruct all nine prior adapted scripts exactly (before added headers and terminal newline). Split points were checked for balanced delimiters and reviewed at expression boundaries. This is not a full R syntax parse or runtime test: R and original data/checkpoints were not available. No automatic runner is provided because scientific decisions require review. Original missing query preparation and environment compatibility remain unresolved.

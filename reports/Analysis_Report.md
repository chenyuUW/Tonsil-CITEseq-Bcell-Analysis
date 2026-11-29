# Multimodal single-cell analysis of human tonsil B cells and AICDA-associated states

## 1. Background, hypothesis and objectives

Class-switch recombination (CSR) and somatic hypermutation (SHM) are two distinct biological processes in B-cell biology, both initiated by activation-induced cytidine deaminase (AID), encoded by *AICDA*. Despite this shared molecular feature, B cells undergoing CSR and SHM may exhibit distinct transcriptional programs.

[Roco et al. (2019)](https://doi.org/10.1016/j.immuni.2019.07.001) demonstrated that CSR occurs predominantly before B cells enter germinal centers (GCs) and becomes substantially less frequent following GC differentiation. This finding, together with discussions with researchers specializing in B-cell biology, motivated the broader working hypothesis that **CSR occurs predominantly outside germinal centers, whereas SHM is primarily associated with B cells within germinal centers.**

Based on this biological framework, this project investigates whether transcriptionally distinguishable subpopulations can be identified within AICDA-expressing B cells through systematic refinement of clustering granularity and resolution. Multimodal immune-cell classification, B-cell-specific reclustering, clustering stability assessment, reference-based cell-state annotation and differential gene expression analysis are employed to explore transcriptional heterogeneity.

The ultimate objective is to identify candidate molecular markers or gene expression signatures that may distinguish CSR-associated from SHM-associated B-cell states at the single-cell transcriptomic level. These candidate features provide a basis for subsequent spatial evaluation using complementary Xenium and Visium HD datasets.

## 2. Data source and study design

This study uses publicly available human tonsil CITE-seq data from Dutto et al. (2026), [Altered follicular immunity in secondary lymphoid organs is associated with interferon hyperactivity in Down syndrome](https://doi.org/10.64898/2026.08.04.741562).

The dataset comprises six biological samples from two experimental groups:

| Condition | Sample IDs | Number of donors |
|---|---|---:|
| Disomy 21 (D21) | S03, S05, S06 | 3 |
| Trisomy 21 (T21) | S16, S17, S22 | 3 |

Both gene expression (RNA) and antibody-derived tag (ADT) count matrices were obtained from the Cell Ranger-processed [public dataset](https://doi.org/10.5281/zenodo.21799990).

The availability of paired transcriptomic and surface protein measurements enables multimodal immune-cell classification and provides a biological framework for identifying and refining B-cell populations prior to AICDA-focused transcriptional analysis.

The analytical workflow comprises sample-level quality control, multimodal data integration, immune-cell annotation, donor-level differential expression analysis, B-cell reclustering, clustering stability assessment, reference atlas mapping and AICDA-associated cell-state characterization.

## 3. Initial QC and threshold diagnostics

The main `process_sample_qc()` function applies the following inclusive filters before merging:

| Metric | Retained interval |
|---|---|
| `nFeature_RNA` | 200–5,000 |
| `nCount_RNA` | 700–30,000 |
| `percent.mt` | ≤25% |

Mitochondrial fraction is computed with `PercentageFeatureSet(pattern = "^MT-")`. Per-sample pre/post-filter counts and total retained cells are printed. These thresholds, rather than an assumed alternative from the presentation or another analysis, define the main code path.

The separate `batch.R` diagnostic script counts individual filter failures; evaluates leave-one-criterion-out retention; tabulates combinations of failed filters; and explores upper feature thresholds (5,000–10,000 in steps of 100) and upper UMI thresholds (30,000–60,000 in steps of 500). Its grid search compares retained cell counts with the hard-coded target 92,350; that target is not an observed result of the packaged run. Some diagnostic blocks use strict inequalities, whereas the main multimodal code uses inclusive thresholds. The exploratory threshold grid is not automatically substituted into the main QC.

Y-chromosome genes are retrieved using `EnsDb.Hsapiens.v86`, intersected with each RNA assay, removed from the raw RNA matrix, and checked for residual Y genes before merging. Sample-prefixed barcodes preserve unique cell identities. No independent doublet-calling algorithm or ambient RNA correction is executed; later cluster-level QC flags mixed profiles instead.

## 4. Global multimodal clustering and manual immune-cell annotation

| Step | Code-defined method |
|---|---|
| RNA normalization | `LogNormalize` |
| RNA variable features | `vst` (default feature number in this block) |
| RNA PCA | 50 PCs after scaling |
| RNA batch correction | Harmony grouped by `patient` |
| ADT normalization | CLR, `margin = 2` |
| ADT PCA | 30 PCs, all ADT features scaled |
| WNN | Harmony dimensions 1–50 and ADT PCs 1–30 |
| Global clustering | `FindClusters(graph.name = "wsnn", algorithm = 3, resolution = 4)` |
| UMAP | `weighted.nn`, seed 1234 |

The global script implements manual annotation, rather than importing the source authors' cell labels. ADT dot plots use author-inspired markers (CD19, IgD, CD27, CD38, CD3, CD4, CD8, CD123, CD11c, CD56 and TCR Vδ2); RNA lineage markers provide additional evidence. `AverageExpression()` generates a cluster-level RNA lineage table, exported as `results/all_clusters_RNA_lineage_validation.csv` in the adapted script. `AddModuleScore()` computes B, T, CD4, CD8, γδ T, NK, cDC and pDC scores. Suspect clusters are inspected against reference clusters using lineage scatter plots, RNA count/feature distributions and UMAP positions. Mixed or unresolved signals do not establish doublet identity on their own.

The final hard-coded annotation maps original cluster IDs 0–78 to 13 labels. The implemented assignments, not tentative comments from earlier inspection blocks, are authoritative for downstream code:

| Major label | Original clusters |
|---|---|
| B_Naive | 0, 2, 9, 29, 31, 35, 76 |
| B_Mem | 7, 16, 19 |
| B_GC | 15, 23, 39, 42, 55, 57, 61 |
| B_PB | 38, 66 |
| CD4 | 33 original cluster IDs |
| CD8 | 12 original cluster IDs |
| CD3_GD / CD3_DN | 2 / 2 original cluster IDs |
| NK / ILC | 2 / 2 original cluster IDs |
| cDC / pDC | 1 / 2 original cluster IDs |
| Others | 36, 67, 73, 75 |

These labels are operational, marker-guided interpretations tied to the historical cluster IDs; a fresh run must check that its cluster composition matches before applying this map.

![Global WNN](../figures/01_global_WNN.png)

*Historical illustration of the annotated WNN embedding, not a newly generated output.*

## 5. Donor-level GC B-cell differential expression

The main script selects `major_celltype == "B_GC"`, extracts raw RNA counts, and sums counts gene by gene within each donor using `Matrix::rowSums()`. The pseudobulk matrix has one column per donor represented in the selected cells. The DESeq2 model is `~ condition`, with D21 as the reference; genes with total counts below 10 across pseudobulk samples are removed. `results(dds, contrast = c("condition", "T21", "D21"))` returns the gene-level comparison and the code extracts the AICDA row.

Additional blocks plot donor-level `log2(normalized counts + 1)`, raw per-cell AICDA UMIs and donor-specific fractions of cells with zero versus positive AICDA counts. The statistical unit for DESeq2 is the donor, not the cell. The code does not save a standalone DESeq2 result CSV; the supplied original presentation values are supplementary only. With three donors per condition, the design has limited power and cannot establish equivalence.

## 6. B-cell refinement, PCA diagnostics and WNN reclustering

The first exploratory B-cell selection adds clusters 36 and 67 to the 19 manually annotated B-cell clusters. The script re-normalizes RNA, selects 2,000 variable features and removes AICDA from the features used for PCA without removing it from the RNA assay. Immunoglobulin genes remain eligible. PCA loadings and original-cluster PC scores are inspected for B-cell, T-cell, cytotoxic and proliferation programs. Code comments identify CD3D, CD3E and CD2 in T-associated loadings and CD8A, CD8B and NKG7 in cytotoxic-associated loadings; these are recorded diagnostic observations, not newly calculated outputs.

The primary analysis then explicitly selects only the 19 original B-cell clusters (7 naive, 3 memory, 7 GC and 2 plasmablast). Original cluster IDs are preserved as `global_cluster`. The final checkpoint assertion checks that clusters 36, 67 and 73 are absent. The number 19 denotes the *original global clusters selected*, not a fixed number of new B-cell clusters. The subsequent Azimuth script checks that the prediction table contains 28,718 rows, an expected historical value rather than an independently verified count here.

| B-cell-specific step | Parameter |
|---|---|
| RNA | LogNormalize, scale factor 10,000; 2,000 HVGs |
| PCA | AICDA excluded from PCA features; 50 PCs |
| Harmony | `patient`, on `pca.B` |
| ADT | CLR margin 2, all features, 30 PCs |
| WNN | Harmony 1–25, ADT 1–15 |
| SLM resolutions | 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0 |
| Clustering / UMAP seeds | 1234 |

The code compares resolutions through cluster sizes, UMAPs, `clustree()`, parent–child contingency tables and selected within-parent `FindMarkers()` contrasts (min.pct 0.10, logfc.threshold 0.25). The displayed marker comparisons exclude AICDA and inspect donor proportions. The main script stores the multi-resolution object as `checkpoints/Bcell_19clusters_final.rds`; it does not explicitly set a final single B-cell clustering resolution. The historical workspace reload is disabled in this package to avoid accidentally replacing objects during an interactive run.

![B-cell WNN](../figures/04_Bcell_WNN_AICDA.png)

*Historical B-cell embedding and AICDA visualization.*

## 7. Donor-stratified clustering stability

`boostrap_30times.R` (renamed `14_stability_setup_and_subsample_function.R` and `15_run_stability_and_export.R`) performs 30 repeated subsamples. Each draw retains floor(0.8 × donor cell count) cells per donor without replacement, using seed `20261011 + run_id`. This is repeated stratified subsampling, not a classical bootstrap. RNA/ADT assays are reconstructed from raw counts, and RNA preprocessing, AICDA-excluded PCA, Harmony, ADT preprocessing, WNN and SLM clustering are repeated. The stability script fixes downstream seeds at 1234.

For resolutions 0.8, 1.0, 1.2 and 1.5, original and reclustered labels are compared on exactly the retained cells. `adjustedRandIndex()` compares entire partitions. For each original cluster, Jaccard similarity is calculated against each new cluster as intersection divided by union, and the largest value is retained; this is best-match scoring, not one-to-one cluster matching. Median best-match Jaccard is summarized per run/resolution, and ARI and Jaccard summaries are calculated across runs.

Checkpointing allows unfinished replicates to resume. The code writes `ARI_all_replicates.csv`, `Jaccard_all_clusters.csv` and `Jaccard_median_by_run.csv` under `checkpoints/Bcell_stability/`. The original CSVs are not supplied; the historical summary is linked separately. Stability is not external validation or proof of biological cell identity.

## 8. Reference-based cell-state annotation

`AUTO(1).R` explicitly calls `RunAzimuth()` using a separately prepared `Dutto_B_query.rds`, the local Human Tonsil Atlas v2 reference (`ref.Rds`, `idx.annoy`), RNA assay, L1 and L2 annotation levels, and `do.adt = FALSE`. The recorded mapping environment is Seurat 5.5.0 / Azimuth 0.5.1. This is active reference mapping, not merely reading precomputed labels. The query-preparation script is not supplied.

Prediction labels, prediction scores and available mapping-score columns are extracted by pattern, prefixed `az_` and saved. `03_AICDA_after_Azimuth(1).R` checks exact equality of cell ID sets, reorders the prediction rows to match the B-cell object, verifies identical order, and integrates metadata. The original WNN embedding is retained. Atlas labels are grouped for visualization into naive, activated, memory, GC-DZ, GC-LZ, GC transition, GC cycling, PB/PC and Other/uncertain states.

The reference inspection code obtains features from `Loadings(ref.model[["refDR"]])` and tests whether AICDA is present. The script prints the result but does not assert the answer. If AICDA participates in reference mapping, its enrichment across predicted states is not independent evidence for the transferred labels; the historical reference-feature observation should be checked against the actual reference version.

![Atlas mapping](../figures/07_Azimuth_annotation.png)

*Historical atlas-label visualization; predictions are not independent ground truth.*

## 9. AICDA detection and positive-cell extraction

`AUTO(1).R` calculates within-state detection fractions for raw UMI thresholds ≥1, ≥2 and ≥3, using each state's cell count as the denominator. This is a descriptive detection-threshold comparison, not a full reclustering or DEG sensitivity analysis at all three thresholds.

`extract_AICDA_positive.R` retrieves raw RNA counts and defines `AICDA_status` from `AICDA_UMI >= 1`; only cells satisfying this condition are selected. L1/L2 label composition, donor and condition counts, within-label positivity and L2 mean AICDA UMI are printed. The subset is saved as `checkpoints/Bcell_AICDA_positive.rds`. The code is authoritative for this threshold; the historical presentation contains an inconsistent >1 label and is not used to redefine it.

## 10. RNA-only AICDA-positive reclustering and marker exploration

The final script initially runs RNA normalization, 2,000 HVGs and AICDA-excluded 30-PC PCA on the positive subset, inspects PC loadings and relative variance within those 30 PCs, then excludes cells assigned to the following Azimuth L1 categories: `CD4 TCM`, `CD4 TFH`, `CD4 TREG`, `CD8 T`, `Cycling T` and `preMBC/doublet`. This is an operational exclusion rule, not a comprehensive validation of every remaining cell. The script reruns RNA normalization, variable-feature selection and PCA on the cleaned subset. It examines CAPC7 scores by L1 label and the upper 5% of scores, without applying that quantile as a further exclusion filter.

| Step | Code-defined setting |
|---|---|
| RNA | LogNormalize, 10,000 scale factor, 2,000 HVGs |
| PCA | 30 PCs; AICDA excluded |
| Neighbors / UMAP | PCs 1–15 |
| Clustering | SLM, resolutions 0.2, 0.4, 0.6, 0.8, 1.0 |
| Working resolution | 0.6 (`RNA_snn_res.0.6`) |
| Positive markers | `FindAllMarkers(only.pos = TRUE, min.pct = 0.10, logfc.threshold = 0.25)` |
| Marker display filter | AICDA excluded; adjusted P < 0.05 |

No ADT WNN or new Harmony correction is performed in this final RNA-only reclustering. The script compares cluster resolutions using `clustree`, ARI between 0.4 and 0.6, a selected parent–child split at 0.6 versus 0.8, and donor composition. It reports top 15 markers per cluster and draws top 10 marker dot plots and heatmaps. Candidate diagnostic genes include B-lineage markers CD79A/MS4A1/CD19/PAX5, T-lineage markers CD3D/CD3G, BCL6/AICDA, PLK1/UBE2C, FCRL4/ITGAX/TNFRSF13B and MCM10/MCM4/UNG. The code separately visualizes AICDA, APEX1, APEX2 and UNG and projects cluster 4 onto the original WNN embedding by matching cell IDs. These are queried candidate genes and states, not independently established CSR/SHM-specific markers.

The cleaned reclustered object is saved as `checkpoints/AICDA_positive_clean_reclustered.rds`. Full marker output tables were not supplied. No validated CSR-versus-SHM classifier is implemented.

![Marker heatmap](../figures/13_AICDA_marker_heatmap.png)

*Historical marker visualization; the exact AICDA inclusion threshold for the original figure must be checked against its saved object.*

## 11. Limitations, reproducibility and attribution

- Manual global labels depend on the historical cluster numbering. Mixed-lineage profiles and atlas predictions are not ground truth; no dedicated doublet or ambient-RNA correction was implemented.
- Donor correction may remove condition-associated variation; six donors limit disease-level inference. Cell-level marker comparisons are exploratory rather than donor-level tests.
- AICDA detection is sparse and does not establish enzyme activity, CSR or SHM. RNA-only clustering may reflect GC differentiation, activation or cell-cycle programs. Cross-platform comparison and read-level or receptor-based validation are future objectives, not completed code paths.
- The original data, full outputs, checkpoint objects, exact package lockfiles and query-preparation code are missing from this repository. The supplied scripts are interactive research records with multiple exploratory branches; they are not a tested unattended pipeline. Numerical outputs cannot be verified without rerunning the analysis or inspecting saved outputs.

The original data acquisition and Cell Ranger processing belong to the source study authors; the reference atlas belongs to its authors. This repository documents the secondary analytical work, including manual annotation, multimodal integration, cluster QC and stability, active reference mapping and AICDA-focused analysis. Original working script bodies are retained in path-adapted, numbered modules; presentation-only evidence remains clearly separated. Confirm release permission before publication.

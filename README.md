# Tonsil CITE-seq B-cell Analysis

A code-centered secondary analysis of human tonsil CITE-seq data from Dutto et al., reconstructing selected RNA/ADT analytical steps and extending them to B-cell refinement, clustering stability, reference-based annotation and exploratory AICDA-associated transcriptional states.

![Global immune-cell WNN embedding](figures/01_global_WNN.png)

*Historical visualization of manual immune-cell annotation; not regenerated from the packaged scripts.*

## Research objective

Class-switch recombination (CSR) and somatic hypermutation (SHM) are two distinct biological processes, both initiated by activation-induced cytidine deaminase (AID), encoded by *AICDA*. Despite this shared molecular feature, B cells undergoing CSR and SHM may exhibit distinct transcriptional programs.

This project investigates whether varying clustering resolutions and refining the granularity of cell-state classification can reveal transcriptionally distinguishable subpopulations within AICDA-expressing B cells. Through systematic reclustering, clustering stability assessment and differential gene expression analysis, the project aims to identify candidate transcriptional markers or gene signatures that may distinguish CSR-associated from SHM-associated B-cell states.

These candidate features can subsequently be evaluated using complementary Xenium and Visium HD spatial transcriptomic analyses, based on the working hypothesis that CSR occurs predominantly before or outside germinal centers, whereas SHM is primarily associated with germinal center B cells.

## Project highlights

- Per-sample RNA QC and threshold diagnostics, Y-chromosome gene exclusion, donor-aware Harmony and RNA/ADT weighted nearest-neighbor (WNN) analysis.
- ADT-first, RNA-supported manual immune-cell annotation, including lineage-marker, module-score and mixed-profile QC.
- Donor-level GC B-cell pseudobulk differential expression with DESeq2 (T21 versus D21).
- B-cell selection from 19 original global clusters, PCA-loading diagnostics, AICDA-excluded RNA PCA, multimodal reclustering and parent–child cluster comparisons.
- Thirty donor-stratified 80% subsamples without replacement, with ARI and best-match Jaccard evaluation across four resolutions.
- Locally executed Azimuth reference mapping, L1/L2 label integration, raw AICDA UMI threshold summaries and RNA-only AICDA-positive reclustering.

[Code-based analysis report](reports/Analysis_Report.md) · [Script guide and provenance](scripts/README.md) · [Input data and execution](data/README.md)

## Repository organization

- `scripts/`: 30 numbered R modules derived from nine original scripts, with execution guide and source map.
- `reports/`: methods and limitations grounded in the scripts.
- `figures/` and `supplementary/`: historical presentation figures and transcribed summaries, kept separate from code-verified methods.
- `results/`: documentation of generated outputs; original output tables are not included.
- `data/`: input layout and environment instructions.

## Data and attribution

- Dutto et al. (2026), [Altered follicular immunity in secondary lymphoid organs is associated with interferon hyperactivity in Down syndrome](https://doi.org/10.64898/2026.08.04.741562) (preprint); [source dataset](https://doi.org/10.5281/zenodo.21799990).
- Massoni-Badosa et al. (2024), [An atlas of cells in the human tonsil](https://pubmed.ncbi.nlm.nih.gov/38301653/); [Azimuth reference files](https://zenodo.org/records/10520081).

This is a secondary analysis, not a complete reproduction of the source paper. The code documents analytical procedures, not independently verified numerical outcomes. Raw inputs, checkpoint objects and original output tables are not redistributed; scripts have been split at analytical stage boundaries and have not been rerun end to end. Review release permissions before publication.

## Related projects

- [Xenium Tonsil Spatial Analysis](https://github.com/chenyuUW/Xenium-Tonsil-Spatial-Analysis)
- [Visium HD Tonsil Spatial Analysis](https://github.com/chenyuUW/Visium-HD-Tonsil-Spatial-Analysis)

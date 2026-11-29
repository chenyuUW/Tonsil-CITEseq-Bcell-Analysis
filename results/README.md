# Generated outputs

This folder does not contain original R output tables. Historical presentation-derived numbers are stored separately in [supplementary](../supplementary/README.md).

The adapted main script writes `results/all_clusters_RNA_lineage_validation.csv`. The stability script writes `ARI_all_replicates.csv`, `Jaccard_all_clusters.csv` and `Jaccard_median_by_run.csv` within `checkpoints/Bcell_stability/`. The other scripts save intermediate/final RDS checkpoints and print summary/marker tables in R; they do not necessarily export those tables as CSVs. Retain the original generated output files locally when rerunning. Generated results and checkpoints are excluded from Git by default.

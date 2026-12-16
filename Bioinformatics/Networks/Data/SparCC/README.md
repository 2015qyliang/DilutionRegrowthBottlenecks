# SparCC estimates from FastSpar

[Table S15](../../../../Table_S15/) · [Summary script](../../01_NetworkSummary.R) · [Checks](../../Check_signs.R) · [Inference](../../Inference/SparCC_sensitivity_pipeline.py)

These files cover the six treatments in Supplementary Methods S8. FastSpar v1.0.0 used 100 iterations, 10 exclusion iterations and an exclusion threshold of 0.1. The [run manifest](run_manifest.json) records the original parameter grid and SHA-256 digests of the [input matrices](../../Inference/00-splitGP/). The tables here retain the reported 20% prevalence threshold, at least five detections and mean relative abundance of at least 0.01%. The full treatment matrices pass 732, 467, 129, 122, 118 and 75 OTUs in D0, D1, D3, D5, D6 and D7, respectively.

## Full treatment networks · sheet 4

- The six [candidate edge files](Edges/) are copies of the original prev20 stability exports named `edge_selection_frequency_n14.csv.gz`, renamed by treatment. They contain 31,405 candidate pairs across treatments. The `rho` and `p` columns come from the full treatment fits. Only the frequency columns refer to the 14-sample subsets.
- Select absolute correlations of at least 0.5, 0.6, 0.7 or 0.8 and raw P ≤ 0.001 from 1,000 null datasets. The coefficient gives the sign. The [24 full-sample summaries](network_metrics_prevalence_rho.tsv) count connected OTUs as nodes. [Module assignments](modules.tsv) include isolates, coded −1. Modularity uses the absolute correlation as the weight.
- These files contain the candidates needed to check the published thresholds. They do not contain all pairwise correlations or the null matrices.

## Networks of 14 samples · sheet 5

The [replicate table](stability_common_n_replicates.tsv) contains sample IDs and counts for 402 sample sets at four cutoffs, giving 1,608 rows. D0 and D1 each supply their single set of 14 samples. D3, D5, D6 and D7 each supply 100 subsets. Replicates are indexed from zero. The full-treatment filter is applied before subsampling. Constant OTUs in a subset are removed.

Only absolute correlation determines subset edges. The analysis did not run a null model on subsets. The [24 aggregate records](stability_common_n.tsv) provide a check on the means. Sheet 5 uses the replicate distributions for medians and quantiles. For D0 and D1 the candidate files also recover the counts without the P filter. For the other groups the saved replicate metrics are the starting point for the summaries. Edge frequencies alone cannot reconstruct individual subset networks.

Run `Rscript --vanilla Bioinformatics/Networks/Check_signs.R` from the project root to verify the retained OTUs, full-sample edge counts and modularity, and the sample sets and replicate summaries. Run `Rscript --vanilla Table_S15/reproduce.R` to rebuild the table outputs and compare them with the workbook.

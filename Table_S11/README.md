# Table S11 · Endpoint community dissimilarity

[Submitted workbook](Table_S11.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

Binary Jaccard, abundance-based and compositional comparisons are reported separately. The overall dispersion test uses 999 permutations. The calculated F statistic is 236.4658394 (236.5 in the text). Cell A19 on the fourth worksheet gives 236.465, which matches truncation to three decimals. The CSV retains full precision.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S11/reproduce.R
~~~

The run writes to `results/Table_S11/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

## Source data

| File | Use |
| --- | --- |
| [TableS11_Global_Jaccard.csv](Source_data/TableS11_Global_Jaccard.csv) | 1.Global_tests_Binary-Jaccard. Global tests with binary Jaccard dissimilarity. |
| [TableS11_Pairwise_Jaccard.csv](Source_data/TableS11_Pairwise_Jaccard.csv) | 2.Pairwise_tests_Binary-Jaccard. Pairwise treatment comparisons. |
| [TableS11_Dispersion_global.csv](Source_data/TableS11_Dispersion_global.csv) | Binary Jaccard global dispersion test. See the note in cell A19 of the fourth worksheet. |
| [TableS11_Dispersion_pairwise.csv](Source_data/TableS11_Dispersion_pairwise.csv) | 3.Beta_dispersion_pairwise_Bi. Pairwise dispersion tests. |
| [Sup_Fig_S3_GlobalStats.csv](Source_data/Sup_Fig_S3_GlobalStats.csv) | 4.Global_tests_Bray-Curtis_CLR. Global abundance-sensitive tests. |
| [Sup_Fig_S3_PairwisePERMANOVA.csv](Source_data/Sup_Fig_S3_PairwisePERMANOVA.csv) | 5.PairwiseTest_BrayCurtis_CLR. Pairwise PERMANOVA results. |
| [Sup_Fig_S3_OrdinationInfo.csv](Source_data/Sup_Fig_S3_OrdinationInfo.csv) | 6.Ordination_info. Bray–Curtis and Aitchison ordination diagnostics. |

## Checks

| File | Use |
| --- | --- |
| [TableS11_diversity_checks.tsv](Source_data/TableS11_diversity_checks.tsv) | Worksheet comparisons for the data blocks computed by the diversity pipeline. |

**Related results**  [Fig. 3](../Figure_3/) · [Fig. S3](../Supplementary_Fig_S3/)

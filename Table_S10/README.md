# Table S10 · Alpha diversity and Hill numbers

[Submitted workbook](Table_S10.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

Compare sample-level diversity measurements and equal-coverage estimates.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S10/reproduce.R
~~~

The run writes to `results/Table_S10/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

## Source data

| File | Use |
| --- | --- |
| [TableS10_Alpha.csv](Source_data/TableS10_Alpha.csv) | 1.Alpha_values. Four alpha-diversity measures per sample. |
| [TableS10_Alpha_summary.csv](Source_data/TableS10_Alpha_summary.csv) | 2.Summary_by_treatment. Descriptive statistics by treatment. |
| [TableS10_Global.csv](Source_data/TableS10_Global.csv) | 3.Global_tests. ANOVA and Kruskal–Wallis results. |
| [TableS10_TukeyHSD.csv](Source_data/TableS10_TukeyHSD.csv) | 4.Pairwise_TukeyHSD_all. Pairwise Tukey comparisons. |
| [TableS10_Wilcoxon.csv](Source_data/TableS10_Wilcoxon.csv) | 5.Pairwise_Wilcoxon_all. Adjusted pairwise Wilcoxon tests. |
| [TableS10_sheet6_Hill_numbers_per_sample.tsv](Source_data/TableS10_sheet6_Hill_numbers_per_sample.tsv) | 6.Hill_numbers_per_sample. Fixed-depth and equal-coverage estimates. |
| [TableS10_sheet7_Hill_numbers_tests.tsv](Source_data/TableS10_sheet7_Hill_numbers_tests.tsv) | 7.Hill_numbers_tests. Comparisons among treatments and D0 versus D1. |
| [TableS10_eta2.csv](Source_data/TableS10_eta2.csv) | Companion to 3.Global_tests. ANOVA effect sizes reported in the text. |

## Checks

| File | Use |
| --- | --- |
| [TableS10_diversity_checks.tsv](Source_data/TableS10_diversity_checks.tsv) | Worksheet comparisons for the data blocks computed by the diversity pipeline. |

**Related results**  [Fig. 3](../Figure_3/) · [Fig. S4](../Supplementary_Fig_S4/)

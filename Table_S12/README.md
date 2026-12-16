# Table S12 · Zeta diversity at common sample sizes

[Submitted workbook](Table_S12.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The default summarizes 2,400 stored fits across four sample sizes. The full-sample zeta calculation has no documented original seed.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S12/reproduce.R
~~~

The run writes to `results/Table_S12/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

## Source data

| File | Use |
| --- | --- |
| [Zeta_commonN_sample_numbers.csv](Source_data/Zeta_commonN_sample_numbers.csv) | Sample_numbers. Original sample counts by treatment. |
| [Zeta_commonN_curve_summary.csv](Source_data/Zeta_commonN_curve_summary.csv) | Curve_summary. Zeta decay and ratio curves from archived fits. |
| [Zeta_commonN_AIC_summary.csv](Source_data/Zeta_commonN_AIC_summary.csv) | AIC_summary. Model AIC distributions from archived fits. |
| [Zeta_commonN_metrics_summary.csv](Source_data/Zeta_commonN_metrics_summary.csv) | Metrics_summary. Zeta metrics by treatment and sample size. |
| [Zeta_commonN_framework_probability_summary.csv](Source_data/Zeta_commonN_framework_probability_summary.csv) | Framework_probability. Iteration-level support for each pattern. |
| [Zeta_commonN_framework_summary.csv](Source_data/Zeta_commonN_framework_summary.csv) | Framework_summary. Summary across iterations for each sample size. |
| [Zeta_commonN_trend_consistency_vs_n14.csv](Source_data/Zeta_commonN_trend_consistency_vs_n14.csv) | Trend_vs_n14. Comparison with n = 14. |
| [Zeta_commonN_framework_by_iteration.csv](Source_data/Zeta_commonN_framework_by_iteration.csv) | Companion to Framework_summary. Estimates for individual iterations. |

## Checks

| File | Use |
| --- | --- |
| [TableS12_diversity_checks.tsv](Source_data/TableS12_diversity_checks.tsv) | Worksheet comparisons for the data blocks computed by the diversity pipeline. |

**Related results**  [Fig. S3](../Supplementary_Fig_S3/)

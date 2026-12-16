# Table S9 · Macroecological distribution fits

[Submitted workbook](Table_S9.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

Parameter estimates and model-fit statistics correspond to Fig. 3B and the supplementary robustness plots.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S9/reproduce.R
~~~

The run writes to `results/Table_S9/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

## Source data

| File | Use |
| --- | --- |
| [TableS9_Macro.csv](Source_data/TableS9_Macro.csv) | Sheet 1 (macroEcoFit). Gamma, Taylor’s law and lognormal parameters by treatment. |

## Checks

| File | Use |
| --- | --- |
| [TableS9_diversity_checks.tsv](Source_data/TableS9_diversity_checks.tsv) | Worksheet comparisons for the data blocks computed by the diversity pipeline. |

**Related results**  [Fig. 3](../Figure_3/) · [Fig. S3](../Supplementary_Fig_S3/)

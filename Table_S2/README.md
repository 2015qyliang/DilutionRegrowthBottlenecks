# Table S2 · Rank-abundance model comparison

[Submitted workbook](Table_S2.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The primary model includes the 2,347 OTUs with positive counts in D0. The alternative pool includes all 3,483 OTUs.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S2/reproduce.R
~~~

The run writes to `results/Table_S2/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md)

**Local scripts**  [Model_comparison.R](Model_comparison.R)

## Source data

| File | Use |
| --- | --- |
| [TableS2_model_comparison.tsv](Source_data/TableS2_model_comparison.tsv) | Sheet 1. Five D0 fits with parameters and model criteria at reported precision |
| [TableS2_D0pool.tsv](Source_data/TableS2_D0pool.tsv) | Sheet 1. Unrounded fits and the additional 3,483-OTU comparison |

## Checks

| File | Use |
| --- | --- |
| [Founder_entry_checks.tsv](Source_data/Founder_entry_checks.tsv) | Data-block comparisons for Tables S2 through S8 from the founder-entry pipeline. |

**Related results**  [Fig. 2](../Figure_2/) · [Table S3](../Table_S3/) · [Table S4](../Table_S4/)

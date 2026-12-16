# Table S4 · Simulated entry versus observed regrowth

[Submitted workbook](Table_S4.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The default uses archived comparison tables. The `--statistics` option in Founder_entry repeats the statistical comparisons from saved simulated memberships.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S4/reproduce.R
~~~

The run writes to `results/Table_S4/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md)

## Source data

| File | Use |
| --- | --- |
| [TableS4_sheet1_D0pool.tsv](Source_data/TableS4_sheet1_D0pool.tsv) | Sheet 1. D0-pool comparisons from the archive or --statistics |
| [TableS4_sheet2_centroid_distance.tsv](Source_data/TableS4_sheet2_centroid_distance.tsv) | Sheet 2. D0-pool centroid distances and bootstrap results from the archive or --statistics |
| [TableS4_sheet3_ranking_summary.tsv](Source_data/TableS4_sheet3_ranking_summary.tsv) | Sheet 3. Rankings for both pools from the archive or --statistics |
| [TableS4_sheet4_alternative_pool.tsv](Source_data/TableS4_sheet4_alternative_pool.tsv) | Sheet 4. Alternative-pool centroid comparisons from the archive or --statistics |

## Checks

| File | Use |
| --- | --- |
| [Founder_entry_checks.tsv](Source_data/Founder_entry_checks.tsv) | Data-block comparisons for Tables S2 through S8 from the founder-entry pipeline. |

**Related results**  [Fig. 2](../Figure_2/) · [Fig. S1](../Supplementary_Fig_S1/) · [Table S3](../Table_S3/)

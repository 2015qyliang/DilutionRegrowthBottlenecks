# Table S14 · Phylogenetic bin contributions

[Submitted workbook](Table_S14.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The first sheet defines the fields. The remaining sheets cover process shares, bin statistics and taxonomy.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S14/reproduce.R
~~~

The run writes to `results/Table_S14/`. The files linked below are the checked reference outputs.

**Pipelines**  [Assembly](../Bioinformatics/Assembly/README.md)

**Local scripts**  [Bin_statistics.R](Bin_statistics.R)

## Source data

| File | Use |
| --- | --- |
| [TableS14_sheet2_full_bin_contributions.tsv](Source_data/TableS14_sheet2_full_bin_contributions.tsv) | Sheet 2. Rebuild 3,750 bin, treatment and process combinations from archived iCAMP fits and counts. |
| [TableS14_sheet3_bin_statistics_by_treatment.tsv](Source_data/TableS14_sheet3_bin_statistics_by_treatment.tsv) | Sheet 3. Calculate detected OTUs and associated bin statistics for the six treatments. |
| [TableS14_sheet4_bin_taxonomy.tsv](Source_data/TableS14_sheet4_bin_taxonomy.tsv) | Sheet 4. Join taxonomy and treatment-specific OTU counts for 125 bins. |

## Checks

| File | Use |
| --- | --- |
| [check_tables.tsv](Source_data/check_tables.tsv) | Sheets 2–4. Compare every data row against the workbook. Sheet 1 defines the columns. The report also includes Table S13. |

**Related results**  [Fig. 4](../Figure_4/) · [Table S13](../Table_S13/)

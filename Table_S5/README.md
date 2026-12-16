# Table S5 · OTU fate, effective founder numbers and read shares

[Submitted workbook](Table_S5.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The founder-entry guide describes the reconstruction of OTU and ASV comparisons and the optional VSEARCH alignment.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S5/reproduce.R
~~~

The run writes to `results/Table_S5/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md)

**Local scripts**  [Abundance_occupancy.R](Abundance_occupancy.R)

## Source data

| File | Use |
| --- | --- |
| [TableS5_sheet1_definition.tsv](Source_data/TableS5_sheet1_definition.tsv) | Sheet 1. D0 class definitions and OTU counts |
| [TableS5_sheet2_occupancy.tsv](Source_data/TableS5_sheet2_occupancy.tsv) | Sheet 2. Occupancy class boundaries |
| [TableS5_sheet3_fate.tsv](Source_data/TableS5_sheet3_fate.tsv) | Sheet 3. Fate, occupancy and relative abundance of D0 OTUs by treatment |
| [TableS5_sheet4_Effective_founder_number.tsv](Source_data/TableS5_sheet4_Effective_founder_number.tsv) | Sheet 4. Effective founder number with bootstrap intervals |
| [TableS5_sheet5_ASV_fate.tsv](Source_data/TableS5_sheet5_ASV_fate.tsv) | Sheet 5. Retention and fate across feature definitions and read depths |
| [TableS5_sheet6_ASV_read_shares.tsv](Source_data/TableS5_sheet6_ASV_read_shares.tsv) | Sheet 6. Read-share sensitivity across feature definitions and read depths |
| [TableS5_sheet7_OTU_ASV_correspondence.tsv](Source_data/TableS5_sheet7_OTU_ASV_correspondence.tsv) | Sheet 7. Correspondence with the two ASV sets using archived matches or --align |

## Checks

| File | Use |
| --- | --- |
| [Founder_entry_checks.tsv](Source_data/Founder_entry_checks.tsv) | Data-block comparisons for Tables S2 through S8 from the founder-entry pipeline. |

**Related results**  [Fig. 2](../Figure_2/) · [Fig. S1](../Supplementary_Fig_S1/) · [Table S7](../Table_S7/)

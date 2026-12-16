# Table S6 · OTU presence, intersections and taxonomy

[Submitted workbook](Table_S6.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The six treatment presence columns and OTU identities determine intersection membership.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S6/reproduce.R
~~~

The run writes to `results/Table_S6/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md)

**Local scripts**  [Intersection_membership.R](Intersection_membership.R)

## Source data

| File | Use |
| --- | --- |
| [TableS6_sheet1_intersections.tsv](Source_data/TableS6_sheet1_intersections.tsv) | Sheet 1. All 60 non-empty treatment combinations in workbook order |
| [TableS6_sheet2_memberships.tsv](Source_data/TableS6_sheet2_memberships.tsv) | Sheet 2. Per-OTU treatment indicators, intersection IDs and membership types |
| [TableS6_sheet3_taxonomy.tsv](Source_data/TableS6_sheet3_taxonomy.tsv) | Sheet 3. Archived taxonomic assignments for all 3,483 OTUs |

## Checks

| File | Use |
| --- | --- |
| [Founder_entry_checks.tsv](Source_data/Founder_entry_checks.tsv) | Data-block comparisons for Tables S2 through S8 from the founder-entry pipeline. |

**Related results**  [Fig. 2](../Figure_2/) · [Table S7](../Table_S7/)

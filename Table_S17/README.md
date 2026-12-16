# Table S17 · Isolated strains and OTU assignments

[Submitted workbook](Table_S17.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The retained historical matches give 96 of 209 node records. Using only the stated 85% threshold gives 117 with the original hits or 118 with the S17 isolate set. See the cultivation guide for the separate calculations.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S17/reproduce.R
~~~

The run writes to `results/Table_S17/`. The files linked below are the checked reference outputs.

**Pipelines**  [Cultivation](../Bioinformatics/Cultivation/README.md)

**Local scripts**  [Match_isolates.R](Match_isolates.R)

## Source data

| File | Use |
| --- | --- |
| [Isolate_records.tsv](Source_data/Isolate_records.tsv) | Sheet 1. Archived strain records and taxonomy. Storage details and Sanger sequences remain in the workbook. |
| [Node_mapping.tsv](Source_data/Node_mapping.tsv) | Sheet 2. Reconstruct all six fields for 209 node records. |
| [S9C.csv](Source_data/S9C.csv) | Sheet 3. Counts, totals and annotations for Fig. S9C. |

## Checks

| File | Use |
| --- | --- |
| [S17_node_selection.tsv](Source_data/S17_node_selection.tsv) | Sheet 2. Eligibility and membership for all 283 candidate records. |
| [Similarity_rule_audit.tsv](Source_data/Similarity_rule_audit.tsv) | Sheet 2. Compare the archived assignments with an identity threshold of 85%. |

**Related results**  [Fig. S9](../Supplementary_Fig_S9/) · [Table S1](../Table_S1/) · [Table S16](../Table_S16/)

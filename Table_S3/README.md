# Table S3 · Founder-entry scenarios

[Submitted workbook](Table_S3.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

These are model definitions. The pipeline checks the seven scenarios, their codes and replicate counts and exports the sampling rules.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S3/reproduce.R
~~~

The run writes to `results/Table_S3/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md)

**Local scripts**  [Entry_scenarios.R](Entry_scenarios.R)

## Source data

| File | Use |
| --- | --- |
| [TableS3_scenarios.tsv](Source_data/TableS3_scenarios.tsv) | Sheet 1. Seven scenarios, weighting rules and simulation counts |
| [TableS3_sampling_stages.tsv](Source_data/TableS3_sampling_stages.tsv) | Sheet 1. Five sampling stages and sample fractions |
| [TableS3_draw_counts.tsv](Source_data/TableS3_draw_counts.tsv) | Sheet 1. Membership matrix dimensions for both source pools |

## Checks

| File | Use |
| --- | --- |
| [Founder_entry_checks.tsv](Source_data/Founder_entry_checks.tsv) | Data-block comparisons for Tables S2 through S8 from the founder-entry pipeline. |

**Related results**  [Fig. 2](../Figure_2/) · [Table S2](../Table_S2/) · [Table S4](../Table_S4/)

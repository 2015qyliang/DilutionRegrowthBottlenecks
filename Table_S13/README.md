# Table S13 · Within-treatment assembly processes

[Submitted workbook](Table_S13.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

Pair-level results and process summaries are recalculated from archived iCAMP outputs. The pool-size analysis contains 2,400 archived runs, each covering six treatments.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S13/reproduce.R
~~~

The run writes to `results/Table_S13/`. The files linked below are the checked reference outputs.

**Pipelines**  [Assembly](../Bioinformatics/Assembly/README.md)

**Local scripts**  [EffectSizes.R](EffectSizes.R) · [PoolContrasts.R](PoolContrasts.R)

## Source data

| File | Use |
| --- | --- |
| [PDiCAMP_processGroup.csv](Source_data/PDiCAMP_processGroup.csv) | Sheet 1. Select the 2,122 within-treatment pairs from the archived iCAMP turnover export. |
| [Figure4ABC_iCAMP_process_summary.csv](Source_data/Figure4ABC_iCAMP_process_summary.csv) | Sheet 2. Means and descriptive standard errors for five processes across six treatments. |
| [Figure4C_deterministic_stochastic_state_summary.csv](Source_data/Figure4C_deterministic_stochastic_state_summary.csv) | Sheet 3. Combined process percentages with standard errors derived from within-pair sums. |
| [TableS13_sheet4_Pool_size_raw_values.tsv](Source_data/TableS13_sheet4_Pool_size_raw_values.tsv) | Sheet 4. Reformat 14,400 treatment records from 2,400 archived pool-reduction fits. |
| [TableS13_sheet5_Pool_size_summary.tsv](Source_data/TableS13_sheet5_Pool_size_summary.tsv) | Sheet 5. Recalculate 144 summaries by treatment, sampling rule and pool size. |
| [TableS13_sheet6_Pool_size_matched_contrasts.tsv](Source_data/TableS13_sheet6_Pool_size_matched_contrasts.tsv) | Sheet 6. Recalculate 16 matched within-run contrasts. |
| [TableS13_effect_sizes.csv](Source_data/TableS13_effect_sizes.csv) | Sheet 7. Pooled-SD effect sizes for differences in HoS relative to D0. |

## Checks

| File | Use |
| --- | --- |
| [check_tables.tsv](Source_data/check_tables.tsv) | Sheets 1–7. Compare every data row against the workbook. The report also includes Table S14. |

**Related results**  [Fig. 4](../Figure_4/) · [Fig. S5](../Supplementary_Fig_S5/) · [Table S14](../Table_S14/)

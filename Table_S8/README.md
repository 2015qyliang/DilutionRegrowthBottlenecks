# Table S8 · Among-replicate OTU dispersion

[Submitted workbook](Table_S8.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The fourth sheet uses ASV sensitivity results from Founder_entry. Diversity covers sheets 1–3 and 5.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S8/reproduce.R
~~~

The run writes to `results/Table_S8/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md) · [Diversity](../Bioinformatics/Diversity/README.md)

## Source data

| File | Use |
| --- | --- |
| [TableS8_ASV_overdispersion.tsv](Source_data/TableS8_ASV_overdispersion.tsv) | Sheet 4. Among-replicate dispersion by feature definition and read depth |
| [TableS8_sheet1_summary.tsv](Source_data/TableS8_sheet1_summary.tsv) | Sheet 1. Treatment-level dispersion summaries. |
| [TableS8_sheet2_otu_level.tsv](Source_data/TableS8_sheet2_otu_level.tsv) | Sheet 2. Per-OTU dispersion tests, including 9,457 treatment–OTU records. |
| [TableS8_sheet3_occurrence_bins.tsv](Source_data/TableS8_sheet3_occurrence_bins.tsv) | Sheet 3. Dispersion by occurrence bin. |
| [TableS8_prevalence_filters.tsv](Source_data/TableS8_prevalence_filters.tsv) | Sheet 5. Effect of prevalence filtering on the dispersion results. |

## Checks

| File | Use |
| --- | --- |
| [Founder_entry_checks.tsv](Source_data/Founder_entry_checks.tsv) | Data-block comparisons for Tables S2 through S8 from the founder-entry pipeline. |
| [TableS8_diversity_checks.tsv](Source_data/TableS8_diversity_checks.tsv) | Worksheet comparisons for the data blocks computed by the diversity pipeline. |

**Related results**  [Fig. 3](../Figure_3/) · [Fig. S2](../Supplementary_Fig_S2/) · [Table S7](../Table_S7/)

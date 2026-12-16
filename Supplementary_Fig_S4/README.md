# Fig. S4 · Hill diversity at equal depth and coverage

[Submitted figure](Supplementary_Fig_S4.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Compare diversity across orders at a common read count and at matched coverage. The analysis retains bottle-level estimates.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S4/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S4/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

**Local scripts**  [HillNumbers.R](HillNumbers.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Supplementary_Fig_S4.pdf](Panels/Supplementary_Fig_S4.pdf) | Hill numbers at fixed depth and equal coverage. |

## Source data

| File | Use |
| --- | --- |
| [fig_data_per_sample.tsv](Source_data/fig_data_per_sample.tsv) | Plot values by sample for each standardization and Hill order. |
| [01_sample_coverage.tsv](Source_data/01_sample_coverage.tsv) | Estimated sample coverage of each bottle. |
| [05_reads_for_target_coverage.tsv](Source_data/05_reads_for_target_coverage.tsv) | Reads required for interpolation to 97.7% coverage. |

**Related results**  [Fig. 3](../Figure_3/) · [Table S10](../Table_S10/)

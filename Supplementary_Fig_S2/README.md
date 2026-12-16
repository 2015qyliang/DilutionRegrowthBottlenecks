# Fig. S2 · Dispersion at common sample sizes

[Submitted figure](Supplementary_Fig_S2.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Use the Diversity pipeline with `--resample` to repeat the 24,000 treatment-by-iteration calculations. The default uses the [individual draws](../Bioinformatics/Diversity/Data/FigS2_commonN_iteration_summary.csv) to recalculate the summaries. The optional rerun checks every treatment and draw against those records.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S2/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S2/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

**Local scripts**  [Dispersion.R](Dispersion.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Supplementary_Fig_S2.pdf](Panels/Supplementary_Fig_S2.pdf) | Common-sample-size sensitivity of dispersion and occupancy across all six treatments. |

## Source data

| File | Use |
| --- | --- |
| [FigS2_commonN_summary_quantiles.csv](Source_data/FigS2_commonN_summary_quantiles.csv) | Six dispersion and occupancy metrics summarized from 24,000 treatment-by-iteration records. |

**Related results**  [Fig. 3](../Figure_3/) · [Table S8](../Table_S8/)

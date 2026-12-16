# Fig. S6 · FAPROTAX coverage and predicted functions

[Submitted figure](Supplementary_Fig_S6.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

The pipeline re-annotates the OTUs using the archived taxonomy and microeco. The outputs distinguish annotation coverage from function frequencies.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S6/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S6/`. The files linked below are the checked reference outputs.

**Pipelines**  [Assembly](../Bioinformatics/Assembly/README.md)

**Local scripts**  [Sup_Fig_S6.R](Sup_Fig_S6.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Supplementary_Fig_S6.pdf](Panels/Supplementary_Fig_S6.pdf) | A–C. Coverage, Bray–Curtis ordination and six guild profiles. |

## Source data

| File | Use |
| --- | --- |
| [FigS6_annotated_OTUs.tsv](Source_data/FigS6_annotated_OTUs.tsv) | A. OTUs with at least one FAPROTAX assignment. |
| [FigS6_coverage_per_sample.tsv](Source_data/FigS6_coverage_per_sample.tsv) | A. Fraction of reads assigned to annotated OTUs in each sample. |
| [FigS6_coverage_by_group.tsv](Source_data/FigS6_coverage_by_group.tsv) | A. Coverage by treatment, Kruskal–Wallis test and effect size. |
| [FigS6_functional_abundance.tsv](Source_data/FigS6_functional_abundance.tsv) | B–C. All mapped functions as percentages of all reads per sample. |
| [FigS6_ordination.tsv](Source_data/FigS6_ordination.tsv) | B. Bray–Curtis PCoA scores and treatment labels for 148 samples. |
| [FigS6_guilds_per_sample.tsv](Source_data/FigS6_guilds_per_sample.tsv) | C. Six focal guilds as percentages of all reads in each sample. |
| [FigS6_guild_medians_all_reads.tsv](Source_data/FigS6_guild_medians_all_reads.tsv) | C. Treatment medians of the six focal guild percentages. |

**Related results**  [Fig. 4](../Figure_4/) · [Table S14](../Table_S14/)

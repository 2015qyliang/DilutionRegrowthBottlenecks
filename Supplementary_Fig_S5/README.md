# Fig. S5 · Sensitivity of assembly-process contrasts

[Submitted figure](Supplementary_Fig_S5.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Alternative process groupings, balanced sample sizes and source-pool reductions are handled separately.

## Panel B · Equal sample numbers

Each of the six treatments contributes 8, 10, 12 or 14 bottles per run. At each sample number, 100 subsets were drawn without replacement within each treatment and run. The [sample list](../Bioinformatics/Assembly/Data/CommonN_SampleSet.csv) identifies the bottles in each run. [Process means](../Bioinformatics/Assembly/Data/CommonN_ProcessLong.csv) from the bootstrap summaries are combined within each run before calculating the [medians and percentile limits](../Bioinformatics/Assembly/Data/CommonN_Summary.csv). The [archive check](../Bioinformatics/Assembly/README.md#check-the-archived-common-n-runs-for-fig-s5b) describes how to rebuild both input tables from the individual CSV exports.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S5/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S5/`. The files linked below are the checked reference outputs.

**Pipelines**  [Assembly](../Bioinformatics/Assembly/README.md)

**Local scripts**  [Sup_Fig_S5A.R](Sup_Fig_S5A.R) · [Sup_Fig_S5B.R](Sup_Fig_S5B.R) · [Sup_Fig_S5C.R](Sup_Fig_S5C.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Supplementary_Fig_S5A.pdf](Panels/Supplementary_Fig_S5A.pdf) | A(i–ii). Two alternative groupings of assembly processes. |
| [Supplementary_Fig_S5B.pdf](Panels/Supplementary_Fig_S5B.pdf) | B. Comparison at equal sample numbers. |
| [Supplementary_Fig_S5C.pdf](Panels/Supplementary_Fig_S5C.pdf) | C. Sensitivity to the size of the D0 source pool. |

## Source data

| File | Use |
| --- | --- |
| [Supplementary_Fig_S5A_sources.csv](Source_data/Supplementary_Fig_S5A_sources.csv) | A(i–ii). Coordinates and descriptive standard errors from archived pairwise iCAMP estimates. |
| [Supplementary_Fig_S5B_summary.csv](Source_data/Supplementary_Fig_S5B_summary.csv) | B. Medians and percentile limits for 100 archived subsets per sample number. |
| [Supplementary_Fig_S5C_pool.tsv](Source_data/Supplementary_Fig_S5C_pool.tsv) | C. D0 medians and percentile limits for each of 12 pool sizes and two sampling rules. |
| [Supplementary_Fig_S5C_diluted.tsv](Source_data/Supplementary_Fig_S5C_diluted.tsv) | C. Diluted-treatment medians and percentile limits across all 2,400 archived runs. |
| [Figure4C_deterministic_stochastic_state_summary.csv](Source_data/Figure4C_deterministic_stochastic_state_summary.csv) | C. D0 reference point with all 2,347 detected OTUs. |

**Related results**  [Fig. 4](../Figure_4/) · [Table S13](../Table_S13/)

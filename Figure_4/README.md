# Fig. 4 · Assembly processes and phylogenetic bins

[Submitted figure](Figure_4.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

The analysis starts with archived iCAMP estimates. Descriptive standard errors use the pair summaries, including the combined processes in panel C.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Figure_4/reproduce.R
~~~

The run writes to `results/Figure_4/`. The files linked below are the checked reference outputs.

**Pipelines**  [Assembly](../Bioinformatics/Assembly/README.md)

**Local scripts**  [PDiCAMP.R](PDiCAMP.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Figure4A.pdf](Panels/Figure4A.pdf) | A. Relative contributions of five assembly processes. |
| [Figure4B.pdf](Panels/Figure4B.pdf) | B. HoS, DR and DL means with descriptive standard errors. |
| [Figure4C.pdf](Panels/Figure4C.pdf) | C. Selection versus dispersal and drift. |
| [Figure4D_TopBins_RelativeImportance.pdf](Panels/Figure4D_TopBins_RelativeImportance.pdf) | D. Contributions of the displayed phylogenetic bins. |

## Source data

| File | Use |
| --- | --- |
| [Figure4ABC_iCAMP_process_summary.csv](Source_data/Figure4ABC_iCAMP_process_summary.csv) | A–C. Treatment means and standard errors computed from archived iCAMP estimates for within-treatment pairs. |
| [Figure4A_HeS_pairs.csv](Source_data/Figure4A_HeS_pairs.csv) | A. Frequency of HeS above 20% within each treatment. |
| [Figure4C_state_space_summary.csv](Source_data/Figure4C_state_space_summary.csv) | C. Process percentages and their individual standard errors before combining terms. |
| [Figure4C_deterministic_stochastic_state_summary.csv](Source_data/Figure4C_deterministic_stochastic_state_summary.csv) | C. Combined percentages and standard errors computed from the pairwise sums. |
| [Figure4D_plotted_segments.csv](Source_data/Figure4D_plotted_segments.csv) | D. Bins and log-transformed segment values after filtering. |
| [Figure4D_expansion.tsv](Source_data/Figure4D_expansion.tsv) | D. Spearman correlations of bin expansion with the within-bin HoS fraction. |
| [Figure4D_process_shares.tsv](Source_data/Figure4D_process_shares.tsv) | D. Contributions of selected bins to HoS and HeS. |

**Related results**  [Table S13](../Table_S13/) · [Table S14](../Table_S14/) · [Fig. S5](../Supplementary_Fig_S5/) · [Fig. S6](../Supplementary_Fig_S6/)

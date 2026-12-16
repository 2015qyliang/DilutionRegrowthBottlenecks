# Fig. 3 · Community diversity, dispersion and macroecology

[Submitted figure](Figure_3.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Ordination axes can reverse across numerical libraries. Use the distance summaries, NMDS stress and model checks to assess agreement.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Figure_3/reproduce.R
~~~

The run writes to `results/Figure_3/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

**Local scripts**  [Figure3A_IndexOfDispersion.R](Figure3A_IndexOfDispersion.R) · [Figure3B_MacLaw.R](Figure3B_MacLaw.R) · [Figure3C_AlphaDiversity.R](Figure3C_AlphaDiversity.R) · [Figure3D_NMDS.R](Figure3D_NMDS.R) · [Figure3E_BetaPartition.R](Figure3E_BetaPartition.R) · [MacLaw_theme.R](MacLaw_theme.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Fig3A_panel.pdf](Panels/Fig3A_panel.pdf) | A. OTU occurrence and variance-to-mean ratio. |
| [MacLaw-gamma_taylor_logn.pdf](Panels/MacLaw-gamma_taylor_logn.pdf) | B(i–iii). Gamma fits, Taylor’s law and lognormal fits. |
| [AlphaPlot.pdf](Panels/AlphaPlot.pdf) | C. Observed richness, Simpson, Shannon and Faith’s phylogenetic diversity. |
| [Figure3D_NMDS.pdf](Panels/Figure3D_NMDS.pdf) | D. NMDS based on binary Jaccard dissimilarity. |
| [Figure3E-betapart.pdf](Panels/Figure3E-betapart.pdf) | E. Binary Jaccard partition into turnover and nestedness. |

## Source data

| File | Use |
| --- | --- |
| [TableS8_sheet2_otu_level.tsv](Source_data/TableS8_sheet2_otu_level.tsv) | A. Occurrence counts, variance-to-mean ratios and statistical classifications. |
| [MacLawDataestimate.Rdata](Source_data/MacLawDataestimate.Rdata) | B. Recomputed model estimates and plotting objects. |
| [TableS9_Macro.csv](Source_data/TableS9_Macro.csv) | B. Fitted parameters by treatment. |
| [TableS10_Alpha.csv](Source_data/TableS10_Alpha.csv) | C. Four diversity measures per sample. |
| [Figure3D_NMDS_scores.csv](Source_data/Figure3D_NMDS_scores.csv) | D. NMDS coordinates. |
| [Figure3D_NMDS_summary.csv](Source_data/Figure3D_NMDS_summary.csv) | D. NMDS stress and model summary. |
| [Figure3E-betaPart.rds](Source_data/Figure3E-betaPart.rds) | E. Pairwise distance matrices for the three components. |
| [Figure3E_Adonis.csv](Source_data/Figure3E_Adonis.csv) | E. PERMANOVA for each distance matrix. |

**Related results**  [Table S8](../Table_S8/) · [Table S9](../Table_S9/) · [Table S10](../Table_S10/) · [Table S11](../Table_S11/) · [Fig. S2](../Supplementary_Fig_S2/) · [Fig. S3](../Supplementary_Fig_S3/) · [Fig. S4](../Supplementary_Fig_S4/)

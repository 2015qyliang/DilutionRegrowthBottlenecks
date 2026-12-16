# Fig. S3 · Macroecology, dissimilarity and zeta diversity

[Submitted figure](Supplementary_Fig_S3.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Quantitative panels use calculated distances and the archived zeta fits. The default includes summary curves and the common-size analysis.

The interval membership flag in the S3A summary uses a tolerance of 10⁻¹² for floating-point arithmetic when the two interval limits coincide. The plotted means and quantiles use the original estimates.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S3/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S3/`. The files linked below are the checked reference outputs.

**Pipelines**  [Diversity](../Bioinformatics/Diversity/README.md)

**Local scripts**  [FigS3A_MacLaw.R](FigS3A_MacLaw.R) · [FigS3B_BrayCurtis.R](FigS3B_BrayCurtis.R) · [FigS3C_Aitchison.R](FigS3C_Aitchison.R) · [FigS3D_F_Zeta.R](FigS3D_F_Zeta.R) · [FigS3G_CommonN.R](FigS3G_CommonN.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Sup_Fig_S3_MacroRobustness.pdf](Panels/Sup_Fig_S3_MacroRobustness.pdf) | A. Stability of macroecological parameters across 1,000 subsamples. |
| [Sup_Fig_S3_B_NMDS_BrayCurtis.pdf](Panels/Sup_Fig_S3_B_NMDS_BrayCurtis.pdf) | B. Bray–Curtis NMDS. |
| [Sup_Fig_S3_C_PCoA_CLR_Aitchison.pdf](Panels/Sup_Fig_S3_C_PCoA_CLR_Aitchison.pdf) | C. Principal coordinates based on Aitchison distance. |
| [Sup_Fig_S3-zeta.pdf](Panels/Sup_Fig_S3-zeta.pdf) | D–F. Full-sample zeta diversity decay, ratios and model comparison. |
| [FigS_Zeta_commonN_primary_n14.pdf](Panels/FigS_Zeta_commonN_primary_n14.pdf) | G. Zeta diversity, ratios and model AIC at n = 14. |

## Source data

| File | Use |
| --- | --- |
| [Sup_Fig_S3_MacroRobustness.csv](Source_data/Sup_Fig_S3_MacroRobustness.csv) | A. Recalculated full-sample and subsampling estimates and quantiles. |
| [Sup_Fig_S3_Macro_iterations.csv](Source_data/Sup_Fig_S3_Macro_iterations.csv) | A. Per-treatment fitted parameters for 1,000 equal-size subsamples. |
| [FigS3B_BrayCurtis_scores.csv](Source_data/FigS3B_BrayCurtis_scores.csv) | B. Bray–Curtis coordinates by sample. |
| [FigS3C_Aitchison_scores.csv](Source_data/FigS3C_Aitchison_scores.csv) | C. Aitchison coordinates by sample. |
| [Sup_Fig_S3_OrdinationInfo.csv](Source_data/Sup_Fig_S3_OrdinationInfo.csv) | B–C. Ordination diagnostics and zero handling. |
| [Zeta_full_sample.csv](Source_data/Zeta_full_sample.csv) | D–F. Archived full-sample curves and AIC by default. Optional refits use --zeta. |
| [Zeta_commonN_curve_summary.csv](Source_data/Zeta_commonN_curve_summary.csv) | G. Decay and retention-ratio summaries at n = 8, 10, 12 and 14. |
| [Zeta_commonN_AIC_summary.csv](Source_data/Zeta_commonN_AIC_summary.csv) | G. AIC distributions by model and treatment. |

**Related results**  [Fig. 3](../Figure_3/) · [Table S9](../Table_S9/) · [Table S11](../Table_S11/) · [Table S12](../Table_S12/)

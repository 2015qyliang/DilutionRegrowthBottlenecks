# Diversity, dispersion and macroecology

This pipeline produces the numerical inputs and statistical panels for [Figure 3](../../Figure_3/), [Fig. S2](../../Supplementary_Fig_S2/), [Fig. S3](../../Supplementary_Fig_S3/) and [Fig. S4](../../Supplementary_Fig_S4/). It covers 29 data blocks in Tables S7–S12. [outputs.tsv](outputs.tsv) lists each file, display and worksheet assignment. All commands start at the repository root.

```sh
Rscript --vanilla Bioinformatics/Diversity/pipeline.R --check-only
Rscript --vanilla Bioinformatics/Diversity/pipeline.R
Rscript --vanilla Bioinformatics/Diversity/pipeline.R --verify
```

The first command requires R and readxl. It checks dimensions, 148 per-sample richness values, six treatment-level dispersion estimates and the saved resampling data. The second runs the calculations and plots in separate R environments, then compares results with the reference workbooks. The third checks existing results without repeating the calculations. All three use `results/_work/Diversity/` as the working output directory.

## Starting data

The [count table](../Data/OTUtable.txt) contains 3,483 OTUs across 148 samples. Its sample order must match the [group assignments](../Data/samplesGroup.txt). The [taxonomy](Data/OTUTax.txt) and [FastTree phylogeny](Data/OTUFastTree.txt) describe the OTUs used in these analyses. The workbooks in the table directories supply the comparison values for validation. Each analysis computes its results from the data and the saved fits described below.

## Reproduction map

| Display and workbook | Calculation | Drawing |
|---|---|---|
| Fig. 3A, Fig. S2, [S8](../../Table_S8/) sheets 1–3 | [04_IndexOfDispersion.R](04_IndexOfDispersion.R) computes OTU occurrence, sample variance divided by mean count, Pearson dispersion tests and within-treatment Benjamini–Hochberg corrections. | [3A](../../Figure_3/Figure3A_IndexOfDispersion.R), [S2](../../Supplementary_Fig_S2/Dispersion.R) |
| [S7](../../Table_S7/) sheets 14–15, S8 sheet 5 | [01_Prevalence.R](01_Prevalence.R) evaluates detection in at least 1, 2, 3 or 5 bottles, intersections, retention of abundant and rare OTUs, and ten multinomial draws per setting at observed library sizes. Low-count screens alone cannot identify contamination. | Tabular outputs |
| Fig. 3B, [S9](../../Table_S9/) | [08_MacLawData.R](08_MacLawData.R), [09_MacLawPars.R](09_MacLawPars.R) and [10_MacLawTests.R](10_MacLawTests.R) fit abundance fluctuations, Taylor’s law and mean abundances following [Grilli’s analysis](https://github.com/jacopogrilli/lawsdiv). Goodness-of-fit tests use the fitted Gamma and lognormal models. | [3B](../../Figure_3/Figure3B_MacLaw.R) |
| Fig. 3C, [S10](../../Table_S10/) numbered sheets 1–5 | [12_AlphaDiversity.R](12_AlphaDiversity.R) computes richness, Simpson, Shannon and Faith’s phylogenetic diversity. It reports ANOVA, Tukey comparisons, Kruskal–Wallis and adjusted Wilcoxon comparisons. Eta squared uses F and the two degrees of freedom. | [3C](../../Figure_3/Figure3C_AlphaDiversity.R) |
| Fig. 3D, [S11](../../Table_S11/) numbered sheets 1–3 | [05_BinaryJaccard.R](05_BinaryJaccard.R) computes NMDS, PERMANOVA, ANOSIM, MRPP, dispersion and pairwise comparisons. The revised tests use 999 permutations. | [3D](../../Figure_3/Figure3D_NMDS.R) |
| Fig. 3E | [07_BetaPartition.R](07_BetaPartition.R) partitions Jaccard dissimilarity into turnover and nestedness following Baselga, then runs PERMANOVA with adonis2. | [3E](../../Figure_3/Figure3E_BetaPartition.R) |
| Fig. S3A | [11_MacLawResampling.R](11_MacLawResampling.R) uses 1,000 draws of 14 bottles per treatment. The matrix and long-format implementations are compared for the full data and first draw. | [S3A](../../Supplementary_Fig_S3/FigS3A_MacLaw.R) |
| Fig. S3B–C, S11 numbered sheets 4–6 | [06_BrayCurtisCLR.R](06_BrayCurtisCLR.R) calculates Bray–Curtis on relative abundances and Aitchison distance after adding 0.5 to counts before CLR transformation. It exports both sets of coordinates and the statistical tests. Bray–Curtis stress is displayed to two decimal places. | [S3B](../../Supplementary_Fig_S3/FigS3B_BrayCurtis.R), [S3C](../../Supplementary_Fig_S3/FigS3C_Aitchison.R) |
| Fig. S3D–G, [S12](../../Table_S12/) | [15_ZetaSummary.R](15_ZetaSummary.R) summarizes full-sample curves and regression AIC, then common-size curves, slopes, AIC and trend checks at 8, 10, 12 and 14 bottles. | [S3D–F](../../Supplementary_Fig_S3/FigS3D_F_Zeta.R), [S3G](../../Supplementary_Fig_S3/FigS3G_CommonN.R) |
| Fig. S4, S7 sheets 11–12, S10 numbered sheets 6–7 | [02_Coverage.R](02_Coverage.R) and [03_HillNumbers.R](03_HillNumbers.R) compute Hill numbers at orders 0, 1 and 2, dominance, equal-coverage intersections over 100 iterations at 14 bottles per treatment, and pooled richness under read thresholds. | [S4](../../Supplementary_Fig_S4/HillNumbers.R) |

The [founder-entry pipeline](../Founder_entry/) supplies the complementary S7 results and the ASV sensitivity analysis in S8 sheet 4. The ASV comparison shares its input preparation and rarefaction with S5.

## Resampling and saved fits

The final OTU table contains **23,462–37,778 assigned reads per sample**. Fig. S4 uses one fixed-depth draw at 23,462 and interpolation at 97.7% coverage. The upstream depth of 38,260 precedes filtering and OTU assignment. Hill numbers and prevalence each start with seed 20261116 in separate random streams.

- **Fig. S2.** The default run summarizes the [24,000 original treatment-by-iteration records](Data/FigS2_commonN_iteration_summary.csv) and checks the resulting [144 summary rows](Data/FigS2_commonN_summary_quantiles.csv). The exported per-draw CSVs round the last significant digits. The check allows a tolerance of 10⁻¹⁰ in the summaries. All dispersion and prevalence tests in S8 are computed from the OTU table, except for the ASV analysis described above. Use `--resample` for 1,000 draws per sample size and 24,000 treatment-by-iteration rows. This run uses the original L’Ecuyer-CMRG streams and checks all six statistics for every draw before comparing the resulting quantiles with the saved summaries.
- **Fig. S3D–G.** [Data/Zeta](Data/Zeta/) contains the full-sample curves, ratios and AIC extracted from the six original fitted objects, plus 12 original per-draw CSVs. The default rebuilds S12 from 2,400 fits (4 sample sizes × 100 draws × 6 treatments). The optional `--zeta` run recomputes [full-sample fits](13_ZetaDiversity.R) and [common-size fits](14_ZetaCommonN.R). The latter uses the original per-task seeds and generator in serial order. The original full-sample analysis did not record its initial seed. The new full-sample run uses seed 123, so curves and AIC may vary.

```sh
Rscript --vanilla Bioinformatics/Diversity/pipeline.R --resample
Rscript --vanilla Bioinformatics/Diversity/pipeline.R --zeta
```

## Validation and software

[16_CheckTables.R](16_CheckTables.R) compares 11,019 calculated rows with the corresponding cells, including 9,457 OTU-by-treatment records. A separate check compares the overall binary Jaccard dispersion test with the note in Table S11, fourth worksheet, cell A19. It handles published text bounds on small P values and checks floating-point values with a relative tolerance of 10⁻⁸ and an absolute floor of 10⁻¹⁶. A mismatch stops the run and identifies the output, column and row. It writes one `TableS*_diversity_checks.tsv` file per workbook. S10 and S11 number their sheets after an introductory note. The check files use physical positions, counting the introductory sheet.

The pipeline was tested with R 4.6.1 on Windows and requires Cairo graphics. The [environment check](../../environment.R) covers the standard dependencies. See [R_packages.tsv](../../R_packages.tsv) for versions. The optional betapart package provides an independent numerical check of the binary Jaccard partition. A new zeta fit requires zetadiv. The original common-size zeta analysis used R 4.5.2 and zetadiv 1.3.0. Monte Carlo summaries and permutation results can differ across versions. A full run writes `sessionInfo.txt`.

The scripts render the statistical panels. The final publication layout, lettering and typography were composed separately. Fig. S2 retains “Non-uniform OTUs” as printed in the submitted PDF. In this analysis those labels denote OTUs above the upper dispersion threshold. In the macroecological analysis, sampling-corrected variance may be negative for very sparse OTUs and the square-root step can issue a warning. The fit of Taylor’s law uses positive means and positive corrected variances.

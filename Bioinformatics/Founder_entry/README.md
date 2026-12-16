# Founder entry, retention and intersections

This pipeline produces the numerical panels of [Fig. 2](../../Figure_2/), [Fig. S1](../../Supplementary_Fig_S1/), Tables S2–S6 and the common-sample-size and sequence-unit analyses in Tables S7 and S8. Start in the repository root in a fresh R session.

```sh
Rscript --vanilla Bioinformatics/Founder_entry/pipeline.R
```

All calculations are written to `results/_work/Founder_entry/`. The root driver distributes the files listed in [outputs.tsv](outputs.tsv) to their corresponding targets. The default run fits the rank-abundance models, computes the effective founder estimates, read shares, retention, occupancy, treatment intersections, all 4,000 common-size draws for Table S7, and OTU/ASV sensitivity statistics. Selected expensive steps read the original study outputs, as specified below. [12_CheckTables.R](12_CheckTables.R) compares 28 blocks with the revised workbooks and writes `Founder_entry_checks.tsv`. An unexpected mismatch stops the run.

## Repeating additional calculations

Options may be combined. Run `--align` with VSEARCH 2.32.0 on PATH, or set the `VSEARCH` environment variable to its executable. Simulations, permutations and fate subsampling can take hours.

```sh
Rscript --vanilla Bioinformatics/Founder_entry/pipeline.R --align --statistics
Rscript --vanilla Bioinformatics/Founder_entry/pipeline.R --align --simulate --resample
```

| Option | Additional work | Default source |
|---|---|---|
| `--align` | Recompute the OTU-to-ASV sequence matches used for Table S5, sheet 7. | Two archived class summaries in [OTU_ASV_support.tsv](Data/OTU_ASV_support.tsv). |
| `--statistics` | Repeat comparisons and centroid-distance analyses from simulated memberships for both pools, including 999 permutations and 1,000 bootstrap samples. | Four archived Table S4 data files. The default checks their transfer to the workbook. |
| `--simulate` | Generate 100 sequential draws for each of the seven scenarios per pool, compare memberships with the archive and run `--statistics`. | [EntryScenarios.rds](Data/EntryScenarios.rds). |
| `--resample` | Repeat 12,000 fate subsamples for S1B–C and the separate series of 1,000 samples at n = 14 for S1D, then check the panel summaries. | Four original panel summaries in [Data](Data/). The 4,000 Table S7 samples are always regenerated. |

## From data to figures and tables

[Sequence data](../Data/) provide the 3,483-OTU count matrix, sample labels, pseudo-pooled DADA2 and UNOISE counts, and all three sets of representative sequences. The [sequence guide](../README.md) describes the processing steps. The [taxonomy](../Diversity/Data/OTUTax.txt) is shared with the diversity pipeline.

| Analysis | Scripts and interpretation |
|---|---|
| Fig. 2A–C and Tables S2–S4 | [01_SimulationSeven.R](01_SimulationSeven.R) and [02_CentroidDistance.R](02_CentroidDistance.R) define the source distributions, sampling rules and statistical comparisons. [Model_comparison.R](../../Table_S2/Model_comparison.R) checks the rounded fits and [Entry_scenarios.R](../../Table_S3/Entry_scenarios.R) checks the scenario codes, strategy labels and counts. S3 describes the study design. The explanatory prose and Fig. 2B schematic were prepared separately. |
| Fig. 2D and Table S5 | [03_EffectiveFounderNumber.R](03_EffectiveFounderNumber.R) estimates effective founder numbers with 300 bottle bootstraps. The estimates combine entry, persistence and detection. [06_ReadShare.R](06_ReadShare.R) and [Plot_read_shares.R](../../Figure_2/Plot_read_shares.R) compare bottle-level shares, including zeros, with the combined D0 share. [Abundance_occupancy.R](../../Table_S5/Abundance_occupancy.R) checks the 0.1% D0 class boundary, class sizes and occupancy intervals. |
| Fig. 2E and Table S6 | [Plot_founder_entry.R](../../Figure_2/Plot_founder_entry.R) also draws A, C and D(i–ii). It derives within-sample read fractions and treatment-level OTU indicators. [Intersection_membership.R](../../Table_S6/Intersection_membership.R) assigns 3,483 OTUs to 60 non-empty intersections and checks all taxonomy fields. Workbook ties are ordered by decreasing degree and then by the six Boolean indicators. Preserve the panel's own plotting order when reading its inset. |
| Fig. S1A | [Plot_S1A.R](../../Supplementary_Fig_S1/Plot_S1A.R) computes ordinary binary Jaccard ordinations from the alternative-pool simulations and observed samples. The centroid-distance analysis uses a Lingoes correction. PCoA axis signs may reverse with numerical libraries. |
| Fig. S1B–D and Table S7 sheets 2–10 | [08_CommonN_Fate.R](08_CommonN_Fate.R), [09_CommonN_Intersections.R](09_CommonN_Intersections.R), [10_FigS1D_Intersections.R](10_FigS1D_Intersections.R), [Plot_S1BCD.R](../../Supplementary_Fig_S1/Plot_S1BCD.R) and [Check_common_n.R](../../Table_S7/Check_common_n.R). The n = 14 panel uses its own seed reset. The table uses n = 8, 10, 12 and 14 in sequence. Both series are retained. The six-bit representation of treatment presence accelerates counting while preserving the original draw order. Table S7 sheet 1 contains documentation. |
| Table S5 sheets 5–7, S7 sheet 13, S8 sheet 4 | [04_MatchRepresentatives.R](04_MatchRepresentatives.R) and [05_FeatureSensitivity.R](05_FeatureSensitivity.R) examine OTU, DADA2 and UNOISE counts and a common depth of 19,744 reads per sample. Each unit definition is analyzed separately. The [diversity pipeline](../Diversity/) produces the remaining S7 and S8 analyses. |

## Reproducibility details

- The primary source pool contains 2,347 OTUs with positive total counts across 14 D0 samples. The 3,483-OTU pool from the first submission provides the alternative comparisons and Fig. S1A ordinations. The stored simulation matrices contain only OTUs detected at least once, with replicates in columns. The code restores omitted zeros and recomputes observed memberships from counts.
- [RankAbundanceFit_all.txt](Data/RankAbundanceFit_all.txt) preserves the original alternative-pool weights. For this pool, the effective rank assignment was recovered from the archived C1 draws. The original columns group D0 totals of zero and one as a tie in input order. The script reconstructs that ordering, assigns weights by rank and checks simulated memberships against the archive. The primary pool uses the positive totals in stable descending order.
- Fig. 2A plots log-transformed integer mean read counts, with values below one set to one for fitting and plotting. The reference PDF labels its axis as relative abundance. The analysis and regenerated panel retain the count scale. Final typesetting and manual artwork remain in the reference PDFs.
- Tested with R 4.6.1, vegan 2.7-6, ape 5.8-1, data.table 1.18.6.1, tidyverse 2.0.0, dplyr 1.2.1, ggplot2 4.0.3, ggsci 5.2.0, patchwork 1.3.2, scales 1.4.0 and readxl 1.6.0. Use a UTF-8 locale and Cairo graphics support.

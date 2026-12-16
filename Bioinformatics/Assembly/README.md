# Assembly processes and functional annotation

The same iCAMP estimates underlie [Figure 4](../../Figure_4/), [Figure S5](../../Supplementary_Fig_S5/), [Table S13](../../Table_S13/) and [Table S14](../../Table_S14/). [Figure S6](../../Supplementary_Fig_S6/) uses the OTU counts and taxonomy for FAPROTAX. Run the pipeline from the repository root in a fresh R session.

```sh
Rscript --vanilla Bioinformatics/Assembly/pipeline.R
```

This command writes panel PDFs, source tables, `check_tables.tsv` and `sessionInfo.txt` under `results/_work/Assembly/`. It uses saved iCAMP estimates and recomputes FAPROTAX annotations from the OTU counts and taxonomy. It does not launch null model fits. See [outputs.tsv](outputs.tsv) for the file names associated with each figure and table. The submission PDFs in the figure directories preserve the final page assembly and manual typography.

The default run was checked with R 4.6.1, data.table 1.18.6.1, dplyr 1.2.1, tidyr 1.3.2, ggplot2 4.0.3, ggsci 5.2.0, ggrepel 0.9.8, reshape2 1.4.5, doBy 4.7.2, stringr 1.6.0, patchwork 1.3.2, readxl 1.6.0, microeco 2.4.1, ape 5.8-1 and vegan 2.7-6. microeco emits deprecation notices for the original annotation functions. Version 2.4.1 still implements them. The FAPROTAX figure uses Cairo PDF output.

The [Zenodo guide](../Zenodo.md) links the two iCAMP archives to Fig. S5B and Fig. S5C. For the pool reductions, the optional command below reads the ZIP directly, checks the five contributions for each group against [runs_long.tsv](Data/runs_long.tsv) and writes a new table under `results/_work/Assembly/Pool/`.

```sh
python Bioinformatics/verify_zenodo.py --pool inputs/PoolSensitivityBasedAll.zip
```

## Inputs and outputs

| Figure or table | Script and source | What is computed |
|---|---|---|
| Fig. 4A–D and Table S13 sheets 1–3 and 7 | [02_ProcessFractions.R](02_ProcessFractions.R) reads the original iCAMP turnover and bin exports in `Data/PD.*.csv`. [EffectSizes.R](../../Table_S13/EffectSizes.R) calculates the contrasts. | Select 2,122 within-treatment bottle pairs and calculate process means, descriptive SEs, the frequency of HeS above 20% and the pooled-SD effect sizes for HoS. [PDiCAMP.R](../../Figure_4/PDiCAMP.R) draws four panels. |
| Fig. S5A | [03_AlternateAndCommonN.R](03_AlternateAndCommonN.R) uses the pair summaries | Compare HoS with DL + DR and HoS with DR. |
| Fig. S5B | [03_AlternateAndCommonN.R](03_AlternateAndCommonN.R) reads `Data/CommonN_ProcessLong.csv` and `Data/CommonN_SampleSet.csv` | Compute joint process fractions per iteration, then medians and 2.5% and 97.5% quantiles across 100 subsets per treatment at each of 8, 10, 12 and 14 bottles. |
| Fig. S5C and Table S13 sheets 4–6 | [PoolContrasts.R](../../Table_S13/PoolContrasts.R) reads `Data/runs_long.tsv`. [04_PoolCurves.R](04_PoolCurves.R) calculates the medians and limits for the plot. | Compare D0 and each diluted treatment within the same pool-reduction runs. The plot and the matched contrasts use different summaries as described below. |
| Fig. 4D and Table S14 | [Bin_statistics.R](../../Table_S14/Bin_statistics.R) reads counts, shared bin assignments, bin contributions, within-bin fractions and taxonomic labels | Rebuild 3,750 bin–treatment–process rows, treatment occupancy, taxonomy, bin contributions to HoS and HeS and the expansion correlations. |
| Fig. S6 | [05_FAPROTAX.R](05_FAPROTAX.R) reads the OTU counts, sample labels, taxonomy and tree | Recalculate annotation coverage, its Kruskal–Wallis test and effect size, Bray–Curtis ordination and six guild profiles as percentages of all reads. Only coverage is tested. |
| Workbook comparisons | [06_CheckTables.R](06_CheckTables.R) | Compare numerical and text fields of all ten data sheets with [Table S13](../../Table_S13/Table_S13.xlsx) and [Table S14](../../Table_S14/Table_S14.xlsx). Skip footnotes and the S14 definition sheet. Absolute tolerance is 10⁻⁸. |

The primary [OTU count table](../Data/OTUtable.txt) contains 3,483 OTUs by 148 samples. [Sample labels](../Data/samplesGroup.txt), [taxonomy](../Diversity/Data/OTUTax.txt) and the [FastTree phylogeny](../Diversity/Data/OTUFastTree.txt) are shared with the diversity pipeline. The unmodified FastTree file has 3,494 tips, covering every OTU in the input table plus 11 additional tips. The main analysis uses iCAMP species matching. The FAPROTAX analysis uses microeco's dataset matching. No treatment was assigned a separate phylogenetic tree for the primary analysis.

Two collections of expensive computations are represented by compact files.

* **Common sample number.** The 400 original `*_ProcessLong.csv` files and 400 corresponding `*_SampleSet.csv` files were joined under a single header for each file type. These contain 12,000 process estimates and 26,400 sample memberships. The estimates use the bootstrap mean column of the recorded fits. `CommonN_Summary.csv` is the archived cross-check for the 24 summaries.
* **D0 pool matching.** Each of the 2,400 original `PD.ProcessImportance_EachGroup.csv` files contributes six treatment rows. All five process values for each of the 14,400 rows in `runs_long.tsv` were compared against the individual exports. The D0 grid has 12 sizes (547 through 2,197 in steps of 150), two sampling rules and 100 draw seeds. The weighted rule uses mean D0 relative abundance across bottles. D1 has more detected OTUs than D0 and cannot be matched by reducing D0. For D3–D7 the primary comparison takes the largest grid size at or below treatment richness. The next larger size is a sensitivity check. Open symbols in Fig. S5C summarize all 2,400 runs for each diluted treatment. The final contrasts in Table S13 sheet 6 use only the matched subsets.

## Reading the estimates

* HoS and HeS denote homogeneous and heterogeneous selection. DL, HD and DR denote dispersal limitation, homogenizing dispersal and drift. For Fig. 4C, the code sums HoS + HeS and DL + HD + DR within each pair before computing each sample SD divided by the square root of the number of pairs. For Fig. S5A(i), the horizontal error uses DL + DR. Pairs share bottles, so these SEs describe variation under the figure convention and understate uncertainty across independent bottles.
* The main analysis shares 125 bins. Fig. 4D ranks bins by summed contributions to HoS, DL and DR, takes the ten largest, excludes unnamed families as in the original plotting script and displays contributions greater than 1%. Nine bins have displayed segments. The Table S14 flag marks the nine selected bins across six treatments and these three processes (162 rows). A flagged row still needs BPtk > 0.01 to be drawn. Each segment uses log10(100 × BPtk).
* For each diluted treatment, the Spearman test includes bins whose mean relative abundance exceeds 0.1% there. Expansion is log10[(Binwt + 0.0001)/(D0 Binwt + 0.0001)]. The response is the within-bin turnover fraction Ptk for HoS. This comparison does not measure growth rates.
* The coverage and six-guild medians in `Data/FigS6_*.tsv` are archived references checked after the FAPROTAX calculations. The code checks all 148 coverage values, all six group summaries, guild medians and PCoA axis percentages. With FAPROTAX v1.2.12, 921 OTUs were annotated and the first two axes explain 58.2% and 13.8% of the positive eigenvalue sum.

## Check the archived common-n runs for Fig. S5B

The [sample memberships](Data/CommonN_SampleSet.csv) and [process estimates](Data/CommonN_ProcessLong.csv) suffice for the standard rerun. The [summary](Data/CommonN_Summary.csv) is an independent check on the 24 plotted points. To check the underlying exports, run [CommonN_bootstrap.R](CommonN_bootstrap.R) from the repository root with the path to the unpacked archive.

```sh
Rscript --vanilla Bioinformatics/Assembly/CommonN_bootstrap.R "path/to/iCAMP_equalized"
```

Preserve the structure `n8/n8_iter001/n8_iter001_SampleSet.csv` with matching `_BootSummary.csv` and `_ProcessLong.csv` files for each of the 400 tasks. The script checks the number and treatment of the sampled bottles, extracts the bootstrap `Mean` of each process, and checks all 30 contributions per task against both sets of saved estimates. The drift category (DR) can appear as `Drift.and.Others` or `Drift`. The two rebuilt inputs go to `results/_work/Assembly/CommonN/`. The reference data stay unchanged.

The bootstrap means within a fit and the percentiles across subsets summarize different sources of variation. For each treatment in each fit, the analysis sums HoS + HeS and DL + HD + DR separately. The [panel script](../../Supplementary_Fig_S5/Sup_Fig_S5B.R) plots the median of each sum and its 2.5th and 97.5th percentiles over the 100 fits at each sample number.

## Optional iCAMP refits

The commands below are optional. Use a separate R process for each task. Only the `fit` command starts expensive calculations. The other modes generate a task list, check the exact inputs or collect completed fits.

```sh
Rscript --vanilla Bioinformatics/Assembly/01-iCAMPdiy.R plan
Rscript --vanilla Bioinformatics/Assembly/01-iCAMPdiy.R prepare Random_1147_seed_001
Rscript --vanilla Bioinformatics/Assembly/01-iCAMPdiy.R prepare Weight_547_seed_050
Rscript --vanilla Bioinformatics/Assembly/01-iCAMPdiy.R prepare n14_iter100
```

For a new main fit, run `Rscript --vanilla Bioinformatics/Assembly/01-iCAMPdiy.R fit main`. Additional fits use the same command with the task name from `results/_work/Assembly/Refit/tasks.txt` in place of `main`. There are 2,801 fits in total, one main fit, 400 common-n fits and 2,400 pool fits. Schedule these separately. Each uses 100 null randomizations and 100 bootstrap iterations. The refit launcher uses ape and iCAMP (installed version 1.9.1), defaults to two workers and a 16 GB memory setting, and accepts `ICAMP_NWORKER` and `ICAMP_MEMORY_G`. It keeps the compact process estimates per task and the main bin and pair exports. The large distance matrices and model details reside in per-session temporary directories.

After **all** tasks have completed, use

```sh
Rscript --vanilla Bioinformatics/Assembly/01-iCAMPdiy.R collect
Rscript --vanilla Bioinformatics/Assembly/pipeline.R --refitted
```

This produces iCAMP summaries in `results/_work/Assembly/Refit/Summaries/`. This mode skips FAPROTAX and the exact archived workbook comparisons. Common-n refits use the recorded sample memberships. The original seed numbers control D0 draws. A new task-specific seed initializes each null model because the original parallel worker streams were not archived. The computational check for this release covered the default path, task generation and representative input preparation, including comparison of both example D0 matrices with their archived counterparts. The full stochastic refit grid was not rerun. Fresh estimates can vary with the random streams, workers and package versions.

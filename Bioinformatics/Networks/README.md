# Potential association networks

Run the following command at the repository root to regenerate the quantitative panels and data for Figs. S7, S8 and S10 and Tables S15 and S16.

```sh
Rscript --vanilla reproduce.R Supplementary_Fig_S7 Supplementary_Fig_S8 Supplementary_Fig_S10 Table_S15 Table_S16
```

[Pipeline](pipeline.R) · [Output map](outputs.tsv) · [Network data](Data/)

## MENA networks in Table S15

The [MENA folder](Data/MENA/README.md) contains the [800 subset records](Data/MENA/Subset_status.tsv), the [400 network summaries](Data/MENA/Network_metrics.tsv) and the [original reports](Data/MENA/MENA_common_n14.zip) used for sheet 3 and the Fig. S8 eligibility check. The [MENA checks](Check_MENA.R) count successful submissions by treatment, select the lowest 100 successful seeds and compare the selected networks with their individual exports.

## Edge signs in Table S15

The [SparCC](Data/SparCC/README.md) and [SPIEC-EASI](Data/SPIEC_EASI/README.md) folders contain the selected outputs for the six treatments in Supplementary Methods S8. Sheet 4 uses full-sample networks and sheet 5 uses 14 samples per network. The treatment inputs and external inference scripts are in [Inference](Inference/).

Run `Rscript --vanilla Bioinformatics/Networks/Check_signs.R` to check the archived inputs alone. The default [summary script](01_NetworkSummary.R) runs this check before writing the two tables. External summaries supplied through environment variables bypass the archive check. The table pipeline still compares the calculated results with the submitted workbook.

The [Zenodo guide](../Zenodo.md) identifies the two archived inference outputs and the parameter sets retained for Table S15.

## From archived networks to figures

| Calculation | Inputs and checks |
|---|---|
| [Network properties](01_NetworkSummary.R) | The six original networks, the corresponding means and SDs from 1,000 random networks per treatment, and the archived FastSpar and SPIEC-EASI fits supply the comparisons in [S15](../../Table_S15/). The workflow recalculates standardized effects, equal-size network summaries and sign contrasts. |
| [Accumulation](02_Accumulation.R) | Exact hypergeometric expectations and bands from 1,000 subsets per sample number supply [Fig. S8](../../Supplementary_Fig_S8/) and S15 sheet 6. The code checks detection and eligibility separately. |
| [Node selection](../../Table_S16/Node_attributes.R) | The [node and edge tables](Data/NetInfo/) yield 1,063 records from modules with at least five nodes. Within each network, 283 records in total have betweenness at or above the corresponding mean among these nodes. [Fig. S10D](../../Supplementary_Fig_S10/) shows the ten named families with more than five selected records. The two generic uncultured labels are excluded from the panel. |
| [Network topology](03_Topology.R) | Recompute node and edge counts, mean degree, clustering, modularity, module counts, path length and density. Compare to S15 at the precision of the archived table. [Fig. S7A](../../Supplementary_Fig_S7/) uses the original network edges, module IDs and Fruchterman–Reingold layout with seed 618. Small modules are grey. Layouts can vary between igraph versions. |
| [Stability summaries](04_Stability.R) | Reuse the deletion simulations in [KnockRes](Data/KnockRes/), recompute efficiency after deleting each node and calculate the original node persistence measure. [Plot_S10CD.R](../../Supplementary_Fig_S10/Plot_S10CD.R) draws panels C and D. |

The full network inputs and the main OTU table differ in 1,136 unit entries in D0. The affected OTUs each occur in one D0 sample in the network matrix and are absent from D0 in the main table. The membership check confirms the same set reaching the eight-sample criterion. Richness and accumulation use the main table.

### Checks requiring interpretation

- **Degrees in S16.** In D0, the 2,091 edges give a degree sum of 4,182 and a mean of 10.077. The original node file has a degree sum of 6,403. Of its 415 records, 325 degrees differ from the edge counts, including 317 of the 363 D0 records shown in S16 sheet 1. The other five networks agree. S16 preserves the recorded node attributes. S7A and S10A use the edge list for topology. See [Degree_audit.tsv](../../Table_S16/Source_data/Degree_audit.tsv). With the same module membership and the same threshold rule, unweighted undirected betweenness from the D0 edge list selects 56 nodes, of which 41 overlap the 80 selected by the archived values. The remaining treatments agree. S10D and the input to S17 use the historical selection.
- **Robustness in S10C(i).** The archived plotting routine selected 50% random removal and removal of five hubs where available, using unweighted values without a cascade. The written method describes 5% random removal and abundance weighting. The reconstruction retains the plotted values, including the two available five-hub results for D0 and D1. [The 5% results](../../Supplementary_Fig_S10/Source_data/S10C_5pct_comparison.tsv) are supplied for comparison. Missing targeted results are not zeros.
- **Panel archives.** [S7B](../../Supplementary_Fig_S7/Panel_B/) and [S10B](../../Supplementary_Fig_S10/Panel_B/) contain renamed original materials. They are outside the execution path.

## Random networks in Table S15

The [six input tables](Data/Random_networks/) preserve 1,000 random networks per treatment, each with the observed node and link counts. [06_RandomNetworks.R](06_RandomNetworks.R) calculates the four null means and sample SDs per treatment and checks sheets 1 and 2. Sheet 2 uses the mean and SD rounded to three decimal places in sheet 1. The [comparison file](../../Table_S15/Source_data/Random_networks_check.tsv) gives the reported statistic in Table_SES, a sensitivity check using unrounded null moments in SES_unrounded_null, and a calculation using unrounded observed and null statistics in SES_unrounded. D0 modularity illustrates the effect of small null SDs. The reported SES is 73.60 and the full-precision estimate is 80.69.

To generate the 6,000 networks again, run `Rscript --vanilla Bioinformatics/Networks/06_RandomNetworks.R --simulate` from the repository root. The optional reconstruction uses igraph and the original seed sequence 1–1,000 within each treatment. It retains vertex order when computing the overlap of consecutive adjacency rows. The comparison is written to `results/_work/Networks/Random_networks_all_metrics.tsv`.

## Node importance in Supplementary Methods S8

[Node_attributes.R](../../Table_S16/Node_attributes.R) ranks the six [archived Gini scores](Data/MeanDecreaseGini.tsv) for each treatment. The [ranked table](../../Table_S16/Source_data/Node_importance.tsv) uses all 1,327 node records across the six networks. This diagnostic is separate from selecting nodes in large modules for Table S16 and Fig. S10D. It does not test a measured ecological response.

With the optional randomForest package (tested with 4.7-1.2), run the [forest analysis](05_NodeImportance.R) from the project root.

```sh
Rscript --vanilla Bioinformatics/Networks/05_NodeImportance.R
```

This fits an unsupervised random forest per network using six standardized attributes, 5,000 trees and two variables per split. The original seed was unavailable. The rerun uses seed 20261216 and writes `Node_importance_check.tsv` and `MeanDecreaseGini_rerun.tsv` under `results/_work/Networks/`. The highest-ranked attributes were stress and betweenness in all six networks. Individual scores can vary between fits.

## Optional reruns

```sh
Rscript --vanilla Bioinformatics/Networks/Inference/03-splitGP.R
Rscript --vanilla Bioinformatics/Networks/pipeline.R --simulate
```

The first command reconstructs the six treatment inputs and 800 candidate subsets. It checks all 800 input audit records and compares the 400 matrices used in the summary with [MENA_common_n14.zip](Data/MENA/MENA_common_n14.zip). Subsets use a 20% prefilter (three of 14). The external MENAP analysis uses majority = 8, missing fill = 0.01, logarithm = c, similarity = pcc, and RMT-selected thresholds. D7 produced 119 successful networks from 500 subsets. Its summary uses the first 100 successful seeds, with a median of 52 nodes. The archive contains 19 further global reports. No data are submitted to a service.

The second command recomputes the costly removal simulations on a working copy. Outputs go to `results/_work/Networks/`. The sign comparisons depend on the inference method. New fits require the relevant external tools.

```sh
python Bioinformatics/Networks/Inference/SparCC_sensitivity_pipeline.py --input-dir Bioinformatics/Networks/Inference/00-splitGP --outdir results/FastSpar --scratch-dir results/FastSpar_scratch
Rscript --vanilla Bioinformatics/Networks/Inference/SPIEC_EASI.R --input-dir Bioinformatics/Networks/Inference/00-splitGP --out results/SPIEC_EASI
```

FastSpar requires a Linux environment with local scratch space, the three FastSpar executables, NumPy, pandas, SciPy and NetworkX. SPIEC-EASI requires SpiecEasi, pulsar, igraph and jsonlite. The reported contrasts select 20% prevalence, mean relative abundance of at least 0.01% and the additional minimum of five samples for FastSpar. The 100 common-size FastSpar subsets use magnitude alone. The 30 SPIEC-EASI subsets use StARS. To compare new fits, set `FASTSPAR_SUMMARY` and `SPIEC_SUMMARY` to the corresponding summary directories and run `Rscript --vanilla Bioinformatics/Networks/01_NetworkSummary.R`.

# Table S15 · Network topology, edge signs and accumulation

[Submitted workbook](Table_S15.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

Sheet 1 uses the historical full-network summary. Eight empirical metrics are recalculated separately. Sheets 2–6 use archived fits and reconstructed accumulation curves.

## MENA networks in sheet 3

[Subset outcomes](../Bioinformatics/Networks/Data/MENA/Subset_status.tsv) · [Per-network metrics](../Bioinformatics/Networks/Data/MENA/Network_metrics.tsv) · [Source archive and methods](../Bioinformatics/Networks/Data/MENA/README.md)

D0 and D1 each use one full network. For D3, D5 and D6 all 100 submissions per treatment returned networks. For D7, 119 of 500 returned networks. The 100 successful networks with the lowest seed numbers supply the D7 medians and quantiles. The [validation script](../Bioinformatics/Networks/Check_MENA.R) checks the selected seeds before summarization.

## Edge signs in sheets 4 and 5

| Method | Full treatments | Sets of 14 samples | Supporting data |
| --- | --- | --- | --- |
| [SparCC](../Bioinformatics/Networks/Data/SparCC/README.md) | [24 networks](../Bioinformatics/Networks/Data/SparCC/network_metrics_prevalence_rho.tsv) | [1,608 replicate records](../Bioinformatics/Networks/Data/SparCC/stability_common_n_replicates.tsv) | [Candidate pairs](../Bioinformatics/Networks/Data/SparCC/Edges/) and [modules](../Bioinformatics/Networks/Data/SparCC/modules.tsv) |
| [SPIEC-EASI](../Bioinformatics/Networks/Data/SPIEC_EASI/README.md) | [18 networks](../Bioinformatics/Networks/Data/SPIEC_EASI/01_full_sample_network_metrics.tsv) | [366 replicate records](../Bioinformatics/Networks/Data/SPIEC_EASI/04_common_n_replicate_metrics.tsv) | [Samples](../Bioinformatics/Networks/Data/SPIEC_EASI/task_manifest.tsv), [StARS paths](../Bioinformatics/Networks/Data/SPIEC_EASI/stars_path.tsv), [edges](../Bioinformatics/Networks/Data/SPIEC_EASI/edges.tsv) and [modules](../Bioinformatics/Networks/Data/SPIEC_EASI/modules.tsv) |

The [archive checks](../Bioinformatics/Networks/Check_signs.R) run before the [summary calculations](../Bioinformatics/Networks/01_NetworkSummary.R). Sheet 4 includes six additional MENA rows. Sheet 5 summarizes the 14-sample results by method, threshold and treatment. Where a treatment has exactly 14 samples, only one sample set is available.

The [random network check](../Bioinformatics/Networks/README.md#random-networks-in-table-s15) rebuilds the reference distributions and documents the effect of rounding on the reported standardized effect sizes.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S15/reproduce.R
~~~

The run writes to `results/Table_S15/`. The files linked below are the checked reference outputs.

**Pipelines**  [Networks](../Bioinformatics/Networks/README.md)

**Local scripts**  [Check_metrics.R](Check_metrics.R)

## Source data

| File | Use |
| --- | --- |
| [TableS15_sheet1_network_metrics.tsv](Source_data/TableS15_sheet1_network_metrics.tsv) | Sheet 1. Archived network properties and random reference values. |
| [TableS15_sheet2_SES_vs_random.tsv](Source_data/TableS15_sheet2_SES_vs_random.tsv) | Sheet 2. Standardized differences from random networks. |
| [TableS15_sheet3_MENA_common_n14.tsv](Source_data/TableS15_sheet3_MENA_common_n14.tsv) | Sheet 3. Topology in equal-size MENAP subsets. |
| [TableS15_sheet4_sign_full_sample.tsv](Source_data/TableS15_sheet4_sign_full_sample.tsv) | Sheet 4. Association signs in the full-sample networks. |
| [TableS15_sheet5_sign_common_n14.tsv](Source_data/TableS15_sheet5_sign_common_n14.tsv) | Sheet 5. Association signs at equal sample size. |
| [TableS15_sheet6_OTU_accumulation.tsv](Source_data/TableS15_sheet6_OTU_accumulation.tsv) | Sheet 6. Expected detections and eligibility in Fig. S8. |

## Checks

| File | Use |
| --- | --- |
| [Network_topology.tsv](Source_data/Network_topology.tsv) | Sheet 1. Recompute eight empirical metrics per network. |
| [Random_networks_check.tsv](Source_data/Random_networks_check.tsv) | Sheets 1–2. Null means, sample SDs and effect sizes across 6,000 random networks. |

**Related results**  [Fig. S7](../Supplementary_Fig_S7/) · [Fig. S8](../Supplementary_Fig_S8/) · [Fig. S10](../Supplementary_Fig_S10/) · [Table S16](../Table_S16/)

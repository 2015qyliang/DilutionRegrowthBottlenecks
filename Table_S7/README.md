# Table S7 · Robustness of intersections, richness and retention

[Submitted workbook](Table_S7.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

This target runs both pipelines. Founder_entry covers sheets 2–10 and 13. Diversity covers sheets 11, 12, 14 and 15. The first sheet describes the data.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S7/reproduce.R
~~~

The run writes to `results/Table_S7/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md) · [Diversity](../Bioinformatics/Diversity/README.md)

**Local scripts**  [Check_common_n.R](Check_common_n.R)

## Source data

| File | Use |
| --- | --- |
| [Sample_numbers.csv](Source_data/Sample_numbers.csv) | Sheet 2. Sample counts by treatment |
| [Analysis_parameters.csv](Source_data/Analysis_parameters.csv) | Sheet 3. Replicate grid, treatment order, detection rule and seed |
| [Observed_full_data.csv](Source_data/Observed_full_data.csv) | Sheet 4. Observed OTU richness and intersections |
| [Equalized_summary_all_n.csv](Source_data/Equalized_summary_all_n.csv) | Sheet 5. Distributions at four common sample sizes |
| [Trend_vs_n14.csv](Source_data/Trend_vs_n14.csv) | Sheet 6. Common sample sizes compared with 14 replicates |
| [Framework_by_iteration.csv](Source_data/Framework_by_iteration.csv) | Sheet 7. Richness rank and presence checks for 4,000 draws |
| [Framework_summary.csv](Source_data/Framework_summary.csv) | Sheet 8. Summary of the repeated draws |
| [Occupancy_threshold_summary.csv](Source_data/Occupancy_threshold_summary.csv) | Sheet 9. Occupancy and minimum-replicate thresholds |
| [Full_equalized_iterations.csv](Source_data/Full_equalized_iterations.csv) | Sheet 10. All 72,000 regenerated draw-by-metric records |
| [TableS7_ASV_intersections.tsv](Source_data/TableS7_ASV_intersections.tsv) | Sheet 13. Intersection sensitivity to OTU and ASV definitions |
| [TableS7_Equal_coverage_intersections.tsv](Source_data/TableS7_Equal_coverage_intersections.tsv) | Sheet 11 (Equal_coverage_intersections). Equal-coverage intersections over 100 iterations. |
| [TableS7_Equal_coverage_iterations.tsv](Source_data/TableS7_Equal_coverage_iterations.tsv) | Sheet 11. Counts for 71 sets or totals at k = 1 and 2, each over 100 equal-coverage draws. |
| [TableS7_Read_threshold.tsv](Source_data/TableS7_Read_threshold.tsv) | Sheet 12 (Read_threshold). Pooled richness and intersection sensitivity to read thresholds. |
| [TableS7_prevalence_filters.tsv](Source_data/TableS7_prevalence_filters.tsv) | Sheet 14 (Prevalence_filters). Effects of minimum occurrence thresholds. |
| [TableS7_low_count_detections.tsv](Source_data/TableS7_low_count_detections.tsv) | Sheet 15 (Low_count_detections). Low-count detections by treatment. |

## Checks

| File | Use |
| --- | --- |
| [Founder_entry_checks.tsv](Source_data/Founder_entry_checks.tsv) | Data-block comparisons for Tables S2 through S8 from the founder-entry pipeline. |
| [TableS7_diversity_checks.tsv](Source_data/TableS7_diversity_checks.tsv) | Worksheet comparisons for the data blocks computed by the diversity pipeline. |

**Related results**  [Fig. 2](../Figure_2/) · [Fig. S1](../Supplementary_Fig_S1/) · [Table S6](../Table_S6/) · [Table S8](../Table_S8/)

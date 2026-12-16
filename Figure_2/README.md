# Fig. 2 · Founder entry and neutral regrowth

[Submitted figure](Figure_2.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Fig. 2B is a conceptual drawing. Its simulation definitions and sampling stages are included. Fig. 2A uses integer mean read counts on a log scale. The submitted axis label says relative abundance.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Figure_2/reproduce.R
~~~

The run writes to `results/Figure_2/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md)

**Local scripts**  [Plot_founder_entry.R](Plot_founder_entry.R) · [Plot_read_shares.R](Plot_read_shares.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Figure_2A.pdf](Panels/Figure_2A.pdf) | A. D0 rank-abundance profile and five fitted models |
| [Fig2C_panel.pdf](Panels/Fig2C_panel.pdf) | C. Observed versus simulated founder-entry comparisons |
| [Fig2D_i_ii.pdf](Panels/Fig2D_i_ii.pdf) | D(i–ii). Retention and occupancy by D0-defined OTU class |
| [Fig2Diii_share_D0abundant.pdf](Panels/Fig2Diii_share_D0abundant.pdf) | D(iii). Read shares of the abundant D0 OTUs |
| [Figure2E_UpSet_main_with_inset.pdf](Panels/Figure2E_UpSet_main_with_inset.pdf) | E. Intersections across the six treatments |

## Source data

| File | Use |
| --- | --- |
| [RankAbundanceFit_D0pool.txt](Source_data/RankAbundanceFit_D0pool.txt) | A. Integer mean read counts and fitted counts by OTU |
| [TableS3_scenarios.tsv](Source_data/TableS3_scenarios.tsv) | B. Scenario codes and weighting rules for the hand-drawn schematic |
| [TableS3_sampling_stages.tsv](Source_data/TableS3_sampling_stages.tsv) | B. Sequential sampling fractions and seed offsets |
| [Fig2C_values.tsv](Source_data/Fig2C_values.tsv) | C. Seven scenarios per treatment from the S4 statistics |
| [Fig2D_retention_summary.csv](Source_data/Fig2D_retention_summary.csv) | D(i). Retention and mean occupancy |
| [Fig2D_occupancy_class_summary.csv](Source_data/Fig2D_occupancy_class_summary.csv) | D(ii). Occupancy class frequencies |
| [Fig2Diii_share_summary.tsv](Source_data/Fig2Diii_share_summary.tsv) | D(iii). Per-treatment mean shares, intervals and tests |
| [Neutral_share_test_by_treatment.tsv](Source_data/Neutral_share_test_by_treatment.tsv) | D(iii). D0 reference shares and bottle-level statistical comparisons |
| [Figure2E_set_sizes.csv](Source_data/Figure2E_set_sizes.csv) | E. Treatment-level richness |
| [Figure2E_main_plot_intersections.csv](Source_data/Figure2E_main_plot_intersections.csv) | E. Displayed intersections and plot IDs |
| [Figure2E_all_intersections.csv](Source_data/Figure2E_all_intersections.csv) | E. All intersection sizes and OTU lists in plotting order |

**Related results**  [Table S2](../Table_S2/) · [Table S3](../Table_S3/) · [Table S4](../Table_S4/) · [Table S5](../Table_S5/) · [Table S6](../Table_S6/) · [Table S7](../Table_S7/) · [Fig. S1](../Supplementary_Fig_S1/)

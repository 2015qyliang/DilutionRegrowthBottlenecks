# Fig. S1 · Founder-entry comparisons, retention and intersections

[Submitted figure](Supplementary_Fig_S1.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

The plots use archived replicate-subsampling summaries where specified. The founder-entry guide explains the separate seeds for the diagram and workbook.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S1/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S1/`. The files linked below are the checked reference outputs.

**Pipelines**  [Founder entry](../Bioinformatics/Founder_entry/README.md)

**Local scripts**  [Plot_S1A.R](Plot_S1A.R) · [Plot_S1BCD.R](Plot_S1BCD.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [FigS1A_panel.pdf](Panels/FigS1A_panel.pdf) | A. Binary Jaccard ordinations using the alternative pool |
| [FigS1B.pdf](Panels/FigS1B.pdf) | B. OTU fate by treatment under replicate subsampling |
| [FigS1C.pdf](Panels/FigS1C.pdf) | C. Class contrasts under replicate subsampling |
| [FigS1D.pdf](Panels/FigS1D.pdf) | D. Intersection and occupancy sensitivity |

## Source data

| File | Use |
| --- | --- |
| [FigS1A_coordinates.csv](Source_data/FigS1A_coordinates.csv) | A. Observed and simulated coordinates from the saved memberships |
| [Summary_framework_by_treatment.csv](Source_data/Summary_framework_by_treatment.csv) | B. Treatment summaries from archived draws or --resample |
| [Summary_framework_contrast.csv](Source_data/Summary_framework_contrast.csv) | C. Class contrasts from archived draws or --resample |
| [Equalized_replicate_summary.csv](Source_data/Equalized_replicate_summary.csv) | D. Separate n = 14 series from archived draws or --resample |
| [Occupancy_threshold_summary.csv](Source_data/Occupancy_threshold_summary.csv) | D. Original panel summary or --resample |

**Related results**  [Fig. 2](../Figure_2/) · [Table S4](../Table_S4/) · [Table S5](../Table_S5/) · [Table S7](../Table_S7/)

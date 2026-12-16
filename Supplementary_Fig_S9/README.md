# Fig. S9 · Cultivation and isolate families

[Submitted figure](Supplementary_Fig_S9.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Panel A shows isolate counts. Panel C uses the fifteen most frequently isolated families. The displayed family labels and highlights follow Table S17 sheet 3.

**Panel B** is preserved in [the renamed archive](Panel_B/). The pipeline skips this panel.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S9/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S9/`. The files linked below are the checked reference outputs.

**Pipelines**  [Cultivation](../Bioinformatics/Cultivation/README.md)

**Local scripts**  [Plot_S9AC.R](Plot_S9AC.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [S9A.pdf](Panels/S9A.pdf) | A. Identified isolates per treatment. |
| [S9C.pdf](Panels/S9C.pdf) | C. Counts of the fifteen most frequently isolated families. |

## Source data

| File | Use |
| --- | --- |
| [S9A_isolate_counts.tsv](Source_data/S9A_isolate_counts.tsv) | A. Counts for six treatments. |
| [S9C.csv](Source_data/S9C.csv) | C. Six treatments by fifteen families, including zeros and highlighting. |

**Related results**  [Table S1](../Table_S1/) · [Table S17](../Table_S17/) · [Fig. S10](../Supplementary_Fig_S10/)

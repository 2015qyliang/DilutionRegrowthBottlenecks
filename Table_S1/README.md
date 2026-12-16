# Table S1 · Samples and data usage by treatment

[Submitted workbook](Table_S1.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

Sample and isolate counts are compared with the analysis inputs. Cultivated bottle counts and design labels are taken from the workbook.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S1/reproduce.R
~~~

The run writes to `results/Table_S1/`. The files linked below are the checked reference outputs.

**Pipelines**  [Study design](../Bioinformatics/Study_design/README.md)

**Local scripts**  [Study_design.R](Study_design.R)

## Source data

| File | Use |
| --- | --- |
| [Study_design.tsv](Source_data/Study_design.tsv) | Check treatment sizes and strain counts. Cultivation sample numbers are supplied by Table S1. |

**Related results**  [Fig. S9](../Supplementary_Fig_S9/) · [Table S17](../Table_S17/)

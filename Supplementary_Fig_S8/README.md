# Fig. S8 · Detected and network-eligible OTUs

[Submitted figure](Supplementary_Fig_S8.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

The two panels separate taxon detection from occurrence in at least eight samples. The shaded intervals come from 1,000 subsets per sample number. The final increment in panel B is the difference between the expected counts at N and N − 1 bottles, divided by the full count at N. Only OTUs present in exactly eight bottles can lose eligibility when one bottle is omitted.

The [MENA subset records](../Bioinformatics/Networks/Data/MENA/README.md) support a separate check of the eight-sample eligibility rule in the 400 summarized networks. The accumulation curves themselves use the main OTU table.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S8/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S8/`. The files linked below are the checked reference outputs.

**Pipelines**  [Networks](../Bioinformatics/Networks/README.md)

**Local scripts**  [Plot_accumulation.R](Plot_accumulation.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [Supplementary_Fig_S8.pdf](Panels/Supplementary_Fig_S8.pdf) | A–B. Detected OTUs and OTUs in at least eight samples. |

## Source data

| File | Use |
| --- | --- |
| [S8_accumulation_intervals.tsv](Source_data/S8_accumulation_intervals.tsv) | A–B. Expectations and intervals at each sample number. |
| [R2M3_endpoint_summary.tsv](Source_data/R2M3_endpoint_summary.tsv) | Final increments and eligibility by treatment. |
| [S8_last_sample_eligibility.tsv](Source_data/S8_last_sample_eligibility.tsv) | B. Expected gain in OTUs meeting the eight-sample criterion when the last bottle is added. |

## Checks

| File | Use |
| --- | --- |
| [R2M3_MENA_majority_check.tsv](Source_data/R2M3_MENA_majority_check.tsv) | Verify membership at the eight-sample criterion. |

**Related results**  [Fig. S7](../Supplementary_Fig_S7/) · [Table S15](../Table_S15/)

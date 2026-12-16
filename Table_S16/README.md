# Table S16 · Network nodes and modules

[Submitted workbook](Table_S16.xlsx) · [Run script](reproduce.R) · [Project index](../README.md)

The archived node attributes are preserved. In D0, 317 of the 363 node degrees on sheet 1 differ from the edge-list reconstruction. See Degree_audit.tsv for the two values.

The [node importance analysis](../Bioinformatics/Networks/README.md#node-importance-in-supplementary-methods-s8) in Supplementary Methods S8 uses the full networks. The extra source table gives the archived rankings. These rankings do not alter the node selection in either worksheet.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Table_S16/reproduce.R
~~~

The run writes to `results/Table_S16/`. The files linked below are the checked reference outputs.

**Pipelines**  [Networks](../Bioinformatics/Networks/README.md)

**Local scripts**  [Node_attributes.R](Node_attributes.R)

## Source data

| File | Use |
| --- | --- |
| [Node_attributes.tsv](Source_data/Node_attributes.tsv) | Sheet 1. Attributes and module assignments of 1,063 nodes in large modules. |
| [Large_modules.tsv](Source_data/Large_modules.tsv) | Sheet 2. Attributes and taxonomy of 283 selected node records. |
| [Node_importance.tsv](Source_data/Node_importance.tsv) | Supplementary Methods S8. Gini importance of six attributes across all nodes of each network. |

## Checks

| File | Use |
| --- | --- |
| [Degree_audit.tsv](Source_data/Degree_audit.tsv) | Compare archived node degrees against the six edge lists. |

**Related results**  [Fig. S7](../Supplementary_Fig_S7/) · [Fig. S10](../Supplementary_Fig_S10/) · [Table S15](../Table_S15/) · [Table S17](../Table_S17/)

# Fig. S7 · Full association networks

[Submitted figure](Supplementary_Fig_S7.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Panel A uses the original edges and module assignments. Node positions can vary across igraph versions. Check the network metrics and the degree comparison.

**Panel B** is preserved in [the renamed archive](Panel_B/). The pipeline skips this panel.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S7/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S7/`. The files linked below are the checked reference outputs.

**Pipelines**  [Networks](../Bioinformatics/Networks/README.md)

**Local scripts**  [Plot_S7A.R](Plot_S7A.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [S7A_networks.pdf](Panels/S7A_networks.pdf) | A. Full networks, module colours and network metrics. |

## Source data

| File | Use |
| --- | --- |
| [S7A_nodes.tsv](Source_data/S7A_nodes.tsv) | A. Coordinates, node IDs, module IDs and colours. |
| [Network_topology.tsv](Source_data/Network_topology.tsv) | A. Node numbers, links and modularity. |

## Checks

| File | Use |
| --- | --- |
| [Degree_audit.tsv](Source_data/Degree_audit.tsv) | A. Compare node attributes with degrees computed from edges. |

**Related results**  [Fig. S8](../Supplementary_Fig_S8/) · [Fig. S10](../Supplementary_Fig_S10/) · [Table S15](../Table_S15/) · [Table S16](../Table_S16/)

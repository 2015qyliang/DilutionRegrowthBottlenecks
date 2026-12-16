# Fig. S10 · Network metrics, stability and selected families

[Submitted figure](Supplementary_Fig_S10.pdf) · [Run script](reproduce.R) · [Project index](../README.md)

Panel C(i) uses 50% random removal and the unweighted, no-cascade simulation rows. The written method describes 5% and abundance weighting. The 5% comparison is provided separately.

**Panel B** is preserved in [the renamed archive](Panel_B/). The pipeline skips this panel.

## Reproduce

Run from the repository root.

~~~sh
Rscript --vanilla Supplementary_Fig_S10/reproduce.R
~~~

The run writes to `results/Supplementary_Fig_S10/`. The files linked below are the checked reference outputs.

**Pipelines**  [Networks](../Bioinformatics/Networks/README.md)

**Local scripts**  [Plot_S10A.R](Plot_S10A.R) · [Plot_S10CD.R](Plot_S10CD.R)

## Regenerated panels

| File | Use |
| --- | --- |
| [S10A_topology.pdf](Panels/S10A_topology.pdf) | A. Nodes, links, mean degree, clustering and modularity. |
| [S10C-Simulation.pdf](Panels/S10C-Simulation.pdf) | C(i). Robustness under random and targeted removal. |
| [S10C-Vulnerability.pdf](Panels/S10C-Vulnerability.pdf) | C(ii). Network vulnerability. |
| [S10C-PersistenceNodes.pdf](Panels/S10C-PersistenceNodes.pdf) | C(iii). Node persistence. |
| [S10D-largeFamily.pdf](Panels/S10D-largeFamily.pdf) | D. Network-associated families across treatments. |

## Source data

| File | Use |
| --- | --- |
| [Network_topology.tsv](Source_data/Network_topology.tsv) | A. Empirical metrics from the six networks. |
| [S10C-simuRandomDelt.txt](Source_data/S10C-simuRandomDelt.txt) | C(i). Historical random removal at 50%, unweighted, no cascade. |
| [S10C-simuTargetDelt.txt](Source_data/S10C-simuTargetDelt.txt) | C(i). Targeted removal of five hubs where available. |
| [S10C-EffiVulnDF.txt](Source_data/S10C-EffiVulnDF.txt) | C(ii). Global efficiency and maximum relative drop after node removal. |
| [S10C-Persistence.txt](Source_data/S10C-Persistence.txt) | C(iii). Original persistence ratios for D1 to D7. |
| [S10D_families.tsv](Source_data/S10D_families.tsv) | D. Selected counts for the ten named families shown. |

## Checks

| File | Use |
| --- | --- |
| [S10C_5pct_comparison.tsv](Source_data/S10C_5pct_comparison.tsv) | C(i). The 5% rows in the archived simulations for comparison with the written method. |

**Related results**  [Fig. S7](../Supplementary_Fig_S7/) · [Fig. S8](../Supplementary_Fig_S8/) · [Table S15](../Table_S15/) · [Table S16](../Table_S16/)

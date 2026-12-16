# DilutionRegrowthBottlenecks

**Founder sampling and non-neutral regrowth jointly shape microbial community reassembly after dilution bottlenecks**

Authors: **Qi-Yun Liang**, Wen-Xing Yu, Ke-Lei Zhu, Guan-Jun Chen, **Da-Shuai Mu***, **Zong-Jun Du***

[Bioinformatics and analysis pipelines](Bioinformatics/README.md) · [Output index](Output_index.tsv) · [Package versions](R_packages.tsv)

The [Zenodo data record](https://doi.org/10.5281/zenodo.25303590) contains the standardized sequencing inputs and archived iCAMP, SparCC and SPIEC-EASI results. See the [archive guide](Bioinformatics/Zenodo.md) for the six downloads, file checks and their connections to the figures. The default rerun uses the compact data in this repository.

The repository root contains the 31 original submission files, including the [study design schematic](Figure_1.pdf). Use the figure and table folders for panel and worksheet guides, source data and rerun commands. Figure 1 has no computational pipeline.

- The PDF or workbook at the top of each folder is the submitted reference. The `Source_data/` subfolder contains the numerical outputs and checks from a verified run. `Panels/` contains the regenerated quantitative panels.
- The original materials for [S7B](Supplementary_Fig_S7/Panel_B/), [S9B](Supplementary_Fig_S9/Panel_B/) and [S10B](Supplementary_Fig_S10/Panel_B/) are archived under the current figure numbers. These three panels are excluded from execution.
- The shared inputs and pipelines are in [Bioinformatics](Bioinformatics/). The table and figure folders contain their own entry points and any display-specific code. Download the entire repository before running a target.

## Data provenance

**Qi-Yun Liang** generated all experimental data during their **PhD candidacy (2019–2023)** at the Marine College, Shandong University at Weihai, China. These data correspond to Chapters 2 and 3 of the PhD thesis.

梁其云 (2023). [*The Contributions of Marinilabiliales in Microbial Community Succession during Sediment Enrichment Cultures Process*](https://doi.org/10.27272/d.cnki.gshdu.2023.007434). 博士学位论文, 山东大学.

## Run the analyses

Use a UTF-8 locale and start at the repository root. The default run was tested with R 4.6.1 and Cairo graphics on Windows. The Python check uses only the standard library.

```sh
python verify_files.py
Rscript --vanilla environment.R
Rscript --vanilla reproduce.R
```

If packages are missing, run `Rscript --vanilla environment.R --install`. This optional step needs an internet connection and installs available CRAN versions into `.R-library/`. [R_packages.tsv](R_packages.tsv) records versions used for testing. More costly or external analyses have separate instructions in the pipeline guides.

For one result, run either of the following commands. For several, pass their folder names together. Shared work runs once.

```sh
Rscript --vanilla Figure_2/reproduce.R
Rscript --vanilla reproduce.R Figure_2
Rscript --vanilla reproduce.R Supplementary_Fig_S8 Table_S15 Table_S16
```

Use `Rscript --vanilla reproduce.R --list` to see the pipeline assignments. Each run writes to `results/<folder>/` and creates module logs, `results/outputs.tsv` and `results/sessionInfo.txt`. A failed comparison stops the run. The submitted references and checked outputs stay unchanged.

## What the checks establish

The default path starts from archived feature tables and selected computational intermediates. It recalculates statistics, draws quantitative panels and compares outputs with the workbooks. The pipeline guides distinguish fresh calculations from checks of stored simulations, externally fitted networks, zeta fits and iCAMP estimates. Some tables supply design or specimen records. Their recorded information is carried through. Conceptual artwork, final typography and page assembly are preserved in the submitted PDF files.

The [sequence guide](Bioinformatics/README.md) describes the external inputs and the limits of reconstructing the earlier FLASH and OTU steps. The feature checks include 148 samples, 3,483 OTUs, 1,981 DADA2 ASVs and 21,461 UNOISE features. The study accession is [PRJNA1474416](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1474416).

**Known discrepancies.** The source code and submitted files retain differences in the [Fig. 2A scale](Figure_2/), [S10C removal settings](Supplementary_Fig_S10/), [S16 node degrees](Table_S16/) and [S17 isolate matches](Table_S17/). The corresponding guides identify the calculation used and provide checks where possible. Matching the archived result does not resolve a discrepancy with a written method.

## Figures

| Result | Question or analysis | Pipeline |
| --- | --- | --- |
| [Fig. 2](Figure_2/) | Founder entry and neutral regrowth | Founder entry |
| [Fig. 3](Figure_3/) | Community diversity, dispersion and macroecology | Diversity |
| [Fig. 4](Figure_4/) | Assembly processes and phylogenetic bins | Assembly |

## Supplementary figures

| Result | Question or analysis | Pipeline |
| --- | --- | --- |
| [Fig. S1](Supplementary_Fig_S1/) | Founder-entry comparisons, retention and intersections | Founder entry |
| [Fig. S2](Supplementary_Fig_S2/) | Dispersion at common sample sizes | Diversity |
| [Fig. S3](Supplementary_Fig_S3/) | Macroecology, dissimilarity and zeta diversity | Diversity |
| [Fig. S4](Supplementary_Fig_S4/) | Hill diversity at equal depth and coverage | Diversity |
| [Fig. S5](Supplementary_Fig_S5/) | Sensitivity of assembly-process contrasts | Assembly |
| [Fig. S6](Supplementary_Fig_S6/) | FAPROTAX coverage and predicted functions | Assembly |
| [Fig. S7](Supplementary_Fig_S7/) | Full association networks | Networks |
| [Fig. S8](Supplementary_Fig_S8/) | Detected and network-eligible OTUs | Networks |
| [Fig. S9](Supplementary_Fig_S9/) | Cultivation and isolate families | Cultivation |
| [Fig. S10](Supplementary_Fig_S10/) | Network metrics, stability and selected families | Networks |

## Supplementary tables

| Result | Question or analysis | Pipeline |
| --- | --- | --- |
| [Table S1](Table_S1/) | Samples and data usage by treatment | Study design |
| [Table S2](Table_S2/) | Rank-abundance model comparison | Founder entry |
| [Table S3](Table_S3/) | Founder-entry scenarios | Founder entry |
| [Table S4](Table_S4/) | Simulated entry versus observed regrowth | Founder entry |
| [Table S5](Table_S5/) | OTU fate, effective founder numbers and read shares | Founder entry |
| [Table S6](Table_S6/) | OTU presence, intersections and taxonomy | Founder entry |
| [Table S7](Table_S7/) | Robustness of intersections, richness and retention | Founder entry · Diversity |
| [Table S8](Table_S8/) | Among-replicate OTU dispersion | Founder entry · Diversity |
| [Table S9](Table_S9/) | Macroecological distribution fits | Diversity |
| [Table S10](Table_S10/) | Alpha diversity and Hill numbers | Diversity |
| [Table S11](Table_S11/) | Endpoint community dissimilarity | Diversity |
| [Table S12](Table_S12/) | Zeta diversity at common sample sizes | Diversity |
| [Table S13](Table_S13/) | Within-treatment assembly processes | Assembly |
| [Table S14](Table_S14/) | Phylogenetic bin contributions | Assembly |
| [Table S15](Table_S15/) | [MENA topology](Bioinformatics/Networks/Data/MENA/README.md), [SparCC](Bioinformatics/Networks/Data/SparCC/README.md) and [SPIEC-EASI](Bioinformatics/Networks/Data/SPIEC_EASI/README.md) edge signs, and accumulation | Networks |
| [Table S16](Table_S16/) | Network nodes and modules | Networks |
| [Table S17](Table_S17/) | Isolated strains and OTU assignments | Cultivation |

## Study provenance

Qi-Yun Liang generated the experimental data at the Marine College, Shandong University, Weihai, China during doctoral work in 2019–2023. Chapters 2 and 3 of the [doctoral thesis](https://doi.org/10.27272/d.cnki.gshdu.2023.007434) describe the related experiments.

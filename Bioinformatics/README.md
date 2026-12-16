# Bioinformatics and analysis pipelines

[Project index](../README.md) · [File assignments](../Output_index.tsv)

The primary analysis uses 97% OTUs. Two sensitivity analyses use DADA2 and UNOISE. The sequence-processing scripts and shared inputs are here. The following pipelines link the processed data to the paper. Each runs in a separate R session. Start commands at the repository root.

| Pipeline | Figures and tables | Processing |
|---|---|---|
| [Study design](Study_design/README.md) | Table S1 | Check design and cultivation totals. |
| [Founder entry](Founder_entry/README.md) | Fig. 2, Fig. S1, Tables S2–S8 | Fit rank-abundance distributions, compare simulated entries, and analyse retention, overlap and sequence units. |
| [Diversity](Diversity/README.md) | Fig. 3, Figs. S2–S4, Tables S7–S12 | Recalculate dispersion, Hill numbers, macroecological fits, distances and zeta summaries. |
| [Assembly](Assembly/README.md) | Fig. 4, Figs. S5–S6, Tables S13–S14 | Summarize assembly processes, bins and pool reductions and repeat FAPROTAX annotation. |
| [Networks](Networks/README.md) | Figs. S7, S8 and S10, Tables S15–S16 | Recover [MENA topology](Networks/Data/MENA/README.md), compare [SparCC](Networks/Data/SparCC/README.md) and [SPIEC-EASI](Networks/Data/SPIEC_EASI/README.md) edge signs, reconstruct accumulation curves and summarize selected nodes. |
| [Cultivation](Cultivation/README.md) | Fig. S9, Table S17 | Summarize isolates and reconstruct the historical OTU assignments. |

For a published result, use its folder entry point, for example `Rscript --vanilla Table_S7/reproduce.R`. It runs both contributing pipelines. To work on one underlying analysis, run the corresponding `pipeline.R` here. Direct runs write to `results/_work/`. Each module's `outputs.tsv` connects these files to the destination folders.

## Sequence processing and feature checks

The commands below describe the sequence-processing steps requested in R2m3 and the sequence-unit sensitivity analyses in R1m4. The primary OTU route and the two ASV routes use different error models and input files.


```sh
Rscript --vanilla reproduce.R Bioinformatics
```

This offline check uses R, data.table and digest. It verifies sample membership, feature identifiers, representative sequences, count dimensions, read tracking and selected pooled richness values. It writes `Read_counts.tsv` and `Pooled_richness.tsv` to `results/Bioinformatics/`. Per-sample counts and treatment-level pooled richness measure different quantities.

| Route | Included starting point | Checks and downstream use |
|---|---|---|
| Primary OTU | [3,483 OTUs](Data/OTUtable.txt), [representatives](Data/archived_3483_otu_representatives.fasta) and [sample groups](Data/samplesGroup.txt) | 148 samples across D0, D1, D3, D5, D6 and D7. [Taxonomy](Diversity/Data/OTUTax.txt) and [tree](Diversity/Data/OTUFastTree.txt) are archived. |
| UNOISE | [Filtered unique sequences by treatment](Data/Filtered_uniques/), retaining sample IDs and multiplicities | Rebuild [21,461 centroids](Data/centroids_UNOISE_ms2.fa) and [the 97% mapping table](Data/table_UNOISE_ms2_map97.tsv) with VSEARCH. |
| DADA2 | [Pseudo-pooled outputs and processing checks](Data/dada2_pseudo/) | 1,981 ASVs. IDs are SHA-256 digests of the nucleotide sequences prefixed with `ASV_`. |

Run `Rscript --vanilla Bioinformatics/Founder_entry/pipeline.R --align` with VSEARCH on PATH to recompute OTU–ASV matches for S5. See [Figure 2](../Figure_2/README.md) for S7–S8 and the other comparisons.

## Input provenance

The [Zenodo guide](Zenodo.md) identifies the external input files and the supplementary model outputs. For the length calculation in Supplementary Methods S2, [05_MergedLengths.py](05_MergedLengths.py) checks the [148 per-sample records](Data/merged_lengths.tsv). With the extracted merged FASTQs, add the second argument shown below to verify every file digest and recalculate all lengths. The 5,662,480 standardized reads contain 2,364,370,819 bases and have a mean length of 417.55 bp.

```sh
python Bioinformatics/05_MergedLengths.py
python Bioinformatics/05_MergedLengths.py --merged inputs/00-fastq
```

The [merged manifest](Data/merged_inputs.tsv) identifies 148 standardized FASTQs containing 38,260 reads each. The [paired manifest](Data/paired_inputs.tsv) identifies 296 files used for the paired sensitivity analysis. These are separate analysis inputs. The paired files for the DADA2 check are already standardized. They cannot reconstruct the 7,429,952 pre-standardization merged reads reported in Supplementary Methods S2.

The manifests identify the **processed revision files**. Eleven samples have quality-score changes relative to an earlier archive. In the archived comparison the post-filter UNOISE sequence multiplicities were unchanged and the paired filter retained two fewer pairs overall. No unmodified instrument-read provenance is implied. FASTQ files are external. The study accession is [PRJNA1474416](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1474416). Check filenames, layout and SHA-256 before using a download. The accession alone does not establish that the exact FASTQs used here are recoverable.

## UNOISE

Python 3 and VSEARCH 2.32.0 are required. The first command works from the included compressed files. Allow space for intermediate FASTA files under `results/`.

```sh
python Bioinformatics/02_UNOISE.py --threads 4
```

To start earlier, place each `SAMPLE.fastq` in `inputs/merged/` and run the following command. Append `--check-filter` to stop after comparing the ordered unique sequences and their abundances. Supply `--vsearch PATH` if needed.

```sh
python Bioinformatics/02_UNOISE.py --merged inputs/merged --threads 4
```

The merged route verifies file digests, filters at maxEE 2 and maxN 0, and dereplicates within samples. Both routes compare the resulting stream with [combined.sha256](Data/Filtered_uniques/combined.sha256). The script then pools the counts, retains sequences observed at least twice, runs UNOISE with alpha 2, removes chimeras de novo and maps filtered sequences at 97% identity. The two output files must match the archived files line by line.

## DADA2

Use R with dada2 1.40.0 and digest. To repeat consensus chimera removal and the final quantitative checks without external read files, start from the included [merged count matrix](Data/dada2_pseudo/merged_before_chimera.rds).

```sh
Rscript --vanilla Bioinformatics/04_DADA2.R chimera
```

This intermediate was rebuilt using the archived filtered reads and the two saved error models. A full-size check recovered all 1,981 ASVs, 3,911,418 non-chimeric reads and every sample count by sequence digest. The upstream trimming and filtering checks reproduced all 296 filtered FASTQs. Error models were reused for this verification.

Before running the complete sequence below, place the matching `SAMPLE_R1.fastq` and `SAMPLE_R2.fastq` in `inputs/paired/`. Use an empty working directory for a new run.

```sh
python Bioinformatics/03_TrimPaired.py --workers 3
Rscript --vanilla Bioinformatics/04_DADA2.R filter
Rscript --vanilla Bioinformatics/04_DADA2.R learn F
Rscript --vanilla Bioinformatics/04_DADA2.R learn R
Rscript --vanilla Bioinformatics/04_DADA2.R F
Rscript --vanilla Bioinformatics/04_DADA2.R R
Rscript --vanilla Bioinformatics/04_DADA2.R final
```

The filter stage can be split across workers. For three workers, run `filter 1 3`, `filter 2 3` and `filter 3 3` in separate processes and wait for all three before learning. The default `filter` processes all samples.

The Python step verifies the hashes, orients and trims the paired reads and checks primer tracking. The R stages filter the reads, learn direction-specific error rates from 18 fixed sample files, then use pseudo-pooling across the 148 samples in each direction. Merged sequences undergo consensus chimera removal. The final check compares the feature set, all counts by sample and sequence digest, and the tracking totals. Filtering and learning are shared with the earlier run. The results used in this revision come from pseudo-pooling.

- `DADA_PAIRS` changes the paired input location. `DADA_WORK` changes the working directory (default `results/Bioinformatics/DADA2`). `DADA_THREADS` sets inference and chimera-removal threads.
- To restart at F and R, set `DADA_CHECKPOINT` to an absolute directory containing `filtered/SAMPLE_F.fastq`, `filtered/SAMPLE_R.fastq`, `errors_F.rds` and `errors_R.rds`. The two learned models, training IDs, rates and filtered FASTQ digests are included in [dada2_pseudo](Data/dada2_pseudo/). The filtered reads remain external.

## Auditing the earlier OTU pipeline

These scripts implement the steps described in S2 and test the outcome against the archive. The original controller, FLASH options, historical sampling seed and exact reference checksums were unavailable. Reproducing the primary analyses starts at the archived OTU matrix.

1. [00_FLASH_audit.py](00_FLASH_audit.py) requires pre-standardization, demultiplexed pairs, FLASH 1.2.11, explicit `--options` and an integer `--seed`. Use `python Bioinformatics/00_FLASH_audit.py --help` for the file names. Include only processing options, with one thread for stable ordering. Its sampling routine is a reconstruction. It reports the merged total, selects the standardized number of reads per sample and compares SHA-256 values with the revision files. A mismatch stops the audit.
2. [01_OTU_audit.py](01_OTU_audit.py) starts from the matching standardized merged FASTQs. It applies the S2 length and expected-error filters, reference chimera screening with RDP Gold, dereplication, singleton removal, 97% clustering and read mapping at 80%. The optional SILVA 138 NR99 input yields a best-hit alignment file. The archived taxonomic annotation is used for figures.

```sh
python Bioinformatics/01_OTU_audit.py --merged inputs/merged --gold inputs/rdp_gold.fasta --silva inputs/SILVA_138_NR99.fasta
```

The audit compares sequences and complete abundance vectors independent of labels. It writes `comparison.txt` and exits with a failure if reconstructed counts differ. Neither audit overwrites the archived matrix.

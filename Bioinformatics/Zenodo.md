# Study data on Zenodo

[Data record 25303590](https://doi.org/10.5281/zenodo.25303590) · [File sizes and MD5](Data/Zenodo_files.tsv) · [Analysis guide](README.md) · [Project](../README.md)

The project contains the code, feature tables and compact results used by the default figure and table workflows. The six archives on Zenodo support additional checks and reruns. Keep the original ZIP names. Each archive can be verified separately.

| Download | Analysis | What to use |
| --- | --- | --- |
| [00-fastq.zip](https://zenodo.org/records/25303590/files/00-fastq.zip) | Supplementary Methods S2 and UNOISE | 148 standardized merged FASTQs. Compare the [manifest](Data/merged_inputs.tsv) and run [05_MergedLengths.py](05_MergedLengths.py) to check read lengths. |
| [00-PairEndFQ.zip](https://zenodo.org/records/25303590/files/00-PairEndFQ.zip) | DADA2 sensitivity for Tables S5, S7 and S8 | 296 processed input FASTQs. Check the [file identities](Data/paired_inputs.tsv) and use the [DADA2 instructions](README.md#dada2). |
| [iCAMP_equalized.zip](https://zenodo.org/records/25303590/files/iCAMP_equalized.zip) | [Fig. S5B](../Supplementary_Fig_S5/README.md) | 400 equal-sample fits. The [archive checker](Assembly/CommonN_bootstrap.R) expects the extracted directory with n8, n10, n12 and n14. Use the repository panel for the final figure. |
| [PoolSensitivityBasedAll.zip](https://zenodo.org/records/25303590/files/PoolSensitivityBasedAll.zip) | [Fig. S5C](../Supplementary_Fig_S5/) and [Table S13](../Table_S13/), sheets 4–6 | 2,400 reduced-pool fits in `R1M1_PoolSensitivityBasedAll/`. Read the group exports directly from the ZIP with the optional pool check below. |
| [SparCC_results.zip](https://zenodo.org/records/25303590/files/SparCC_results.zip) | [Table S15](../Table_S15/), sheets 4–5 | Use the [SparCC selection](Networks/Data/SparCC/README.md) for full networks with P ≤ 0.001 and common-n correlations filtered by magnitude alone. |
| [SPIEC_EASI_results.zip](https://zenodo.org/records/25303590/files/SPIEC_EASI_results.zip) | [Table S15](../Table_S15/), sheets 4–5 | Use [SPIEC-EASI](Networks/Data/SPIEC_EASI/README.md) under `SPIEC_EASI_results/` with full-sample prev20 and common_n n14. The alternate prevOnly analysis is outside the paper. |

The two FASTQ sets are processed revision inputs. See [input provenance](README.md#input-provenance) for the processing history and known limits. The [MENA reports and subset status records](Networks/Data/MENA/README.md) and [random network measurements](Networks/Data/Random_networks/) are distributed with this repository.

## Verification

Run the following examples from the repository root. The [checksum script](verify_zenodo.py) uses the Python standard library. The first example checks all six archives in one directory. The second requires only the pool ZIP. It also checks 72,000 contributions from the archived group-level exports.

```sh
python Bioinformatics/verify_zenodo.py inputs
python Bioinformatics/verify_zenodo.py --pool inputs/PoolSensitivityBasedAll.zip
```

After extracting the corresponding archives, run any relevant individual check.

```sh
python Bioinformatics/05_MergedLengths.py --merged inputs/00-fastq
Rscript --vanilla Bioinformatics/Assembly/CommonN_bootstrap.R inputs/iCAMP_equalized
```

The two iCAMP checks validate stored estimates. For new null models, see [optional iCAMP refits](Assembly/README.md#optional-icamp-refits). The common-n MENA analysis uses a separate subset design described in [Networks](Networks/README.md).

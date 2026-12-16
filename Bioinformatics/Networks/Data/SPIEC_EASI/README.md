# SPIEC-EASI network results

[Table S15](../../../../Table_S15/) · [Summary script](../../01_NetworkSummary.R) · [Checks](../../Check_signs.R) · [Inference](../../Inference/SPIEC_EASI.R)

The [configuration](config.json) records the original analysis grid, software versions and checksums for the [six input matrices](../../Inference/00-splitGP/). Local directory names have been removed. The release includes the conditions reported in Supplementary Methods S8. Each full sample or subset was filtered at 20% prevalence and 0.01% mean relative abundance. The full treatment matrices pass 732, 467, 130, 123, 118 and 75 OTUs in D0, D1, D3, D5, D6 and D7, respectively.

SPIEC-EASI v2.0.0 used centered log-ratio counts with a pseudocount of one, Meinshausen–Bühlmann neighborhood selection and OR symmetrization. StARS used 100 subsamples of 80% of the samples and 50 penalties. The ratio of minimum to maximum penalty was 0.01.

## Files and keys

| File | Content |
| --- | --- |
| [Task manifest](task_manifest.tsv) | Six full treatments and 122 sets of 14 samples. The sample IDs are separated by semicolons. D0 and D1 contribute one set each. D3, D5, D6 and D7 contribute 30 each. |
| [Full-sample results](01_full_sample_network_metrics.tsv) | Sheet 4. Six treatments at StARS thresholds 0.01, 0.025 and 0.05, giving 18 records. |
| [Replicate results](04_common_n_replicate_metrics.tsv) | Sheet 5. The 122 sample sets at three thresholds give 366 records. |
| [StARS paths](stars_path.tsv) | All 50 penalties for each of the 128 tasks, giving 6,400 rows. Selection uses the archived pulsar instability scale. |
| [Selected edges](edges.tsv) | 44,517 rows across all tasks and thresholds, with original coefficients, signs and selection frequencies. The same OTU pair may appear in multiple networks. |
| [Module assignments](modules.tsv) | Original OTU and module IDs, including unassigned isolates. Modularity uses unsigned, unweighted links. |

Join a metric row to the manifest on `analysis`, `group` and `rep`. Full treatments use replicate 0. The sample subsets begin at 1. Use `task_id` for the path and `task_id` plus `thresh` for the edges and modules. For each threshold select the penalty immediately before the first crossing of that threshold, bounded by the first and last indices.

The 17 networks with zero edges have a metric row and no edge rows. Keep them when counting networks and summarizing edge counts. Negative-edge percentages are undefined for these networks, so their percentage quantiles use only networks with edges. Modularity is also undefined for an empty graph.

Run `Rscript --vanilla Bioinformatics/Networks/Check_signs.R` from the project root to verify the subsets, OTU filters, penalty choices, coefficient signs, node counts and modularity. Run `Rscript --vanilla Table_S15/reproduce.R` to compare the resulting summaries with the workbook.

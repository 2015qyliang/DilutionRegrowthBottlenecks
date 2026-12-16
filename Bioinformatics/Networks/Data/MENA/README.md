# MENA networks from sets of 14 samples

[Table S15, sheet 3](../../../../Table_S15/Source_data/TableS15_sheet3_MENA_common_n14.tsv) · [Fig. S8 eligibility check](../../../../Supplementary_Fig_S8/Source_data/R2M3_MENA_majority_check.tsv) · [Input reconstruction](../../Inference/03-splitGP.R) · [Validation](../../Check_MENA.R)

D0 and D1 each have 14 samples. Their values in sheet 3 come directly from the [full treatment networks](../Full_networks.tsv). For D3, D5, D6 and D7 the analysis drew 14 samples without replacement within each treatment. The selection rule in Supplementary Methods S8 takes the 100 successful networks with the lowest seed numbers per treatment.

| Treatment | Subsets submitted | Networks returned | Dataset errors | Networks summarized | Median nodes |
| --- | ---: | ---: | ---: | ---: | ---: |
| D3 | 100 | 100 | 0 | 100 | 173 |
| D5 | 100 | 100 | 0 | 100 | 133 |
| D6 | 100 | 100 | 0 | 100 | 97 |
| D7 | 500 | 119 | 381 | 100 | 52 |

The D7 median describes the selected successful fits. Failed fits have no topology measurements. The D7 draws used seeds 1–500. The first 100 successful draws end at seed 399. Nineteen later successes contribute only to the recovery count. The analysis did not generate random reference networks for these subsets. Sheet 2 compares the full treatment networks with their random references.

## Files

- [Subset_status.tsv](Subset_status.tsv) has one row per treatment and seed. The three batches contain all four treatments at seeds 1–100, then D7 at seeds 101–200 and 201–500. The status field records the final MENAP outcome after retries. The summarized flag identifies membership in sheet 3. Sample IDs were regenerated from the seed and original group order. The recorded input audit includes the OTU count for all 800 submissions, the count detected in at least eight samples for 500 and the blank-cell count for 700. Empty fields denote unavailable audit values.
- [Network_metrics.tsv](Network_metrics.tsv) lists all 400 summarized networks. Join by treatment and seed. The metrics are the RMT threshold, node count, link count, average degree (avgK), average clustering coefficient (avgCC), average path distance (APD), module count and modularity. The [summary script](../../01_NetworkSummary.R) uses the source reports and verifies this table before calculating medians and 2.5% and 97.5% quantiles.
- [MENA_common_n14.zip](MENA_common_n14.zip) contains the 400 matrices and the corresponding global, node and module reports. The additional_D7 folder contains the global reports for the other 19 successful D7 draws. The archive has 1,619 files. The [network OTU matrix](../02-OTUtable.txt) and [sample groups](../02-samplesGroup.txt) are shared with other network checks.

## Reproduction

Run these commands from the project root.

~~~sh
Rscript --vanilla Bioinformatics/Networks/Check_MENA.R
Rscript --vanilla Bioinformatics/Networks/Inference/03-splitGP.R
Rscript --vanilla reproduce.R Table_S15 Supplementary_Fig_S8
~~~

The first command checks the submission records, successful and selected seeds, node and link totals, membership and archived metrics. The second regenerates the 800 candidate inputs and checks the available audit fields and all 400 included matrices. The last command checks the workbook and recomputes Fig. S8 using the main OTU table.

The input script retains OTUs detected in at least 20% of each subset, or three of 14 samples. Zero counts are written as blanks. MENAP then uses majority = 8, missing fill = 0.01, logarithm = c, similarity = pcc and a separate RMT threshold for each network. The local workflow checks the original external fits and does not submit data to MENAP.

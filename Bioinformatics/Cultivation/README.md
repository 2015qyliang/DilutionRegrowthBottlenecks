# Non-targeted cultivation and OTU–isolate mapping

Run from the repository root.

```sh
Rscript --vanilla reproduce.R Supplementary_Fig_S9 Table_S17
```

[Pipeline](pipeline.R) · [Output map](outputs.tsv) · [Reference figure](../../Supplementary_Fig_S9/) · [Table S17](../../Table_S17/)

[Plot_S9AC.R](../../Supplementary_Fig_S9/Plot_S9AC.R) counts [3,112 identified isolates](Data/AllIsolatedStrainsTaxon.txt) and the fifteen most frequently isolated families by treatment. The source lineage names are retained in the data. Two display labels follow sheet 3 of S17. Storage records and partial Sanger sequences are supplied on sheet 1. The 196 stored strains, 195 tree representatives and 196 distinct network OTUs refer to different sets. [Panel B](../../Supplementary_Fig_S9/Panel_B/) contains renamed tree materials. No tree inference or iTOL formatting is run.

## Reconstructing the 209 node records

1. [Node selection](01_NodeSelection.R) starts from the [283 selected network records](../Networks/Data/Arc/03-filterNodes.txt) also checked against S16. Within each treatment and module, count distinct OTU IDs and distinct lineages defined by phylum, class, order and family. Requiring at least five of each retains 217 records. This follows the historical family-summary script.
2. Use the [retained isolate mapping](../Networks/Data/Arc/03-subAllOtusCult.txt). Keep unmatched records and exclude the eight records assigned to isolate IDs absent from the archived 3,112. This second rule reconstructs the archived rows. Its original justification was not documented.
3. [Match_isolates.R](../../Table_S17/Match_isolates.R) reconstructs all six columns on sheet 2 and compares them with the workbook. It also checks all 90 family-by-treatment combinations on sheet 3, including totals and display labels.

## Similarity threshold

The [archived BLAST output](Data/Blast2Cultured.txt) has 264 hits for 265 queries. The retained mapping coincides with the 132 highest percent identities. The reason for that selection was not recorded. It cannot be reproduced by the stated 85% threshold alone.

| Rule on the 209 records | Node records matched | Distinct OTUs | Records at ≥97% |
|---|---:|---:|---:|
| Archived mapping | 96 | 88 | 15 |
| Original hits, ≥85% alone | 117 | 107 | 15 |
| Search against S17 sheet 1, ≥85% alone | 118 | 108 | 15 |

After the R run, repeat the single-target search with Python 3, openpyxl and BLAST+ (tested with 2.17.0).

```sh
python Bioinformatics/Cultivation/CheckBLAST.py
```

The script uses the [original queries](Data/03-subAllOtus.fasta), rebuilds the reference from S17 sheet 1, and writes hits and comparisons to `results/_work/Cultivation/BLAST/`. The historical reference had 3,166 entries. Of the 264 hits, 232 kept the same top ID and identity after switching to the 3,112 current entries. One of the 96 historical matches changed ID at equal identity. An external reference can be supplied with `--database-fasta path/to/reference.fasta --out results/alternative`. These comparisons leave the reference workbook unchanged.

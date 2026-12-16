# Fig. 3D and Table S11. Community composition and dispersion.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

library(ggsci)
library(vegan)
library(tidyverse)
## ---------------------------------------------------------
## 1. Read metadata and OTU table
## ---------------------------------------------------------

dclassDF = read.table(
  file.path(input, "samplesGroup.txt"),
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

## rows = samples, columns = OTUs
otuSampleDF = t(read.table(
  file.path(input, "OTUtable.txt"),
  header = TRUE,
  sep = "\t",
  row.names = 1,
  check.names = FALSE
))

otuSampleDF = as.data.frame(otuSampleDF)

## ---------------------------------------------------------
## 2. Prepare sample metadata
## ---------------------------------------------------------

if (!"Group" %in% colnames(dclassDF)) {
  stop("Column 'Group' was not found in samplesGroup.txt.")
}

treatment_order = c("D0", "D1", "D3", "D5", "D6", "D7")

sample_info = dclassDF %>%
  as_tibble() %>%
  mutate(
    Group = factor(Group, levels = treatment_order)
  )

## Align OTU table with metadata
otuSampleDF = otuSampleDF[sample_info$SampleID, , drop = FALSE]

## Remove OTUs absent from all samples
otuSampleDF = otuSampleDF[, colSums(otuSampleDF) > 0, drop = FALSE]

## Convert to numeric matrix
otu_mat = as.matrix(otuSampleDF)
storage.mode(otu_mat) = "numeric"

## ---------------------------------------------------------
## 3. Binary Jaccard distance and NMDS
## ---------------------------------------------------------

dist_jaccard = vegdist(
  otu_mat,
  method = "jaccard",
  binary = TRUE
)

set.seed(123)

nmds = metaMDS(
  dist_jaccard,
  k = 2,
  trymax = 100,
  wascores = TRUE,
  trace = FALSE
)

nmds_scores = as.data.frame(scores(nmds, display = "sites")) %>%
  rownames_to_column("SampleID") %>%
  as_tibble()

## Standardize NMDS coordinate column names
if (all(c("MDS1", "MDS2") %in% colnames(nmds_scores))) {
  nmds_scores = nmds_scores %>%
    rename(NMDS1 = MDS1, NMDS2 = MDS2)
}

nmds_scores = nmds_scores %>%
  left_join(sample_info, by = "SampleID") %>%
  rename(`Dilution treatment` = Group)

nmds_summary = tibble(
  `Distance metric` = "Binary Jaccard",
  `Ordination method` = "NMDS",
  Dimensions = 2,
  Stress = nmds$stress,
  `No. samples` = nrow(otu_mat),
  `No. OTUs` = ncol(otu_mat),
  `Binary distance` = TRUE,
  `Input table` = "OTUtable.txt"
)

## ---------------------------------------------------------
## 4. Global tests: PERMANOVA, ANOSIM, MRPP
## ---------------------------------------------------------

adon_global = adonis2(
  dist_jaccard ~ Group,
  data = sample_info,
  permutations = 999
)

anosim_global = anosim(
  dist_jaccard,
  grouping = sample_info$Group,
  permutations = 999
)

mrpp_global = mrpp(
  dist_jaccard,
  grouping = sample_info$Group,
  permutations = 999
)

global_tests_jaccard = tibble(
  Test = c("PERMANOVA", "ANOSIM", "MRPP"),
  `Distance metric` = "Binary Jaccard",
  Factor = "Dilution treatment",
  Statistic = c(
    NA_real_,
    as.numeric(anosim_global$statistic),
    as.numeric(mrpp_global$delta)
  ),
  `R2 / R / A` = c(
    adon_global$R2[1],
    as.numeric(anosim_global$statistic),
    as.numeric(mrpp_global$A)
  ),
  `F statistic` = c(
    adon_global$F[1],
    NA_real_,
    NA_real_
  ),
  `P value` = c(
    adon_global$`Pr(>F)`[1],
    anosim_global$signif,
    mrpp_global$Pvalue
  ),
  Permutations = 999
)

## ---------------------------------------------------------
## 5. Pairwise PERMANOVA / ANOSIM / MRPP
## ---------------------------------------------------------

run_pairwise_tests = function(comm, meta, distance_method, binary, distance_label) {

  pair_list = combn(treatment_order, 2, simplify = FALSE)

  out = map_dfr(pair_list, function(pair) {

    g1 = pair[1]
    g2 = pair[2]

    keep = meta$Group %in% c(g1, g2)

    comm_sub = comm[keep, , drop = FALSE]
    comm_sub = comm_sub[, colSums(comm_sub) > 0, drop = FALSE]

    meta_sub = meta[keep, , drop = FALSE] %>%
      droplevels()

    dist_sub = vegdist(
      comm_sub,
      method = distance_method,
      binary = binary
    )

    ad_sub = adonis2(
      dist_sub ~ Group,
      data = meta_sub,
      permutations = 999
    )

    an_sub = anosim(
      dist_sub,
      grouping = meta_sub$Group,
      permutations = 999
    )

    mr_sub = mrpp(
      dist_sub,
      grouping = meta_sub$Group,
      permutations = 999
    )

    tibble(
      `Group 1` = g1,
      `Group 2` = g2,
      Comparison = paste(g1, "vs", g2),
      `Distance metric` = distance_label,

      `PERMANOVA R2` = ad_sub$R2[1],
      `PERMANOVA F` = ad_sub$F[1],
      `PERMANOVA P` = ad_sub$`Pr(>F)`[1],

      `ANOSIM R` = as.numeric(an_sub$statistic),
      `ANOSIM P` = an_sub$signif,

      `MRPP delta` = as.numeric(mr_sub$delta),
      `MRPP A` = as.numeric(mr_sub$A),
      `MRPP P` = mr_sub$Pvalue
    )
  }) %>%
    mutate(
      `PERMANOVA q` = p.adjust(`PERMANOVA P`, method = "BH"),
      `ANOSIM q` = p.adjust(`ANOSIM P`, method = "BH"),
      `MRPP q` = p.adjust(`MRPP P`, method = "BH"),
      Significance = case_when(
        `PERMANOVA q` < 0.001 ~ "***",
        `PERMANOVA q` < 0.01 ~ "**",
        `PERMANOVA q` < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    )

  return(out)
}

pairwise_tests_jaccard = run_pairwise_tests(
  comm = otu_mat,
  meta = sample_info,
  distance_method = "jaccard",
  binary = TRUE,
  distance_label = "Binary Jaccard"
)

## ---------------------------------------------------------
## 6. Beta-dispersion tests for Binary Jaccard
## ---------------------------------------------------------

bd = betadisper(
  dist_jaccard,
  group = sample_info$Group
)

bd_perm = permutest(
  bd,
  permutations = 999
)

beta_dispersion_global = tibble(
  `Distance metric` = "Binary Jaccard",
  Test = "Beta-dispersion",
  `F statistic` = bd_perm$tab[1, "F"],
  `P value` = bd_perm$tab[1, "Pr(>F)"],
  Permutations = 999
)

beta_dispersion_pairwise = TukeyHSD(bd)$group %>%
  as.data.frame() %>%
  rownames_to_column("Raw comparison") %>%
  as_tibble() %>%
  separate(
    `Raw comparison`,
    into = c("Group 1", "Group 2"),
    sep = "-",
    remove = FALSE
  ) %>%
  transmute(
    `Group 1`,
    `Group 2`,
    Comparison = paste(`Group 1`, "vs", `Group 2`),
    `Distance metric` = "Binary Jaccard",
    `Difference in distance to centroid` = diff,
    `Lower 95% CI` = lwr,
    `Upper 95% CI` = upr,
    `Adjusted P value` = `p adj`,
    Significance = case_when(
      `Adjusted P value` < 0.001 ~ "***",
      `Adjusted P value` < 0.01 ~ "**",
      `Adjusted P value` < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

distance_to_centroid = tibble(
  SampleID = names(bd$distances),
  `Distance to centroid` = as.numeric(bd$distances)
) %>%
  left_join(sample_info, by = "SampleID") %>%
  rename(`Dilution treatment` = Group)

source(file.path(root, "Figure_3/Figure3D_NMDS.R"), local = TRUE, encoding = "UTF-8")

## Table S11
write.csv(nmds_scores, "Figure3D_NMDS_scores.csv", row.names = FALSE)
write.csv(nmds_summary, "Figure3D_NMDS_summary.csv", row.names = FALSE)
write.csv(select(global_tests_jaccard, -'Distance metric'), "TableS11_Global_Jaccard.csv", row.names = FALSE)
write.csv(pairwise_tests_jaccard, "TableS11_Pairwise_Jaccard.csv", row.names = FALSE)
write.csv(beta_dispersion_global, "TableS11_Dispersion_global.csv", row.names = FALSE)
write.csv(select(beta_dispersion_pairwise, -'Distance metric'), "TableS11_Dispersion_pairwise.csv", row.names = FALSE)

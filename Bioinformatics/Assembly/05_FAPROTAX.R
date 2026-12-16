# coding: utf-8
##########################################################################
# Fig. S6. Annotation coverage, ordination and descriptive guild profiles.
# R1M7. Only the coverage analysis includes a between-treatment test.
##########################################################################

suppressPackageStartupMessages({
  library(microeco); library(ape); library(vegan); library(ggplot2); library(ggsci); library(patchwork)
})

IN = "Bioinformatics/Assembly/Data"
OUT = "results/_work/Assembly"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
say = function(...) message(...)
say("Fig. S6, microeco ", as.character(packageVersion("microeco")))

## ------------------------------------------------------------------ 1-2. data, groups
sample_info = read.table("Bioinformatics/Data/samplesGroup.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
rownames(sample_info) = sample_info$SampleID
otu_table = read.table("Bioinformatics/Data/OTUtable.txt", header = TRUE, sep = "\t", row.names = 1,
                        stringsAsFactors = FALSE, check.names = FALSE)
taxonomy_table = read.table("Bioinformatics/Diversity/Data/OTUTax.txt", header = TRUE, sep = "\t", row.names = 1,
                             stringsAsFactors = FALSE, check.names = FALSE)
phylo_tree = read.tree("Bioinformatics/Diversity/Data/OTUFastTree.txt")
dataset = microtable$new(sample_table = sample_info, otu_table = otu_table,
                          tax_table = taxonomy_table, phylo_tree = phylo_tree)
dataset$tidy_dataset()

group_levels = c("D0", "D1", "D3", "D5", "D6", "D7")
si = dataset$sample_table
si$SampleID = rownames(si)
si$Group = factor(si$Group, levels = group_levels)
meta_group = data.frame(SampleID = si$SampleID, Group = si$Group, stringsAsFactors = FALSE)
rownames(meta_group) = meta_group$SampleID
group_pal = pal_nejm()(6); names(group_pal) = group_levels

## ------------------------------------------------------------------ 3-5. FAPROTAX, coverage, % of all reads
func = trans_func$new(dataset = dataset)
func$for_what = "prok"
func$cal_spe_func(prok_database = "FAPROTAX")
func$cal_spe_func_perc(abundance_weighted = TRUE, perc = TRUE, dec = 4)

otu_anno = func$res_spe_func
if (!any(rownames(otu_anno) %in% rownames(dataset$otu_table)) &&
    any(colnames(otu_anno) %in% rownames(dataset$otu_table))) otu_anno = t(otu_anno)
otu_anno = as.matrix(otu_anno)
annotated_otus = rownames(otu_anno)[rowSums(otu_anno > 0) > 0]
otu_counts  = as.matrix(dataset$otu_table)
otu_relabun = sweep(otu_counts, 2, colSums(otu_counts), "/")
annotated_otus = intersect(annotated_otus, rownames(otu_relabun))
coverage_sample = colSums(otu_relabun[annotated_otus, , drop = FALSE])
coverage_df = data.frame(SampleID = names(coverage_sample), Coverage = as.numeric(coverage_sample),
                          stringsAsFactors = FALSE)
coverage_df$Group = factor(meta_group[coverage_df$SampleID, "Group"], levels = group_levels)
say(sprintf("Samples %d, OTUs %d, OTUs with >= 1 FAPROTAX function %d", nrow(coverage_df), nrow(otu_counts), length(annotated_otus)))

func_table = func$res_spe_func_perc
func_table$SampleID = rownames(func_table)
func_group = merge(meta_group[, c("SampleID", "Group")], func_table, by = "SampleID")
func_mat = func_group[, !(colnames(func_group) %in% c("SampleID", "Group"))]
rownames(func_mat) = func_group$SampleID
for (i in seq_len(ncol(func_mat))) func_mat[, i] = as.numeric(func_mat[, i])
func_mat[is.na(func_mat)] = 0
func_mat = func_mat[, colSums(func_mat) > 0]
meta_func = meta_group[rownames(func_mat), ]
meta_func$Group = factor(meta_func$Group, levels = group_levels)

focal_levels = c("chemoheterotrophy", "aerobic_chemoheterotrophy", "anaerobic_chemoheterotrophy",
                  "sulfate_respiration", "sulfite_respiration", "respiration_of_sulfur_compounds")
stopifnot(all(focal_levels %in% colnames(func_mat)))
focal_names = c(chemoheterotrophy = "Chemoheterotrophy", aerobic_chemoheterotrophy = "Aerobic chemoheterotrophy",
                 anaerobic_chemoheterotrophy = "Anaerobic chemoheterotrophy", sulfate_respiration = "Sulfate respiration",
                 sulfite_respiration = "Sulfite respiration",
                 respiration_of_sulfur_compounds = "Respiration of sulfur compounds")

## ------------------------------------------------------------------ coverage statistics (the only test kept)
kw = kruskal.test(Coverage ~ Group, data = coverage_df)
H  = unname(kw$statistic); k = nlevels(coverage_df$Group); n = nrow(coverage_df)
eta2H = (H - k + 1) / (n - k)
by_g = do.call(rbind, lapply(group_levels, function(g) {
  x = coverage_df$Coverage[coverage_df$Group == g]
  data.frame(Group = g, n = length(x), median = median(x), min = min(x), max = max(x), mean = mean(x))
}))
say(sprintf("Coverage: Kruskal-Wallis H = %.2f, df = %d, P = %.3g, eta2_H = %.3f", H, kw$parameter, kw$p.value, eta2H))
say("Coverage by treatment, median [range]: ",
    paste(sprintf("%s %.2f [%.2f-%.2f]", by_g$Group, by_g$median, by_g$min, by_g$max), collapse = "; "))

med_now = do.call(rbind, lapply(focal_levels, function(fn) {
  s = tapply(func_mat[, fn], meta_func$Group, median)
  data.frame(Function = fn, Group = names(s), Median = as.numeric(s))
}))
## ------------------------------------------------------------------ tables
write.table(data.frame(coverage_df[order(coverage_df$Group, coverage_df$SampleID), c("SampleID", "Group")],
                       Coverage = round(coverage_df$Coverage[order(coverage_df$Group, coverage_df$SampleID)], 6)),
            file.path(OUT, "FigS6_coverage_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(transform(by_g, median = round(median, 4), min = round(min, 4), max = round(max, 4), mean = round(mean, 4)),
                  KW_H = c(round(H, 2), rep(NA, 5)), KW_df = c(unname(kw$parameter), rep(NA, 5)),
                  KW_P = c(signif(kw$p.value, 3), rep(NA, 5)), eta2_H = c(round(eta2H, 3), rep(NA, 5))),
            file.path(OUT, "FigS6_coverage_by_group.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write.table(transform(med_now, Median = round(Median, 4)), file.path(OUT, "FigS6_guild_medians_all_reads.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

d  = vegdist(func_mat, method = "bray")
pc = cmdscale(d, eig = TRUE, k = 2)
eig = pc$eig[pc$eig > 0]
pct = pc$eig[1:2] / sum(eig) * 100
say(sprintf("PCoA of %% of all reads: axis 1 %.1f%%, axis 2 %.1f%%", pct[1], pct[2]))
stopifnot(all(round(pct, 1) == c(58.2, 13.8)))

write.table(data.frame(SampleID = rownames(func_mat), func_mat, check.names = FALSE),
            file.path(OUT, "FigS6_functional_abundance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(SampleID = rownames(func_mat), Group = meta_func$Group,
                       PCoA1 = pc$points[, 1], PCoA2 = pc$points[, 2]),
            file.path(OUT, "FigS6_ordination.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

## Compare every treatment, bottle and focal guild with the archived export.
for (tab in c("coverage_by_group", "coverage_per_sample", "guild_medians_all_reads")) {
  nm = paste0("FigS6_", tab, ".tsv")
  expected = read.delim(file.path(IN, nm))
  observed = read.delim(file.path(OUT, nm))
  stopifnot(isTRUE(all.equal(observed, expected, tolerance = 1e-10)))
}
say("Fig. S6 coverage, PCoA variance and guild medians verified.")

## Save the annotated OTU IDs and the six guild profiles underlying panel C.
write.table(data.frame(SampleID = rownames(func_mat), Group = meta_func$Group,
                       func_mat[, focal_levels, drop = FALSE], check.names = FALSE),
            file.path(OUT, "FigS6_guilds_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(OTU = annotated_otus), file.path(OUT, "FigS6_annotated_OTUs.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

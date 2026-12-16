# R1M3. Tables S7 and S10 and Fig. S4.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

suppressPackageStartupMessages({ library(data.table); library(vegan) })
IN = input
OUTR = "Hill"
OUT = "."
D = OUT
TR  = c("D0", "D1", "D3", "D5", "D6", "D7")
set.seed(20261116)                                                     # as in 02_Coverage.R

# ---- data, ordered exactly as in 02_Coverage.R (section 1)
otu_dt = fread(file.path(IN, "OTUtable.txt"))
otu = round(as.matrix(otu_dt[, -1, with = FALSE])); rownames(otu) = as.character(otu_dt[[1]])
meta = fread(file.path(IN, "samplesGroup.txt")); setnames(meta, c("SampleID", "Group"), c("sample", "treatment"))
meta[, sample := as.character(sample)]
meta = meta[sample %in% colnames(otu) & treatment %in% TR]
meta[, treatment := factor(treatment, levels = TR)]; setorder(meta, treatment, sample)
otu = otu[, meta$sample, drop = FALSE]; otu = otu[rowSums(otu) > 0, , drop = FALSE]
depth = colSums(otu); FIXED = unname(min(depth)); stopifnot(FIXED == 23462)
otu_fd = t(rrarefy(t(otu), FIXED))                                    # first random draw after set.seed, as in the original
hill = function(x, q) { p = x[x > 0] / sum(x); if (q == 0) length(p) else if (q == 1) exp(-sum(p * log(p))) else sum(p^q)^(1 / (1 - q)) }
fd = data.table(sample = colnames(otu_fd), q0 = apply(otu_fd, 2, hill, 0), q1 = apply(otu_fd, 2, hill, 1), q2 = apply(otu_fd, 2, hill, 2))

# ---- equal coverage (saved), coverage, reads needed, dominance (saved)
ec  = dcast(fread(file.path(OUTR, "02_hill_equal_coverage_per_sample.tsv")), sample ~ q, value.var = "value")
setnames(ec, c("0", "1", "2"), c("e0", "e1", "e2"))
m   = fread(file.path(OUTR, "05_reads_for_target_coverage.tsv"))
cov = fread(file.path(OUTR, "01_sample_coverage.tsv"))
dom = fread(file.path(OUTR, "04_dominance_per_sample.tsv"))
S6 = Reduce(function(a, b) merge(a, b, by = "sample"), list(meta[, .(sample, treatment)], cov[, .(sample, reads, coverage)],
             m, fd, ec, dom[, .(sample, berger_parker, top10_share)]))
S6[, treatment := factor(treatment, levels = TR)]; setorder(S6, treatment, sample)
stopifnot(nrow(S6) == 148, all(S6$reads == depth[S6$sample]))
TAB6 = S6[, .(SampleID = sample, `Dilution treatment` = as.character(treatment), `Reads in OTU table` = reads,
               `Sample coverage (Good-Turing)` = coverage, `Reads needed for 97.7% coverage` = reads_for_target_coverage,
               `q = 0, fixed depth (23,462 reads)` = q0, `q = 1, fixed depth (23,462 reads)` = q1, `q = 2, fixed depth (23,462 reads)` = q2,
               `q = 0, equal coverage (97.7%)` = e0, `q = 1, equal coverage (97.7%)` = e1, `q = 2, equal coverage (97.7%)` = e2,
               `Berger-Parker dominance (fixed depth)` = berger_parker, `Share of the 10 most abundant OTUs (fixed depth)` = top10_share)]
fwrite(TAB6, file.path(OUT, "TableS10_sheet6_Hill_numbers_per_sample.tsv"), sep = "\t")

# ---- tests: Kruskal-Wallis over six treatments; D0 vs D1 Wilcoxon with Hodges-Lehmann shift (D1 - D0)
hl = function(x, y) { w = suppressWarnings(wilcox.test(y, x, conf.int = TRUE, exact = FALSE)); c(unname(w$estimate), w$conf.int, w$p.value) }
vars = list(c("q = 0 (richness)", "Fixed depth (23,462 reads)", "q0"), c("q = 1 (exponential Shannon)", "Fixed depth (23,462 reads)", "q1"),
             c("q = 2 (inverse Simpson)", "Fixed depth (23,462 reads)", "q2"), c("q = 0 (richness)", "Equal coverage (97.7%)", "e0"),
             c("q = 1 (exponential Shannon)", "Equal coverage (97.7%)", "e1"), c("q = 2 (inverse Simpson)", "Equal coverage (97.7%)", "e2"),
             c("Berger-Parker dominance", "Fixed depth (23,462 reads)", "berger_parker"),
             c("Share of the 10 most abundant OTUs", "Fixed depth (23,462 reads)", "top10_share"))
TAB7 = rbindlist(lapply(vars, function(v) {
  y = S6[[v[3]]]; g = S6$treatment; kw = kruskal.test(y ~ g); h = hl(y[g == "D0"], y[g == "D1"])
  med = tapply(y, g, median)
  data.table(Metric = v[1], Standardization = v[2],
             `Median D0` = med[["D0"]], `Median D1` = med[["D1"]], `Median D3` = med[["D3"]], `Median D5` = med[["D5"]],
             `Median D6` = med[["D6"]], `Median D7` = med[["D7"]],
             `Kruskal-Wallis chi-squared` = unname(kw$statistic), `Kruskal-Wallis P value` = kw$p.value,
             `D1 minus D0 (Hodges-Lehmann)` = h[1], `D1 minus D0, 95% CI lower` = h[2], `D1 minus D0, 95% CI upper` = h[3],
             `Wilcoxon P value, D0 vs D1` = h[4])
}))
fwrite(TAB7, file.path(OUT, "TableS10_sheet7_Hill_numbers_tests.tsv"), sep = "\t")

# check against the original test table (03) for the six Hill rows
o3 = fread(file.path(OUTR, "03_hill_D0_vs_D1_tests.tsv"))
chk = cbind(TAB7[1:6], o3)
stopifnot(all(abs(chk$`Median D0` - chk$D0_median) < 1e-8), all(abs(chk$`Median D1` - chk$D1_median) < 1e-8),
          all(abs(chk$`D1 minus D0 (Hodges-Lehmann)` - chk$D1_minus_D0) < 1e-8), all(abs(chk$`Wilcoxon P value, D0 vs D1` / chk$p_D0_vs_D1 - 1) < 1e-8),
          all(abs(chk$`Kruskal-Wallis chi-squared` - chk$KW_chi2) < 1e-8))
cat("Table S10 sheet 7 reproduces 03_hill_D0_vs_D1_tests.tsv (fixed-depth rarefaction reproduced exactly)\n")

# ---- Table S7: equal-coverage intersections (saved, 14 bottles per treatment, 100 thinning iterations)
i8 = fread(file.path(OUTR, "08_intersections_equal_coverage_n14.tsv"))
lab = function(s) fifelse(grepl("^Total ", s), paste0("Total OTUs in ", sub("^Total ", "", s)),
               fifelse(grepl(" not in ", s), sub("^(D[0-9]) not in (D[0-9])$", "\\1 OTUs not detected in \\2", s),
               fifelse(grepl("&", s), paste0("Intersection: ", s), paste0("Intersection: ", s, " only"))))
ord = function(s) fifelse(grepl("^Total", s), 1L, fifelse(grepl("not detected", s), 2L, 3L))
E = i8[, .(`Presence rule` = fifelse(k == 1, "Detected in >= 1 of 14 bottles", "Detected in >= 2 of 14 bottles"), Metric = lab(set),
            Median = median, `2.5% quantile` = lo, `97.5% quantile` = hi, k)]
E[, o := ord(Metric)]
E[, tr := fifelse(o == 1L, match(sub("Total OTUs in ", "", Metric), TR), 0L)]
setorder(E, k, o, tr, -Median); E[, c("o", "tr", "k") := NULL]
fwrite(E, file.path(OUT, "TableS7_Equal_coverage_intersections.tsv"), sep = "\t")

# ---- Table S7: read-threshold (computed here) sensitivity of pooled D0 and D1 richness
pooled = function(t) {
  P = otu >= t
  pres = sapply(TR, function(g) rowSums(P[, meta$sample[meta$treatment == g], drop = FALSE]) > 0)
  only = function(g) sum(pres[, g] & rowSums(pres[, setdiff(TR, g), drop = FALSE]) == 0)
  data.table(D0 = sum(pres[, "D0"]), D1 = sum(pres[, "D1"]), D1_only = only("D1"), D0_and_D1 = sum(pres[, "D0"] & pres[, "D1"]),
             all_six = sum(rowSums(pres) == 6))
}
RT = rbindlist(lapply(c(1, 2, 5), function(t) cbind(version = "OTUs (97%)", rule = sprintf("Detection needs >= %d read%s in a bottle", t, ifelse(t > 1, "s", "")), pooled(t))))
stopifnot(RT[1, D0] == 2347, RT[1, D1] == 3039, RT[1, D1_only] == 393, RT[1, all_six] == 204)
R = copy(RT)
R[, ratio := D1 / D0]
TAB7b = R[, .(`Presence rule` = rule, `Total OTUs in D0` = D0, `Total OTUs in D1` = D1,
               `D1 / D0` = ratio, `Intersection: D1 only` = D1_only, `Intersection: D0&D1 (inclusive)` = D0_and_D1,
               `Intersection: all six treatments` = all_six)]
fwrite(TAB7b, file.path(OUT, "TableS7_Read_threshold.tsv"), sep = "\t")
print(TAB7b)
print(TAB7[, .(Metric, Standardization, `Median D0`, `Median D1`, d = `D1 minus D0 (Hodges-Lehmann)`, p = signif(`Wilcoxon P value, D0 vs D1`, 2))])
fwrite(S6[, .(sample, treatment, q0, q1, q2, e0, e1, e2)], file.path(OUT, "fig_data_per_sample.tsv"), sep = "\t")


source(file.path(root, "Supplementary_Fig_S4/HillNumbers.R"), local = TRUE, encoding = "UTF-8")

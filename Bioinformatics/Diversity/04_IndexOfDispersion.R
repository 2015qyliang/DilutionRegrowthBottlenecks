# Fig. 3A, Fig. S2 and Table S8. Variance-to-mean ratios across bottles.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
F3 = input
OUT = "."
FIG = "."
logf = file.path(OUT, "log_fig3A_figS2.txt"); cat("", file = logf)
say = function(...) { s = sprintf(...); cat(s, "\n"); cat(s, "\n", file = logf, append = TRUE) }
TR = c("D0", "D1", "D3", "D5", "D6", "D7")

otu_raw = read.table(file.path(F3, "OTUtable.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
otu_mat = as.matrix(otu_raw[, setdiff(colnames(otu_raw), "OTUID"), drop = FALSE]); mode(otu_mat) = "numeric"
rownames(otu_mat) = otu_raw$OTUID
sample_groups = setNames(lapply(TR, function(g) grep(paste0("^", g), colnames(otu_mat), value = TRUE)), TR)
stopifnot(identical(unname(lengths(sample_groups)), c(14L, 14L, 20L, 20L, 40L, 40L)))

## per-OTU statistics for a set of bottles (OTUs detected in at least one of them)
otu_stats = function(X) {
  X = X[rowSums(X > 0) > 0, , drop = FALSE]
  n = ncol(X); m = rowMeans(X); v = rowSums((X - m)^2) / (n - 1); f = rowSums(X > 0)
  stat = (n - 1) * v / m                                     # = sum((x - E)^2 / E) with E = mean, as chisq.test(x)
  p = pchisq(stat, n - 1, lower.tail = FALSE)
  data.frame(OTU = rownames(X), n = n, fN = f, occ = f / n, fM = m, fV = v, VMR = v / m, chisq = stat, P = p,
             q = p.adjust(p, "BH"), stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------- full data: Fig. 3A and Table S8 sheets 1-3
full = bind_rows(lapply(TR, function(g) cbind(Group = g, otu_stats(otu_mat[, sample_groups[[g]], drop = FALSE]))))
stopifnot(nrow(full) == 9457)
n_zero = sum(full$VMR == 0)
say("OTU-treatment pairs with VMR = 0 (identical counts in all bottles; no log10 value): %d", n_zero)

full = full %>% mutate(Group = factor(Group, levels = TR), log10VMR = ifelse(VMR > 0, log10(VMR), NA_real_),
                        Uniformity = ifelse(P <= 0.05, "Over-dispersed", "Not over-dispersed"))
s1 = full %>% group_by(Group) %>% summarise(
  `No. of replicates` = first(n), `No. OTUs tested` = n(),
  `No. OTUs not over-dispersed` = sum(Uniformity == "Not over-dispersed"), `No. over-dispersed OTUs (P <= 0.05)` = sum(Uniformity == "Over-dispersed"),
  `% over-dispersed OTUs (P <= 0.05)` = 100 * mean(P <= 0.05), `No. over-dispersed OTUs (BH q <= 0.05)` = sum(q <= 0.05),
  `% over-dispersed OTUs (BH q <= 0.05)` = 100 * mean(q <= 0.05),
  `Median occurrence count` = median(fN), `Median treatment occupancy` = median(occ),
  `Median variance-to-mean ratio` = median(VMR), `VMR first quartile` = unname(quantile(VMR, 0.25)),
  `VMR third quartile` = unname(quantile(VMR, 0.75)), `Median log10 variance-to-mean ratio` = median(log10VMR, na.rm = TRUE),
  `Chi-square critical VMR (P = 0.05)` = qchisq(0.95, first(n) - 1) / (first(n) - 1), .groups = "drop") %>%
  rename(`Dilution treatment` = Group)
say("Sheet 1: %% over-dispersed (P) %s; (q) %s; median VMR %s",
    paste(sprintf("%s %.1f", s1$`Dilution treatment`, s1$`% over-dispersed OTUs (P <= 0.05)`), collapse = ", "),
    paste(sprintf("%.1f", s1$`% over-dispersed OTUs (BH q <= 0.05)`), collapse = "/"),
    paste(sprintf("%.2f [%.2f-%.2f]", s1$`Median variance-to-mean ratio`, s1$`VMR first quartile`, s1$`VMR third quartile`), collapse = ", "))
s2 = full %>% arrange(Group, OTU) %>% transmute(`Dilution treatment` = as.character(Group), OTUID = OTU, `No. of replicates` = n,
  `Occurrence count` = fN, `Treatment occupancy` = occ, `Mean abundance` = fM, `Abundance variance` = fV,
  `Variance-to-mean ratio` = VMR, `log10 variance-to-mean ratio` = log10VMR, `Chi-square statistic` = chisq,
  `Chi-square P` = P, `Chi-square q` = q, `Over-dispersion result` = Uniformity)
s3 = full %>% mutate(`Occurrence bin` = case_when(occ == 1 ~ "Persistent", occ >= 0.75 ~ "High occupancy",
                                                   occ >= 0.25 ~ "Intermediate occupancy", TRUE ~ "Transient")) %>%
  group_by(Group, `Occurrence bin`) %>%
  summarise(`No. OTUs` = n(), `No. over-dispersed OTUs` = sum(Uniformity == "Over-dispersed"),
            `% over-dispersed OTUs` = 100 * mean(Uniformity == "Over-dispersed"),
            `Median log10 variance-to-mean ratio` = median(log10VMR, na.rm = TRUE), .groups = "drop") %>%
  arrange(Group, `Occurrence bin`) %>% rename(`Dilution treatment` = Group)
num = function(d) { for (j in seq_along(d)) if (is.numeric(d[[j]])) {   # 8 significant digits, no padding;
  x = d[[j]]                                                              # in log10 columns only, floating noise around 0
  if (grepl("log10", names(d)[j])) x[!is.na(x) & abs(x) < 1e-12] = 0     # (e.g. -4.8e-17) is written as 0; P and q keep
                                                                           # their real small values (e.g. 1e-50)
  x[!is.na(x) & abs(x) < .Machine$double.xmin] = 0                       # subnormal P/q (< 2.2e-308): 0, as Excel stores them
  d[[j]] = ifelse(is.na(x), "", trimws(formatC(x, digits = 8, format = "g"))) }; d }
write.table(num(s1), file.path(OUT, "TableS8_sheet1_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
write.table(num(s2), file.path(OUT, "TableS8_sheet2_otu_level.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
write.table(num(s3), file.path(OUT, "TableS8_sheet3_occurrence_bins.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")


source(file.path(root, "Figure_3/Figure3A_IndexOfDispersion.R"), local = TRUE, encoding = "UTF-8")

## Common-n resampling. Use the same L'Ecuyer streams for all 4,000 draws.
if(recompute) {
  RNGkind("L'Ecuyer-CMRG")
  n_grid = c(8, 10, 12, 14); n_iter = 1000
  iters = vector("list", length(n_grid) * n_iter); k = 0
  t0 = Sys.time()
  for (common_n in n_grid) for (it in seq_len(n_iter)) {
    set.seed(1000000 + common_n * 10000 + it)
    sampled = lapply(sample_groups, function(cols) sample(cols, size = common_n, replace = FALSE))
    k = k + 1
    iters[[k]] = bind_rows(lapply(TR, function(g) {
      s = otu_stats(otu_mat[, sampled[[g]], drop = FALSE])
      data.frame(Common_n = common_n, Iteration = it, Group = g, N_OTUs_tested = nrow(s),
                 Fraction_nonuniform_P = mean(s$P <= 0.05), Fraction_nonuniform_Q = mean(s$q <= 0.05),
                 Median_VMR = median(s$VMR), Median_occupancy = median(s$occ), Fraction_low_occupancy = mean(s$occ <= 0.25))
    }))
  }
  iter_summary = bind_rows(iters)
  say("Common-n subsampling: %d iterations x 6 treatments in %.0f s", nrow(iter_summary) / 6, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  write.csv(iter_summary, "FigS2_commonN_iteration_summary.csv", row.names = FALSE)
}

## Check all six metrics for each common-n draw before computing the intervals.
archived = read.csv(file.path(src, "Data", "FigS2_commonN_iteration_summary.csv"))
if (recompute) {
  stopifnot(isTRUE(all.equal(iter_summary, archived, tolerance = 1e-10, check.attributes = FALSE)))
  say("Matched all 24,000 treatment-by-iteration records to the archive.")
} else {
  iter_summary = archived
}
stopifnot(nrow(iter_summary) == 24000L, setequal(iter_summary$Common_n, c(8, 10, 12, 14)),
          setequal(iter_summary$Group, TR), setequal(iter_summary$Iteration, 1:1000),
          all(table(iter_summary$Common_n, iter_summary$Group, iter_summary$Iteration) == 1L),
          all(is.finite(as.matrix(iter_summary[,4:9]))))
quant = iter_summary %>%
  pivot_longer(c(N_OTUs_tested, Fraction_nonuniform_P, Fraction_nonuniform_Q, Median_VMR, Median_occupancy, Fraction_low_occupancy),
               names_to = "Metric", values_to = "Value") %>%
  group_by(Common_n, Group, Metric) %>%
  summarise(Mean = mean(Value), SD = sd(Value), Median = median(Value), Q2.5 = quantile(Value, 0.025), Q97.5 = quantile(Value, 0.975), .groups = "drop")
stopifnot(nrow(quant) == 144)
write.csv(quant, file.path(OUT, "FigS2_commonN_summary_quantiles.csv"), row.names = FALSE)
mv = quant %>% filter(Metric == "Median_VMR", Common_n == 14)
say("Median VMR at n = 14 (median over iterations): %s", paste(sprintf("%s %.2f", mv$Group, mv$Median), collapse = ", "))


source(file.path(root, "Supplementary_Fig_S2/Dispersion.R"), local = TRUE, encoding = "UTF-8")

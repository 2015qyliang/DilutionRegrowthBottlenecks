############################################################################
# Figure 2D(iii). Endpoint read shares against the neutral expectation

suppressPackageStartupMessages(library(data.table))
otu = as.matrix(read.table(file.path(IN, "OTUtable.txt"), header = TRUE, sep = "\t", row.names = 1))
grp = read.table(file.path(IN, "samplesGroup.txt"), header = TRUE, sep = "\t")
G = setNames(grp$Group, grp$SampleID)
stopifnot(all(colnames(otu) %in% names(G)))
RA = sweep(otu, 2, colSums(otu), "/")
d0 = names(G)[G == "D0"]
p0 = rowMeans(RA[, d0])                                   # D0 profile = mean relative abundance
A = names(p0)[p0 >= 0.001]                               # D0-abundant (primary cutoff, Table S5)
R = names(p0)[p0 > 0 & p0 < 0.001]                       # D0-rare
U = names(p0)[p0 == 0]                                   # not detected in D0
stopifnot(length(A) == 110, length(R) == 2237, length(U) == 1136)

sets = list(`D0-abundant (>=0.1%, 110 OTUs)` = A,
             `D0-rare (<0.1%, 2,237 OTUs)` = R,
             `not detected in D0 (1,136 OTUs)` = U)
res = rbindlist(lapply(names(sets), function(sn) {
  S <- sets[[sn]]; e <- sum(p0[S])                          # neutral expectation = D0 share
  rbindlist(lapply(c("D0", "D1", "D3", "D5", "D6", "D7"), function(g) {
    s  <- colSums(RA[S, names(G)[G == g], drop = FALSE])    # observed share per bottle
    tt <- if (g == "D0") NULL else t.test(s, mu = e)
    wx <- if (g == "D0") NULL else suppressWarnings(wilcox.test(s, mu = e, exact = FALSE))
    s0 <- colSums(RA[S, d0, drop = FALSE])                  # D0 bottles: conservative two-sample version
    wt <- if (g == "D0") NULL else t.test(s, s0)
    data.table(OTU_set = sn, n_OTUs = length(S), treatment = g, n_bottles = length(s),
               D0_share_expected = round(e, 4), mean_share = round(mean(s), 4),
               ci95_lo = if (is.null(tt)) NA else round(tt$conf.int[1], 4), ci95_hi = if (is.null(tt)) NA else round(tt$conf.int[2], 4),
               median_share = round(median(s), 4), min_share = round(min(s), 4), max_share = round(max(s), 4),
               mean_over_expected = if (e > 0) round(mean(s) / e, 3) else NA_real_,
               pct_bottles_below_expected = round(100 * mean(s < e), 1),
               t_stat = if (is.null(tt)) NA else round(unname(tt$statistic), 2),
               t_P = if (is.null(tt)) NA else signif(tt$p.value, 3),
               wilcoxon_V = if (is.null(wx)) NA else unname(wx$statistic),
               wilcoxon_P = if (is.null(wx)) NA else signif(wx$p.value, 3),
               sd_share = round(sd(s), 4), welch_vs_D0_bottles_t = if (is.null(wt)) NA else round(unname(wt$statistic), 2),
               welch_vs_D0_bottles_P = if (is.null(wt)) NA else signif(wt$p.value, 3))
  }))
}))
fwrite(res, file.path(OUT, "Neutral_share_test_by_treatment.tsv"), sep = "\t")


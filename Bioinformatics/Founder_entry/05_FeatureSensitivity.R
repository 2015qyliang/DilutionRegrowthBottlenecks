############################################################################
# Fate, read shares, intersections and dispersion with OTUs and ASVs

# All reads, followed by rarefaction to the minimum depth of the three tables.
# Source classes are recalculated separately in each analysis.
suppressPackageStartupMessages({ library(data.table); library(vegan) })
TR = c("D0", "D1", "D3", "D5", "D6", "D7"); DIL <- TR[-1]
grp = fread(file.path(IN, "samplesGroup.txt")); G <- setNames(grp$Group, grp$SampleID)
smp = function(g) names(G)[G == g]
rd = function(f) { d <- fread(f); setnames(d, 1, "id"); m <- as.matrix(d[, -1, with = FALSE]); rownames(m) <- sub(";.*", "", d$id)
  miss <- setdiff(names(G), colnames(m)); if (length(miss)) m <- cbind(m, matrix(0, nrow(m), length(miss), dimnames = list(NULL, miss)))
  m[rowSums(m) > 0, names(G), drop = FALSE] }
UNITS = c(OTU = "OTUs (97%, manuscript table)", DADA2 = "ASVs, DADA2 (pseudo-pooled)", UNOISE = "ASVs, UNOISE (minimum size 2)")
tabs = list(OTU = rd(file.path(IN, "OTUtable.txt")),
             DADA2 = rd(file.path(IN, "dada2_pseudo/counts.tsv")),
             UNOISE = rd(file.path(IN, "table_UNOISE_ms2_map97.tsv")))
DEPTH = min(sapply(tabs, function(m) min(colSums(m))))
stopifnot(DEPTH == 19744, all(sapply(tabs, nrow) == c(3483, 1981, 21461)))
set.seed(20261202)
rar = lapply(tabs, function(m) { r <- t(rrarefy(t(m), DEPTH)); r[rowSums(r) > 0, , drop = FALSE] })
runs = list(); for (u in names(tabs)) { runs[[paste(u, "all")]] <- tabs[[u]]; runs[[paste(u, "rar")]] <- rar[[u]] }
lab_depth = function(n) ifelse(grepl(" all$", n), "All reads", sprintf("Rarefied to %s reads", format(DEPTH, big.mark = ",")))
lab_unit = function(n) UNITS[[sub(" .*", "", n)]]
cat("features:", paste(sprintf("%s %d", names(tabs), sapply(tabs, nrow)), collapse = "; "), "| common depth", DEPTH, "\n")

fate = function(M) {
  RA <- sweep(M, 2, colSums(M), "/"); eps <- 0.5 * min(RA[RA > 0])
  p0 <- rowMeans(RA[, smp("D0")]); d0 <- names(p0)[p0 > 0]; cls <- ifelse(p0[d0] >= 0.001, "abundant", "rare")
  medpres <- function(g) apply(RA[d0, smp(g), drop = FALSE], 1, function(v) if (any(v > 0)) median(v[v > 0]) else 0)
  m0 <- medpres("D0")
  rbindlist(lapply(DIL, function(g) {
    occ <- rowMeans(RA[d0, smp(g), drop = FALSE] > 0); ret <- occ > 0; lfc <- log10((medpres(g) + eps) / (m0 + eps))
    a <- cls == "abundant"; r <- !a
    tab <- matrix(c(sum(ret & a), sum(!ret & a), sum(ret & r), sum(!ret & r)), 2)
    w <- suppressWarnings(wilcox.test(lfc[ret & a], lfc[ret & r], exact = FALSE))
    data.table(treatment = g, n_abundant = sum(a), n_rare = sum(r), ret_abundant = 100 * mean(ret[a]), ret_rare = 100 * mean(ret[r]),
               odds_ratio = (tab[1, 1] * tab[2, 2]) / (tab[2, 1] * tab[1, 2]), fisher_P = fisher.test(tab)$p.value,
               translost_abundant = 100 * mean(occ[a] <= 0.25), translost_rare = 100 * mean(occ[r] <= 0.25),
               lfc_med_abundant = median(lfc[ret & a]), lfc_med_rare = median(lfc[ret & r]), wilcox_P = w$p.value,
               effect_r = abs(qnorm(w$p.value / 2)) / sqrt(sum(ret)), pct_rare_retained_increased = 100 * mean(lfc[ret & r] > 0),
               max_lfc_rare = max(lfc[ret & r]), max_lfc_abundant = max(lfc[ret & a]))
  }))
}
share = function(M) {
  RA <- sweep(M, 2, colSums(M), "/"); p0 <- rowMeans(RA[, smp("D0")])
  sets <- list(`D0-abundant` = names(p0)[p0 >= 0.001], `D0-rare` = names(p0)[p0 > 0 & p0 < 0.001], `Not detected in D0` = names(p0)[p0 == 0])
  rbindlist(lapply(names(sets), function(sn) {
    S <- sets[[sn]]; e <- sum(p0[S]); s0 <- colSums(RA[S, smp("D0"), drop = FALSE])
    rbindlist(lapply(DIL, function(g) {
      s <- colSums(RA[S, smp(g), drop = FALSE]); tt <- t.test(s, mu = e)
      wx <- suppressWarnings(wilcox.test(s, mu = e, exact = FALSE))
      data.table(set = sn, n_features = length(S), treatment = g, D0_share = e, mean_share = mean(s),
                 t_P = tt$p.value, welch_P = t.test(s, s0)$p.value, n_bottles = length(s),
                 ci95_lo = tt$conf.int[1], ci95_hi = tt$conf.int[2], median_share = median(s),
                 pct_bottles_below = 100 * mean(s < e), wilcoxon_P = wx$p.value)
    }))
  }))
}
sets = function(M) {
  P <- sapply(TR, function(g) rowSums(M[, smp(g), drop = FALSE] > 0) > 0)
  code <- apply(P, 1, function(x) paste(TR[x], collapse = "&")); tb <- sort(table(code), decreasing = TRUE); ex <- function(s) sum(code == s)
  data.table(pooled_D0 = sum(P[, "D0"]), pooled_D1 = sum(P[, "D1"]), D1_over_D0 = sum(P[, "D1"]) / sum(P[, "D0"]),
             D1_only = ex("D1"), D0_only = ex("D0"), D0_D1_inclusive = sum(P[, "D0"] & P[, "D1"]), largest_set = names(tb)[1],
             all_six = ex(paste(TR, collapse = "&")), D1_to_D7_only = ex(paste(DIL, collapse = "&")), D3_to_D7_only = ex(paste(TR[3:6], collapse = "&")))
}
disp = function(M) rbindlist(lapply(TR, function(g) {
  X <- M[, smp(g), drop = FALSE]; X <- X[rowSums(X) > 0, , drop = FALSE]
  mu <- rowMeans(X); p <- pchisq(rowSums((X - mu)^2) / mu, ncol(X) - 1, lower.tail = FALSE)
  data.table(treatment = g, n_features = nrow(X), pct_overdispersed = 100 * mean(p <= 0.05),
             n_features_ge3 = sum(rowSums(X > 0) >= 3), pct_overdispersed_ge3 = 100 * mean(p[rowSums(X > 0) >= 3] <= 0.05))
}))
FATE = rbindlist(lapply(names(runs), function(n) cbind(unit = lab_unit(n), reads = lab_depth(n), fate(runs[[n]]))))
SHARE = rbindlist(lapply(names(runs), function(n) cbind(unit = lab_unit(n), reads = lab_depth(n), share(runs[[n]]))))
SETS = rbindlist(lapply(names(runs), function(n) cbind(unit = lab_unit(n), reads = lab_depth(n), sets(runs[[n]]))))
DISP = rbindlist(lapply(names(runs), function(n) cbind(unit = lab_unit(n), reads = lab_depth(n), disp(runs[[n]]))))
stopifnot(FATE[unit == UNITS[["OTU"]] & reads == "All reads" & treatment == "D3", round(odds_ratio, 2)] == 3.73)

############################################################################
# sheets for the supplementary tables
# Table S5: abundant/rare fate and read shares, by unit
S5a = FATE[, .(`Sequence units` = unit, Reads = reads, `Dilution treatment` = treatment, `No. abundant features` = n_abundant,
                `No. rare features` = n_rare, `Retained, abundant (%)` = ret_abundant, `Retained, rare (%)` = ret_rare,
                `Odds ratio, retention abundant vs rare` = odds_ratio, `Fisher's exact test P value` = fisher_P,
                `Transient or lost, abundant (%)` = translost_abundant, `Transient or lost, rare (%)` = translost_rare,
                `Median log10 fold change vs D0, retained abundant` = lfc_med_abundant, `Median log10 fold change vs D0, retained rare` = lfc_med_rare,
                `Wilcoxon rank-sum test P value, abundant vs rare` = wilcox_P, `Effect size r` = effect_r,
                `Retained rare features that increased (%)` = pct_rare_retained_increased,
                `Largest increase, rare (log10)` = max_lfc_rare, `Largest increase, abundant (log10)` = max_lfc_abundant)]
# The manuscript leaves the infinite D1 odds ratios blank.
S5a[!is.finite(S5a[[8]]), (names(S5a)[8]) := NA_real_]
fwrite(S5a, file.path(OUT, "TableS5_sheet5_ASV_fate.tsv"), sep = "\t")
S5b = SHARE[, .(`Sequence units` = unit, Reads = reads, `D0-defined set` = set, `No. features` = n_features, `Dilution treatment` = treatment,
                 `Read share in D0` = D0_share, `Mean read share in treatment` = mean_share,
                 `One-sample t test P value (vs D0 share)` = t_P, `Welch t test P value (vs D0 bottles)` = welch_P,
                 "95% CI of the mean, lower" = ci95_lo, "95% CI of the mean, upper" = ci95_hi,
                 "Median read share in treatment" = median_share, "Bottles below the D0 share (%)" = pct_bottles_below,
                 "Wilcoxon signed-rank test P value (vs D0 share)" = wilcoxon_P)]

fwrite(S5b, file.path(OUT, "TableS5_sheet6_ASV_read_shares.tsv"), sep = "\t")
sup = fread(file.path(if (align) OUT else DATA, "OTU_ASV_support.tsv"))
sup = sup[ASV_set %in% c("DADA2, pseudo-pooled", "UNOISE, minsize 2 (rebuilt)")]
S5c = sup[, .(`ASV set` = fifelse(grepl("DADA2", ASV_set), UNITS[["DADA2"]], UNITS[["UNOISE"]]), `No. ASVs` = ASVs,
               `D0-defined OTU class` = D0_class, `No. OTUs` = OTUs, `OTUs with an ASV within 97% identity (%)` = pct_OTUs_with_ASV,
               `Share of the class's D0 reads in these OTUs (%)` = pct_D0_reads_of_class)]
fwrite(S5c, file.path(OUT, "TableS5_sheet7_OTU_ASV_correspondence.tsv"), sep = "\t")
# Table S7: treatment totals and intersections, by unit
S7 = SETS[, .(`Sequence units` = unit, Reads = reads, `Total in D0` = pooled_D0, `Total in D1` = pooled_D1, `D1 / D0` = D1_over_D0,
               `Intersection: D1 only` = D1_only, `Intersection: D0 only` = D0_only, `Intersection: D0&D1 (inclusive)` = D0_D1_inclusive,
               `Largest intersection` = largest_set, `Intersection: all six treatments` = all_six,
               `Intersection: D1&D3&D5&D6&D7 only` = D1_to_D7_only, `Intersection: D3&D5&D6&D7 only` = D3_to_D7_only)]
fwrite(S7, file.path(OUT, "TableS7_ASV_intersections.tsv"), sep = "\t")
# Table S8: over-dispersed fractions, by unit
S8 = DISP[, .(`Sequence units` = unit, Reads = reads, `Dilution treatment` = treatment, `No. features tested` = n_features,
               `% non-uniform features (chi-square P <= 0.05)` = pct_overdispersed, `No. features in >= 3 replicates` = n_features_ge3,
               `% non-uniform features in >= 3 replicates` = pct_overdispersed_ge3)]
fwrite(S8, file.path(OUT, "TableS8_ASV_overdispersion.tsv"), sep = "\t")

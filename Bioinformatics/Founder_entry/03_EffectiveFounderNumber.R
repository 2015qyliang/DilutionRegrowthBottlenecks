############################################################################
# Table S5, sheet 4. Effective founder number from endpoint occupancy

# Model: if each bottle receives founders drawn at random from D0, OTU i (mean D0 relative abundance p_i) is present
# in a bottle with probability 1 - exp(-N_eff * p_i); log10 N_eff is fitted by maximum likelihood over D0-detected OTUs;
# 95% intervals from 300 bootstrap resamples of bottles. Repeated with D0-abundant OTUs (p_i >= 0.001) only.
# Fold decreases compare each treatment with the next stronger dilution, from unrounded estimates
suppressPackageStartupMessages(library(data.table))
set.seed(20261126)
q = function(x, p) as.numeric(quantile(x, p, na.rm = TRUE))

otu = fread(file.path(IN, "OTUtable.txt"))
M = as.matrix(otu[, -1]); rownames(M) <- otu$OTUID
grp = fread(file.path(IN, "samplesGroup.txt")); G <- setNames(grp$Group, grp$SampleID)
stopifnot(identical(colnames(M), names(G)))       # per-sample totals 23,462-37,778 reads (rarefied before OTU-level QC)
RA = sweep(M, 2, colSums(M), "/")
samples = function(g) names(G)[G == g]
p0 = rowMeans(RA[, samples("D0"), drop = FALSE])

fitN = function(k, n, p) {
  nll <- function(lg) { lam <- 10^lg * p; -(sum(k * log(-expm1(-lam))) - sum((n - k) * lam)) }
  o <- optimize(nll, c(0, 12)); c(logN = o$minimum, at_bound = o$minimum > 11.9)
}
d0set = which(p0 > 0)
stopifnot(length(d0set) == 2347)
res = rbindlist(lapply(c("D1", "D3", "D5", "D6", "D7"), function(g) {
  X <- M[d0set, samples(g)] > 0; p <- p0[d0set]
  rbindlist(lapply(list(all = rep(TRUE, length(p)), abundant = p >= 0.001), function(sel) {
    f  <- fitN(rowSums(X[sel, ]), ncol(X), p[sel])
    bt <- replicate(300, { b <- sample(ncol(X), replace = TRUE); fitN(rowSums(X[sel, b, drop = FALSE]), ncol(X), p[sel])[1] })
    data.table(logN = f[1], at_bound = as.logical(f[2]), lo = q(bt, .025), hi = q(bt, .975), n_OTUs = sum(sel), n_bottles = ncol(X))
  }), idcol = "set")[, treatment := g]
}))
stopifnot(!any(res$at_bound))

# ---- sheet 4 of Table S5
dil = c(D1 = 1, D3 = 3, D5 = 5, D6 = 6, D7 = 7)
nxt = c(D1 = "D3", D3 = "D5", D5 = "D6", D6 = "D7", D7 = NA)
res[, set := factor(set, levels = c("all", "abundant"))]
setorder(res, set, treatment)
S = res[, {
  v <- setNames(logN, treatment)
  nx <- nxt[treatment]; steps <- dil[nx] - dil[treatment]
  fold <- 10^(v - v[nx])
  .(`Dilution treatment` = treatment,
    `OTU set` = fifelse(set == "all", "All D0-detected OTUs", "Abundant OTUs"),
    `No. of OTUs` = n_OTUs, `No. of replicates` = n_bottles,
    N_eff = 10^logN, `N_eff, 2.5% bootstrap quantile` = 10^lo, `N_eff, 97.5% bootstrap quantile` = 10^hi,
    `Next dilution treatment` = nx, `Dilution fold to next treatment` = 10^steps,
    `Fold decrease in N_eff to next treatment` = fold, `Fold decrease in N_eff per tenfold dilution` = fold^(1 / steps))
}, by = set][, set := NULL]
fwrite(S, file.path(OUT, "TableS5_sheet4_Effective_founder_number.tsv"), sep = "\t", na = "")

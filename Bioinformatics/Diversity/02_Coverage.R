# R1M3. Single-bottle Hill numbers and intersections among six sets at equal coverage.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

library(iNEXT)
library(vegan)
library(data.table)
in_dir = input
out_dir = "Hill"
dir.create(out_dir, showWarnings = FALSE)
TREAT_ORDER     = c("D0", "D1", "D3", "D5", "D6", "D7")
FIXED_DEPTH     = 23462   # Minimum library size in the final OTU table
COMMON_N        = 14      # bottles per treatment after subsampling
N_ITER = 100
OCC_K           = c(1, 2) # presence = detected in >= k selected bottles
set.seed(20261116)

log_msg = function(...) cat(sprintf(...), "\n", sep = "")
summ    = character(0)
add     = function(...) { s = sprintf(...); summ <<- c(summ, s); cat(s, "\n", sep = "") }

## ---- 1. Read data -----------------------------------------------------------
otu_dt = fread(file.path(in_dir, "OTUtable.txt"))           # OTUID, D001, D002, ...
otu = as.matrix(otu_dt[, -1, with = FALSE])
rownames(otu) = as.character(otu_dt[[1]])
otu = round(otu)
meta = fread(file.path(in_dir, "samplesGroup.txt"))     # SampleID, Group
setnames(meta, c("SampleID", "Group"), c("sample", "treatment"))
meta[, sample := as.character(sample)]
stopifnot(all(c("sample", "treatment") %in% names(meta)))
meta = meta[sample %in% colnames(otu) & treatment %in% TREAT_ORDER]
TREATS = TREAT_ORDER[TREAT_ORDER %in% meta$treatment]
meta[, treatment := factor(treatment, levels = TREATS)]
setorder(meta, treatment, sample)
otu = otu[, meta$sample, drop = FALSE]
otu = otu[rowSums(otu) > 0, , drop = FALSE]
depth = colSums(otu)
stopifnot(min(depth) == FIXED_DEPTH)
is_rarefied = length(unique(depth)) == 1
if (is_rarefied) FIXED_DEPTH = unname(depth[1])
if (!is_rarefied && FIXED_DEPTH > min(depth)) {
  add("Fixed depth %d exceeds the shallowest sample (%d reads); using %d so that all samples are kept.",
      FIXED_DEPTH, min(depth), min(depth))
  FIXED_DEPTH = unname(min(depth))
}
grp = split(meta$sample, meta$treatment)
add("Input: %d OTUs x %d samples; %s table (depth %s)", nrow(otu), ncol(otu),
    if (is_rarefied) "rarefied" else "unrarefied",
    if (is_rarefied) FIXED_DEPTH else sprintf("%d-%d", min(depth), max(depth)))
add("Bottles per treatment: %s", paste(sprintf("%s=%d", names(grp), lengths(grp)), collapse = ", "))
if (!all(c("D0", "D1") %in% TREATS)) stop("D0 and D1 are required.")

## Fixed-depth table (as in the manuscript)
if (is_rarefied) {
  otu_fd = otu
} else {
  keep = depth >= FIXED_DEPTH
  if (any(!keep)) log_msg("Dropping %d samples below %d reads for fixed-depth values.", sum(!keep), FIXED_DEPTH)
  otu_fd = t(rrarefy(t(otu[, keep, drop = FALSE]), FIXED_DEPTH))
}
rel_fd = sweep(otu_fd, 2, colSums(otu_fd), "/")

## ---- helpers -----------------------------------------------------------------
hill = function(x, q) {
  p = x[x > 0] / sum(x)
  if (q == 0) length(p) else if (q == 1) exp(-sum(p * log(p))) else sum(p^q)^(1 / (1 - q))
}
# Chao & Jost (2012) interpolated sample coverage at size m < n
cov_at_m = function(x, m) {
  x = x[x > 0]; n = sum(x)
  1 - sum(x / n * exp(lchoose(n - x, m) - lchoose(n - 1, m)))
}
# smallest integer m with coverage >= C (binary search; coverage increases with m)
m_for_C = function(x, C) {
  n = sum(x); lo = 1; hi = n - 1
  if (cov_at_m(x, hi) < C) return(NA_integer_)
  while (hi - lo > 1) { mid = (lo + hi) %/% 2; if (cov_at_m(x, mid) >= C) hi = mid else lo = mid }
  as.integer(hi)
}
# Jost (2007) equal-weight alpha, gamma, beta from an OTU x bottle count matrix
hl_test = function(x, y) {  # Wilcoxon with Hodges-Lehmann shift (y - x)
  w = suppressWarnings(wilcox.test(y, x, conf.int = TRUE, exact = FALSE))
  c(shift = unname(w$estimate), lcl = w$conf.int[1], ucl = w$conf.int[2], p = w$p.value)
}

## ---- 2. Sample coverage and the common coverage target -----------------------
f1  = colSums(otu == 1); f2 = colSums(otu == 2)
sc_gt = 1 - f1 / depth * ((depth - 1) * f1 / ((depth - 1) * f1 + 2 * f2))
sc_gt[f1 == 0] = 1
c_end = 1 - f1 / depth                       # coverage reached by interpolation
C_TARGET = floor(min(c_end) * 1000) / 1000   # every sample can be interpolated to this
cov_dt = data.table(sample = names(depth), treatment = meta$treatment, reads = depth,
                     singletons = f1, doubletons = f2, coverage = sc_gt)
fwrite(cov_dt, file.path(out_dir, "01_sample_coverage.tsv"), sep = "\t")
add("Sample coverage (Good-Turing) by treatment, median [min-max]: %s",
    paste(cov_dt[, sprintf("%s %.4f [%.4f-%.4f]", treatment[1], median(coverage), min(coverage), max(coverage)),
                 by = treatment]$V1, collapse = "; "))
add("Common coverage target (interpolation only): C = %.3f, set by sample %s (%s)", C_TARGET,
    names(which.min(c_end)), as.character(meta$treatment[which.min(c_end)]))
if (all(f1 == 0)) warning("No singletons in any sample: coverage estimates are uninformative. ",
                          "Was the table filtered for singletons per sample?")

## ---- 3. Per-sample Hill numbers: fixed depth vs equal coverage ---------------
fd = rbindlist(lapply(colnames(otu_fd), function(s) data.table(
  sample = s, q = c(0, 1, 2), value = sapply(c(0, 1, 2), function(q) hill(otu_fd[, s], q)))))
fd[, method := sprintf("Fixed depth (%d reads)", FIXED_DEPTH)]

xl  = lapply(colnames(otu), function(s) { v = otu[, s]; v[v > 0] }); names(xl) = colnames(otu)
est = as.data.table(estimateD(xl, q = c(0, 1, 2), datatype = "abundance",
                               base = "coverage", level = C_TARGET, nboot = 0))
ec = est[, .(sample = Assemblage, q = Order.q, value = qD, m = m)]
ec[, method := sprintf("Equal coverage (C = %.3f)", C_TARGET)]
hill_dt = merge(rbind(fd, ec[, .(sample, q, value, method)]), meta, by = "sample")
fwrite(merge(ec, meta, by = "sample"), file.path(out_dir, "02_hill_equal_coverage_per_sample.tsv"), sep = "\t")

stat_rows = list()
for (meth in unique(hill_dt$method)) for (qq in 0:2) {
  d  = hill_dt[method == meth & q == qq]
  kw = kruskal.test(value ~ treatment, data = d)
  h  = hl_test(d[treatment == "D0", value], d[treatment == "D1", value])
  stat_rows[[length(stat_rows) + 1]] = data.table(
    method = meth, q = qq,
    D0_median = median(d[treatment == "D0", value]), D1_median = median(d[treatment == "D1", value]),
    D1_minus_D0 = h["shift"], CI_low = h["lcl"], CI_high = h["ucl"], p_D0_vs_D1 = h["p"],
    KW_chi2 = unname(kw$statistic), KW_p = kw$p.value)
}
stat_dt = rbindlist(stat_rows)
fwrite(stat_dt, file.path(out_dir, "03_hill_D0_vs_D1_tests.tsv"), sep = "\t")
for (i in seq_len(nrow(stat_dt))) with(stat_dt[i], add(
  "Per-sample q=%d, %s: D0 %.1f vs D1 %.1f; D1-D0 = %.1f [%.1f, %.1f], P = %.2g",
  q, method, D0_median, D1_median, D1_minus_D0, CI_low, CI_high, p_D0_vs_D1))
## ---- 4. Dominance metrics (tests the premise of the comment) -----------------
dom_dt = rbindlist(lapply(colnames(rel_fd), function(s) {
  p = sort(rel_fd[, s], decreasing = TRUE); p = p[p > 0]
  data.table(sample = s, berger_parker = p[1], top10_share = sum(head(p, 10)),
             simpson_concentration = sum(p^2), evenness_q2_q0 = (1 / sum(p^2)) / length(p),
             pielou_J = -sum(p * log(p)) / log(length(p)))
}))
dom_dt = merge(dom_dt, meta, by = "sample")
fwrite(dom_dt, file.path(out_dir, "04_dominance_per_sample.tsv"), sep = "\t")
## ---- 5. Coverage-based rarefaction loop ---------------------------------------
m_vec = vapply(colnames(otu), function(s) m_for_C(otu[, s], C_TARGET), integer(1))
fwrite(data.table(sample = names(m_vec), reads_for_target_coverage = m_vec),
       file.path(out_dir, "05_reads_for_target_coverage.tsv"), sep = "\t")
add("Reads needed for C = %.3f, median by treatment: %s", C_TARGET,
    paste(sapply(names(grp), function(g) sprintf("%s %d", g, as.integer(median(m_vec[grp[[g]]])))), collapse = ", "))

code_name = function(code) sapply(code, function(cd)
  paste(TREATS[bitwAnd(cd, 2^(seq_along(TREATS) - 1)) > 0], collapse = "&"))
inter_rows = list()
for (it in seq_len(N_ITER)) {
  Xr = t(rrarefy(t(otu), sample = m_vec)); rownames(Xr) = rownames(otu)
  sel = lapply(grp, function(s) if (length(s) > COMMON_N) sample(s, COMMON_N) else s)
  # intersections at k = 1, 2
  for (k in OCC_K) {
    Pt = sapply(sel, function(s) rowSums(Xr[, s, drop = FALSE] > 0) >= k)
    code = as.vector(Pt %*% 2^(seq_along(TREATS) - 1))
    tb = table(code[code > 0])
    inter_rows[[length(inter_rows) + 1]] = rbind(
      data.table(iter = it, k = k, set = code_name(as.integer(names(tb))), n = as.integer(tb)),
      data.table(iter = it, k = k,
                 set = c(paste0("Total ", TREATS), "D1 not in D0", "D0 not in D1"),
                 n = c(colSums(Pt), sum(Pt[, "D1"] & !Pt[, "D0"]), sum(Pt[, "D0"] & !Pt[, "D1"]))))
  }
  if (it %% 20 == 0) log_msg("  iteration %d / %d", it, N_ITER)
}

q95 = function(x) list(median = median(x), lo = quantile(x, 0.025, names = FALSE), hi = quantile(x, 0.975, names = FALSE))
inter_all = rbindlist(inter_rows)
inter_all = inter_all[CJ(iter = unique(iter), k = unique(k), set = unique(set)), on = .(iter, k, set)]
inter_all[is.na(n), n := 0L]
stopifnot(nrow(inter_all) == 14200L, all(table(inter_all$iter, inter_all$k) == 71L),
          !anyDuplicated(inter_all[, .(iter, k, set)]))
fwrite(inter_all, "TableS7_Equal_coverage_iterations.tsv", sep = "\t")
inter_sum = inter_all[, q95(n), by = .(k, set)][order(k, -median)]
fwrite(inter_sum, file.path(out_dir, "08_intersections_equal_coverage_n14.tsv"), sep = "\t")

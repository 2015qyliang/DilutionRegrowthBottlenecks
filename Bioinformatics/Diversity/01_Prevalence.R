# R1M8. Minimum occupancy, retention and detection sensitivity for Tables S7 and S8.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

suppressPackageStartupMessages(library(data.table))
F2 = input
OUT = "."
logf = file.path(OUT, "Prevalence_summary.txt"); cat("", file = logf)
say = function(...) { s = sprintf(...); cat(s, "\n"); cat(s, "\n", file = logf, append = TRUE) }

TREATS = c("D0", "D1", "D3", "D5", "D6", "D7"); DIL = c("D3", "D5", "D6", "D7"); K = c(1, 2, 3, 5)
ABUNDANT_CUTOFF = 0.001; N_NULL = 10
CONTAM_GENERA = c("Ralstonia", "Bradyrhizobium", "Methylobacterium", "Methylorubrum",
  "Methylobacterium-Methylorubrum", "Sphingomonas", "Cutibacterium", "Propionibacterium",
  "Corynebacterium", "Staphylococcus", "Streptococcus", "Lawsonella", "Micrococcus", "Kocuria",
  "Afipia", "Burkholderia-Caballeronia-Paraburkholderia", "Pelomonas", "Herbaspirillum",
  "Undibacterium", "Delftia", "Lactobacillus", "Finegoldia", "Anaerococcus", "Peptoniphilus")
set.seed(20261116)

d = fread(file.path(F2, "OTUtable.txt")); otu = round(as.matrix(d[, -1, with = FALSE])); rownames(otu) = as.character(d[[1]])
meta = fread(file.path(F2, "samplesGroup.txt")); setnames(meta, c("SampleID", "Group"), c("sample", "treatment"))
meta = meta[sample %in% colnames(otu) & treatment %in% TREATS]
meta[, treatment := factor(treatment, levels = TREATS)]; setorder(meta, treatment, sample)
otu = otu[rowSums(otu[, meta$sample]) > 0, meta$sample]
rel = sweep(otu, 2, colSums(otu), "/")
grp = split(meta$sample, meta$treatment)
tax = fread(file.path(src, "Data", "OTUTax.txt")); setnames(tax, 1, "OTU")
genus = setNames(sub("^g__", "", as.character(tax$Genus[match(rownames(otu), tax$OTU)])), rownames(otu))
dep = colSums(otu)
say("OTU table: %d OTUs x %d samples; reads per sample %s-%s (median %s)", nrow(otu), ncol(otu),
    format(min(dep), big.mark = ","), format(max(dep), big.mark = ","), format(median(dep), big.mark = ","))

## ---------------------------------------------------------------- functions
code_name = function(code, labs) sapply(code, function(cd) paste(labs[bitwAnd(cd, 2^(seq_along(labs) - 1)) > 0], collapse = "&"))
presence = function(Cm, sets, kk) sapply(names(sets), function(t) rowSums(Cm[, sets[[t]], drop = FALSE] >= 1) >= kk[[t]])
p0 = rowMeans(rel[, grp$D0, drop = FALSE])
A0 = names(p0)[p0 >= ABUNDANT_CUTOFF]; R0 = names(p0)[p0 > 0 & p0 < ABUNDANT_CUTOFF]
zero_D0 = rowSums(otu[, grp$D0, drop = FALSE]) == 0
zero_D0D1 = rowSums(otu[, c(grp$D0, grp$D1), drop = FALSE]) == 0
test_uniform = function(X) { n = ncol(X); m = rowMeans(X); v = apply(X, 1, var); p = rep(NA_real_, nrow(X)); ok = m > 0
  p[ok] = pchisq((n - 1) * v[ok] / m[ok], n - 1, lower.tail = FALSE); p }
diag_3a = function(X) { pu = test_uniform(X);
  c(n_otus = sum(!is.na(pu)), nonuniform = mean(pu <= 0.05, na.rm = TRUE),
    nonuniform_fdr = mean(p.adjust(pu, "BH") <= 0.05, na.rm = TRUE)) }
null_3a = function(samples, otus) {
  depth = colSums(otu[, samples, drop = FALSE]); pbar = rowMeans(rel[, samples, drop = FALSE])
  rowMeans(sapply(seq_len(N_NULL), function(i) {
    Y = sapply(depth, function(dd) rmultinom(1, dd, pbar)); rownames(Y) = rownames(otu)
    diag_3a(Y[otus, , drop = FALSE]) })) }

## ---------------------------------------------------------------- k = 1, 2, 3, 5
M = list(); D3A = list()
for (k in K) {
  P = presence(otu, grp, setNames(as.list(rep(k, 6)), TREATS))
  labs = colnames(P); code = as.vector(P %*% 2^(seq_along(labs) - 1)); tb = table(code[code > 0])
  inter = setNames(as.integer(tb), code_name(as.integer(names(tb)), labs))
  get = function(nm) if (nm %in% names(inter)) inter[[nm]] else 0L
  ids = rownames(P); tot = colSums(P)
  multi = sum(inter[sapply(strsplit(names(inter), "&", fixed = TRUE), function(s) length(s) >= 2 && all(s %in% DIL))])
  ret_a = colSums(P[intersect(A0, ids), DIL, drop = FALSE]) / length(A0)
  ret_r = colSums(P[intersect(R0, ids), DIL, drop = FALSE]) / length(R0)
  M[[as.character(k)]] = c(setNames(tot, paste0("total_", labs)),
    D1_specific = get("D1"), D1_specific_rank = rank(-inter, ties.method = "min")[["D1"]],
    D0_D1_shared = get("D0&D1"), D0D1_largest_intersection = as.numeric(names(which.max(inter)) == "D0&D1"),
    D0_and_D1 = sum(P[, "D0"] & P[, "D1"]), D1_not_D0 = sum(P[, "D1"] & !P[, "D0"]), D1_not_D0_strict = sum(P[, "D1"] & zero_D0[ids]),
    all_treatment_core = get(paste(labs, collapse = "&")), D1_D3_D5_D6_D7 = get("D1&D3&D5&D6&D7"), D3_D5_D6_D7 = get("D3&D5&D6&D7"),
    multi_dilution_shared = multi, multi_dilution_strict = sum(rowSums(P[, DIL, drop = FALSE]) >= 2 & zero_D0D1[ids]),
    D1_highest_total = as.numeric(names(which.max(tot)) == "D1"),
    setNames(ret_a, paste0("retained_abundant_", DIL)), setNames(ret_r, paste0("retained_rare_", DIL)),
    abundant_gt_rare_all = as.numeric(all(ret_a > ret_r)))
  D3A[[as.character(k)]] = rbindlist(lapply(TREATS, function(t) {
    otus = rownames(otu)[P[, t]]; X = otu[otus, grp[[t]], drop = FALSE]
    o = diag_3a(X); nl = null_3a(grp[[t]], otus)
    vmr = apply(X, 1, var) / rowMeans(X); occ = rowSums(X > 0) / ncol(X)
    data.table(treatment = t, k = k, n_otus = o[["n_otus"]], nonuniform = o[["nonuniform"]], nonuniform_fdr = o[["nonuniform_fdr"]],
               null_nonuniform = nl[["nonuniform"]],
               vmr_median = median(vmr), vmr_q1 = unname(quantile(vmr, 0.25)), vmr_q3 = unname(quantile(vmr, 0.75)),
               occupancy_median = median(occ))
  }))
}
MM = do.call(rbind, M); D3 = rbindlist(D3A)
## ---------------------------------------------------------------- low-count detections per treatment
low = rbindlist(lapply(TREATS, function(t) {
  X = otu[, grp[[t]], drop = FALSE]; o = rowSums(X > 0); det = o > 0
  pbar_t = sapply(grp, function(s) rowMeans(rel[, s, drop = FALSE]))
  other = apply(pbar_t[, setdiff(colnames(pbar_t), t), drop = FALSE], 1, max) >= ABUNDANT_CUTOFF
  tr = which(X > 0 & X <= 2, arr.ind = TRUE)[, 1]; so = which(X >= 10, arr.ind = TRUE)[, 1]
  a_here = intersect(A0, rownames(X)[det]); isc = genus %in% CONTAM_GENERA
  data.table(treatment = t, bottles = ncol(X), otus = sum(det), occ_1 = sum(o == 1), occ_2 = sum(o == 2),
             occ_3_4 = sum(o %in% 3:4), occ_5plus = sum(o >= 5), share_otus_occ_le2 = mean(o[det] <= 2),
             read_share_occ_le2 = mean(colSums(rel[names(o)[o %in% 1:2], grp[[t]], drop = FALSE])),
             contam_otus = sum(isc & det), contam_read_share = mean(colSums(rel[isc, grp[[t]], drop = FALSE])),
             trace_detections = length(tr), trace_abundant_elsewhere = mean(other[tr]), solid_abundant_elsewhere = mean(other[so]),
             D0_abundant_retained_trace_only = if (length(a_here)) mean(apply(X[a_here, , drop = FALSE], 1, max) <= 2) else NA_real_)
}))
say("Contaminant genera: %d OTUs in all; read share by treatment %s (max %.2f%%)", sum(genus %in% CONTAM_GENERA, na.rm = TRUE),
    paste(sprintf("%s %.3f%%", low$treatment, 100 * low$contam_read_share), collapse = ", "), 100 * max(low$contam_read_share))
say("OTUs in 1-2 bottles: %s", paste(sprintf("%s %d (%.0f%% of OTUs, %.2f%% of reads)", low$treatment, low$occ_1 + low$occ_2,
    100 * low$share_otus_occ_le2, 100 * low$read_share_occ_le2), collapse = "; "))
say("Trace (1-2 read) detections from OTUs abundant elsewhere: %s", paste(sprintf("%s %.1f%%", low$treatment, 100 * low$trace_abundant_elsewhere), collapse = ", "))

## ---------------------------------------------------------------- tables
fmt = function(x) ifelse(abs(x - round(x)) < 1e-9, as.character(round(x)), sprintf("%.1f", x))   # no padding
pct = function(x) sprintf("%.1f", 100 * x)
rows7 = list(
  c("Total OTUs in D0", "total_D0"), c("Total OTUs in D1", "total_D1"), c("Total OTUs in D3", "total_D3"),
  c("Total OTUs in D5", "total_D5"), c("Total OTUs in D6", "total_D6"), c("Total OTUs in D7", "total_D7"),
  c("D1 has the largest total (1 = yes)", "D1_highest_total"),
  c("Intersection: D1 only", "D1_specific"), c("Rank of the D1-only set among all intersections", "D1_specific_rank"),
  c("Intersection: D0&D1 only", "D0_D1_shared"), c("D0&D1-only set is the largest intersection (1 = yes)", "D0D1_largest_intersection"),
  c("OTUs in both D0 and D1 (inclusive)", "D0_and_D1"), c("OTUs in D1 but not D0 (inclusive)", "D1_not_D0"),
  c("OTUs in D1 with 0 reads in every D0 bottle", "D1_not_D0_strict"),
  c("Intersection: all six treatments", "all_treatment_core"), c("Intersection: D1&D3&D5&D6&D7 only", "D1_D3_D5_D6_D7"),
  c("Intersection: D3&D5&D6&D7 only", "D3_D5_D6_D7"),
  c("OTUs shared only among D3-D7 (in >= 2 of them, not in D0 or D1)", "multi_dilution_shared"),
  c("OTUs shared only among D3-D7, 0 reads in every D0 and D1 bottle", "multi_dilution_strict"))
for (t in DIL) rows7[[length(rows7) + 1]] = c(sprintf("Retained D0-abundant OTUs in %s (%%)", t), paste0("retained_abundant_", t))
for (t in DIL) rows7[[length(rows7) + 1]] = c(sprintf("Retained D0-rare OTUs in %s (%%)", t), paste0("retained_rare_", t))
rows7[[length(rows7) + 1]] = c("Abundant retention > rare retention in every diluted treatment (1 = yes)", "abundant_gt_rare_all")
T7 = rbindlist(lapply(rows7, function(r) {
  v = MM[, r[2]]; isp = grepl("^retained_", r[2])
  as.data.table(setNames(as.list(c(r[1], if (isp) pct(v) else fmt(v))), c("Metric", sprintf("k >= %d", K))))
}))
fwrite(T7, file.path(OUT, "TableS7_prevalence_filters.tsv"), sep = "\t")
T8 = D3[order(k, match(treatment, TREATS)), .(`Minimum bottles (k)` = k, `Dilution treatment` = treatment, `No. OTUs tested` = n_otus,
  `% over-dispersed (chi-square P <= 0.05)` = pct(nonuniform), `% over-dispersed (BH q <= 0.05)` = pct(nonuniform_fdr),
  `Median variance-to-mean ratio` = sprintf("%.2f", vmr_median),
  `VMR first quartile` = sprintf("%.2f", vmr_q1), `VMR third quartile` = sprintf("%.2f", vmr_q3),
  `Median treatment occupancy` = sprintf("%.2f", occupancy_median),
  `% over-dispersed, simulated counts without among-bottle differences` = pct(null_nonuniform))]
fwrite(T8, file.path(OUT, "TableS8_prevalence_filters.tsv"), sep = "\t")
TL = low[, .(`Dilution treatment` = treatment, Bottles = bottles, `OTUs detected` = otus, `OTUs in 1 bottle` = occ_1, `OTUs in 2 bottles` = occ_2,
  `OTUs in 3-4 bottles` = occ_3_4, `OTUs in >= 5 bottles` = occ_5plus, `% of OTUs in 1-2 bottles` = pct(share_otus_occ_le2),
  `% of reads from OTUs in 1-2 bottles` = sprintf("%.2f", 100 * read_share_occ_le2),
  `OTUs of common reagent- or human-associated genera` = contam_otus, `% of reads from these genera` = sprintf("%.3f", 100 * contam_read_share),
  `Detections of 1-2 reads` = trace_detections, `% of them from OTUs abundant (>= 0.1%) in another treatment` = pct(trace_abundant_elsewhere),
  `% of detections of >= 10 reads from OTUs abundant in another treatment` = pct(solid_abundant_elsewhere),
  `% of retained D0-abundant OTUs seen only at <= 2 reads` = pct(D0_abundant_retained_trace_only))]
fwrite(TL, file.path(OUT, "TableS7_low_count_detections.tsv"), sep = "\t")

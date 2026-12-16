# Check Figure 3 and its supplementary tables

xlsx = function(n, sheet, skip = 1L, count = Inf) {
  as.data.frame(readxl::read_excel(workbook(n),
                                    sheet = sheet, col_names = FALSE, skip = skip,
                                    col_types = "text", n_max = count, .name_repair = "minimal"),
                stringsAsFactors = FALSE)
}
X = as.matrix(read.delim(file.path(input, "OTUtable.txt"), row.names = 1, check.names = FALSE))
meta = read.delim(file.path(input, "samplesGroup.txt"))
stopifnot(identical(colnames(X), meta$SampleID), nrow(X) == 3483L,
          ncol(X) == 148L, all(X >= 0), min(colSums(X)) == 23462L)
alpha = xlsx(10, "1.Alpha_values")
stopifnot(identical(alpha[[1]], colnames(X)), all(colSums(X > 0) == as.numeric(alpha[[3]])))
groups = split(seq_len(ncol(X)), meta$Group)
raw = t(vapply(groups, function(j) {
  count = X[,j]
  count = count[rowSums(count) > 0, ]
  v = apply(count, 1, var) / rowMeans(count)
  c(nrow(count), 100 * mean(pchisq(v * (length(j) - 1), length(j) - 1, lower.tail = FALSE) <= 0.05))
}, numeric(2)))
over = xlsx(8, 1, count = 6)
stopifnot(all(raw[,1] == as.numeric(over[[3]])), max(abs(raw[,2] - as.numeric(over[[6]]))) < 1e-6)
cache = file.path(src,"Data","Zeta")
for(n in c(8,10,12,14)) {
  z = read.csv(file.path(cache, paste0("metrics_common_n", n, ".csv")))
  stopifnot(nrow(z) == 600, all(z$Common_n == n), length(unique(z$Iteration)) == 100)
}
stopifnot(nrow(read.csv(file.path(src,"Data","FigS2_commonN_summary_quantiles.csv"))) == 144,
          nrow(read.csv(file.path(src,"Data","FigS2_commonN_iteration_summary.csv"))) == 24000L)
message("Verified OTU dimensions, 148 richness values, six dispersion estimates and saved resampling records.")

if(!quick) {
  checks = list()
  compare = function(file, n, sheet, keep = NULL, skip = 1L) {
    path = if(grepl("Zeta_common", file)) file.path("Zeta", file) else file
    calc = read.table(path, header = TRUE, sep = if(endsWith(file,"tsv")) "\t" else ",",
                      colClasses = "character", na.strings = c("NA",""), quote = '"',
                      comment.char = "", check.names = FALSE)
    if(!is.null(keep)) calc = calc[, keep, drop = FALSE]
    ref = xlsx(n, sheet, skip = skip, count = nrow(calc))
    if(!identical(dim(calc), dim(ref))) stop("Unexpected dimensions in ",file)
    for(j in seq_along(calc)) {
      a = calc[[j]]
      b = ref[[j]]
      b[b %in% c("-", "NA")] = NA_character_
      eq = (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & tolower(a) == tolower(b))
      a1 = suppressWarnings(as.numeric(a))
      b1 = suppressWarnings(as.numeric(sub("^<","", b)))
      numeric = is.finite(a1) & is.finite(b1)
      bound = numeric & startsWith(b,"<")
      eq[bound] = a1[bound] < b1[bound]
      i = numeric & !bound
      eq[i] = abs(a1[i] - b1[i]) <= pmax(1e-16, 1e-8 * abs(b1[i]))
      if(!all(eq)) stop("Mismatch in ", file, ", column ", j, ", row ", which(!eq)[1])
    }
    checks[[file]] <<- data.frame(Table = paste0("S", n), Sheet = as.character(sheet), Output = path,
                                 Rows = nrow(calc), Columns = ncol(calc), Match = TRUE)
    message(file, " agrees with Table S", n, " (", nrow(calc), " rows).")
  }
  compare("TableS7_Equal_coverage_intersections.tsv", 7, "Equal_coverage_intersections")
  compare("TableS7_Read_threshold.tsv", 7, "Read_threshold")
  compare("TableS7_prevalence_filters.tsv", 7, "Prevalence_filters")
  compare("TableS7_low_count_detections.tsv", 7, "Low_count_detections")
  compare("TableS8_sheet1_summary.tsv", 8, 1)
  compare("TableS8_sheet2_otu_level.tsv", 8, 2)
  compare("TableS8_sheet3_occurrence_bins.tsv", 8, 3)
  compare("TableS8_prevalence_filters.tsv", 8, 5)
  compare("TableS9_Macro.csv", 9, 1, skip = 3L)
  compare("TableS10_Alpha.csv", 10, 2)
  compare("TableS10_Alpha_summary.csv", 10, 3)
  compare("TableS10_Global.csv", 10, 4, skip = 2L)
  compare("TableS10_TukeyHSD.csv", 10, 5)
  compare("TableS10_Wilcoxon.csv", 10, 6)
  compare("TableS10_sheet6_Hill_numbers_per_sample.tsv", 10, 7)
  compare("TableS10_sheet7_Hill_numbers_tests.tsv", 10, 8)
  compare("TableS11_Global_Jaccard.csv", 11, 2)
  compare("TableS11_Pairwise_Jaccard.csv", 11, 3)
  compare("TableS11_Dispersion_pairwise.csv", 11, 4)
  # The overall dispersion test appears in a note below the 15 pairwise contrasts.
  y = read.csv("TableS11_Dispersion_global.csv", check.names = FALSE)
  note = readxl::read_excel(workbook(11), sheet = 4, range = "A19", col_names = FALSE,
                            col_types = "text", .name_repair = "minimal")[[1]]
  vals = as.numeric(regmatches(note, gregexpr("[0-9]+([.][0-9]+)?", note))[[1]])
  f = y[["F statistic"]]
  stopifnot(nrow(y) == 1, y[["Distance metric"]] == "Binary Jaccard", y$Test == "Beta-dispersion",
            length(vals) == 3L, vals[1] %in% c(round(f, 3), trunc(f * 1000) / 1000),
            vals[2] == y[["P value"]], vals[3] == y$Permutations)
  message("Table S11, sheet 4, A19: overall dispersion F = ", signif(f, 10),
          ", P = ", vals[2], ", permutations = ", vals[3], ".")
  compare("Sup_Fig_S3_GlobalStats.csv", 11, 5)
  compare("Sup_Fig_S3_PairwisePERMANOVA.csv", 11, 6)
  compare("Sup_Fig_S3_OrdinationInfo.csv", 11, 7)
  zeta = c("sample_numbers","curve_summary","AIC_summary","metrics_summary",
           "framework_probability_summary","framework_summary","trend_consistency_vs_n14")
  for(i in seq_along(zeta)) compare(paste0("Zeta_commonN_",zeta[i],".csv"), 12, i+1L)
  q = read.csv("FigS2_commonN_summary_quantiles.csv")
  q0 = read.csv(file.path(src,"Data","FigS2_commonN_summary_quantiles.csv"))
  stopifnot(isTRUE(all.equal(q, q0, tolerance = 1e-10)))
  results = do.call(rbind, checks)
  stopifnot(nrow(results) == 29L, sum(results$Rows) == 11019L)
  for(tab in unique(results$Table)) {
    write.table(results[results$Table == tab, ], paste0("Table", tab, "_diversity_checks.tsv"),
                quote = FALSE, row.names = FALSE, sep = "\t")
  }
  message("Table checks passed. See README for the separate ASV analysis.")
}

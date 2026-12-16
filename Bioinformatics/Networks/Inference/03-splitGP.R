if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# Rebuild the input tables used for the common-n network runs.
# The local prefilter is 20% within each subset. MENAP's own majority is 8.
suppressPackageStartupMessages(library(data.table))
root = "Bioinformatics/Networks/Data"
out = "results/_work/Networks/Inference"
dir.create(file.path(out, "MENA"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(out, "00-splitGP"), showWarnings = FALSE, recursive = TRUE)
otusDF = read.delim(file.path(root, "02-OTUtable.txt"), check.names = FALSE)
sampleDF = read.delim(file.path(root, "02-samplesGroup.txt"))
mena = file.path(root, "MENA")
unzip(file.path(mena, "MENA_common_n14.zip"), exdir = tempdir())
jobs = fread(file.path(mena, "Subset_status.tsv"), na.strings = "")
stopifnot(nrow(jobs)==800L, !anyDuplicated(jobs[,.(treatment,seed)]))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
naudit = 0L
nchecked = 0L
for (dl in c("D0","D1","D3","D5","D6","D7")) {
  samdf = sampleDF[sampleDF$Group == dl, ]
  splitTable = function(ids) {
    d = otusDF[, ids, drop = FALSE]
    use = rowSums(d != 0) >= ncol(d) / 5
    data.frame(OTUID = otusDF$OTUID[use], d[use, , drop = FALSE])
  }
  write.table(splitTable(samdf$SampleID), file.path(out, "00-splitGP", paste0("04-", dl,"_otusDF.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  if (dl %in% c("D0","D1")) next
  for (rdseed in jobs[treatment == dl, seed]) {
    set.seed(rdseed)
    idsample = sample(samdf$SampleID, 14, replace = FALSE)
    mat = splitTable(idsample)
    record = jobs[treatment == dl & seed == rdseed]
    counts = as.matrix(mat[, -1])
    detected = rowSums(counts > 0)
    stopifnot(nrow(record)==1L, !anyDuplicated(idsample), all(detected>=3L),
              record$samples == paste(idsample,collapse=","), nrow(mat) == record$input_otus,
              is.na(record$reported_majority8) || record$reported_majority8 == sum(detected >= 8L),
              is.na(record$reported_blanks) || record$reported_blanks == sum(counts == 0))
    naudit = naudit + 1L
    mat[mat == 0] = NA
    name = sprintf("%s_seed%03d_OTUs.txt", dl, rdseed)
    write.table(mat, file.path(out, "MENA", name), sep = "\t", na = "", quote = FALSE, row.names = FALSE)
    old = file.path(tempdir(), "inputs", name)
    stopifnot(file.exists(old) == record$summarized)
    if (file.exists(old)) {
      if (!identical(readLines(old, warn = FALSE), readLines(file.path(out, "MENA", name))))
        stop("The regenerated subset differs from the archived input for ", name)
      nchecked = nchecked + 1L
    }
  }
}
stopifnot(nchecked == 400L, naudit == nrow(jobs),
          sum(!is.na(jobs$reported_majority8))==500L, sum(!is.na(jobs$reported_blanks))==700L)
cat("PASS 800 input OTU counts, 500 majority counts and 700 blank-cell counts.\n")
cat("PASS 400 archived MENA input tables, 800 candidate subsets written.\n")

if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# Input checks for the 148-sample dilution series.
# Run from the repository root with Rscript --vanilla Bioinformatics/reproduce.R
suppressPackageStartupMessages(library(data.table))
dat = "Bioinformatics/Data"
out = "results/Bioinformatics"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
meta = fread(file.path(dat, "samplesGroup.txt"))
stopifnot(nrow(meta) == 148L, !anyDuplicated(meta$SampleID),
          identical(names(table(meta$Group)), c("D0","D1","D3","D5","D6","D7")),
          all(table(meta$Group) == c(14,14,20,20,40,40)))

####################################################################################################
# Check feature counts and sequence identifiers before downstream analyses.
readCounts = function(tab, reps, n, sha = FALSE) {
  d = fread(file.path(dat, tab), sep = "\t", check.names = FALSE)
  f = readLines(file.path(dat, reps), warn = FALSE)
  ids = sub(";.*$", "", sub("^>", "", grep("^>", f, value = TRUE)))
  stopifnot(!anyDuplicated(ids), length(ids) == n, nrow(d) == n, ncol(d) == 149,
            !anyDuplicated(d[[1]]), setequal(ids, d[[1]]), setequal(names(d)[-1], meta$SampleID))
  if (sha) {
    parts = f[seq(2, length(f), by = 2)]
    keys = vapply(parts, digest::digest, character(1), algo = "sha256", serialize = FALSE, USE.NAMES = FALSE)
    stopifnot(all(paste0("ASV_", keys) == ids))
  }
  m = as.matrix(d[, meta$SampleID, with = FALSE])
  rownames(m) = d[[1]]
  stopifnot(!anyNA(m), all(m >= 0), all(m == floor(m)))
  m
}
otu = readCounts("OTUtable.txt", "archived_3483_otu_representatives.fasta", 3483L)
dd = readCounts("dada2_pseudo/counts.tsv", "dada2_pseudo/representatives.fasta", 1981L, TRUE)
un = readCounts("table_UNOISE_ms2_map97.tsv", "centroids_UNOISE_ms2.fa", 21461L)
track = fread(file.path(dat, "dada2_pseudo/read_tracking.tsv"))
qc = fread(file.path(dat, "merged_inputs.tsv"))
pairs = fread(file.path(dat, "paired_inputs.tsv"))
stopifnot(setequal(qc$sample, meta$SampleID), all(qc$input_reads == 38260), nrow(qc) == 148L,
          all(qc$filtered_reads + qc$excluded_qc == qc$input_reads),
          setequal(pairs$sample, meta$SampleID), all(table(pairs$sample, pairs$end) == 1L), nrow(pairs) == 296L,
          all(track$nonchimera == colSums(dd)[track$sample]),
          all(track$ASVs == colSums(dd > 0)[track$sample]),
          all(range(colSums(otu)) == c(23462,37778)))
# Reconcile the merged matrix before re-running the consensus chimera call.
# This check is independent of the optional Bioconductor package.
pre = readRDS(file.path(dat, "dada2_pseudo/merged_before_chimera.rds"))
pre_ids = paste0("ASV_", vapply(colnames(pre), digest::digest, character(1),
                                algo = "sha256", serialize = FALSE, USE.NAMES = FALSE))
keep = match(rownames(dd), pre_ids)
stopifnot(identical(rownames(pre), track$sample), !anyDuplicated(pre_ids),
          ncol(pre) == 19314L, sum(pre) == 4463513L, all(rowSums(pre) == track$merged),
          !anyNA(keep), all(t(pre[, keep]) == dd[, rownames(pre)]))
cat("PASS all merged sample totals and", length(dd), "retained ASV counts before chimera removal.\n")
counts = data.frame(meta, Merged = qc$input_reads[match(meta$SampleID, qc$sample)],
                    OTU = colSums(otu), DADA2 = colSums(dd), UNOISE = colSums(un))
fwrite(counts, file.path(out, "Read_counts.tsv"), sep = "\t")
richness = sapply(list(OTU = otu, DADA2 = dd, UNOISE = un), function(x) {
  sapply(split(meta$SampleID,meta$Group), function(ids) sum(rowSums(x[, ids]) > 0))
})
stopifnot(all(richness[,1] == c(2347,3039,1270,854,1016,931)),
          all(richness[1:2,2] == c(1205,1129)), all(richness[1:2,3] == c(14068,6690)))
fwrite(data.frame(Group = rownames(richness), richness), file.path(out, "Pooled_richness.tsv"), sep = "\t")
print(richness)
cat("PASS archived 148-sample feature tables and corresponding FASTA identifiers.\n")

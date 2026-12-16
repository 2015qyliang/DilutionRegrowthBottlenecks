############################################################################
# Table S5, sheet 7. Correspondence with the two sets of ASVs

library(data.table)

# Optional alignment check against the deposited representative sequences.
VS = Sys.getenv("VSEARCH", unset = "vsearch")
REF = file.path(IN, "archived_3483_otu_representatives.fasta")
dbs = c("DADA2, pseudo-pooled" = file.path(IN, "dada2_pseudo", "representatives.fasta"),
        "UNOISE, minsize 2 (rebuilt)" = file.path(IN, "centroids_UNOISE_ms2.fa"))
stopifnot(file.exists(REF), all(file.exists(dbs)))
grp = fread(file.path(IN, "samplesGroup.txt")); G <- setNames(grp$Group, grp$SampleID)
d = fread(file.path(IN, "OTUtable.txt")); M <- as.matrix(d[, -1, with = FALSE]); rownames(M) <- d[[1]]
RA = sweep(M, 2, colSums(M), "/"); p0 <- rowMeans(RA[, names(G)[G == "D0"]])
cls = ifelse(p0 >= 0.001, "D0-abundant", ifelse(p0 > 0, "D0-rare", "not detected in D0"))
ref_ids = sub(";.*", "", sub("^>", "", grep("^>", readLines(REF), value = TRUE)))
stopifnot(all(rownames(M) %in% ref_ids))

res = rbindlist(lapply(names(dbs), function(n) {
  b6 <- tempfile(fileext = ".b6")
  status = system2(VS, c("--usearch_global", shQuote(REF), "--db", shQuote(dbs[[n]]), "--id", "0.97", "--strand", "plus",
                "--maxaccepts", "1", "--threads", "2", "--blast6out", shQuote(b6), "--quiet"))
  stopifnot(status == 0, file.exists(b6), file.size(b6) > 0)
  hit <- if (file.size(b6) > 0) unique(sub(";.*", "", fread(b6, header = FALSE)$V1)) else character(0)
  n_asv <- sum(grepl("^>", readLines(dbs[[n]])))
  data.table(ASV_set = n, ASVs = n_asv, OTU = rownames(M), cls = cls[rownames(M)], hit = rownames(M) %in% hit, p0 = p0[rownames(M)])[,
    .(OTUs = .N, pct_OTUs_with_ASV = round(100 * mean(hit), 1),
      pct_D0_reads_of_class = if (cls[1] == "not detected in D0") NA_real_ else round(100 * sum(p0[hit]) / sum(p0), 1)),
    by = .(ASV_set, ASVs, D0_class = cls)]
}))
setorder(res, ASV_set, D0_class)

fwrite(res, file.path(OUT, "OTU_ASV_support.tsv"), sep = "\t")
check = fread(file.path(DATA, "OTU_ASV_support.tsv"))
stopifnot(isTRUE(all.equal(res, check, check.attributes = FALSE)))

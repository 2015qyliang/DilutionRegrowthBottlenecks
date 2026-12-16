if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# Paired-end ASV inference for the revision (R1m4).
# Run from the repository root. See README.md for stage order.
suppressPackageStartupMessages(library(dada2))
stopifnot(as.character(packageVersion("dada2")) == "1.40.0")
DATA = normalizePath("Bioinformatics/Data", mustWork = TRUE)
meta = read.delim(file.path(DATA, "samplesGroup.txt"), stringsAsFactors = FALSE)
samples = meta$SampleID
stopifnot(length(samples) == 148L, !anyDuplicated(samples))
args = commandArgs(trailingOnly = TRUE)
stage = args[1]
stopifnot(stage %in% c("filter", "learn", "F", "R", "final", "chimera"))
cores = as.integer(Sys.getenv("DADA_THREADS", "4"))
outDir = Sys.getenv("DADA_WORK", "results/Bioinformatics/DADA2")
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
setwd(outDir)
SRC = Sys.getenv("DADA_CHECKPOINT", "pipeline")
WORK = "pipeline/inference"
OUT = "outputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

####################################################################################################
# Filter the trimmed pairs and learn separate error models.
for (folder in c("pipeline/filtered","pipeline/inference","pipeline/sample_filter","outputs/error_model")) dir.create(folder,recursive=TRUE,showWarnings=FALSE)
fpath <- function(sample,end) file.path("pipeline/filtered",paste0(sample,"_",end,".fastq"))
getN <- function(z) sum(getUniques(z))
export <- function(tab,path,row.names=FALSE) write.table(tab,file=path,sep="\t",quote=FALSE,row.names=row.names)
if (stage=="filter") {
    check = read.delim(file.path(DATA, "dada2_pseudo/filtered_file_validation.tsv"))
    subset_ids = samples
    if (length(args) > 1L) {
        part = as.integer(args[2])
        parts = as.integer(args[3])
        stopifnot(length(args) == 3, 1 <= part, part <= parts, parts <= length(samples))
        subset_ids = samples[seq(part, length(samples), by = parts)]
    }
    for (s in subset_ids) {
        stats <- file.path("pipeline/sample_filter",paste0(s,".tsv"))
        
        res <- filterAndTrim(file.path("pipeline/trimmed",paste0(s,"_F.fastq")),fpath(s,"F"),
               file.path("pipeline/trimmed",paste0(s,"_R.fastq")),fpath(s,"R"),compress=FALSE,
               maxEE=c(2,3),maxN=0,truncQ=0,truncLen=0,minLen=100,rm.phix=TRUE,
               matchIDs=TRUE,id.field=1,qualityType="FastqQuality",multithread=FALSE,OMP=FALSE,n=40000)
        stopifnot(nrow(res)==1,res[1,2]>0)
        for (dirn in c("F", "R")) {
            expected = check[check$sample == s & check$direction == dirn, ]
            stopifnot(nrow(expected) == 1, res[1,2] == expected$filtered_records)
            if (digest::digest(file = fpath(s,dirn), algo = "sha256") != expected$sha256)
                warning("Filtered FASTQ bytes differ for ",s," ",dirn,". Check headers and line endings.")
        }
        export(data.frame(sample=s,primer_retained=as.integer(res[1,1]),filtered=as.integer(res[1,2])),stats)
        cat("FILTER",s,res[1,1],res[1,2],"\n");flush.console()
    }
} else if (stage=="learn") {
    end <- args[2]
    stopifnot(end %in% c("F", "R"))
    # Balanced learning from three files per treatment, independent of outcomes.
    # D0 uses the same three fixed training file labels as in the reference analysis.
    picks <- unlist(lapply(unique(meta$Group),function(g) {
       ids <- samples[meta$Group==g]
       if (g=="D0") return(c("D001","D002","D003"))
       ids[round(seq(1,length(ids),length.out=3))]
    }),use.names=FALSE)
    baseline = file.path(DATA, "dada2_pseudo")
    stopifnot(length(picks)==18L, identical(picks, readLines(file.path(baseline, paste0("training_samples_",end,".txt")))))
    set.seed(20261119)
    err <- learnErrors(fpath(picks,end),nbases=Inf,randomize=FALSE,multithread=4L,verbose=TRUE,
                       qualityType="FastqQuality",MAX_CONSIST=10)
    stopifnot(nrow(err$err_out)==16L,all(is.finite(err$err_out)),all(err$err_out>=0))
    saveRDS(err,file.path("pipeline",paste0("errors_",end,".rds")))
    original = readRDS(file.path(baseline,paste0("errors_",end,".rds")))
    if (!isTRUE(all.equal(err$err_out,original$err_out,tolerance = 1e-8)))
        warning("Learned error rates differ from the analysis checkpoint.")
    export(data.frame(substitution=rownames(err$err_out),err$err_out,check.names=FALSE),
           file.path("outputs/error_model",paste0("learned_rates_",end,".tsv")))
    export(data.frame(substitution=rownames(err$trans),err$trans,check.names=FALSE),
           file.path("outputs/error_model",paste0("training_transitions_",end,".tsv")))
    writeLines(picks,file.path("outputs/error_model",paste0("training_samples_",end,".txt")))
    pdf(file.path("outputs/error_model",paste0("error_model_",end,".pdf")),width=8,height=8)
    print(plotErrors(err,nominalQ=TRUE))
    dev.off()
}

# Infer each direction, merge, remove chimeras and export.
fq <- function(end) file.path(SRC, "filtered", paste0(samples, "_", end, ".fastq"))
t0 <- Sys.time()
if (stage %in% c("F", "R")) {
  err <- readRDS(file.path(SRC, paste0("errors_", stage, ".rds")))
  derep <- derepFastq(fq(stage), qualityType = "FastqQuality"); names(derep) <- samples
  dd <- dada(derep, err = err, pool = "pseudo", multithread = cores, verbose = FALSE)
  saveRDS(list(derep = derep, dada = dd), file.path(WORK, paste0("dada2_pseudo_", stage, ".rds")))
  cat("DADA2 pseudo-pool", stage, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
} else if (stage == "final") {
  f <- readRDS(file.path(WORK, "dada2_pseudo_F.rds")); r <- readRDS(file.path(WORK, "dada2_pseudo_R.rds"))
  mergers <- mergePairs(f$dada, f$derep, r$dada, r$derep, minOverlap = 12, maxMismatch = 0, trimOverhang = TRUE, verbose = FALSE)
  pre <- makeSequenceTable(mergers)
  saveRDS(pre, file.path(OUT, "merged_before_chimera.rds"), compress = "xz")
} else if (stage == "chimera") {
  pre <- readRDS(file.path(DATA, "dada2_pseudo/merged_before_chimera.rds"))
}

if (stage %in% c("final", "chimera")) {
  tab <- removeBimeraDenovo(pre, method = "consensus", multithread = cores, verbose = FALSE)
  seqs <- colnames(tab)
  ids <- vapply(seqs, function(s) paste0("ASV_", digest::digest(s, algo = "sha256", serialize = FALSE)), character(1), USE.NAMES = FALSE)
  stopifnot(identical(rownames(tab), samples), !anyDuplicated(ids))
  write.table(data.frame(ASV_ID = ids, t(tab), check.names = FALSE), file.path(OUT, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines(as.vector(rbind(paste0(">", ids), seqs)), file.path(OUT, "representatives.fasta"))
  write.table(data.frame(sample = samples, merged = rowSums(pre), nonchimera = rowSums(tab), ASVs = rowSums(tab > 0)),
              file.path(OUT, "read_tracking.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("FINAL", length(seqs), "ASVs;", sum(tab), "reads in", nrow(tab), "samples\n")
}

if (stage %in% c("final", "chimera")) {
  reference = read.delim(file.path(DATA, "dada2_pseudo/counts.tsv"), check.names = FALSE, row.names = 1)
  expect = as.matrix(reference[ids, samples, drop = FALSE])
  stopifnot(nrow(reference) == length(ids), setequal(rownames(reference), ids), all(t(tab) == expect))
  track = read.delim(file.path(DATA, "dada2_pseudo/read_tracking.tsv"))
  stopifnot(identical(track$sample, samples), all(rowSums(pre) == track$merged),
            all(rowSums(tab) == track$nonchimera), all(rowSums(tab > 0) == track$ASVs))
  cat("MATCH DADA2 counts, by sequence digest and sample\n")
}

# Read the MENAP exports and select the networks summarized in Table S15, sheet 3.
# Run by 01_NetworkSummary.R or directly from the project root.
if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
suppressPackageStartupMessages(library(data.table))
mena_data = "Bioinformatics/Networks/Data/MENA"
md = file.path(tempdir(), "MENA")
unzip(file.path(mena_data, "MENA_common_n14.zip"), exdir = md)
jobs = fread(file.path(mena_data, "Subset_status.tsv"), na.strings = "")
setorder(jobs, treatment, seed)
stopifnot(nrow(jobs) == 800L, !anyDuplicated(jobs[, .(treatment, seed)]),
          setequal(jobs$treatment, c("D3","D5","D6","D7")),
          all(jobs$status %in% c("done","dataset_error")),
          all(jobs[, identical(seed, seq_len(.N)), by = treatment]$V1))

# Count each submitted treatment and seed once. A failed fit has no network metrics.
jobs[, selected := status == "done" & cumsum(status == "done") <= 100L, by = treatment]
stopifnot(identical(jobs$selected, jobs$summarized))
counts = jobs[, .(submitted = .N, returned = sum(status == "done"),
                 failed = sum(status == "dataset_error"), summarized = sum(selected)), by = treatment]
submitted = setNames(counts$submitted, counts$treatment)
returned = setNames(counts$returned, counts$treatment)
print(counts)
stopifnot(all(counts$summarized == 100L), returned[["D7"]] == 119L,
          sum(counts$failed) == 381L, all(counts[treatment != "D7", failed] == 0L))
jobs[, file_id := sprintf("%s_seed%03d", treatment, seed)]
expected = paste0(jobs[selected == TRUE, file_id], ".txt")
for (folder in c("Global_Network_properties","Individual_nodes_centrality","Module_Separation")) {
    stopifnot(setequal(list.files(file.path(md, folder)), expected))
}
stopifnot(setequal(list.files(file.path(md, "inputs")),
                   paste0(jobs[selected == TRUE, file_id], "_OTUs.txt")))
extra = list.files(file.path(md, "additional_D7"))
stopifnot(setequal(extra, paste0(jobs[status == "done" & !selected, file_id], ".txt")),
          all(jobs[status == "done" & !selected, treatment] == "D7"))
read_global <- function(f) {
  l <- strsplit(readLines(f, warn = FALSE), "\t")
  v <- setNames(sapply(l, `[`, 2), sapply(l, `[`, 1))
  cut <- as.numeric(sub(".*\\(([0-9.]+)\\)\\s*$", "\\1", v[["Network Indexes"]]))
  c(cutoff = cut, nodes = as.numeric(v[["Total nodes"]]), links = as.numeric(v[["Total links"]]),
    avgK = as.numeric(v[["Average degree (avgK)"]]), avgCC = as.numeric(v[["Average clustering coefficient (avgCC)"]]),
    APD = as.numeric(v[["Average path distance (GD)"]]))
}
read_module <- function(f) {
  l <- readLines(f, n = 2, warn = FALSE)
  c(modules = as.numeric(sub("^#module:\\s*", "", l[1])), modularity = as.numeric(sub("^modularity:\\s*", "", l[2])))
}
gf <- list.files(file.path(md, "Global_Network_properties"), "^D[0-9]_seed[0-9]+\\.txt$")
cn <- rbindlist(lapply(gf, function(f) {
  g <- read_global(file.path(md, "Global_Network_properties", f)); m <- read_module(file.path(md, "Module_Separation", f))
  data.table(treatment = substr(f, 1, 2), seed = as.integer(sub("^D[0-9]_seed([0-9]+)\\.txt$", "\\1", f)), t(c(g, m)))
}))
# Compare the per-network table with the reports and the reported edges with node degrees.
for (f in extra) stopifnot(all(is.finite(read_global(file.path(md, "additional_D7", f)))))
setorder(cn, treatment, seed)
reference = fread(file.path(mena_data, "Network_metrics.tsv"))
setorder(reference, treatment, seed)
stopifnot(identical(names(cn), names(reference)), nrow(cn) == 400L, nrow(reference) == nrow(cn))
for (nm in names(cn)) stopifnot(all(cn[[nm]] == reference[[nm]]))
for (i in seq_len(nrow(cn))) {
    id = sprintf("%s_seed%03d", cn$treatment[i], cn$seed[i])
    f = paste0(id, ".txt")
    nodes = strsplit(readLines(file.path(md, "Individual_nodes_centrality", f), warn=FALSE)[-1], "\t")
    modules = strsplit(readLines(file.path(md, "Module_Separation", f), warn=FALSE)[-(1:3)], "\t")
    ids = vapply(nodes, `[`, character(1), 1L)
    degree = as.integer(vapply(nodes, `[`, character(1), 2L))
    member = vapply(modules, `[`, character(1), 2L)
    mat = readLines(file.path(md, "inputs", paste0(id,"_OTUs.txt")), warn=FALSE)
    sample_ids = strsplit(mat[1], "\t")[[1]][-1]
    stopifnot(length(ids)==cn$nodes[i], !anyDuplicated(ids), sum(degree)==2*cn$links[i],
              length(member)==length(ids), setequal(ids,member), length(sample_ids)==14L,
              identical(paste(sample_ids,collapse=","),jobs$samples[jobs$file_id==id]),
              length(mat)-1L==jobs$input_otus[jobs$file_id==id])
}
message("PASS MENA: 800 subsets, 419 returned, 400 summarized, 19 further global reports.")

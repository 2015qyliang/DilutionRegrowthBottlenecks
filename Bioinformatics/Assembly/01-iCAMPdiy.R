if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# coding: utf-8
##########################################################################
# Optional null-model fits, one task per R process. See README.md.
#   Rscript Bioinformatics/Assembly/01-iCAMPdiy.R plan
#   Rscript Bioinformatics/Assembly/01-iCAMPdiy.R prepare Random_1147_seed_001
#   Rscript Bioinformatics/Assembly/01-iCAMPdiy.R fit main
##########################################################################

args = commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Choose plan, prepare, fit or collect. See Bioinformatics/Assembly/README.md.")
IN = "Bioinformatics/Assembly/Data"
OUT = "results/_work/Assembly/Refit"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
group_levels = c("D0","D1","D3","D5","D6","D7")
sizes = seq(2197, 500, -150)
pool = expand.grid(Seed = 1:100, Size = sizes, Method = c("Random","Weight"),
                   stringsAsFactors = FALSE)
pool$Task = with(pool, sprintf("%s_%d_seed_%03d", Method, Size, Seed))
sampled = read.csv(file.path(IN, "CommonN_SampleSet.csv"))
common = unique(sampled$IterationID)
tasks = c("main", common, pool$Task)
stopifnot(length(tasks) == 2801, !anyDuplicated(tasks))

if (args[1] == "plan") {
  writeLines(tasks, file.path(OUT, "tasks.txt"))
  message(length(tasks), " task names written. No models fitted.")
  quit(save = "no")
}

if (args[1] == "collect") {
  get_rows = function(task) read.csv(file.path(OUT, task, "process.csv"))
  files = file.path(OUT, tasks, "process.csv")
  if (!all(file.exists(files))) stop("Missing fits: ", sum(!file.exists(files)))
  tab_common = do.call(rbind, lapply(common, get_rows))
  tab_pool = do.call(rbind, lapply(pool$Task, get_rows))
  stopifnot(nrow(tab_common) == 12000, nrow(tab_pool) == 14400)
  write.csv(tab_common, file.path(OUT, "CommonN_ProcessLong.csv"), row.names = FALSE)
  write.table(tab_pool, file.path(OUT, "runs_long.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
  quit(save = "no")
}

stopifnot(length(args) == 2, args[1] %in% c("prepare", "fit"), args[2] %in% tasks)
task = args[2]
work = file.path(OUT, task)
dir.create(work, recursive = TRUE, showWarnings = FALSE)
library(ape)
comm = t(read.delim("Bioinformatics/Data/OTUtable.txt", row.names = 1, check.names = FALSE))
treat = read.delim("Bioinformatics/Data/samplesGroup.txt", row.names = 1)
tree = read.tree("Bioinformatics/Diversity/Data/OTUFastTree.txt")
taxon = read.delim("Bioinformatics/Diversity/Data/OTUTax.txt", row.names = 1)
stopifnot(identical(rownames(comm), rownames(treat)), all(colnames(comm) %in% tree$tip.label))
is_common = task %in% common
is_pool = task %in% pool$Task

##########################################################################
# Pool reduction repeats the original draw, keeping every non-D0 sample.
if (is_pool) {
  job = pool[pool$Task == task, ]
  D0 = comm[treat$Group == "D0", ]
  D0 = D0[, colSums(D0) > 0]
  rest = comm[treat$Group != "D0", ]
  rest = rest[, colSums(rest) > 0]
  weights = NULL
  if (job$Method == "Weight") {
    weights = colMeans(sweep(D0, 1, rowSums(D0), FUN = "/"))
    weights = weights / sum(weights)
  }
  set.seed(job$Seed)
  keep = sample(colnames(D0), job$Size, replace = FALSE, prob = weights)
  otus = union(keep, colnames(rest))
  comm = comm[, otus]
  comm[treat$Group == "D0", setdiff(otus, keep)] = 0
  stopifnot(sum(colSums(comm[treat$Group == "D0", ]) > 0) == job$Size)
  taxon = taxon[otus, ]
  tree = read.tree(text = write.tree(keep.tip(tree, otus)))
}

# Use the actual common-n memberships. Rebuilding the random stream after
# each iCAMP call would change later subsets across R versions.
if (is_common) {
  source("Bioinformatics/Assembly/CommonN_bootstrap.R", local = TRUE, encoding = "UTF-8")
  selection = sampled[sampled$IterationID == task, ]
  comm = comm[selection$SampleID, ]
  comm = comm[, colSums(comm) > 0]
  treat = treat[selection$SampleID, , drop = FALSE]
  treat$Group = factor(treat$Group, levels = group_levels)
  stopifnot(all(treat$Group == selection$Group), all(table(treat$Group) == selection$N[1]))
}
if (args[1] == "prepare") {
  write.csv(data.frame(SampleID = rownames(comm), comm),
            file.path(work, "OTUtable.csv"), row.names = FALSE)
  message(nrow(comm), " samples, ", ncol(comm), " OTUs. No model fitted.")
  quit(save = "no")
}

##########################################################################
# Model parameters from the main and sensitivity scripts.
library(iCAMP)
if (file.exists(file.path(work, "process.csv"))) stop("Fit already present: ", task)
set.seed(20260604L + match(task, tasks))
nworker = as.integer(Sys.getenv("ICAMP_NWORKER", "2"))
memory.G = as.numeric(Sys.getenv("ICAMP_MEMORY_G", "16"))
rand.time = 100
prefix = if (is_common) task else "PD"
save.wd = tempfile("icamp_")
dir.create(save.wd)
pd.big = pdist.big(tree = tree, wd = save.wd, nworker = nworker, memory.G = memory.G)
icres = icamp.big(comm = comm,
                  pd.desc = pd.big$pd.file,
                  pd.spname = pd.big$tip.label,
                  pd.wd = pd.big$pd.wd,
                  rand = rand.time,
                  tree = tree,
                  prefix = prefix,
                  output.wd = save.wd,
                  nworker = nworker,
                  memory.G = memory.G,
                  unit.sum = rowSums(comm),
                  ds = 0.2, pd.cut = NA,
                  sp.check = TRUE,
                  phylo.rand.scale = "within.bin",
                  taxa.rand.scale = "across.all",
                  phylo.metric = "bMPD",
                  sig.index = 'Confidence',
                  bin.size.limit = 12,
                  rtree.save = FALSE,
                  detail.save = TRUE,
                  qp.save = FALSE,
                  detail.null = FALSE,
                  ignore.zero = TRUE,
                  correct.special = TRUE,
                  special.method = "depend",
                  ses.cut = 1.96, rc.cut = 0.95, conf.cut = 0.975,
                  omit.option = "no", meta.ab = NULL)

icamp.result = icres$CbMPDiCBraya
icboot = icamp.boot(icamp.result = icamp.result,
                    treat = treat,
                    rand.time = rand.time,
                    compare = TRUE,
                    silent = FALSE,
                    between.group = TRUE,
                    ST.estimation = TRUE)

# For common-n, the archived script extracted the bootstrap Mean column.
if (is_common) {
  process = common_n_process(icboot$summary, selection, task)
} else {
  icbin = icamp.bins(icamp.detail = icres$detail, treat = treat, clas = taxon,
                     silent = FALSE, boot = TRUE, rand.time = rand.time, between.group = TRUE)
  means = as.data.frame(icbin$Pt, stringsAsFactors = FALSE)
  means = means[means$Group %in% group_levels, c("Group", "HoS", "HeS", "DL", "HD", "DR")]
  means[, -1] = lapply(means[, -1], function(x) as.numeric(as.character(x)))
  stopifnot(nrow(means) == 6L, all(abs(rowSums(means[, -1]) - 1) < 1e-6))
  if (is_pool) {
    names(means)[1] = "treatment"
    process = data.frame(task = task, method = job$Method, pool_size = job$Size, seed = job$Seed,
                         means, deterministic = means$HoS + means$HeS)
  } else {
    process = means
    export = function(x, suffix) {
      write.csv(x, file.path(work, paste0("PD.", suffix, ".csv")), row.names = FALSE)
    }
    export(icbin$Ptuv, "ProcessImportance_EachTurnover")
    export(icbin$Ptk, "ProcessImportance_EachBin_EachGroup")
    export(icbin$BPtk, "BinContributeToProcess_EachGroup")
    export(data.frame(ID = rownames(icbin$Class.Bin), icbin$Class.Bin), "Taxon_Bin")
    export(icbin$Bin.TopClass, "Bin_TopTaxon")
  }
}
writeLines(capture.output(sessionInfo()), file.path(work, "sessionInfo.txt"))
write.csv(process, file.path(work, "process.csv"), row.names = FALSE)

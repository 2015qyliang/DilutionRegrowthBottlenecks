# Mean process contributions from a common-n iCAMP bootstrap summary.
# Sourced by 01-iCAMPdiy.R for new fits. Run directly to check the original CSV exports:
# Rscript --vanilla Bioinformatics/Assembly/CommonN_bootstrap.R path/to/iCAMP_equalized

common_n_process = function(summary_df, selection, task) {
  groups = c("D0","D1","D3","D5","D6","D7")
  processes = c("HoS","HeS","DL","HD","DR")
  keymap = c(HomogeneousSelection = "HoS", HeterogeneousSelection = "HeS",
             DispersalLimitation = "DL", HomogenizingDispersal = "HD",
             DriftandOthers = "DR", Drift = "DR")
  x = as.data.frame(summary_df, stringsAsFactors = FALSE)
  stopifnot(all(c("Group","Process","Mean") %in% names(x)))
  key = gsub("[^a-zA-Z]", "", as.character(x$Process))
  idx = key %in% names(keymap) & x$Group %in% groups
  process = data.frame(N = selection$N[1], Iteration = selection$Iteration[1], IterationID = task,
                       Group = as.character(x$Group[idx]), Process = unname(keymap[key[idx]]),
                       Contribution = as.numeric(as.character(x$Mean[idx])),
                       Source = "icamp.boot.summary", stringsAsFactors = FALSE)
  freq = table(factor(process$Group, levels = groups), factor(process$Process, levels = processes))
  if (!all(freq == 1L) || !all(is.finite(process$Contribution))) {
    stop(task, ": expected one finite bootstrap mean for each of six groups and five processes.")
  }
  process
}

if (sys.nframe() == 0L) {
  args = commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Supply the directory containing n8, n10, n12 and n14.")
  base = normalizePath(args[1], mustWork = TRUE)
  input = "Bioinformatics/Assembly/Data"
  out = "results/_work/Assembly/CommonN"
  meta = read.delim("Bioinformatics/Data/samplesGroup.txt", stringsAsFactors = FALSE)
  group_for = setNames(meta$Group,meta$SampleID)
  process_rows = sample_rows = list()
  for (n in c(8L,10L,12L,14L)) {
    for (i in seq_len(100L)) {
      task = sprintf("n%d_iter%03d",n,i)
      prefix = file.path(base,paste0("n",n),task,task)
      selection = read.csv(paste0(prefix,"_SampleSet.csv"), stringsAsFactors = FALSE)
      stopifnot(nrow(selection) == 6L*n, !anyDuplicated(selection$SampleID),
                all(selection$Group == group_for[selection$SampleID]),
                all(table(factor(selection$Group,levels=unique(meta$Group))) == n),
                all(selection$N == n), all(selection$Iteration == i), all(selection$IterationID == task))
      x = read.csv(paste0(prefix,"_BootSummary.csv"), stringsAsFactors = FALSE)
      estimates = common_n_process(x,selection,task)
      saved = read.csv(paste0(prefix,"_ProcessLong.csv"), stringsAsFactors = FALSE)
      if (!isTRUE(all.equal(estimates,saved,tolerance=1e-12,check.attributes=FALSE))) {
        stop(task, ": extracted means differ from the original ProcessLong table.")
      }
      process_rows[[length(process_rows)+1L]] = estimates
      sample_rows[[length(sample_rows)+1L]] = selection
    }
  }
  joined = list(CommonN_ProcessLong=do.call(rbind,process_rows), CommonN_SampleSet=do.call(rbind,sample_rows))
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  for (key in names(joined)) {
    name = paste0(key,".csv")
    ref = read.csv(file.path(input,name), stringsAsFactors = FALSE)
    tab = joined[[key]]
    if (!isTRUE(all.equal(tab,ref,tolerance=1e-12,check.attributes=FALSE))) {
      stop(name, ": combined data differ from the repository reference.")
    }
    write.csv(tab,file.path(out,name),row.names=FALSE)
    message("PASS ", name, " (", nrow(tab), " rows).")
  }
  message("PASS 400 common-n fits. Rebuilt inputs are in ", out)
}

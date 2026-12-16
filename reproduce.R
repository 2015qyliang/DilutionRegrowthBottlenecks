# Run from the repository root, or use the reproduce.R file in a figure or table folder.
# The shared pipelines run once per analysis even when two targets use the same data.
if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Start in the repository root.")
if (dir.exists(".R-library")) {
  existing = Sys.getenv("R_LIBS")
  libs = c(normalizePath(".R-library"), existing[nzchar(existing)])
  Sys.setenv(R_LIBS = paste(libs, collapse = .Platform$path.sep))
}

##############################################################################
modules = c("Study_design", "Founder_entry", "Diversity", "Assembly", "Networks", "Cultivation")
plan = do.call(rbind, lapply(modules, function(m) {
  path = file.path("Bioinformatics", m, "outputs.tsv")
  x = read.delim(path,quote="",fileEncoding="UTF-8",check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(identical(names(x),c("Target","File","Role","Content")))
  data.frame(Module = m, x)
}))
targets = c(paste0("Figure_",2:4),paste0("Supplementary_Fig_S",1:10),paste0("Table_S",1:17))
stopifnot(setequal(plan$Target,targets), !anyDuplicated(file.path(plan$Target,basename(plan$File))))
args = commandArgs(trailingOnly = TRUE)
if (exists("display_target",inherits=FALSE)) args = c(display_target,args)
if ("--list" %in% args) {
    for (t in targets) cat(t, "  ", paste(unique(plan$Module[plan$Target == t]),collapse=", "),"\n")
    quit(save="no",status=0)
}
if (length(args) && any(!args %in% c(targets,"Bioinformatics"))) stop("Unknown target. Use --list to see all figure and table folders.")
if (length(args)) plan = plan[plan$Target %in% args,]
dir.create("results", showWarnings=FALSE)
dir.create("results/_work", showWarnings=FALSE)
started = Sys.time()
jobs = c("Bioinformatics",modules[modules %in% plan$Module])
for (m in jobs) {
    script = if (m=="Bioinformatics") "Bioinformatics/reproduce.R" else file.path("Bioinformatics",m,"pipeline.R")
    log = file.path("results",paste0(m,".log"))
    message(format(Sys.time()),"  ",m," -> ",log)
    rc = system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",script),stdout=log,stderr=log)
    if (rc != 0L) {
        cat(tail(readLines(log,warn=FALSE),20),sep="\n")
        stop("Failure in ",m,". See ",log)
    }
    block = plan[plan$Module == m,]
    if (!nrow(block)) next
    for (j in seq_len(nrow(block))) {
        src = file.path("results","_work",m,block$File[j])
        dest = file.path("results",block$Target[j])
        dir.create(dest,recursive=TRUE,showWarnings=FALSE)
        if (!file.exists(src) || file.size(src)==0 || !file.copy(src,dest,overwrite=TRUE)) stop("Missing output: ",src)
    }
}
plan$Output = file.path("results",plan$Target,basename(plan$File))
write.table(plan, "results/outputs.tsv",sep="\t",row.names=FALSE,quote=FALSE)
writeLines(c(capture.output(sessionInfo()),paste("Pipelines",paste(jobs,collapse=", "))),"results/sessionInfo.txt")
message("PASS ",length(unique(plan$Target))," figure and table folders, ",nrow(plan)," file assignments. ",
        round(as.numeric(difftime(Sys.time(),started,units="mins")),2)," min.")

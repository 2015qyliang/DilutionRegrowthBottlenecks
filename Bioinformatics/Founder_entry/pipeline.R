if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
############################################################################
# Figure 2 and Supplementary Figure S1
# Run from the repository root with Rscript --vanilla Bioinformatics/Founder_entry/pipeline.R

args = commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--statistics", "--simulate", "--resample", "--align")))
redraw = "--simulate" %in% args
statistics = "--statistics" %in% args || redraw
resample = "--resample" %in% args
align = "--align" %in% args

IN = file.path("Bioinformatics", "Data")
MODULE = file.path("Bioinformatics", "Founder_entry")
DATA = file.path(MODULE, "Data")
OUT = file.path("results", "_work", "Founder_entry")
if (!file.exists(file.path(IN, "OTUtable.txt"))) stop("Run from the repository root.")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

pdf(NULL)
run = function(f, folder = MODULE) {
  message(folder, " / ", f)
  source(file.path(folder, f), encoding = "UTF-8")
}

run("01_SimulationSeven.R")
run("02_CentroidDistance.R")
run("03_EffectiveFounderNumber.R")
if (align) run("04_MatchRepresentatives.R")
run("05_FeatureSensitivity.R")
run("06_ReadShare.R")
run("Plot_read_shares.R", "Figure_2")
run("Plot_founder_entry.R", "Figure_2")
run("Plot_S1A.R", "Supplementary_Fig_S1")
if (resample) run("08_CommonN_Fate.R")
run("09_CommonN_Intersections.R")
if (resample) run("10_FigS1D_Intersections.R")
run("Plot_S1BCD.R", "Supplementary_Fig_S1")
run("12_CheckTables.R")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
invisible(dev.off())
message("Figure 2, Fig. S1 and supplementary table checks complete.")

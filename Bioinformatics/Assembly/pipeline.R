if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# coding: utf-8
##########################################################################
# Run once from the repository root: Rscript --vanilla Bioinformatics/Assembly/pipeline.R
# Use the recorded iCAMP outputs. FAPROTAX is recomputed from OTU counts.
##########################################################################

needed = c("data.table", "dplyr", "tidyr", "ggplot2", "ggsci", "ggrepel",
           "reshape2", "doBy", "stringr", "patchwork", "readxl", "microeco",
           "ape", "vegan")
missing_packages = setdiff(needed, rownames(installed.packages()))
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))

if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Run from the repository root.")
refitted = "--refitted" %in% commandArgs(trailingOnly = TRUE)
input = "Bioinformatics/Assembly/Data"
OUT = "results/_work/Assembly"
if (refitted) {
  fits = file.path(OUT, "Refit")
  OUT = file.path(fits, "Summaries")
  copies = c(file.path(input, "CommonN_SampleSet.csv"),
             file.path(fits, c("CommonN_ProcessLong.csv","runs_long.tsv")),
             file.path(fits, "main", c("PD.ProcessImportance_EachTurnover.csv",
                                       "PD.BinContributeToProcess_EachGroup.csv",
                                       "PD.ProcessImportance_EachBin_EachGroup.csv",
                                       "PD.Taxon_Bin.csv", "PD.Bin_TopTaxon.csv")))
  input = file.path(fits, "Data")
  dir.create(input, recursive = TRUE, showWarnings = FALSE)
  stopifnot(all(file.exists(copies)), all(file.copy(copies, input, overwrite = TRUE)))
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
run_module = function(files) {
  work = new.env(parent = globalenv())
  work$refitted = refitted
  work$IN = input
  work$OUT = OUT
  for (f in files) {
    message("Running ", f)
    sys.source(f, envir = work)
  }
}

suppressPackageStartupMessages({
  run_module(c("Bioinformatics/Assembly/02_ProcessFractions.R",
               "Table_S13/EffectSizes.R",
               "Figure_4/PDiCAMP.R",
               "Table_S14/Bin_statistics.R",
               "Bioinformatics/Assembly/03_AlternateAndCommonN.R",
               "Table_S13/PoolContrasts.R",
               "Bioinformatics/Assembly/04_PoolCurves.R",
               "Supplementary_Fig_S5/Sup_Fig_S5A.R",
               "Supplementary_Fig_S5/Sup_Fig_S5B.R",
               "Supplementary_Fig_S5/Sup_Fig_S5C.R"))
  if (!refitted) {
    run_module(c("Bioinformatics/Assembly/05_FAPROTAX.R",
                 "Supplementary_Fig_S6/Sup_Fig_S6.R"))
    run_module("Bioinformatics/Assembly/06_CheckTables.R")
  }
})
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
message("Outputs: ", OUT)

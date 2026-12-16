if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# Figure 3 and Supplementary Figs. S2-S4
# Rscript --vanilla Bioinformatics/Diversity/pipeline.R

args = commandArgs(trailingOnly = TRUE)
allowed = c("--check-only", "--resample", "--zeta", "--verify")
if(any(!args %in% allowed)) stop("Unknown option. See Bioinformatics/Diversity/README.md.")
quick = "--check-only" %in% args
recompute = "--resample" %in% args
rerun_zeta = "--zeta" %in% args
verify = "--verify" %in% args
if((quick || verify) && length(args) > 1) stop("Run --verify or --check-only separately.")

## 1. Check inputs and dependencies
root = normalizePath(".")
src = file.path(root, "Bioinformatics", "Diversity")
input = normalizePath("Bioinformatics/Data", mustWork = TRUE)
workbook = function(n) file.path(root, paste0("Table_S", n), paste0("Table_S", n, ".xlsx"))
stopifnot(all(file.exists(file.path(input, c("OTUtable.txt", "samplesGroup.txt")))),
          all(file.exists(file.path(src, "Data", c("OTUTax.txt", "OTUFastTree.txt")))),
          all(file.exists(workbook(7:12))))
needed = "readxl"
if(!quick && !verify) {
  needed = c(needed, "data.table", "dplyr", "tidyr", "ggplot2", "ragg",
             "tidyverse", "vegan", "ape", "microeco", "GUniFrac", "gridExtra",
             "ggsci", "pracma", "reshape2", "scales", "RColorBrewer", "iNEXT",
             "viridis", "patchwork")
  if(rerun_zeta) needed = c(needed, "zetadiv")
}
missing = setdiff(needed, rownames(installed.packages()))
if(length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))

out = file.path("results", "_work", "Diversity")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
setwd(out)
options(dplyr.summarise.inform = FALSE, warn = 1)
run_script = function(file) {
  message("Running ", file)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(123)
  suppressPackageStartupMessages(source(file.path(root, file), local = new.env(parent = globalenv()),
                                         encoding = "UTF-8", echo = FALSE))
}

## 2. Analyses, separate workspaces and independent RNG states
if(!quick && !verify) {
  run_script("Bioinformatics/Diversity/01_Prevalence.R")
  run_script("Bioinformatics/Diversity/02_Coverage.R")
  run_script("Bioinformatics/Diversity/03_HillNumbers.R")
  run_script("Bioinformatics/Diversity/04_IndexOfDispersion.R")
  run_script("Bioinformatics/Diversity/05_BinaryJaccard.R")
  run_script("Bioinformatics/Diversity/06_BrayCurtisCLR.R")
  run_script("Bioinformatics/Diversity/07_BetaPartition.R")
  run_script("Bioinformatics/Diversity/08_MacLawData.R")
  run_script("Bioinformatics/Diversity/09_MacLawPars.R")
  run_script("Figure_3/Figure3B_MacLaw.R")
  run_script("Bioinformatics/Diversity/10_MacLawTests.R")
  run_script("Bioinformatics/Diversity/11_MacLawResampling.R")
  run_script("Bioinformatics/Diversity/12_AlphaDiversity.R")
  if(rerun_zeta) {
    run_script("Bioinformatics/Diversity/13_ZetaDiversity.R")
    run_script("Bioinformatics/Diversity/14_ZetaCommonN.R")
  }
  run_script("Bioinformatics/Diversity/15_ZetaSummary.R")
  writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
}
## 3. Check results independently against the revised workbooks
run_script("Bioinformatics/Diversity/16_CheckTables.R")


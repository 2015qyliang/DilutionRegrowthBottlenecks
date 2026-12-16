if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# Potential association networks (Figs. S7, S8 and S10)
# Run from the repository root.
suppressPackageStartupMessages({
    library(data.table)
    library(readxl)
})
source("Bioinformatics/Networks/01_NetworkSummary.R", local = new.env(), encoding = "UTF-8")
source("Bioinformatics/Networks/02_Accumulation.R", local = new.env(), encoding = "UTF-8")


source("Table_S15/Check_metrics.R",encoding="UTF-8")
source("Bioinformatics/Networks/06_RandomNetworks.R", local = new.env(), encoding = "UTF-8")
source("Table_S16/Node_attributes.R",encoding="UTF-8")
source("Bioinformatics/Networks/03_Topology.R",encoding="UTF-8")
source("Supplementary_Fig_S7/Plot_S7A.R",encoding="UTF-8")
source("Supplementary_Fig_S10/Plot_S10A.R",encoding="UTF-8")

# Use fresh, isolated copies for the original node-removal code.
baseDir = normalizePath(".")
stability = file.path(out,"Stability")
dir.create(stability,showWarnings=FALSE,recursive=TRUE)
inputs = c("KnockRes","NetInfo","OTUtableRela.txt","RMT_value.txt","OTUTax.txt")
if ("--simulate" %in% commandArgs(trailingOnly=TRUE)) inputs = c(inputs,"KnockFns")
stopifnot(all(file.copy(file.path("Bioinformatics/Networks/Data",inputs),stability,recursive=TRUE,overwrite=TRUE)))
setwd(stability)
set.seed(618)
grDevices::pdf(NULL)
source(file.path(baseDir,"Bioinformatics/Networks/04_Stability.R"),encoding="UTF-8")
source(file.path(baseDir,"Supplementary_Fig_S10/Plot_S10CD.R"),encoding="UTF-8")
invisible(dev.off())
setwd(baseDir)
cat("PASS S7A, S8, S10A/C/D, S15 and S16.\n")

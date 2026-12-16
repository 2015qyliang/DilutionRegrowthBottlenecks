if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# Cultivation and node-to-isolate mapping, Fig. S9 and Table S17
# Run from the repository root with Rscript --vanilla Bioinformatics/Cultivation/pipeline.R
suppressPackageStartupMessages(library(readxl))
root = normalizePath(".")
out = "results/_work/Cultivation"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
file = file.path(root, "Table_S17/Table_S17.xlsx")
s17 = lapply(1:3, function(i) as.data.frame(read_excel(file, sheet = i, col_types = "text")))
dataPath = file.path(root, "Bioinformatics/Cultivation/Data")
stopifnot(file.copy(file.path(dataPath, "AllIsolatedStrainsTaxon.txt"), out, overwrite = TRUE))
setwd(out)
grDevices::pdf(NULL)
source(file.path(root, "Supplementary_Fig_S9/Plot_S9AC.R"), encoding = "UTF-8")
invisible(dev.off())
source(file.path(root,"Bioinformatics/Cultivation/01_NodeSelection.R"),encoding="UTF-8")
source(file.path(root,"Table_S17/Match_isolates.R"),encoding="UTF-8")

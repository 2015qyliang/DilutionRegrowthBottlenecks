# Rebuild Supplementary_Fig_S7 from its source pipeline(s).
display_target = "Supplementary_Fig_S7"
if (file.exists("../Bioinformatics/Data/OTUtable.txt") && !file.exists("Bioinformatics/Data/OTUtable.txt")) setwd("..")
if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Run from the root of the repository or from Supplementary_Fig_S7.")
source("reproduce.R",local=TRUE,encoding="UTF-8")

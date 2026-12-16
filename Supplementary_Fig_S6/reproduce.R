# Rebuild Supplementary_Fig_S6 from its source pipeline(s).
display_target = "Supplementary_Fig_S6"
if (file.exists("../Bioinformatics/Data/OTUtable.txt") && !file.exists("Bioinformatics/Data/OTUtable.txt")) setwd("..")
if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Run from the root of the repository or from Supplementary_Fig_S6.")
source("reproduce.R",local=TRUE,encoding="UTF-8")

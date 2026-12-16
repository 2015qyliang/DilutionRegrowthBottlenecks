# Rebuild Figure_3 from its source pipeline(s).
display_target = "Figure_3"
if (file.exists("../Bioinformatics/Data/OTUtable.txt") && !file.exists("Bioinformatics/Data/OTUtable.txt")) setwd("..")
if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Run from the root of the repository or from Figure_3.")
source("reproduce.R",local=TRUE,encoding="UTF-8")

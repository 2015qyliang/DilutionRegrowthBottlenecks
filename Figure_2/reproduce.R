# Rebuild Figure_2 from its source pipeline(s).
display_target = "Figure_2"
if (file.exists("../Bioinformatics/Data/OTUtable.txt") && !file.exists("Bioinformatics/Data/OTUtable.txt")) setwd("..")
if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Run from the root of the repository or from Figure_2.")
source("reproduce.R",local=TRUE,encoding="UTF-8")

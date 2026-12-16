# Rebuild Table_S14 from its source pipeline(s).
display_target = "Table_S14"
if (file.exists("../Bioinformatics/Data/OTUtable.txt") && !file.exists("Bioinformatics/Data/OTUtable.txt")) setwd("..")
if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Run from the root of the repository or from Table_S14.")
source("reproduce.R",local=TRUE,encoding="UTF-8")

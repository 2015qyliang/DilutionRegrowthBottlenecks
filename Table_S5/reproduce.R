# Rebuild Table_S5 from its source pipeline(s).
display_target = "Table_S5"
if (file.exists("../Bioinformatics/Data/OTUtable.txt") && !file.exists("Bioinformatics/Data/OTUtable.txt")) setwd("..")
if (!file.exists("Bioinformatics/Data/OTUtable.txt")) stop("Run from the root of the repository or from Table_S5.")
source("reproduce.R",local=TRUE,encoding="UTF-8")

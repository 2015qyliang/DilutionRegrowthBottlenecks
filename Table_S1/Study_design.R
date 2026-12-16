if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# Reconcile the six treatments with Table S1.
meta = read.delim("Bioinformatics/Data/samplesGroup.txt")
tab = readxl::read_excel("Table_S1/Table_S1.xlsx")
isolates = read.delim("Bioinformatics/Cultivation/Data/AllIsolatedStrainsTaxon.txt")
ids = tab[[1]]
stopifnot(length(ids) == 6L, all(table(meta$Group)[ids] == tab[[3]]),
          all(table(isolates$Group)[ids] == tab[[8]]),
          sum(tab[[3]]) == 148, sum(tab[[7]]) == 143, sum(tab[[8]]) == 3112)
dir.create("results/_work/Study_design", showWarnings = FALSE, recursive = TRUE)
write.table(data.frame(Treatment = ids, Sequenced = tab[[3]], Cultivated = tab[[7]], Isolates = tab[[8]]),
            "results/_work/Study_design/Study_design.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("PASS S1: 148 sequenced samples, 143 cultivated samples, 3112 isolates.\n")

# Fig. 3E. Partitioning binary Jaccard dissimilarity.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

# http://webspersoais.usc.es/export9/sites/persoais/persoais/andres.baselga/pdfs/Baselga-Orme2012.pdf
# https://github.com/pnnl/brislawn-2018-founders-species
# https://cran.r-project.org/web/packages/betapart/betapart.pdf
library(ggplot2)
library(ggsci)
library(grid)
library(viridis)
library(tidyverse)
library(reshape2)
library(vegan)

################################################

otuSampleDF = t(read.table(file.path(input, 'OTUtable.txt'), header = T,sep = '\t',row.names = 1))
otuSampleDF = as.matrix(otuSampleDF)
otuSampleDF[otuSampleDF != 0] = 1

## Binary Jaccard partition (Baselga, as in betapart::beta.pair).
## A is shared richness and B and C are unique richness in two samples.
A = tcrossprod(otuSampleDF)
B = rowSums(otuSampleDF) - A
C = t(B)
turnover = 2 * pmin(B, C) / (A + 2 * pmin(B, C))
total = (B + C) / (A + B + C)
beta = list(beta.jac = as.dist(total), beta.jtu = as.dist(turnover),
            beta.jne = as.dist(total - turnover))
stopifnot(isTRUE(all.equal(as.numeric(beta$beta.jac),
                           as.numeric(vegdist(otuSampleDF, method = "jaccard", binary = TRUE)))))
if(requireNamespace("betapart", quietly = TRUE)) {
  original = betapart::beta.pair(otuSampleDF, index.family = "jaccard")
  for(k in names(beta)) stopifnot(isTRUE(all.equal(as.numeric(original[[k]]), as.numeric(beta[[k]]))))
}
saveRDS(beta, 'Figure3E-betaPart.rds')


source(file.path(root, "Figure_3/Figure3E_BetaPartition.R"), local = TRUE, encoding = "UTF-8")

## 999 permutations per distance matrix
set.seed(123)
group = substr(rownames(otuSampleDF), 1, 2)
tests = lapply(beta, function(d) {
  fit = adonis2(d ~ group, permutations = 999)
  data.frame(R2 = fit$R2[1], pseudo_F = fit$F[1], P = fit$'Pr(>F)'[1])
})
stats = do.call(rbind, tests)
stats$Component = c("Total", "Turnover", "Nestedness")
write.csv(stats, "Figure3E_Adonis.csv", row.names = FALSE)

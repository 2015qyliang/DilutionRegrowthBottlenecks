# Fig. S3D-F. Full-sample Monte Carlo zeta curves.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

library(zetadiv)
library(tidyverse)

####################################################################

data.spec = as.matrix(t(read.table(file.path(input, 'OTUtable.txt'),
                                   header = T, sep = '\t', row.names = 1)))
data.spec[data.spec != 0] = 1
## The earlier full-sample script did not fix the Monte Carlo seed.
## Keep this seeded rerun separate from the archived plotting data.
set.seed(123)
groups = c("D0", "D1", "D3", "D5", "D6", "D7")
all_samples = lapply(groups, function(g) {
  d = as.data.frame(data.spec[startsWith(rownames(data.spec), g), colSums(data.spec) > 0])
  z = Zeta.decline.mc(d, xy = NULL, orders = seq_len(nrow(d)), sam = 1000,
                      confint.level = 0.95, rescale = TRUE, normalize = TRUE,
                      empty.row = "empty", plot = FALSE)
  data.frame(Group = g, Order = seq_along(z$zeta.val), Zeta = z$zeta.val,
             Ratio = c(z$ratio, NA), Exponential_AIC = z$aic$AIC[1],
             PowerLaw_AIC = z$aic$AIC[2])
})
dir.create("Zeta", showWarnings = FALSE)
write.csv(bind_rows(all_samples), "Zeta/Zeta_all_samples.csv", row.names = FALSE)

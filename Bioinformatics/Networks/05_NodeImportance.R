if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# coding: utf-8
##########################################################################
# Supplementary Methods S8. Variable importance across the six networks.
# Rscript --vanilla Bioinformatics/Networks/05_NodeImportance.R
# This diagnostic uses every node in each archived node-attribute table.
# Table S16 and Fig. S10D apply a separate module and betweenness filter.
##########################################################################
suppressPackageStartupMessages(library(randomForest))

data = "Bioinformatics/Networks/Data"
out = "results/_work/Networks"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
groups = c("D0", "D1", "D3", "D5", "D6", "D7")
fields = c("node.degree", "node.betw", "node.stress", "node.evcent", "Zi", "Pi")
ref = read.delim(file.path(data, "MeanDecreaseGini.tsv"), check.names = FALSE)
stopifnot(identical(names(ref), c("NetIndex", groups)), identical(ref$NetIndex, fields))
files = sort(list.files(file.path(data, "NetInfo"), pattern = "node_attribute[.]txt$",
                        full.names = TRUE))
stopifnot(identical(substr(basename(files), 1, 2), groups))

# The original script did not record an RNG state for these fits.
# Set a fixed seed for the rerun and retain the original Gini values separately.
set.seed(20261216L)
gini = data.frame(NetIndex = fields)
checks = list()
for (i in seq_along(groups)) {
    g = groups[i]
    nodes = read.delim(files[i])
    x = scale(nodes[, fields], center = TRUE, scale = TRUE)
    stopifnot(!anyDuplicated(nodes$id), all(is.finite(x)))
    # The original call supplied no response variable (unsupervised mode).
    fit = randomForest(x, mtry = 2, ntree = 5000, proximity = TRUE)
    stopifnot(identical(rownames(fit$importance), fields),
              "MeanDecreaseGini" %in% colnames(fit$importance))
    gini[[g]] = fit$importance[, "MeanDecreaseGini"]
    original = rank(-ref[[g]], ties.method = "min")
    rerun = rank(-gini[[g]], ties.method = "min")
    checks[[g]] = data.frame(Group = g, Nodes = nrow(x), Attribute = fields,
                             Archived_Gini = ref[[g]], Rerun_Gini = gini[[g]],
                             Archived_rank = original, Rerun_rank = rerun)
    stopifnot(identical(fields[order(original)[1:2]], c("node.stress", "node.betw")))
    message(g, " (", nrow(x), " nodes) rerun top two: ",
            paste(fields[order(rerun)[1:2]], collapse = ", "))
}
audit = do.call(rbind, checks)
write.table(gini, file.path(out, "MeanDecreaseGini_rerun.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(audit, file.path(out, "Node_importance_check.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
if (all((audit$Archived_rank <= 2) == (audit$Rerun_rank <= 2))) {
    message("PASS The two highest-ranked attributes agree in all six networks.")
} else {
    warning("At least one top-two set changed. Inspect Node_importance_check.tsv.")
}
message("R ", getRversion(), ", randomForest ", packageVersion("randomForest"))

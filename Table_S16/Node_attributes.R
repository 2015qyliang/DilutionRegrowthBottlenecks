# Network topology, node attributes and selection for family summaries.
data = "Bioinformatics/Networks/Data"
tax = fread(file.path(data, "OTUTax.txt"))
raw = fread(file.path(data, "Full_networks.tsv"), skip = 1, header = FALSE, colClasses = "character")
nodes = list()
groups = c("D0","D1","D3","D5","D6","D7")
affected = fread(file.path(data, "02-OTUtable.txt"))
metadata = fread("Bioinformatics/Data/samplesGroup.txt")
for (i in seq_along(groups)) {
    g = groups[i]
    files = list.files(file.path(data,"NetInfo"), pattern = paste0("^", g, " "), full.names = TRUE)
    nd = fread(files[grepl("node_attribute", files)])
    edges = fread(files[grepl("edge_attribute", files)])
    value = function(k) as.numeric(sub(" .*", "", raw[[i+2]][raw[[2]] == k][1]))
    stopifnot(nrow(nd) == value("Total nodes"), nrow(edges) == value("Total links"),
              sum(edges$type > 0) == value("Positive links"), sum(edges$type < 0) == value("Negative links"))
    nd[, Group := g]
    nd[, Module := paste0("M", No..module + 1)]
    nd[, Size := .N, by = Module]
    nd[, Role := ifelse(is.na(Zi) | is.na(Pi), NA_character_,
                 ifelse(Zi > 2.5, ifelse(Pi > 0.62, "Network hubs", "Module hubs"),
                                  ifelse(Pi > 0.62, "Connectors", "Peripherals")))]
    nd[, Selected := Size >= 5 & node.betw >= mean(node.betw[Size >= 5])]
    nodes[[g]] = nd
    # Compare the original network input to the six archived group tables.
    cols = metadata[Group == g, SampleID]
    mat = affected[, c("OTUID", cols), with = FALSE]
    mat = mat[rowSums(as.matrix(mat[, -1]) > 0) >= length(cols)/5]
    ref = fread(file.path("Bioinformatics/Networks/Inference/00-splitGP", paste0("04-", g, "_otusDF.txt")))
    stopifnot(isTRUE(all.equal(as.data.frame(mat), as.data.frame(ref), check.attributes = FALSE)))
}
nd = rbindlist(nodes)[Size >= 5]
nd = merge(nd, tax, by.x = "id", by.y = "OTUID", all.x = TRUE)
tab = read_excel("Table_S16/Table_S16.xlsx", 1, n_max = nrow(nd))
sel = read_excel("Table_S16/Table_S16.xlsx", 2, n_max = sum(nd$Selected))
key = paste(nd$Group, nd$id)
idx = match(paste(tab[[11]], tab[[1]]), key)
stopifnot(nrow(nd) == 1063, !anyNA(idx), !anyDuplicated(key), all(nd$Module[idx] == tab[[7]]))
for (j in c(2:6,8,9)) if (!compare(nd[[j]][idx], tab[[j]])) stop("Mismatch S16, column ", j)
stopifnot(compare(nd$Role[idx], tab[[10]]), sum(nd$Selected) == 283,
          setequal(key[nd$Selected], paste(sel[[1]], sel[[3]])))
fwrite(nd, file.path(out, "Node_attributes.tsv"), sep = "\t")
fwrite(nd[Selected == TRUE], file.path(out, "Large_modules.tsv"), sep = "\t")
cat("PASS S16: full network metrics, 1,063 large-module node records and 283 selected records.\n")

x = nd[Selected == TRUE]
idx = match(paste(sel[[1]],sel[[3]]),paste(x$Group,x$id))
for (nm in c("Module","Zi","Pi","Phylum","Class","Order","Family","Genus")) {
    if (!compare(x[[nm]][idx],sel[[nm]])) stop("Mismatch S16 selected nodes, column ", nm)
}

# Supplementary Methods S8. Rank all six attributes using the archived Gini scores.
# The separate forest analysis uses all nodes, before module and betweenness selection.
gini = read.delim("Bioinformatics/Networks/Data/MeanDecreaseGini.tsv", check.names = FALSE)
stopifnot(identical(names(gini), c("NetIndex", "D0", "D1", "D3", "D5", "D6", "D7")),
          nrow(gini) == 6L, !anyDuplicated(gini$NetIndex), all(is.finite(as.matrix(gini[,-1]))))
importance_table = do.call(rbind, lapply(names(gini)[-1], function(g) {
    ord = order(gini[[g]], decreasing = TRUE)
    stopifnot(identical(gini$NetIndex[ord[1:2]], c("node.stress", "node.betw")))
    data.frame(Group = g, Attribute = gini$NetIndex[ord], MeanDecreaseGini = gini[[g]][ord],
               Rank = seq_along(ord))
}))
write.table(importance_table, "results/_work/Networks/Node_importance.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)

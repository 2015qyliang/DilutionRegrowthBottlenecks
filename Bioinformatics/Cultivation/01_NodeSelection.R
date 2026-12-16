# Node selection used for the cultivation comparison.
# The same selected nodes are reconstructed independently by the Table S16 workflow.
input = file.path(root,"Bioinformatics/Networks/Data/Arc")
nc = read.delim(file.path(input, "03-filterNodes.txt"), stringsAsFactors=FALSE)
kept = read.delim(file.path(input, "03-subAllOtusCult.txt"), header=FALSE)
stopifnot(nrow(nc)==283, nrow(kept)==132, !anyDuplicated(kept$V1))

# 14-getFamilySummaryV9.R defines diversity within each treatment and module.
lineage = with(nc,paste(Phylum,Class,Order,Family,sep="--"))
nlevel = function(x) length(unique(x))
nc$nLineages = ave(seq_along(lineage),nc$Group,nc$No..module,FUN=function(i)nlevel(lineage[i]))
nc$nOTUs = ave(seq_along(lineage),nc$Group,nc$No..module,FUN=function(i)nlevel(nc$id[i]))
nc$Eligible = nc$nLineages >= 5 & nc$nOTUs >= 5
nc$ArchivedIsolate = kept$V2[match(nc$id,kept$V1)]

# Inferred from the archived result. Keep unmatched records and exclude hits outside the isolate set.
nc$Retained = nc$Eligible & (is.na(nc$ArchivedIsolate) | nc$ArchivedIsolate %in% allstrains$Strains)
stopifnot(sum(nc$Eligible)==217,sum(nc$Retained)==209)
write.table(nc, "S17_node_selection.tsv", sep="\t",row.names=FALSE,quote=FALSE)
k = nc[nc$Retained, ]
k = k[order(k$Group,k$No..module,k$id,method="radix"),]
matchTab = with(k,data.frame(OTU=id, Module=No..module, Group=Group,
                             Taxonomy=paste(Phylum,Family,sep="--")))

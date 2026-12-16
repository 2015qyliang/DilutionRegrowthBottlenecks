# Rebuild the metrics used by Fig. S7A and Fig. S10A.
# Based on 03-NetIndexSummary.R and 05-gridNetPlotColorModule.R.
suppressPackageStartupMessages(library(igraph))

##########################################################################
measurement = function(g) {
    prefix = file.path(data, "NetInfo", paste0(g, " "))
    paths = list.files(file.path(data, "NetInfo"), full.names = TRUE)
    paths = paths[startsWith(paths,prefix)]
    nodes = read.delim(paths[grepl("node_attribute",paths)])
    links = read.delim(paths[grepl("edge_attribute",paths)])
    net = graph_from_data_frame(links, vertices=nodes, directed=FALSE)
    check = data.frame(Group=g,OTUID=nodes$id,ArchivedDegree=nodes$node.degree,EdgeDegree=as.integer(degree(net)))
    check$Same = check$ArchivedDegree == check$EdgeDegree
    stopifnot(sum(check$EdgeDegree) == 2*nrow(links))
    cat(g,":",sum(!check$Same),"node degrees differ between the archived node list and edge list.\n")
    stats = data.frame(Group=g, Nodes=vcount(net), Links=ecount(net),
                       avgK=mean(degree(net)), avgCC=transitivity(net, type="average"),
                       Modularity=modularity(net,nodes$No..module+1),
                       Modules=length(unique(nodes$No..module)),
                       APD=mean_distance(net), Density=edge_density(net))
    list(net=net,stats=stats,check=check)
}
runs = lapply(groups,measurement)
names(runs) = groups
topology = do.call(rbind,lapply(runs,function(x) x$stats))
expected = t(as.matrix(ses_source[c(2,3,7,8,10,4,6,9),3:8]))
storage.mode(expected) = "numeric"
fwrite(do.call(rbind,lapply(runs,function(z) z$check)), file.path(out,"Degree_audit.tsv"),sep="\t")
print(topology)
print(expected)
stopifnot(all(abs(as.matrix(topology[,-1])-expected) <= 0.000501))
fwrite(topology,file.path(out,"Network_topology.tsv"),sep="\t")
cat("PASS topology from 6 node and edge sets, 8 metrics per network.\n")

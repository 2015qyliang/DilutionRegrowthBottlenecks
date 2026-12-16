# Fig. S7A. Fruchterman-Reingold layout with the published module assignments.
suppressPackageStartupMessages({library(ggsci); library(igraph)})
coord = list()
cairo_pdf(file.path(out,"S7A_networks.pdf"),width=11,height=2.65)
par(mfrow=c(1,6), mar=c(3.9,0.2,1.9,0.2),mgp=c(1,.2,0), xaxs="i",yaxs="i")
for (g in groups) {
    net = runs[[g]]$net
    z = runs[[g]]$stats
    modules = paste0("M", V(net)$No..module+1)
    large = names(which(table(modules) >= 5))
    cols = setNames(colorRampPalette(pal_nejm(alpha=0.75)(8))(length(large)),large)
    colour = cols[modules]
    colour[is.na(colour)] = "grey60"
    set.seed(618)
    xy = layout_with_fr(net)
    coord[[g]] = data.frame(Group=g,OTU=V(net)$name,Module=modules,
                             X=xy[,1],Y=xy[,2],Colour=unname(colour))
    plot(net, layout=xy, vertex.size=2.7, vertex.label=NA, vertex.frame.color=NA,
         vertex.color=colour,edge.width=.3,edge.color="#88888890",margin=0.07)
    mtext(g,3,line=.1,cex=1.1)
    mtext(sprintf("N = %d\nL = %d\nM = %.3f",z$Nodes,z$Links,z$Modularity),1,line=2.7,cex=.83)
}
invisible(dev.off())
fwrite(do.call(rbind,coord),file.path(out,"S7A_nodes.tsv"),sep="\t")

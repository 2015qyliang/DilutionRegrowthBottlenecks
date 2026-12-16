# Fig. S10A. Raw network metrics by dilution.
metrics = c("Nodes","Links","avgK","avgCC","Modularity")
cairo_pdf(file.path(out,"S10A_topology.pdf"),width=10,height=1.92)
par(mfrow=c(1,5),mar=c(2.2,3.8,.4,.4),oma=c(1.3,0,0,0),mgp=c(2.4,.62,0))
for (nm in metrics) {
    plot(seq_along(groups),topology[[nm]],xlab="",ylab=nm,type="o",xaxt="n",
         pch=16,cex=.85,col="#E98C13",lwd=1.2,cex.axis=.82)
    axis(1,at=seq_along(groups),labels=groups,las=2,cex.axis=.82)
}
mtext("Dilution treatment",1,outer=TRUE,line=.05,cex=1)
invisible(dev.off())

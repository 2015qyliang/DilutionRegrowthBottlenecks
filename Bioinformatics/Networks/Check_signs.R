# Check the archived inputs behind Table S15, sheets 4 and 5, from the project root.
# No FastSpar or SPIEC-EASI installation is required to check the fitted networks.
suppressPackageStartupMessages(library(data.table))
base = "Bioinformatics/Networks"
fast = file.path(base, "Data", "SparCC")
spiec = file.path(base, "Data", "SPIEC_EASI")
groups = c("D0","D1","D3","D5","D6","D7")
counts = setNames(lapply(groups, function(g) {
    as.matrix(read.delim(file.path(base,"Inference","00-splitGP",paste0("04-",g,"_otusDF.txt")),
                         row.names=1,check.names=FALSE))
}), groups)
sample_ids = lapply(counts, colnames)
variable = function(x) rowSums(x!=x[,1])>0
eligible = function(x, minimum) {
    rel = sweep(x,2,colSums(x),"/")
    keep = rowSums(x>0)>=max(minimum,ceiling(ncol(x)*0.20)) & rowMeans(rel)>=0.0001 &
           variable(x) & variable(rel)
    rownames(x)[keep]
}
check_samples = function(g, ids, n, sep) {
    x = strsplit(ids, sep, fixed=TRUE)[[1]]
    length(x)==n && !anyDuplicated(x) && all(x %in% sample_ids[[g]])
}

# For each partition, Q is the internal weight fraction minus the expected
# internal fraction from module strengths. Isolates contribute zero.
check_graph = function(edges, nodes, nt, nc, ne, pos, neg, mod, weighted) {
    stopifnot(nrow(nodes)==nt, !anyDuplicated(nodes$OTU_ID), nrow(edges)==ne,
              uniqueN(c(edges$source,edges$target))==nc,
              sum(edges$value>0)==pos, sum(edges$value<0)==neg, pos+neg==ne)
    if (!ne) return(is.na(mod))
    a = match(edges$source, nodes$OTU_ID)
    b = match(edges$target, nodes$OTU_ID)
    stopifnot(!anyNA(a), !anyNA(b), all(a!=b), !anyDuplicated(pmin(a,b)*nt+pmax(a,b)))
    ma = nodes$module[a]
    mb = nodes$module[b]
    stopifnot(!anyNA(ma), !anyNA(mb), all(ma>=0), all(mb>=0))
    w = if (weighted) abs(edges$value) else rep(1,ne)
    strength = rowsum(c(w,w),c(ma,mb),reorder=FALSE)
    q = sum(w[ma==mb])/sum(w) - sum((strength/(2*sum(w)))^2)
    is.finite(mod) && abs(q-mod)<1e-10
}

## SparCC. The rho and p columns in the frequency files describe full samples.
sf = fread(file.path(fast,"network_metrics_prevalence_rho.tsv"))
sm = fread(file.path(fast,"modules.tsv"))
sr = fread(file.path(fast,"stability_common_n_replicates.tsv"))
ss = fread(file.path(fast,"stability_common_n.tsv"))
cuts = c(0.5,0.6,0.7,0.8)
stopifnot(nrow(sf)==24, nrow(ss)==24, nrow(sr)==1608, all(sf$null_reps==1000),
          all(sf$edge_test=="p"), all(sf$edge_test_cutoff==0.001),
          all(c(sf$prevalence_cutoff,sr$prevalence_cutoff,ss$prevalence_cutoff)==0.2),
          all(c(ss$common_n,sr$common_n)==14), all(sr$n_edges==sr$n_positive_edges+sr$n_negative_edges))
for (g in groups) {
    f = file.path(fast, "Edges", paste0(g,".csv.gz"))
    pool = read.csv(gzfile(f),stringsAsFactors=FALSE)
    pool$value = pool$rho
    reps = if (length(sample_ids[[g]])==14) 1L else 100L
    stopifnot(all(pool$common_n==14), all(abs(pool$rho)>=0.5),
              uniqueN(sr[group==g, .(replicate,samples)])==reps)
    kept = eligible(counts[[g]],5)
    tested = function(x) sum(variable(counts[[g]][kept,strsplit(x,",",fixed=TRUE)[[1]],drop=FALSE]))
    for (rc in cuts) {
        s = sf[group==g & rho_cutoff==rc]
        n = sm[group==g & rho_cutoff==rc]
        r = sr[group==g & rho_cutoff==rc]
        z = ss[group==g & rho_cutoff==rc]
        mag = pool[abs(pool$rho)>=rc, ]
        e = mag[mag$p<=0.001, ]
        stopifnot(nrow(s)==1, nrow(z)==1, s$n_samples==length(sample_ids[[g]]),
                  check_graph(e,n,s$n_tested_otus,s$n_connected_otus,s$n_edges,
                              s$n_positive_edges,s$n_negative_edges,s$modularity,TRUE),
                  nrow(r)==reps, identical(sort(r$replicate),seq_len(reps)-1L),
                  all(vapply(r$samples,function(x) check_samples(g,x,14,","),logical(1))),
                  z$n_subsets==reps, setequal(kept,n$OTU_ID),
                  all(vapply(r$samples,tested,numeric(1))==r$n_tested_otus),
                  abs(mean(r$n_edges)-z$n_edges_mean)<1e-9,
                  abs(mean(r$n_connected_otus)-z$n_connected_otus_mean)<1e-9,
                  abs(mean(r$n_positive_edges)-z$n_positive_edges_mean)<1e-9,
                  abs(mean(r$n_negative_edges)-z$n_negative_edges_mean)<1e-9)
        if (reps==1L) stopifnot(nrow(mag)==r$n_edges, sum(mag$rho<0)==r$n_negative_edges,
                                uniqueN(c(mag$source,mag$target))==r$n_connected_otus)
    }
}
message("PASS SparCC: 24 full networks, 402 sets of 14 samples, 1,608 threshold records.")

## SPIEC-EASI. Use the original pulsar instability scale, MB signs and unweighted Q.
tasks = fread(file.path(spiec,"task_manifest.tsv"))
paths = fread(file.path(spiec,"stars_path.tsv"))
ed = fread(file.path(spiec,"edges.tsv"))
nd = fread(file.path(spiec,"modules.tsv"))
ef = fread(file.path(spiec,"01_full_sample_network_metrics.tsv"))
er = fread(file.path(spiec,"04_common_n_replicate_metrics.tsv"))
stopifnot(nrow(ef)==18, nrow(er)==366, nrow(tasks)==128, !anyDuplicated(tasks$task_id),
          nrow(paths)==6400, nrow(ed)==44517, nrow(nd)==47178, all(er$n_samples==14),
          all(ef$analysis=="full_sample"), all(er$analysis=="common_n"),
          all(ed$sign==ifelse(ed$beta>0,"positive","negative")), all(ed$beta!=0),
          all(ef$prevalence==0.2), all(er$prevalence==0.2), sum(er$n_edges==0)==17)
ed[,value:=beta]
fit = merge(rbind(ef,er),tasks,by=c("analysis","group","rep","prevalence"))
stopifnot(nrow(fit)==384, all(fit$n_samples==fit$n_target), all(fit$ambiguous_edges==0),
          all(fit$required_detected==ceiling(0.2*fit$n_samples)),
          !anyDuplicated(fit[,.(task_id,thresh)]), all(fit$thresh %in% c(0.01,0.025,0.05)))
for (g in groups) {
    count = if (length(sample_ids[[g]])==14) 1L else 30L
    stopifnot(nrow(ef[group==g])==3, nrow(er[group==g])==3*count)
}
for (tid in tasks$task_id) {
    task = tasks[task_id==tid]
    path = paths[task_id==tid][order(index)]
    stopifnot(check_samples(task$group,task$samples,task$n_target,";"),
              identical(path$index,1:50), nrow(fit[task_id==tid])==3)
    ids = strsplit(task$samples,";",fixed=TRUE)[[1]]
    kept = eligible(counts[[task$group]][,ids,drop=FALSE],1)
    for (th in c(0.01,0.025,0.05)) {
        s = fit[task_id==tid & thresh==th]
        first = which(path$instability>=th)
        k = if(length(first)) max(1L,first[1]-1L) else nrow(path)
        stopifnot(setequal(kept,nd[task_id==tid & thresh==th,OTU_ID]),
                  s$selected_index==k, abs(path$lambda[k]-s$selected_lambda)<1e-10,
                  abs(path$instability[k]-s$selected_instability)<1e-10,
                  s$threshold_crossed==(length(first)>0),
                  check_graph(ed[task_id==tid & thresh==th],nd[task_id==tid & thresh==th],
                              s$retained_otus,s$nodes_with_edges,s$n_edges,s$positive_edges,
                              s$negative_edges,s$louvain_modularity,FALSE))
    }
}
message("PASS SPIEC-EASI: 128 StARS paths, 18 full and 366 common-size networks, 17 without edges.")

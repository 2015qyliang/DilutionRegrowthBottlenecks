if (dir.exists(".R-library")) .libPaths(c(normalizePath(".R-library"), .libPaths()))
# coding: utf-8
##########################################################################
# Table S15, sheets 1 and 2. Compare the archived random networks with
# the published null summaries and standardized effect sizes (SES).
# Run from the repository root:
# Rscript --vanilla Bioinformatics/Networks/06_RandomNetworks.R
# Optional: --simulate regenerates all four metrics from the recorded seeds.
##########################################################################
suppressPackageStartupMessages(library(readxl))
args = if (sys.nframe() == 0L) commandArgs(trailingOnly = TRUE) else character()
stopifnot(length(args) <= 1, all(args %in% "--simulate"))
data = "Bioinformatics/Networks/Data"
out = "results/_work/Networks"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
group = c("D0", "D1", "D3", "D5", "D6", "D7")
fields = c("APD", "avgCC", "modularity", "nestedness")
labels = c("Average path distance (APD)", "Average clustering coefficient (avgCC)",
           "Modularity", "Nestedness")
source_file = read.delim(file.path(data, "Full_networks.tsv"), colClasses = "character",
                         fileEncoding = "UTF-8", check.names = FALSE)
workbook = "Table_S15/Table_S15.xlsx"
sheet1 = read_excel(workbook, 1, col_types = "text", n_max = 20, .name_repair = "minimal")
sheet2 = read_excel(workbook, 2, n_max = 24)
stopifnot(identical(names(source_file)[3:8], group), identical(names(sheet1)[3:8], group),
          nrow(sheet2) == 24, ncol(sheet2) == 6)
metric = source_file[[2]]
observed = match(labels, metric)
random = which(metric %in% labels & seq_along(metric) > max(observed))
stopifnot(identical(metric[random], labels))
adjacent_overlap = function(net) {
    a = igraph::as_adjacency_matrix(net, sparse = FALSE)
    d = rowSums(a)
    end = length(d)
    shared = sum(a[-1, ] * a[-end, ])
    possible = sum(pmin(d[-1], d[-end]))
    shared / possible
}
# Measure each empirical network using the archived vertex order and module labels.
empirical = function(g) {
    folder = file.path(data, "NetInfo")
    one = function(suffix) {
        paths = list.files(folder, pattern = paste0("^", g, " .*", suffix, "_attribute[.]txt$"),
                           full.names = TRUE)
        stopifnot(length(paths) == 1L)
        read.delim(paths)
    }
    nodes = one("node")
    graph = igraph::graph_from_data_frame(one("edge"), directed = FALSE, vertices = nodes)
    c(igraph::mean_distance(graph), igraph::transitivity(graph, type = "average"),
      igraph::modularity(graph, nodes$No..module + 1), adjacent_overlap(graph))
}
records = list()
inputs = list()
for (g in group) {
    d = read.delim(file.path(data, "Random_networks", paste0(g, ".tsv")))
    stopifnot(nrow(d) == 1000, setequal(names(d), fields), all(is.finite(as.matrix(d))))
    inputs[[g]] = d
    obs = as.numeric(source_file[[g]][observed])
    stopifnot(all(obs == as.numeric(sheet1[[g]][observed])))
    raw = empirical(g)
    stopifnot(all(round(raw, 3) == obs))
    mu = colMeans(d[, fields])
    sigma = sapply(d[, fields], sd)
    # Sheet 2 used the means and sample SDs printed to three decimal places
    # in sheet 1. Keep the unrounded moments in separate columns for checks.
    m = round(mu, 3)
    s = round(sigma, 3)
    cells = paste(m, "\u00b1", s)
    stopifnot(all(s > 0), identical(cells, source_file[[g]][random]),
              identical(cells, sheet1[[g]][random]))
    ses = round((obs - m) / s, 2)
    ix = match(labels, ifelse(sheet2[[2]] == g, sheet2[[1]], NA_character_))
    stopifnot(!anyNA(ix), all(abs(as.matrix(sheet2[ix, 3:6]) - cbind(obs,m,s,ses)) < 1e-8))
    records[[g]] = data.frame(Group = g, Metric = labels, N_networks = nrow(d),
                              Observed = obs, Mean = mu, SD = sigma, Table_mean = m,
                              Table_SD = s, Table_SES = ses,
                              SES_unrounded_null = (obs - mu) / sigma,
                              Observed_unrounded = raw, SES_unrounded = (raw - mu) / sigma)
}
write.table(do.call(rbind, records), file.path(out, "Random_networks_check.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("PASS 6,000 archived random networks. All 24 means, SDs and SES match Table S15.")

##########################################################################
# Optional historical simulations. Each row corresponds to one seed.
# The archived omnivor nestedness statistic compares adjacent rows in
# the adjacency matrix. Preserve vertex order when reproducing it.
# Method: https://rdrr.io/github/clementviolet/omnivor/src/R/nestedness.R
if (length(args)) {
    suppressPackageStartupMessages(library(igraph))
    reruns = list()
    for (g in group) {
        v = as.integer(source_file[[g]][match("Total nodes", metric)])
        e = as.integer(source_file[[g]][match("Total links", metric)])
        one = function(i) {
            set.seed(i)
            net = sample_gnm(n = v, m = e)
            fit = c(modularity = modularity(net, membership(cluster_fast_greedy(net))),
                    avgCC = transitivity(net, type = "average"), APD = mean_distance(net),
                    nestedness = adjacent_overlap(net))
            fit
        }
        run = t(vapply(1:1000, one, numeric(4L)))
        original = as.matrix(inputs[[g]][, colnames(run)])
        delta = abs(run - original)
        stopifnot(all(is.finite(delta)))
        reruns[[g]] = data.frame(Group = g, Seed = 1:1000, run,
                                 Max_absolute_difference = apply(delta, 1, max))
        message(g, " maximum differences: ",
                paste(colnames(run), signif(apply(delta, 2, max), 4), collapse = ", "))
    }
    result = do.call(rbind, reruns)
    name = "Random_networks_all_metrics.tsv"
    write.table(result, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
    if (any(result$Max_absolute_difference > 1e-8)) {
        warning("Regenerated networks differ from archived values. Check package versions.")
    } else {
        message("PASS ", nrow(result), " networks, ", ncol(run), " metrics per network.")
    }
    message("R ", getRversion(), ", igraph ", packageVersion("igraph"))
}

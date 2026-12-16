## Table S15. Potential association networks
## Builds the TSVs for the new sheets of Table S15 from the archived network outputs, which are only read:
##   TableS15_sheet2_SES_vs_random.tsv      MENA full-sample networks against their 1,000 random networks (Table S15, sheet 1)
##   TableS15_sheet3_MENA_common_n14.tsv    MENA networks from 14-sample subsets (D3-D7); D0 and D1 have 14 samples
##   TableS15_sheet4_sign_full_sample.tsv   edge signs: MENA vs SparCC (FastSpar) vs SPIEC-EASI (MB, StARS), all samples
##   TableS15_sheet5_sign_common_n14.tsv    SparCC and SPIEC-EASI networks from 14-sample subsets
## From project root: Rscript --vanilla Bioinformatics/Networks/01_NetworkSummary.R
suppressPackageStartupMessages({ library(data.table) })
NW = "Bioinformatics/Networks/Data"
OUT = "results/_work/Networks"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
TR  <- c("D0", "D1", "D3", "D5", "D6", "D7")
NS  <- c(D0 = 14, D1 = 14, D3 = 20, D5 = 20, D6 = 40, D7 = 40)
q   <- function(v, p) unname(quantile(v, p, na.rm = TRUE, type = 7))
wr  <- function(d, f) { fwrite(d, file.path(OUT, f), sep = "\t", na = ""); cat("written:", f, nrow(d), "rows\n") }

## ---------------------------------------------------------------- 1. Table S15 sheet 1
x = as.matrix(read.delim(file.path(NW, "Full_networks.tsv"), header = FALSE,
                         colClasses = "character", fileEncoding = "UTF-8", check.names = FALSE))
hd <- which(x == "Indexs", arr.ind = TRUE); stopifnot(nrow(hd) == 1)
lab_col <- hd[1, "col"]; hdr_row <- hd[1, "row"]
tcol <- setNames(match(TR, x[hdr_row, ]), TR); stopifnot(!anyNA(tcol))
rand_row <- which(x[, 1] == "Random networks" | x[, lab_col] == "Random networks"); stopifnot(length(rand_row) == 1)
row_of <- function(label, random = FALSE) {
  r <- which(x[, lab_col] == label); r <- if (random) r[r >= rand_row] else r[r < rand_row]  # label row = first random row
  stopifnot(length(r) == 1); r
}
num1 <- function(s) as.numeric(sub("^\\s*([-0-9.eE]+).*$", "\\1", s))          # "1135 (54.3%)" -> 1135
emp <- function(label) sapply(TR, function(t) num1(x[row_of(label), tcol[t]]))
rnd <- function(label) {
  s <- sapply(TR, function(t) x[row_of(label, TRUE), tcol[t]])
  m <- regmatches(s, regexec("^\\s*([-0-9.]+)\\s*\u00b1\\s*([-0-9.]+)\\s*$", s))
  stopifnot(all(lengths(m) == 3))
  list(mean = as.numeric(sapply(m, `[`, 2)), sd = as.numeric(sapply(m, `[`, 3)))
}
metrics <- c("Average path distance (APD)", "Average clustering coefficient (avgCC)", "Modularity", "Nestedness")
ses <- rbindlist(lapply(metrics, function(mt) {
  o <- emp(mt); r <- rnd(mt)
  data.table(Metric = mt, `Dilution treatment` = TR, `Observed network` = o, `Random networks, mean` = r$mean,
             `Random networks, SD` = r$sd, `SES (observed - mean) / SD` = round((o - r$mean) / r$sd, 2))
}))
wr(ses, "TableS15_sheet2_SES_vs_random.tsv")
full <- data.table(treatment = TR, nodes = emp("Total nodes"), links = emp("Total links"), avgK = emp("Average degree (avgK)"),
                   avgCC = emp("Average clustering coefficient (avgCC)"), APD = emp("Average path distance (APD)"),
                   modules = emp("Modules"), modularity = emp("Modularity"),
                   positive = emp("Positive links"), negative = emp("Negative links"))
full[, cutoff := sapply(TR, function(t) num1(x[row_of("Cut-off of network construction"), tcol[t]]))]
stopifnot(all(full$positive + full$negative == full$links))

## ---------------------------------------------------------------- 2. MENA common n = 14
source("Bioinformatics/Networks/Check_MENA.R", local = TRUE, encoding = "UTF-8")
mvars <- c(nodes = "Nodes", links = "Links", avgK = "Average degree (avgK)", avgCC = "Average clustering coefficient (avgCC)",
           APD = "Average path distance (APD)", modules = "Modules", modularity = "Modularity", cutoff = "RMT similarity threshold")
mdig  <- c(nodes = 1, links = 1, avgK = 2, avgCC = 3, APD = 3, modules = 1, modularity = 3, cutoff = 3)   # display rounding
mena_cn <- rbindlist(lapply(TR, function(t) rbindlist(lapply(names(mvars), function(v) {
  if (t %in% c("D0", "D1"))
    data.table(`Dilution treatment` = t, `Samples in treatment` = NS[[t]], `Subsets of 14 samples submitted` = NA_integer_,
               `Networks returned` = NA_integer_, `Networks summarized` = 1L, Metric = mvars[[v]],
               Median = full[treatment == t][[v]], `2.5% quantile` = NA_real_, `97.5% quantile` = NA_real_)
  else {
    vv <- cn[treatment == t][[v]]
    data.table(`Dilution treatment` = t, `Samples in treatment` = NS[[t]], `Subsets of 14 samples submitted` = submitted[[t]],
               `Networks returned` = returned[[t]], `Networks summarized` = length(vv), Metric = mvars[[v]],
               Median = round(q(vv, 0.5), mdig[[v]]), `2.5% quantile` = round(q(vv, 0.025), mdig[[v]]),
               `97.5% quantile` = round(q(vv, 0.975), mdig[[v]]))
  }
}))))
wr(mena_cn, "TableS15_sheet3_MENA_common_n14.tsv")

## ---------------------------------------------------------------- 3. edge signs, all samples
spPath = Sys.getenv("FASTSPAR_SUMMARY", file.path(NW, "SparCC"))
sePath = Sys.getenv("SPIEC_SUMMARY", file.path(NW, "SPIEC_EASI"))
if (!nzchar(Sys.getenv("FASTSPAR_SUMMARY")) && !nzchar(Sys.getenv("SPIEC_SUMMARY"))) {
    source("Bioinformatics/Networks/Check_signs.R", local = new.env(), encoding = "UTF-8")
}
sp <- fread(file.path(spPath, "network_metrics_prevalence_rho.tsv"))
sp <- sp[prevalence_cutoff == 0.2 & edge_test == "p" & abs(edge_test_cutoff - 0.001) < 1e-12]
stopifnot(nrow(sp) == 24, setequal(sp$group, TR))
se <- fread(file.path(sePath, "01_full_sample_network_metrics.tsv"))
se <- se[analysis == "full_sample" & abs(prevalence - 0.2) < 1e-12]
stopifnot(nrow(se) == 18, all(se$ambiguous_edges == 0))
cat("SPIEC-EASI full sample, threshold not crossed (provisional networks):",
    paste(se[threshold_crossed != TRUE, paste(group, thresh)], collapse = ", "), "\n")
sign_full <- rbind(
  full[, .(Method = "MENA (Pearson correlation, RMT threshold, iDIRECT)", `Edge selection` = sprintf("RMT threshold %.2f", cutoff),
           `Dilution treatment` = treatment, Samples = NS[treatment], `OTUs tested` = NA_real_, Nodes = nodes, Edges = links,
           `Positive edges` = positive, `Negative edges` = negative, Modularity = modularity)],
  sp[order(rho_cutoff, match(group, TR)), .(Method = "SparCC (FastSpar)", `Edge selection` = sprintf("|rho| >= %.1f, P <= 0.001", rho_cutoff),
         `Dilution treatment` = group, Samples = n_samples, `OTUs tested` = n_tested_otus, Nodes = n_connected_otus, Edges = n_edges,
         `Positive edges` = n_positive_edges, `Negative edges` = n_negative_edges, Modularity = round(modularity, 3))],
  se[order(thresh, match(group, TR)), .(Method = "SPIEC-EASI (MB, StARS)", `Edge selection` = sprintf("StARS threshold %s", thresh),
         `Dilution treatment` = group, Samples = n_samples, `OTUs tested` = retained_otus, Nodes = nodes_with_edges, Edges = n_edges,
         `Positive edges` = positive_edges, `Negative edges` = negative_edges, Modularity = round(louvain_modularity, 3))])
stopifnot(all(sign_full$`Positive edges` + sign_full$`Negative edges` == sign_full$Edges))
sign_full[, `Negative edges (%)` := round(100 * `Negative edges` / Edges, 1)]
setcolorder(sign_full, c(setdiff(names(sign_full), c("Negative edges (%)", "Modularity")), "Negative edges (%)", "Modularity"))
wr(sign_full, "TableS15_sheet4_sign_full_sample.tsv")

## ---------------------------------------------------------------- 4. edge signs, common n = 14
spr <- fread(file.path(spPath, "stability_common_n_replicates.tsv"))
spr <- spr[prevalence_cutoff == 0.2 & common_n == 14]
sps <- fread(file.path(spPath, "stability_common_n.tsv"))
sps <- sps[prevalence_cutoff == 0.2 & common_n == 14]
ser <- fread(file.path(sePath, "04_common_n_replicate_metrics.tsv"))
ser <- ser[analysis == "common_n" & n_samples == 14 & abs(prevalence - 0.2) < 1e-12]
cat("SparCC common-n replicates per group:", paste(spr[rho_cutoff == 0.6, .N, by = group][, paste(group, N)], collapse = ", "), "\n")
cat("SPIEC-EASI common-n replicates per group:", paste(ser[abs(thresh - 0.025) < 1e-12, .N, by = group][, paste(group, N)], collapse = ", "), "\n")
summ <- function(method, sel, t, nsub, edges, neg, nodes, mod) {
  ok <- edges > 0
  if (nsub == 1) q <- function(v, p) if (p == 0.5) unname(median(v)) else NA_real_   # one network: no range
  data.table(Method = method, `Edge selection` = sel, `Dilution treatment` = t, `Samples in treatment` = NS[[t]],
             `Networks (14 samples each)` = nsub, `Networks with no edge` = sum(!ok),
             `Nodes, median` = round(q(nodes, 0.5), 1), `Edges, median` = round(q(edges, 0.5), 1),
             `Edges, 2.5% quantile` = round(q(edges, 0.025), 1), `Edges, 97.5% quantile` = round(q(edges, 0.975), 1),
             `Negative edges (%), median` = round(100 * q(neg[ok] / edges[ok], 0.5), 1),
             `Negative edges (%), 2.5% quantile` = round(100 * q(neg[ok] / edges[ok], 0.025), 1),
             `Negative edges (%), 97.5% quantile` = round(100 * q(neg[ok] / edges[ok], 0.975), 1),
             `Modularity, median` = if (is.null(mod)) NA_real_ else round(q(mod, 0.5), 3))
}
sign_cn <- rbind(
  rbindlist(lapply(c(0.5, 0.6, 0.7, 0.8), function(rc) rbindlist(lapply(TR, function(t) {
    d <- spr[group == t & abs(rho_cutoff - rc) < 1e-12]
    if (nrow(d) == 0) {                                   # 14 samples: the full-sample |rho|-only network
      s <- sps[group == t & abs(rho_cutoff - rc) < 1e-12]; stopifnot(nrow(s) == 1, isTRUE(s$is_full_sample))
      summ("SparCC (FastSpar)", sprintf("|rho| >= %.1f (no significance filter)", rc), t, 1L, s$n_edges_mean,
           s$n_negative_edges_mean, s$n_connected_otus_mean, NULL)
    } else summ("SparCC (FastSpar)", sprintf("|rho| >= %.1f (no significance filter)", rc), t, nrow(d), d$n_edges,
                d$n_negative_edges, d$n_connected_otus, NULL)
  })))),
  rbindlist(lapply(c(0.01, 0.025, 0.05), function(th) rbindlist(lapply(TR, function(t) {
    d <- ser[group == t & abs(thresh - th) < 1e-12]
    if (nrow(d) == 0) d <- se[group == t & abs(thresh - th) < 1e-12]   # 14 samples: the full-sample network
    summ("SPIEC-EASI (MB, StARS)", sprintf("StARS threshold %s", th), t, nrow(d), d$n_edges, d$negative_edges,
         d$nodes_with_edges, d$louvain_modularity)
  })))))
wr(sign_cn, "TableS15_sheet5_sign_common_n14.tsv")

## ---------------------------------------------------------------- console summary for the text
cat("\nSES, avgCC and modularity:\n"); print(ses[Metric %in% c("Average clustering coefficient (avgCC)", "Modularity"),
                                                .(Metric, `Dilution treatment`, `SES (observed - mean) / SD`)])
cat("\nMENA common n = 14 (median and 95% range):\n")
print(mena_cn[Metric %in% c("Nodes", "Links", "Average clustering coefficient (avgCC)", "Modularity"),
              .(`Dilution treatment`, Metric, Median, `2.5% quantile`, `97.5% quantile`)])
cat("\nNegative edges (%), all samples:\n")
print(dcast(sign_full, Method + `Edge selection` ~ `Dilution treatment`, value.var = "Negative edges (%)")[, c("Method", "Edge selection", TR), with = FALSE])
cat("\nNegative edges (%), common n = 14 (median):\n")
print(dcast(sign_cn, Method + `Edge selection` ~ `Dilution treatment`, value.var = "Negative edges (%), median")[, c("Method", "Edge selection", TR), with = FALSE])

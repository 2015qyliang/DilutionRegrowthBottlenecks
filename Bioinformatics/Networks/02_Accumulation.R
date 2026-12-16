# Fig. S8 and Table S15, sheet 6. Run after 01_NetworkSummary.R.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
C = "Bioinformatics/Networks/Data"
OUT = "results/_work/Networks"
FIG = file.path(OUT, "figures")
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
LOG <- file.path(OUT, "log_R2M3.txt"); cat("", file = LOG)
say <- function(...) { s <- sprintf(...); cat(s, "\n"); cat(s, "\n", file = LOG, append = TRUE) }
TR <- c("D0", "D1", "D3", "D5", "D6", "D7")
B <- 1000                                    # random subsets per sample number (for the 2.5-97.5% bands)
set.seed(20261203)

read_tab <- function(p) {
  d <- fread(p, sep = "\t", header = TRUE, data.table = FALSE)
  m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; m
}

## ---------------------------------------------------------------- 1. OTU tables
otu <- read_tab("Bioinformatics/Data/OTUtable.txt")
grp <- fread("Bioinformatics/Data/samplesGroup.txt")
stopifnot(identical(dim(otu), c(3483L, 148L)), setequal(grp$SampleID, colnames(otu)))
g_of <- setNames(grp$Group, grp$SampleID)
grp_m <- fread(file.path(C, "02-samplesGroup.txt"))
stopifnot(nrow(grp_m) == 148, all(g_of[grp_m$SampleID] == grp_m$Group))

## The MENA input table differs only by single reads added in D0 to OTUs not detected there; each such OTU is then
## present in one D0 sample, so it can never meet majority = 8 and the eligible OTUs are the same in both tables.
mena <- read_tab(file.path(C, "02-OTUtable.txt"))
stopifnot(identical(dimnames(mena), dimnames(otu)))
dif <- which(mena != otu, arr.ind = TRUE)
d0 <- names(g_of)[g_of == "D0"]
stopifnot(all(g_of[colnames(otu)[dif[, 2]]] == "D0"), all(mena[dif] == 1), all(otu[dif] == 0),
          all(rowSums(otu[unique(dif[, 1]), d0, drop = FALSE] > 0) == 0),
          all(rowSums(mena[unique(dif[, 1]), d0, drop = FALSE] > 0) == 1))
for (g in TR) {
  cols <- names(g_of)[g_of == g]
  stopifnot(identical(rowSums(otu[, cols] > 0) >= 8, rowSums(mena[, cols] > 0) >= 8))
}
say("MENA input table: identical to the OTU table except %d D0 cells of 1 read, each in an OTU otherwise absent from D0;",
    nrow(dif))
say("  these OTUs occur in one D0 sample only, so presence in >= 8 samples (majority = 8) is identical in every treatment")

## ---------------------------------------------------------------- 2. accumulation curves
## Exact expectations: an OTU present in k of the N samples of a treatment is detected in n random samples (without
## replacement) with probability 1 - C(N - k, n) / C(N, n), and is present in >= m of them with the hypergeometric tail.
acc <- list(); ends <- list(); mc <- list()
for (g in TR) {
  cols <- names(g_of)[g_of == g]; N <- length(cols)
  P <- otu[, cols] > 0; P <- P[rowSums(P) > 0, , drop = FALSE]
  k <- rowSums(P); S <- nrow(P); Pm <- P * 1
  for (n in seq_len(N)) {
    e_det <- sum(1 - dhyper(0, k, N - k, n))
    e_8 <- sum(phyper(7, k, N - k, n, lower.tail = FALSE))
    t20 <- (n + 4) %/% 5                    # ceiling(n / 5): presence in at least 20% of the n samples
    e_20 <- sum(phyper(t20 - 1, k, N - k, n, lower.tail = FALSE))
    if (n < N) {
      Sel <- matrix(0, N, B)
      for (b in seq_len(B)) Sel[sample.int(N, n), b] <- 1
      K <- Pm %*% Sel
      det <- colSums(K > 0); el8 <- colSums(K >= 8)
      ## Monte Carlo check of the exact expectations (4 standard errors)
      mc[[length(mc) + 1]] <- data.table(Group = g, n = n,
        z_det = (mean(det) - e_det) / max(sd(det) / sqrt(B), 1e-9),
        z_8 = if (n >= 8) (mean(el8) - e_8) / max(sd(el8) / sqrt(B), 1e-9) else 0)
    } else {
      det <- S; el8 <- sum(k >= 8)
      stopifnot(abs(e_det - S) < 1e-8, abs(e_8 - sum(k >= 8)) < 1e-8, abs(e_20 - sum(k >= t20)) < 1e-8)
    }
    q <- function(x, p) quantile(x, p, type = 1, names = FALSE)
    acc[[length(acc) + 1]] <- data.table(Group = g, N = N, n = n,
      E_det = e_det, det_lo = q(det, 0.025), det_hi = q(det, 0.975),
      E_8 = e_8, el8_lo = if (n >= 8) q(el8, 0.025) else NA_real_, el8_hi = if (n >= 8) q(el8, 0.975) else NA_real_,
      rule_pct = if (n >= 8) 800 / n else NA_real_, E_20 = e_20, t20 = t20)
  }
  f1 <- sum(k == 1)
  ends[[g]] <- data.table(Group = g, N = N, detected = S, in_one_sample = f1,
                          last_sample_pct = 100 * f1 / N / S,        # = (E[S(N)] - E[S(N - 1)]) / S(N)
                          eligible8_at14 = sum(phyper(7, k, N - k, min(14, N), lower.tail = FALSE)),
                          eligible8_all = sum(k >= 8), rule_pct_all = 800 / N,
                          eligible20_all = sum(k >= (N + 4) %/% 5))
}
acc <- rbindlist(acc); ends <- rbindlist(ends); mc <- rbindlist(mc)
stopifnot(max(abs(mc$z_det)) < 4.5, max(abs(mc$z_8)) < 4.5)
say("Exact expectations agree with the means of %d random subsets per sample number (max |z| %.2f detected, %.2f >= 8 rule)",
    B, max(abs(mc$z_det)), max(abs(mc$z_8)))
stopifnot(identical(ends$detected, c(2347L, 3039L, 1270L, 854L, 1016L, 931L)))

# Validate 400 returned networks against their submitted subsets.
if (!dir.exists(file.path(tempdir(), "MENA"))) unzip(file.path(C, "MENA", "MENA_common_n14.zip"), exdir = file.path(tempdir(), "MENA"))
nodes_dir = file.path(tempdir(), "MENA/Individual_nodes_centrality")
in_dirs = file.path(tempdir(), "MENA/inputs")
nf <- list.files(nodes_dir, pattern = "\\.txt$")
chk <- rbindlist(lapply(nf, function(f) {
  nm <- sub("\\.txt$", "", f)
  src <- file.path(in_dirs, paste0(nm, "_OTUs.txt")); src <- src[file.exists(src)][1]
  stopifnot(!is.na(src))
  d <- fread(src, sep = "\t", header = TRUE, data.table = FALSE, na.strings = "")
  X <- as.matrix(d[, -1])
  pres <- setNames(rowSums(!is.na(X) & X != 0), d[[1]])
  txt <- readLines(file.path(nodes_dir, f), warn = FALSE)
  ids <- unique(unlist(regmatches(txt, gregexpr("OTU_[0-9]+", txt))))
  stopifnot(all(ids %in% names(pres)))
  data.table(Group = sub("_.*", "", nm), net = nm, samples = ncol(X), nodes = length(ids),
             min_pres = min(pres[ids]), at8 = sum(pres[ids] == 8), eligible8 = sum(pres >= 8))
}))
stopifnot(all(chk$samples == 14), all(chk$min_pres >= 8), all(chk[, sum(at8), by = Group]$V1 > 0))
s4 <- chk[, .(networks = .N, nodes_checked = sum(nodes), min_presence = min(min_pres), at_exactly_8 = sum(at8),
              median_eligible8 = median(eligible8)), by = Group]
say("Common-n MENA networks (%d): every node OTU is present in >= 8 of the 14 samples of its subset (majority = 8)", nrow(chk))
for (i in seq_len(nrow(s4))) with(s4[i], say("  %s: %d networks, %d nodes checked, minimum presence %d, %d nodes at exactly 8; median OTUs present in >= 8 of 14: %s",
  Group, networks, nodes_checked, min_presence, at_exactly_8, format(median_eligible8)))

## ---------------------------------------------------------------- 5. outputs
s3 <- fread(file.path(OUT, "TableS15_sheet3_MENA_common_n14.tsv"))
nodes14 <- s3[Metric == "Nodes", .(Group = `Dilution treatment`, nodes = Median)]
say("Text numbers:")
for (g in TR) with(ends[Group == g], say("  %s (n = %d): %d OTUs detected, %d in one sample only; last sample adds %.2f%%; OTUs in >= 8 samples: %.1f at n = 14 (expected), %d with all samples (rule = %.0f%% of samples); >= 20%% of samples: %d; network nodes at n = 14: %s",
  g, N, detected, in_one_sample, last_sample_pct, eligible8_at14, eligible8_all, rule_pct_all, eligible20_all, nodes14[Group == g, nodes]))
say("  last-sample share in the diluted treatments: %.2f-%.2f%%", min(ends[Group != "D0", last_sample_pct]), max(ends[Group != "D0", last_sample_pct]))
say("  ratio of eligible OTUs, all samples / 14 samples: %s", paste(sprintf("%s %.2f", ends$Group, ends$eligible8_all / ends$eligible8_at14), collapse = ", "))

fmt <- function(x, d) ifelse(is.na(x), NA_character_, formatC(round(x, d), format = "f", digits = d, drop0trailing = FALSE))
tab <- acc[, .(`Dilution treatment` = Group, `Samples in treatment` = N, `Number of samples (n)` = n,
               `Detected OTUs, expected` = fmt(E_det, 1), `Detected OTUs, 2.5% quantile` = det_lo, `Detected OTUs, 97.5% quantile` = det_hi,
               `OTUs present in >= 8 of n samples, expected` = ifelse(n >= 8, fmt(E_8, 1), NA_character_),
               `OTUs present in >= 8 of n samples, 2.5% quantile` = el8_lo,
               `OTUs present in >= 8 of n samples, 97.5% quantile` = el8_hi,
               `8 samples as % of n` = fmt(rule_pct, 1),
               `OTUs present in >= 20% of n samples, expected` = fmt(E_20, 1))]
fwrite(tab, file.path(OUT, "TableS15_sheet6_OTU_accumulation.tsv"), sep = "\t", na = "")
fwrite(ends, file.path(OUT, "R2M3_endpoint_summary.tsv"), sep = "\t")

## Last-sample contribution to the number of eligible OTUs in Fig. S8B.
last <- acc[n == N, .(Group, N, eligible = E_8)]
prev_counts <- acc[n == N - 1L, .(Group, previous = E_8)]
last[, previous := prev_counts$previous[match(Group, prev_counts$Group)]]
last[, increment := eligible - previous]
last[, percent_of_final := 100 * increment / eligible]
# An OTU present in exactly eight bottles drops out with probability 8/N.
last[, exactly_eight := vapply(Group, function(g) {
  sum(rowSums(otu[, names(g_of)[g_of == g], drop = FALSE] > 0) == 8L)
}, integer(1))]
stopifnot(nrow(last) == 6L, all(last$eligible > 0),
          max(abs(last$increment - 8 * last$exactly_eight / last$N)) < 1e-8)
fwrite(last, file.path(OUT, "S8_last_sample_eligibility.tsv"), sep = "\t")
fwrite(s4, file.path(OUT, "R2M3_MENA_majority_check.tsv"), sep = "\t")


fwrite(acc, file.path(OUT, "S8_accumulation_intervals.tsv"), sep = "\t")
source("Supplementary_Fig_S8/Plot_accumulation.R", local = TRUE, encoding = "UTF-8")

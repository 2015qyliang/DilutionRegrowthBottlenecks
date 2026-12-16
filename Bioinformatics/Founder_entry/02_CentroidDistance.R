############################################################################
# Figure 2C and Tables S2-S4. Pairwise tests and centroid distances

suppressPackageStartupMessages({ library(vegan); library(ape); library(data.table) })
DL = c("D1", "D3", "D5", "D6", "D7")
CODES = paste0("C", 1:7)
LAB = c(C1 = "Random select", C2 = "Observed probability", C3 = "Broken-stick", C4 = "Preemption",
           C5 = "Lognormal", C6 = "Zipf", C7 = "Zipf-Mandelbrot")          # labels of Table S4 sheet 1
NBOOT = 1000; NPERM <- 999

otudf = read.table(file.path(IN, "OTUtable.txt"), header = TRUE, sep = "\t", row.names = 1)
smpgp = read.table(file.path(IN, "samplesGroup.txt"), header = TRUE, sep = "\t")
zero = otudf[, grepl("D0", colnames(otudf))]
pool = rownames(otudf)[rowSums(zero) > 0]
stopifnot(nrow(otudf) == 3483, ncol(zero) == 14, length(pool) == 2347)
OBS = (as.matrix(otudf) > 0) * 1L

# Restore zeros for OTUs that did not occur in any draw of a scenario.
merged = function(dl, poolname) {
  ids = if (poolname == "D0") pool else rownames(OBS)
  obs = t(OBS[ids, smpgp$SampleID[smpgp$Group == dl]])
  sims = lapply(CODES, function(ci) {
    simulated = entry[[poolname]][[dl]][[ci]]
    stopifnot(all(rownames(simulated) %in% ids), ncol(simulated) == 100)
    m = matrix(0L, nrow = ncol(simulated), ncol = length(ids), dimnames = list(NULL, ids))
    m[, rownames(simulated)] = t(simulated)
    m
  })
  list(m = rbind(obs, do.call(rbind, sims)), g = c(rep("Obs", nrow(obs)), rep(CODES, sapply(sims, nrow))))
}

############################################################################
# statistics
pair_stats = function(m, g, ci, full) {
  keep <- g %in% c("Obs", ci)
  x <- m[keep, , drop = FALSE]; gg <- g[keep]
  x <- x[, colSums(x) != 0, drop = FALSE]
  d <- vegdist(x, method = "jaccard", binary = TRUE)
  df <- data.frame(Group = gg)
  set.seed(2026); ad <- adonis2(d ~ Group, data = df, permutations = 999)
  r <- data.table(code = ci, permanova_R2 = ad[1, "R2"], permanova_F = ad[1, "F"], permanova_p = ad[1, "Pr(>F)"])
  if (full) {
    set.seed(2026); an <- anosim(d, grouping = gg, permutations = 999)
    set.seed(2026); mr <- mrpp(x, grouping = gg, distance = "jaccard", permutations = 999, weight.type = 1)
    bd <- betadisper(d, group = gg); set.seed(2026); bp <- permutest(bd, permutations = 999)
    r[, `:=`(anosim_R = an$statistic, anosim_p = an$signif, mrpp_delta = mr$delta, mrpp_E_delta = mr$E.delta,
             mrpp_A = mr$A, mrpp_p = mr$Pvalue, betadisper_F = bp$tab[1, "F"], betadisper_p = bp$tab[1, "Pr(>F)"],
             mean_dist_to_centroid_obs = mean(bd$distances[gg == "Obs"]),
             mean_dist_to_centroid_sim = mean(bd$distances[gg == ci]))]
  }
  r
}

############################################################################
# location-based comparison
cdist = function(X, a, b) sqrt(sum((colMeans(X[a, , drop = FALSE]) - colMeans(X[b, , drop = FALSE]))^2))

analyse = function(v) {
  x   <- v$m[, colSums(v$m) != 0, drop = FALSE]
  D   <- vegdist(x, method = "jaccard", binary = TRUE)
  pc  <- pcoa(D, correction = "lingoes")
  X   <- if (!is.null(pc$vectors.cor)) pc$vectors.cor else pc$vectors
  idx <- split(seq_len(nrow(X)), v$g)                         # levels C1..C7, Obs (sorted by name)
  dist_to_obs <- function(ix) {
    co <- colMeans(X[ix$Obs, , drop = FALSE])
    sapply(CODES, function(ci) sqrt(sum((colMeans(X[ix[[ci]], , drop = FALSE]) - co)^2)))
  }
  d0 <- dist_to_obs(idx)
  set.seed(2026)                                              # bootstrap within groups
  B  <- t(replicate(NBOOT, dist_to_obs(lapply(idx, function(w) w[sample.int(length(w), replace = TRUE)]))))
  k1 <- which.min(d0)
  diffB <- B - B[, k1]                                        # each scenario minus the closest one
  set.seed(2026)
  P <- sapply(CODES, function(ci) {                           # label permutations: obs vs this scenario
    a <- idx$Obs; b <- idx[[ci]]; ab <- c(a, b); na <- length(a)
    replicate(NPERM, { p <- ab[sample.int(length(ab))]; cdist(X, p[seq_len(na)], p[-seq_len(na)]) })
  })
  ## sqrt(Jaccard) is Euclidean for binary data: PCoA without correction
  pcs <- pcoa(sqrt(D)); ev <- pcs$values$Eigenvalues
  ds  <- sapply(CODES, function(ci) cdist(pcs$vectors, idx$Obs, idx[[ci]]))
  ## checks: (i) Lingoes adds c(1/n_obs + 1/n_sim) to every squared centroid distance -> ranking unchanged;
  ##         (ii) bias-corrected squared distance (minus s2_obs/n_obs + s2_sim/n_sim) gives the same closest scenario
  D2  <- as.matrix(D)^2
  raw2 <- sapply(CODES, function(ci) { a <- idx$Obs; b <- idx[[ci]]
    mean(D2[a, b]) - mean(D2[a, a]) / 2 - mean(D2[b, b]) / 2 })
  nA <- length(idx$Obs); nB <- sapply(CODES, function(ci) length(idx[[ci]]))
  cL <- (d0^2 - raw2) / (1 / nA + 1 / nB)
  s2 <- function(w) { Y <- X[w, , drop = FALSE]; sum(sweep(Y, 2, colMeans(Y))^2) / (length(w) - 1) }
  bc2 <- d0^2 - s2(idx$Obs) / nA - sapply(CODES, function(ci) s2(idx[[ci]]) / nB[ci])
  list(d0 = d0, B = B, diffB = diffB, k1 = k1, P = P, ds = ds, ev_min_rel = min(ev) / max(ev),
       cL = cL, raw2 = raw2, bc2 = bc2, nA = nA,
       first = as.numeric(table(factor(CODES[apply(B, 1, which.min)], levels = CODES))[CODES]) / NBOOT)
}

############################################################################
# run both pools

if (!statistics) {
  files = list.files(DATA, pattern = "^TableS4_sheet.*[.]tsv$", full.names = TRUE)
  stopifnot(length(files) == 4, all(file.copy(files, OUT, overwrite = TRUE)))
  message("Using archived S4 statistics. Pass --statistics to repeat all comparisons.")
} else {
  main_stats = list()
  res = list(); checks <- list()
  for (vn in c("D0", "alternative")) for (dl in DL) {
    cat(vn, dl, "...\n")

    main = vn == "D0"
    groups = merged(dl, if (main) "D0" else "all")
    st = rbindlist(lapply(CODES, function(ci) pair_stats(groups$m, groups$g, ci, main)))
    r2 = st$permanova_R2
    if (main) {
      st[, dilution := dl]
      st[, rank_by_R2 := rank(permanova_R2, ties.method = "min")]
      st[, closest_by_R2 := rank_by_R2 == 1]
      main_stats[[dl]] = st
    }
    r = analyse(groups)
    lo <- apply(r$diffB, 2, quantile, 0.025); hi <- apply(r$diffB, 2, quantile, 0.975)
    lo[r$k1] <- NA; hi[r$k1] <- NA
    res[[paste(vn, dl)]] <- data.table(
      version = vn, dilution = dl, code = CODES, scenario = LAB[CODES], R2 = r2,
      rank_R2 = rank(r2, ties.method = "min"), centroid = unname(r$d0), rank_centroid = rank(r$d0, ties.method = "min"),
      diff_closest = unname(r$d0 - r$d0[r$k1]), diff_lo = unname(lo), diff_hi = unname(hi),
      pct_closest = 100 * r$first,
      perm_lo = unname(apply(r$P, 2, quantile, 0.025)), perm_hi = unname(apply(r$P, 2, quantile, 0.975)),
      perm_p = unname((1 + colSums(sweep(r$P, 2, r$d0, ">="))) / (NPERM + 1)),
      rank_sqrtJ = rank(r$ds, ties.method = "min"),
      rank_raw = rank(r$raw2, ties.method = "min"), rank_bc = rank(r$bc2, ties.method = "min"))
    checks[[paste(vn, dl)]] <- data.table(version = vn, dilution = dl, n_obs = r$nA,
      lingoes_c_min = min(r$cL), lingoes_c_max = max(r$cL), sqrtJ_min_rel_eigen = r$ev_min_rel,
      closest_lingoes = LAB[CODES[r$k1]], closest_raw = LAB[CODES[which.min(r$raw2)]],
      closest_biascorr = LAB[CODES[which.min(r$bc2)]], closest_sqrtJ = LAB[CODES[which.min(r$ds)]],
      max_boot_median_minus_point = max(apply(r$B, 2, median) - r$d0))
  }
  res = rbindlist(res); checks <- rbindlist(checks)
  stopifnot(all(res$rank_raw == res$rank_centroid))             # Lingoes correction does not alter the ranking

  ############################################################################
  # tables
  r4 = function(x) signif(x, 4)
  sheet_cols = function(d) d[, .(`Dilution treatment` = dilution, `Simulated founder-entry scenario` = scenario,
    `PERMANOVA R²` = round(R2, 4), `Rank by PERMANOVA R²` = rank_R2,
    `Centroid distance` = round(centroid, 4), `Rank by centroid distance` = rank_centroid,
    `Difference from the closest scenario` = round(diff_closest, 4),
    `Bootstrap 95% interval of the difference, lower` = round(diff_lo, 4),
    `Bootstrap 95% interval of the difference, upper` = round(diff_hi, 4),
    `Closest in bootstrap resamples (%)` = round(pct_closest, 1),
    `Permutation 95% reference interval, lower` = round(perm_lo, 4),
    `Permutation 95% reference interval, upper` = round(perm_hi, 4),
    `Permutation P` = round(perm_p, 3),
    `Rank by centroid distance, √Jaccard` = rank_sqrtJ)]
  w = function(x, f) fwrite(x, file.path(OUT, f), sep = "\t", na = "", bom = FALSE)
  w(sheet_cols(res[version == "D0"]), "TableS4_sheet2_centroid_distance.tsv")
  w(sheet_cols(res[version == "alternative"]), "TableS4_sheet4_alternative_pool.tsv")

  POOL = c(D0 = "2,347 OTUs detected in D0 (main analysis)",
            alternative = "3,483 OTUs, including 1,136 not detected in D0 (alternative pool)")
  summ = res[, {
    k1 <- which.min(centroid); k2 <- order(centroid)[2]
    oth <- order(-pct_closest); oth <- oth[oth != k1 & pct_closest[oth] > 0]
    list(`Source pool` = POOL[version[1]],
         `Closest by PERMANOVA R²` = scenario[which.min(R2)],
         `Closest by centroid distance` = scenario[k1],
         `Same closest scenario` = ifelse(which.min(R2) == k1, "Yes", "No"),
         `Kendall's τ, R² ranks vs centroid-distance ranks` = round(cor(R2, centroid, method = "kendall"), 2),
         `Closest in bootstrap resamples (%)` = round(pct_closest[k1], 1),
         `Other scenarios closest in bootstrap resamples (%)` =
           if (length(oth)) paste(sprintf("%s %.1f", scenario[oth], pct_closest[oth]), collapse = "; ") else "None",
         `Runner-up by centroid distance` = scenario[k2],
         `Difference, runner-up minus closest` = round(diff_closest[k2], 4),
         `Bootstrap 95% interval, lower` = round(diff_lo[k2], 4),
         `Bootstrap 95% interval, upper` = round(diff_hi[k2], 4))
  }, by = .(version, dilution)]
  summ[, version := factor(version, levels = c("D0", "alternative"))]
  setorder(summ, version, dilution)
  stopifnot(ncol(summ) == 13)
  w(setnames(summ[, c(3, 2, 4:13), with = FALSE], "dilution", "Dilution treatment"), "TableS4_sheet3_ranking_summary.tsv")

  R2_V2 = rbindlist(main_stats)
  ## sheet 1: full statistics of the main analysis in the layout of the archived Table S4 sheet 1
  s1 = R2_V2[match(paste(rep(DL, each = 7), CODES), paste(dilution, code))]
  stopifnot(nrow(s1) == 35, !anyNA(s1$permanova_R2))
  w(s1[, .(`Dilution treatment` = dilution, `Simulated founder-entry scenario` = LAB[code],
           `PERMANOVA R²` = permanova_R2, `PERMANOVA F` = permanova_F, `PERMANOVA P` = permanova_p,
           `ANOSIM R` = anosim_R, `ANOSIM P` = anosim_p, `MRPP δ` = mrpp_delta, `MRPP expected δ` = mrpp_E_delta,
           `MRPP A` = mrpp_A, `MRPP P` = mrpp_p, `Beta-dispersion F` = betadisper_F, `Beta-dispersion P` = betadisper_p,
           `Rank by PERMANOVA R²` = rank_by_R2, `Closest founder-entry scenario` = closest_by_R2)],
    "TableS4_sheet1_D0pool.tsv")

  ############################################################################

}

w = function(x, f) fwrite(x, file.path(OUT, f), sep = "\t", na = "", bom = FALSE)
# Table S2 refit on the 2,347 D0-detected OTUs
mm = rowSums(zero) / ncol(zero)
radtab = function(a, lab) {
  f <- radfit(a); n <- length(a)
  rbindlist(lapply(names(f$models), function(k) {
    mo <- f$models[[k]]; cf <- coef(mo); kk <- sum(!is.na(cf))           # the null model has no parameter
    data.table(pool = lab, n_OTUs = n, model = k, par1 = cf[1], par2 = cf[2], par3 = cf[3],
               deviance = mo$deviance, AIC = AIC(mo), BIC = AIC(mo) - 2 * kk + kk * log(n))
  }), fill = TRUE)
}
a_all = as.integer(mm); a_all[a_all == 0] <- 1L
a_d0 = as.integer(mm[mm > 0]); a_d0[a_d0 == 0] <- 1L
rad = rbind(radtab(a_d0, "D0-detected (2,347)"), radtab(a_all, "all OTUs (3,483), archived Table S2"))
## the archived Table S2 is reproduced by the 3,483-OTU fit
arch = rad[n_OTUs == 3483]
stopifnot(all(abs(arch$AIC - c(118535.06, 102237.98, 18267.86, 10016.18, 9495.87)) < 0.006),
          all(abs(arch$BIC - c(118535.06, 102244.14, 18280.17, 10028.49, 9514.34)) < 0.006),
          all(abs(arch$deviance - c(109736.89, 93437.82, 9465.69, 1214.02, 691.71)) < 0.006))
w(rad, "TableS2_D0pool.tsv")

# coding: utf-8
##########################################################################
# R1M1. D0 pool-size sensitivity for Fig. S5C and Table S13, sheets 4-6.
# Within each run D0 and all other treatments share the recalculated bins.
##########################################################################

library(data.table)
library(ggplot2)

D = OUT
TR = c("D0", "D1", "D3", "D5", "D6", "D7")
DS = setNames(as.integer(sub("D", "", TR)), TR)
RICH = setNames(s2[["OTUs detected"]], s2$Treatment)
MLAB = c(Random = "Random", Weight = "Abundance-weighted")

L = fread(file.path(IN, "runs_long.tsv"))
stopifnot(nrow(L) == 14400L, uniqueN(L$task) == 2400L,
          all(table(L$task, L$treatment) == 1L),
          all(abs(L$HoS + L$HeS - L$deterministic) < 1e-12),
          all(abs(L$deterministic + L$DR + L$HD + L$DL - 1) < 1e-6))
L[, Method := factor(MLAB[method], levels = MLAB)]
L[, Group := factor(treatment, levels = TR)]
q = function(x, p) unname(quantile(x, p))                                       # type 7 quantiles

# ---------------------------------------------------------------- sheet 4: raw values per run
setorder(L, Method, pool_size, seed, Group)
S4 = L[, .(Draw_method = as.character(Method), D0_pool_size_OTUs = pool_size, Draw_seed = seed,
            Group = as.character(Group), Dilution_strength = DS[as.character(Group)],
            HoS, HeS, DL, HD, DR, Deterministic = deterministic)]
fwrite(S4, file.path(D, "TableS13_sheet4_Pool_size_raw_values.tsv"), sep = "\t")

# ---------------------------------------------------------------- sheet 5: summary per treatment x method x size
S5 = L[, .(N_runs = .N,
            Median_percent_Deterministic = 100 * median(deterministic),
            Q2.5_percent_Deterministic   = 100 * q(deterministic, .025),
            Q97.5_percent_Deterministic  = 100 * q(deterministic, .975),
            Median_percent_HoS = 100 * median(HoS),
            Q2.5_percent_HoS   = 100 * q(HoS, .025),
            Q97.5_percent_HoS  = 100 * q(HoS, .975)), by = .(Group, Method, pool_size)]
setorder(S5, Group, Method, pool_size)
S5 = S5[, c(.(Group = as.character(Group), Dilution_strength = DS[as.character(Group)],
               Draw_method = as.character(Method), D0_pool_size_OTUs = pool_size), .SD),
         .SDcols = N_runs:Q97.5_percent_HoS]
stopifnot(nrow(S5) == 144, all(S5$N_runs == 100))
fwrite(S5, file.path(D, "TableS13_sheet5_Pool_size_summary.tsv"), sep = "\t")

# ---------------------------------------------------------------- sheet 6: matched within-run contrasts
grid = sort(unique(L$pool_size))
W = dcast(L, Method + pool_size + seed ~ treatment, value.var = c("deterministic", "HoS"))
S6 = rbindlist(lapply(c("D3", "D5", "D6", "D7"), function(g) {
  sizes = c(max(grid[grid <= RICH[[g]]]), min(grid[grid > RICH[[g]]]))
  labs  = c("Primary: largest D0 pool size <= total OTU richness", "Sensitivity: next larger D0 pool size")
  rbindlist(lapply(1:2, function(k) rbindlist(lapply(levels(L$Method), function(me) {
    w  = W[Method == me & pool_size == sizes[k]]
    dd = w[[paste0("deterministic_", g)]] - w$deterministic_D0
    dh = w[[paste0("HoS_", g)]] - w$HoS_D0
    data.table(Group = g, Dilution_strength = DS[[g]], Total_OTU_richness = RICH[[g]], Matching = labs[k],
               D0_pool_size_OTUs = sizes[k], Draw_method = me, N_runs = nrow(w),
               Median_percent_Deterministic_D0    = 100 * median(w$deterministic_D0),
               Median_percent_Deterministic_Group = 100 * median(w[[paste0("deterministic_", g)]]),
               Median_Group_minus_D0_Deterministic = 100 * median(dd),
               Q2.5_Group_minus_D0_Deterministic   = 100 * q(dd, .025),
               Q97.5_Group_minus_D0_Deterministic  = 100 * q(dd, .975),
               Percent_runs_D0_at_or_above_Group_Deterministic = 100 * mean(dd <= 0),
               Median_percent_HoS_D0    = 100 * median(w$HoS_D0),
               Median_percent_HoS_Group = 100 * median(w[[paste0("HoS_", g)]]),
               Median_Group_minus_D0_HoS = 100 * median(dh),
               Percent_runs_D0_at_or_above_Group_HoS = 100 * mean(dh <= 0))
  }))))
}))
stopifnot(nrow(S6) == 16, all(S6$N_runs == 100))
fwrite(S6, file.path(D, "TableS13_sheet6_Pool_size_matched_contrasts.tsv"), sep = "\t")

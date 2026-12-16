# coding: utf-8
##########################################################################
# Fig. S5A. Two alternative process groupings. Use the same treatment pairs as Fig. 4C.
##########################################################################
state_dat_s5a = state_dat %>%
  mutate(X = Mean_percent_DL + Mean_percent_DR,
         Y = Mean_percent_HoS,
         SE_X = pair_errors$SE_DL_DR[match(Group, pair_errors$Group)],
         SE_Y = SE_percent_HoS,
         Definition = "i. HoS vs DL + DR")

state_dat_s5b = state_dat %>%
  mutate(
    X = Mean_percent_DR,
    Y = Mean_percent_HoS,
    SE_X = SE_percent_DR,
    SE_Y = SE_percent_HoS,
    Definition = "ii. HoS vs DR"
  )

state_dat_s5_all = bind_rows(state_dat_s5a, state_dat_s5b)

write.csv(select(state_dat_s5_all, Group, Definition, X, Y, SE_X, SE_Y),
          file.path(OUT, "Supplementary_Fig_S5A_sources.csv"), row.names = FALSE)

# coding: utf-8
##########################################################################
# Fig. S5B. Each row of CommonN_ProcessLong.csv comes from an individual
# *_ProcessLong.csv in the archived common-n analysis (400 iterations).
##########################################################################

library(ggplot2)

n.grid = c(8, 10, 12, 14)
subsample.time = 100

groups.order = c("D0", "D1", "D3", "D5", "D6", "D7")
process.levels = c("HoS", "HeS", "DL", "HD", "DR")

qtl = function(x, p) {
  x = suppressWarnings(as.numeric(x))
  x = x[is.finite(x)]
  if(length(x) == 0){return(NA_real_)}
  unname(quantile(x, p, na.rm = TRUE, names = FALSE))
}

get_process_value = function(df, process.name) {
  value = df$Contribution[df$Process == process.name]
  if(length(value) == 0){return(0)}
  mean(value, na.rm = TRUE)
}

state_one = function(df) {
  hos = get_process_value(df, "HoS")
  hes = get_process_value(df, "HeS")
  dl = get_process_value(df, "DL")
  hd = get_process_value(df, "HD")
  dr = get_process_value(df, "DR")

  deterministic = hos + hes
  stochastic = dl + hd + dr

  data.frame(
    N = df$N[1],
    Iteration = df$Iteration[1],
    IterationID = df$IterationID[1],
    Group = df$Group[1],
    HoS = hos,
    HeS = hes,
    DL = dl,
    HD = hd,
    DR = dr,
    Deterministic = deterministic,
    Stochastic_DispersalRelated = stochastic,
    DetMinusStoch = deterministic - stochastic,
    stringsAsFactors = FALSE
  )
}

state_summary_one = function(df) {
  det = df$Deterministic
  stoch = df$Stochastic_DispersalRelated

  data.frame(
    N = df$N[1],
    Group = df$Group[1],
    N_success = length(unique(df$Iteration)),
    Deterministic_median = median(det, na.rm = TRUE),
    Deterministic_CI2.5 = qtl(det, 0.025),
    Deterministic_CI97.5 = qtl(det, 0.975),
    Stochastic_median = median(stoch, na.rm = TRUE),
    Stochastic_CI2.5 = qtl(stoch, 0.025),
    Stochastic_CI97.5 = qtl(stoch, 0.975),
    DetMinusStoch_median = median(df$DetMinusStoch, na.rm = TRUE),
    Prob_deterministic_enriched = mean(det > stoch, na.rm = TRUE),
    Prob_stochastic_dominated = mean(stoch > det, na.rm = TRUE),
    Median_state = ifelse(median(det, na.rm = TRUE) >
                            median(stoch, na.rm = TRUE),
                          "Deterministic-enriched",
                          "Stochastic-dominated"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}


process.iter = read.csv(file.path(IN, "CommonN_ProcessLong.csv"))
sampled = read.csv(file.path(IN, "CommonN_SampleSet.csv"))
stopifnot(nrow(process.iter) == 12000L, all(is.finite(process.iter$Contribution)),
          all(process.iter$Group %in% groups.order),
          all(process.iter$Process %in% process.levels),
          all(table(process.iter$IterationID, process.iter$Group, process.iter$Process) == 1L),
          nrow(sampled) == 26400L, !anyDuplicated(sampled[c("SampleID", "IterationID")]),
          setequal(sampled$IterationID, process.iter$IterationID))
counts = aggregate(SampleID ~ Group + IterationID + N, data = sampled, FUN = length)
stopifnot(nrow(counts) == 2400L, all(counts$SampleID == counts$N))

state.key = interaction(process.iter$N, process.iter$Iteration,
                        process.iter$IterationID, process.iter$Group,
                        drop = TRUE, lex.order = TRUE)

state.iter = do.call(rbind, lapply(split(process.iter, state.key), state_one))
state.iter = state.iter[order(state.iter$N, state.iter$Iteration,
                              match(state.iter$Group, groups.order)), ]
rownames(state.iter) = NULL

state.summary = do.call(
  rbind,
  lapply(split(state.iter, list(state.iter$N, state.iter$Group), drop = TRUE),
         state_summary_one)
)

state.summary = state.summary[
  order(state.summary$N, match(state.summary$Group, groups.order)), ]
rownames(state.summary) = NULL


stopifnot(nrow(state.summary) == 24L, all(state.summary$N_success == subsample.time))
if (!refitted) {
  ref = read.csv(file.path(IN, "CommonN_Summary.csv"))
  stopifnot(isTRUE(all.equal(ref, state.summary, tolerance = 1e-9, check.attributes = FALSE)))
}
write.csv(state.summary, file.path(OUT, "Supplementary_Fig_S5B_summary.csv"), row.names = FALSE)

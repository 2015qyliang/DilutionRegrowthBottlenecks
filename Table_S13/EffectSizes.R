## Table S13, effect size of HoS relative to D0.
x0 = 100 * eachTurnoverSub$HoS[eachTurnoverSub$Group == "D0"]
effect = do.call(rbind, lapply(treatment_order[-1], function(g){
  x = 100 * eachTurnoverSub$HoS[eachTurnoverSub$Group == g]
  n0 = length(x0)
  n = length(x)
  pooled = sqrt(((n0 - 1) * var(x0) + (n - 1) * var(x)) / (n0 + n - 2))
  data.frame(Comparison = paste(g, "vs D0"), Process = "Homogeneous selection",
             Process_code = "HoS", N_pairs_D0 = n0, N_pairs_treatment = n,
             Mean_percent_D0 = mean(x0), Mean_percent_treatment = mean(x),
             Pooled_SD_percent = pooled, Cohens_d = (mean(x) - mean(x0)) / pooled)
}))
write.csv(effect, file.path(OUT, "TableS13_effect_sizes.csv"), row.names = FALSE)

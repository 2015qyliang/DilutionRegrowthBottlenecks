# Fig. S3D-G and Table S12. Full-data curves and common-n sensitivity analysis.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

library(grid)
library(ggplot2)
library(ggsci)
library(tidyverse)
library(patchwork)
outdir = "Zeta"
dir.create(outdir, showWarnings = FALSE)
zeta_input = if(rerun_zeta) outdir else file.path(src, "Data", "Zeta")

## Full data (Fig. S3D-F)
original = read.csv(file.path(zeta_input, "Zeta_all_samples.csv"))
ztDiversityDF = original %>% select(ztOrder = Order, ztDiversity = Zeta, Group)
ztRatioDF = original %>% filter(!is.na(Ratio)) %>% select(ztOrder = Order, ztRatio = Ratio, Group)
ztRegrDF = original %>% distinct(Group, Exponential_AIC, PowerLaw_AIC) %>%
  pivot_longer(ends_with("_AIC"), names_to = "ztRegr", values_to = "ztAIC") %>%
  mutate(ztRegr = sub("_AIC$", "", ztRegr))

write.csv(original, file.path(outdir, "Zeta_full_sample.csv"), row.names = FALSE)
source(file.path(root, "Supplementary_Fig_S3/FigS3D_F_Zeta.R"), local = TRUE, encoding = "UTF-8")

## Table S12 from individual draws
n_grid = c(8, 10, 12, 14)
treat_levels = c("D0", "D1", "D3", "D5", "D6", "D7")
dilution_rank = c(D0 = 0, D1 = 1, D3 = 3, D5 = 5, D6 = 6, D7 = 7)
ref_n = 14
qfun = function(x, p) {
  if (all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, p, na.rm = TRUE, names = FALSE))
}

###############################################################################
## 2. Check and read existing CSV files

need_files = unlist(lapply(n_grid, function(n) {
  file.path(zeta_input, c(
    paste0("curve_common_n", n, ".csv"),
    paste0("aic_common_n", n, ".csv"),
    paste0("metrics_common_n", n, ".csv")
  ))
}))

missing_files = need_files[!file.exists(need_files)]
if (length(missing_files) > 0) {
  stop("Missing required files:\n", paste(missing_files, collapse = "\n"))
}

curve_long = bind_rows(lapply(n_grid, function(n) {
  read.csv(file.path(zeta_input, paste0("curve_common_n", n, ".csv")),
           stringsAsFactors = FALSE)
})) %>%
  mutate(Group = factor(Group, levels = treat_levels),
         Common_n = as.integer(Common_n),
         Iteration = as.integer(Iteration),
         Order = as.integer(Order))

aic_long = bind_rows(lapply(n_grid, function(n) {
  read.csv(file.path(zeta_input, paste0("aic_common_n", n, ".csv")),
           stringsAsFactors = FALSE)
})) %>%
  mutate(Group = factor(Group, levels = treat_levels),
         Common_n = as.integer(Common_n),
         Iteration = as.integer(Iteration),
         Model = as.character(Model))

metrics_long = bind_rows(lapply(n_grid, function(n) {
  read.csv(file.path(zeta_input, paste0("metrics_common_n", n, ".csv")),
           stringsAsFactors = FALSE)
})) %>%
  mutate(Group = factor(Group, levels = treat_levels),
         Common_n = as.integer(Common_n),
         Iteration = as.integer(Iteration),
         Dilution_rank = dilution_rank[as.character(Group)])

###############################################################################
## 3. Summary tables

curve_summary = curve_long %>%
  group_by(Common_n, Group, Order) %>%
  summarise(
    Mean_Zeta = mean(Zeta, na.rm = TRUE),
    Median_Zeta = median(Zeta, na.rm = TRUE),
    Q2.5_Zeta = qfun(Zeta, 0.025),
    Q97.5_Zeta = qfun(Zeta, 0.975),
    Mean_Ratio = mean(Ratio, na.rm = TRUE),
    Median_Ratio = median(Ratio, na.rm = TRUE),
    Q2.5_Ratio = qfun(Ratio, 0.025),
    Q97.5_Ratio = qfun(Ratio, 0.975),
    N_iterations = dplyr::n_distinct(Iteration),
    .groups = "drop"
  )

aic_summary = aic_long %>%
  group_by(Common_n, Group, Model) %>%
  summarise(
    Mean_AIC = mean(AIC, na.rm = TRUE),
    Median_AIC = median(AIC, na.rm = TRUE),
    Q2.5_AIC = qfun(AIC, 0.025),
    Q97.5_AIC = qfun(AIC, 0.975),
    N_iterations = dplyr::n_distinct(Iteration),
    .groups = "drop"
  )

metric_cols = c("Exp_slope", "Power_slope", "Zeta_order1", "Zeta_order2",
                 "Zeta_order3", "Zeta_last", "Zeta_half_order",
                 "Last_over_first", "DeltaAIC_ExpMinusPower")
metric_cols = intersect(metric_cols, colnames(metrics_long))

metrics_summary = metrics_long %>%
  pivot_longer(cols = all_of(metric_cols),
               names_to = "Metric", values_to = "Value") %>%
  group_by(Common_n, Group, Metric) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    Q2.5 = qfun(Value, 0.025),
    Q97.5 = qfun(Value, 0.975),
    N_iterations = dplyr::n_distinct(Iteration),
    .groups = "drop"
  )

###############################################################################
## 4. Framework-level summaries by iteration

framework_by_iter = metrics_long %>%
  select(Common_n, Iteration, Group, Dilution_rank,
         any_of(c("Exp_slope", "Power_slope", "Zeta_last", "Zeta_half_order",
                  "Last_over_first", "DeltaAIC_ExpMinusPower", "PowerLaw_better"))) %>%
  group_by(Common_n, Iteration) %>%
  summarise(
    Mean_Zeta_last_D3D7 = mean(Zeta_last[Group %in% c("D3", "D5", "D6", "D7")], na.rm = TRUE),
    Mean_Zeta_last_D5D7 = mean(Zeta_last[Group %in% c("D5", "D6", "D7")], na.rm = TRUE),
    D0_Zeta_last = Zeta_last[Group == "D0"][1],
    D1_Zeta_last = Zeta_last[Group == "D1"][1],
    D7_Zeta_last = Zeta_last[Group == "D7"][1],

    Mean_Exp_slope_D3D7 = mean(Exp_slope[Group %in% c("D3", "D5", "D6", "D7")], na.rm = TRUE),
    D0_Exp_slope = Exp_slope[Group == "D0"][1],
    D7_Exp_slope = Exp_slope[Group == "D7"][1],

    Mean_Power_slope_D3D7 = mean(Power_slope[Group %in% c("D3", "D5", "D6", "D7")], na.rm = TRUE),
    D0_Power_slope = Power_slope[Group == "D0"][1],
    D7_Power_slope = Power_slope[Group == "D7"][1],

    Spearman_ZetaLast_vs_DilutionRank =
      suppressWarnings(cor(Dilution_rank, Zeta_last, method = "spearman", use = "complete.obs")),
    Spearman_ExpSlope_vs_DilutionRank =
      suppressWarnings(cor(Dilution_rank, Exp_slope, method = "spearman", use = "complete.obs")),
    Spearman_PowerSlope_vs_DilutionRank =
      suppressWarnings(cor(Dilution_rank, Power_slope, method = "spearman", use = "complete.obs")),

    Prop_Groups_PowerLawBetter = if ("PowerLaw_better" %in% colnames(cur_data())) {
      mean(PowerLaw_better, na.rm = TRUE)
    } else {
      NA_real_
    },
    .groups = "drop"
  ) %>%
  mutate(
    ZetaLast_D3D7_minus_D0 = Mean_Zeta_last_D3D7 - D0_Zeta_last,
    ZetaLast_D5D7_minus_D0 = Mean_Zeta_last_D5D7 - D0_Zeta_last,
    ZetaLast_D7_minus_D0 = D7_Zeta_last - D0_Zeta_last,

    ExpSlope_D3D7_minus_D0 = Mean_Exp_slope_D3D7 - D0_Exp_slope,
    ExpSlope_D7_minus_D0 = D7_Exp_slope - D0_Exp_slope,

    PowerSlope_D3D7_minus_D0 = Mean_Power_slope_D3D7 - D0_Power_slope,
    PowerSlope_D7_minus_D0 = D7_Power_slope - D0_Power_slope,

    Stronger_lower_high_order_zeta = ZetaLast_D3D7_minus_D0 < 0,
    D7_lower_high_order_zeta = ZetaLast_D7_minus_D0 < 0,
    Stronger_more_negative_exp_slope = ExpSlope_D3D7_minus_D0 < 0,
    D7_more_negative_exp_slope = ExpSlope_D7_minus_D0 < 0,
    ZetaLast_decreases_with_dilution = Spearman_ZetaLast_vs_DilutionRank < 0
  )

framework_metric_cols = c("ZetaLast_D3D7_minus_D0", "ZetaLast_D5D7_minus_D0",
                           "ZetaLast_D7_minus_D0", "ExpSlope_D3D7_minus_D0",
                           "ExpSlope_D7_minus_D0", "PowerSlope_D3D7_minus_D0",
                           "PowerSlope_D7_minus_D0", "Spearman_ZetaLast_vs_DilutionRank",
                           "Spearman_ExpSlope_vs_DilutionRank", "Spearman_PowerSlope_vs_DilutionRank",
                           "Prop_Groups_PowerLawBetter")
framework_metric_cols = intersect(framework_metric_cols, colnames(framework_by_iter))

framework_summary = framework_by_iter %>%
  pivot_longer(cols = all_of(framework_metric_cols),
               names_to = "Framework_metric", values_to = "Value") %>%
  group_by(Common_n, Framework_metric) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    Q2.5 = qfun(Value, 0.025),
    Q97.5 = qfun(Value, 0.975),
    N_iterations = dplyr::n_distinct(Iteration),
    .groups = "drop"
  )

framework_prob = framework_by_iter %>%
  group_by(Common_n) %>%
  summarise(
    Prob_Stronger_lower_high_order_zeta = mean(Stronger_lower_high_order_zeta, na.rm = TRUE),
    Prob_D7_lower_high_order_zeta = mean(D7_lower_high_order_zeta, na.rm = TRUE),
    Prob_Stronger_more_negative_exp_slope = mean(Stronger_more_negative_exp_slope, na.rm = TRUE),
    Prob_D7_more_negative_exp_slope = mean(D7_more_negative_exp_slope, na.rm = TRUE),
    Prob_ZetaLast_decreases_with_dilution = mean(ZetaLast_decreases_with_dilution, na.rm = TRUE),
    Mean_Prop_Groups_PowerLawBetter = mean(Prop_Groups_PowerLawBetter, na.rm = TRUE),
    N_iterations = dplyr::n_distinct(Iteration),
    .groups = "drop"
  )

###############################################################################
## 5. Trend consistency relative to n = 14

reference_metrics = metrics_summary %>%
  filter(Common_n == ref_n) %>%
  select(Group, Metric, Ref_Median = Median)

trend_consistency_vs_n14 = metrics_summary %>%
  left_join(reference_metrics, by = c("Group", "Metric")) %>%
  mutate(
    Difference_from_n14 = Median - Ref_Median,
    Ratio_to_n14 = ifelse(is.na(Ref_Median) | Ref_Median == 0, NA_real_, Median / Ref_Median),
    Same_sign_as_n14 = sign(Median) == sign(Ref_Median)
  )

###############################################################################
otu = read.table(file.path(input, "OTUtable.txt"), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
sample_n = tibble(Group = treat_levels,
                  Original_replicates = sapply(treat_levels, function(g) sum(startsWith(colnames(otu), g))))
write.csv(curve_summary, file.path(outdir, "Zeta_commonN_curve_summary.csv"), row.names = FALSE)
write.csv(aic_summary, file.path(outdir, "Zeta_commonN_AIC_summary.csv"), row.names = FALSE)
write.csv(metrics_summary, file.path(outdir, "Zeta_commonN_metrics_summary.csv"), row.names = FALSE)
write.csv(framework_by_iter, file.path(outdir, "Zeta_commonN_framework_by_iteration.csv"), row.names = FALSE)
write.csv(framework_summary, file.path(outdir, "Zeta_commonN_framework_summary.csv"), row.names = FALSE)
write.csv(framework_prob, file.path(outdir, "Zeta_commonN_framework_probability_summary.csv"), row.names = FALSE)
write.csv(trend_consistency_vs_n14, file.path(outdir, "Zeta_commonN_trend_consistency_vs_n14.csv"), row.names = FALSE)
write.csv(sample_n, file.path(outdir, "Zeta_commonN_sample_numbers.csv"), row.names = FALSE)

source(file.path(root, "Supplementary_Fig_S3/FigS3G_CommonN.R"), local = TRUE, encoding = "UTF-8")

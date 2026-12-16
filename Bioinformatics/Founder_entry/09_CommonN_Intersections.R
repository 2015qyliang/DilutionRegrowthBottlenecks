############################################################
## Sensitivity analysis of treatment-level OTU intersections
## Common-n subsampling grid: n = 8, 10, 12, 14
## Based on the original n = 14 Fig. 2E sensitivity script
############################################################

library(tidyverse)
library(readr)
############################################################
## 0. Parameters

set.seed(123)

otu_file = file.path(IN, "OTUtable.txt")
out_dir  = file.path(OUT, "Intersections")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

treatment_order = c("D0", "D1", "D3", "D5", "D6", "D7")
n_grid = c(8, 10, 12, 14)
n_iter = 1000

## Treatment-level presence definition used in Fig. 2E:
## an OTU is present in a dilution treatment if detected in at least one replicate.
main_presence_mode = "min_replicates"
main_min_replicates = 1

############################################################
## 1. Read OTU table

otu = read_tsv(otu_file, show_col_types = FALSE)

if (!"OTUID" %in% colnames(otu)) {
  stop("The first column should be named OTUID.")
}

sample_groups = list(
  D0 = grep("^D0", colnames(otu), value = TRUE),
  D1 = grep("^D1", colnames(otu), value = TRUE),
  D3 = grep("^D3", colnames(otu), value = TRUE),
  D5 = grep("^D5", colnames(otu), value = TRUE),
  D6 = grep("^D6", colnames(otu), value = TRUE),
  D7 = grep("^D7", colnames(otu), value = TRUE)
)

sample_n = tibble(
  Treatment = names(sample_groups),
  No_replicates = sapply(sample_groups, length)
) %>%
  mutate(Treatment = factor(Treatment, levels = treatment_order)) %>%
  arrange(Treatment)

print(sample_n)

min_n = min(sample_n$No_replicates)
if (any(n_grid > min_n)) {
  stop("All n_grid values must be <= the minimum replicate number across treatments: ", min_n)
}


# One bit per treatment. This vectorized form counts the exact intersections
# in the original order, without pasting strings for each OTU in every draw.
otu_num = as.matrix(otu[, -1]) > 0
key_intersections = c("D0 only", "D1 only", "D3 only", "D5 only", "D6 only", "D7 only",
                      "D0&D1", "D0&D1&D3", "D0&D1&D3&D5&D6&D7",
                      "D1&D3&D5&D6&D7", "D3&D5&D6&D7", "D6&D7")
key_codes = vapply(strsplit(sub(" only$", "", key_intersections), "&", fixed = TRUE),
                   function(x) sum(2^(match(x, treatment_order) - 1)), numeric(1))

make_treatment_pa = function(otu_table, sample_groups, mode = "min_replicates",
                             min_replicates = 1, min_prop = NULL) {
  stopifnot(identical(names(sample_groups), treatment_order))
  vapply(sample_groups, function(cols) {
    detected_n = rowSums(otu_table[, cols, drop = FALSE])
    if (mode == "min_replicates") detected_n >= min_replicates else detected_n / length(cols) >= min_prop
  }, logical(nrow(otu_table)))
}

summarize_intersections = function(pa_table) {
  masks = as.vector(pa_table %*% 2^(seq_along(treatment_order) - 1))
  counts = tabulate(masks, nbins = 63)
  tibble(Metric = c(paste0("Total OTUs in ", treatment_order), paste0("Intersection: ", key_intersections)),
         Value = c(unname(colSums(pa_table)), counts[key_codes]))
}

## Convert one iteration's metric table into framework support indicators.
## These indicators are designed to support the manuscript framework:
## 1) D1 richness / D1-specific fraction remains detectable.
## 2) D0-D7 all-treatment shared core persists.
## 3) Multi-dilution shared fractions not including D0 persist.
## 4) Strong-dilution shared fraction persists.
framework_support_from_metrics = function(metric_df) {
  x = metric_df %>%
    select(Metric, Value) %>%
    deframe()

  total_metrics = paste0("Total OTUs in ", treatment_order)
  total_values = x[total_metrics]
  names(total_values) = treatment_order

  tibble(
    D1_has_highest_total_OTUs = total_values["D1"] == max(total_values, na.rm = TRUE),
    D1_total_rank = rank(-total_values, ties.method = "min")["D1"],
    D1_specific_positive = x["Intersection: D1 only"] > 0,
    D0_D1_shared_positive = x["Intersection: D0&D1"] > 0,
    All_treatment_shared_positive = x["Intersection: D0&D1&D3&D5&D6&D7"] > 0,
    D1_D3_D5_D6_D7_shared_positive = x["Intersection: D1&D3&D5&D6&D7"] > 0,
    D3_D5_D6_D7_shared_positive = x["Intersection: D3&D5&D6&D7"] > 0,
    D6_D7_shared_positive = x["Intersection: D6&D7"] > 0,
    D1_specific_count = x["Intersection: D1 only"],
    All_treatment_shared_count = x["Intersection: D0&D1&D3&D5&D6&D7"],
    D1_D3_D5_D6_D7_shared_count = x["Intersection: D1&D3&D5&D6&D7"],
    D3_D5_D6_D7_shared_count = x["Intersection: D3&D5&D6&D7"]
  )
}

############################################################
## 3. Original observed values from full data

pa_original = make_treatment_pa(
  otu_num,
  sample_groups,
  mode = main_presence_mode,
  min_replicates = main_min_replicates
)

observed_metrics = summarize_intersections(pa_original) %>%
  rename(Observed_value = Value)

observed_framework = framework_support_from_metrics(
  observed_metrics %>% rename(Value = Observed_value)
) %>%
  mutate(Analysis = "Original full data")

############################################################
## 4. Common-n equalized replicate-number analysis

equalized_iterations = map_dfr(n_grid, function(target_n) {

  map_dfr(seq_len(n_iter), function(i) {

    if (i %% 50 == 0 || i == 1 || i == n_iter) {
      message("Running n = ", target_n, ", iteration ", i, " / ", n_iter)
    }

    sampled_groups = lapply(sample_groups, function(cols) {
      sample(cols, size = target_n, replace = FALSE)
    })

    pa_i = make_treatment_pa(
      otu_num,
      sampled_groups,
      mode = main_presence_mode,
      min_replicates = main_min_replicates
    )

    summarize_intersections(pa_i) %>%
      mutate(
        Analysis = "Equalized replicate number",
        Iteration = i,
        `No. replicates per treatment` = target_n
      )
  })
})

equalized_summary = equalized_iterations %>%
  group_by(Analysis, `No. replicates per treatment`, Metric) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    `2.5% quantile` = quantile(Value, 0.025, na.rm = TRUE),
    `97.5% quantile` = quantile(Value, 0.975, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(observed_metrics, by = "Metric") %>%
  mutate(
    `Observed within 95% interval` =
      Observed_value >= `2.5% quantile` &
      Observed_value <= `97.5% quantile`,
    `Mean relative to observed` = if_else(Observed_value == 0, NA_real_, Mean / Observed_value),
    `Median relative to observed` = if_else(Observed_value == 0, NA_real_, Median / Observed_value)
  )

## n = 14 as the primary reference trend
equalized_n14_reference = equalized_summary %>%
  filter(`No. replicates per treatment` == 14) %>%
  select(Metric,
         Median_n14 = Median,
         Mean_n14 = Mean,
         `2.5% quantile_n14` = `2.5% quantile`,
         `97.5% quantile_n14` = `97.5% quantile`)

trend_vs_n14 = equalized_summary %>%
  left_join(equalized_n14_reference, by = "Metric") %>%
  mutate(
    `Median relative to n14` = if_else(Median_n14 == 0, NA_real_, Median / Median_n14),
    `Mean relative to n14` = if_else(Mean_n14 == 0, NA_real_, Mean / Mean_n14),
    `Median difference from n14` = Median - Median_n14,
    `95% interval overlaps n14 interval` =
      (`2.5% quantile` <= `97.5% quantile_n14`) &
      (`97.5% quantile` >= `2.5% quantile_n14`)
  )

############################################################
## 5. Framework-support summaries by iteration

framework_by_iteration = equalized_iterations %>%
  group_by(`No. replicates per treatment`, Iteration) %>%
  group_modify(~ framework_support_from_metrics(.x)) %>%
  ungroup() %>%
  mutate(Analysis = "Equalized replicate number")

framework_summary = framework_by_iteration %>%
  group_by(Analysis, `No. replicates per treatment`) %>%
  summarise(
    Prob_D1_has_highest_total_OTUs = mean(D1_has_highest_total_OTUs, na.rm = TRUE),
    Median_D1_total_rank = median(D1_total_rank, na.rm = TRUE),
    Prob_D1_specific_positive = mean(D1_specific_positive, na.rm = TRUE),
    Prob_D0_D1_shared_positive = mean(D0_D1_shared_positive, na.rm = TRUE),
    Prob_all_treatment_shared_positive = mean(All_treatment_shared_positive, na.rm = TRUE),
    Prob_D1_D3_D5_D6_D7_shared_positive = mean(D1_D3_D5_D6_D7_shared_positive, na.rm = TRUE),
    Prob_D3_D5_D6_D7_shared_positive = mean(D3_D5_D6_D7_shared_positive, na.rm = TRUE),
    Prob_D6_D7_shared_positive = mean(D6_D7_shared_positive, na.rm = TRUE),
    Median_D1_specific_count = median(D1_specific_count, na.rm = TRUE),
    D1_specific_count_2.5 = quantile(D1_specific_count, 0.025, na.rm = TRUE),
    D1_specific_count_97.5 = quantile(D1_specific_count, 0.975, na.rm = TRUE),
    Median_all_treatment_shared_count = median(All_treatment_shared_count, na.rm = TRUE),
    All_treatment_shared_count_2.5 = quantile(All_treatment_shared_count, 0.025, na.rm = TRUE),
    All_treatment_shared_count_97.5 = quantile(All_treatment_shared_count, 0.975, na.rm = TRUE),
    Median_D1_D3_D5_D6_D7_shared_count = median(D1_D3_D5_D6_D7_shared_count, na.rm = TRUE),
    D1_D3_D5_D6_D7_shared_count_2.5 = quantile(D1_D3_D5_D6_D7_shared_count, 0.025, na.rm = TRUE),
    D1_D3_D5_D6_D7_shared_count_97.5 = quantile(D1_D3_D5_D6_D7_shared_count, 0.975, na.rm = TRUE),
    Median_D3_D5_D6_D7_shared_count = median(D3_D5_D6_D7_shared_count, na.rm = TRUE),
    D3_D5_D6_D7_shared_count_2.5 = quantile(D3_D5_D6_D7_shared_count, 0.025, na.rm = TRUE),
    D3_D5_D6_D7_shared_count_97.5 = quantile(D3_D5_D6_D7_shared_count, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

############################################################
## 6. Occupancy threshold sensitivity using full data
## This retains the original threshold analysis and can be shown next to common-n results.

threshold_settings = tribble(
  ~Threshold_type, ~mode, ~min_replicates, ~min_prop,
  ">=1 replicate",   "min_replicates", 1, NA_real_,
  ">=2 replicates",  "min_replicates", 2, NA_real_,
  ">=5% replicates", "min_prop", NA_real_, 0.05,
  ">=10% replicates", "min_prop", NA_real_, 0.10
)

occupancy_summary = pmap_dfr(
  threshold_settings,
  function(Threshold_type, mode, min_replicates, min_prop) {
    pa_t = make_treatment_pa(
      otu_num,
      sample_groups,
      mode = mode,
      min_replicates = min_replicates,
      min_prop = min_prop
    )

    summarize_intersections(pa_t) %>%
      mutate(
        Analysis = "Occupancy threshold",
        Threshold_type = Threshold_type
      )
  }
) %>%
  left_join(observed_metrics, by = "Metric") %>%
  mutate(`Relative to original` = if_else(Observed_value == 0, NA_real_, Value / Observed_value))
write_csv(observed_metrics, file.path(out_dir, "Observed_full_data.csv"))
write_csv(equalized_summary, file.path(out_dir, "Equalized_summary_all_n.csv"))
write_csv(trend_vs_n14, file.path(out_dir, "Trend_vs_n14.csv"))
write_csv(framework_by_iteration, file.path(out_dir, "Framework_by_iteration.csv"))
write_csv(framework_summary, file.path(out_dir, "Framework_summary.csv"))
write_csv(occupancy_summary, file.path(out_dir, "Occupancy_threshold_summary.csv"))
write_csv(equalized_iterations, file.path(out_dir, "Full_equalized_iterations.csv"))

write_csv(sample_n, file.path(out_dir, "Sample_numbers.csv"))
parameters = data.frame(Parameter = c("treatment_order", "n_grid", "n_iter", "presence_mode",
                                      "min_replicates", "random_seed"),
                        Value = c(paste(treatment_order, collapse = ", "), paste(n_grid, collapse = ", "),
                                  n_iter, main_presence_mode, main_min_replicates, 123))
write_csv(parameters, file.path(out_dir, "Analysis_parameters.csv"))

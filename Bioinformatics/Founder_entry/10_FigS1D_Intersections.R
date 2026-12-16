############################################################################
# Figure S1D. Reuse treatment groups and functions from 09_CommonN_Intersections.R

## 4. Original observed values

pa_original = make_treatment_pa(otu_num,  sample_groups,
                                mode = "min_replicates",  min_replicates = 1 )

observed_metrics = summarize_intersections(pa_original) %>%
  rename(Observed_value = Value)

## 5. Equalized replicate number analysis

set.seed(123)

target_n = min(sapply(sample_groups, length))
n_iter = 1000

equalized_iterations = map_dfr(seq_len(n_iter), function(i) {

  ## 5 iter -> show the process
  if (i %% 100 == 0 || i == n_iter) {
    message("Running iteration ", i, " / ", n_iter)
  }

  sampled_groups = lapply(sample_groups, function(cols) {
    sample(cols, size = target_n, replace = FALSE)
  })

  pa_i = make_treatment_pa(
    otu_num,
    sampled_groups,
    mode = "min_replicates",
    min_replicates = 1
  )

  summarize_intersections(pa_i) %>%
    mutate(
      Analysis = "Equalized replicate number",
      Iteration = i,
      `No. replicates per treatment` = target_n
    )
})

equalized_summary = equalized_iterations %>%
  group_by(Analysis, `No. replicates per treatment`, Metric) %>%
  summarise(Mean = mean(Value, na.rm = TRUE),
            SD = sd(Value, na.rm = TRUE),
            Median = median(Value, na.rm = TRUE),
            `2.5% quantile` = quantile(Value, 0.025, na.rm = TRUE),
            `97.5% quantile` = quantile(Value, 0.975, na.rm = TRUE),
            .groups = "drop"  ) %>%
  left_join(observed_metrics, by = "Metric") %>%
  mutate(
    `Observed within 95% interval` =
      Observed_value >= `2.5% quantile` &
      Observed_value <= `97.5% quantile`   )

## ---------------------------------------------------------
## 6. Occupancy threshold analysis

threshold_settings = tribble(~Threshold_type, ~mode, ~min_replicates, ~min_prop,
                             ">=1 replicate", "min_replicates", 1, NA_real_,
                             ">=2 replicates", "min_replicates", 2, NA_real_,
                             ">=5% replicates", "min_prop", NA_real_, 0.05,
                             ">=10% replicates", "min_prop", NA_real_, 0.10 )

occupancy_summary = pmap_dfr(
  threshold_settings,
  function(Threshold_type, mode, min_replicates, min_prop) {

    pa_t = make_treatment_pa(otu_num, sample_groups, mode = mode,
                             min_replicates = min_replicates, min_prop = min_prop )

    summarize_intersections(pa_t) %>%
      mutate(
        Analysis = "Occupancy threshold",
        Threshold_type = Threshold_type
      )
  }
) %>%
  left_join(observed_metrics, by = "Metric") %>%
  mutate(`Relative to original` = Value / Observed_value  )

write_csv(equalized_summary, file.path(OUT, "Equalized_replicate_summary.csv"))
write_csv(occupancy_summary, file.path(OUT, "Occupancy_threshold_summary.csv"))

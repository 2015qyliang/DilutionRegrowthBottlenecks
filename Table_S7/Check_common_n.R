# Check all nine data sheets for the common-n and occupancy analysis.
blocks = c("Sample_numbers", "Analysis_parameters", "Observed_full_data",
           "Equalized_summary_all_n", "Trend_vs_n14", "Framework_by_iteration",
           "Framework_summary", "Occupancy_threshold_summary", "Full_equalized_iterations")
ranges = c("A2:B7", "A2:B7", "A2:B19", "A2:L73", "A2:T73", "A2:O4001", "A2:V5",
           "A2:F73", "A2:E72001")
for (i in seq_along(blocks)) {
  actual = tab(file.path("Intersections", paste0(blocks[i], ".csv")))
  check(paste("S7", blocks[i]), actual, sheet(7, i + 1, ranges[i]))
}

# coding: utf-8
##########################################################################
# Compare every data row of S13 and S14 with the deposited workbooks.
# The files below contain only estimates recomputed by this module.
##########################################################################

library(readxl)
OUT = "results/_work/Assembly"
check_table = function(n, sheet, file, rows, tolerance = 1e-8) {
  input = file.path(paste0("Table_S", n), paste0("Table_S", n, ".xlsx"))
  ref = read_excel(input, sheet = sheet, n_max = rows, .name_repair = "minimal")
  val = read.table(file.path(OUT, file), header = TRUE, check.names = FALSE,
                   sep = if (endsWith(file, ".csv")) "," else "\t",
                   stringsAsFactors = FALSE, na.strings = "", quote = "\"",
                   comment.char = "", row.names = NULL)
  stopifnot(nrow(val) == rows, identical(dim(ref), dim(val)))
  err = 0
  for (j in seq_len(ncol(ref))) {
    x = val[[j]]
    y = ref[[j]]
    if (!identical(is.na(x), is.na(y))) stop(file, ": NA mismatch at column ", j)
    if (is.numeric(y)) {
      if (!is.numeric(x)) stop(file, ": non-numeric estimate at column ", j)
      e = max(abs(x - y), na.rm = TRUE)
      if (!is.finite(e) || e > tolerance) stop(file, ": numeric mismatch at column ", j, ", max error ", e)
      err = max(err, e)
    } else if (!identical(as.character(x), as.character(y))) {
      stop(file, ": text mismatch at column ", j)
    }
  }
  message("S", n, " sheet ", sheet, " checked: ", rows, " rows.")
  data.frame(Table = paste0("S", n), Sheet_position = sheet, File = file, Rows = rows,
             Max_absolute_error = err, Tolerance = tolerance)
}

checks = rbind(
  check_table(13, 1, "PDiCAMP_processGroup.csv", 2122),
  check_table(13, 2, "Figure4ABC_iCAMP_process_summary.csv", 30),
  check_table(13, 3, "Figure4C_deterministic_stochastic_state_summary.csv", 6),
  check_table(13, 4, "TableS13_sheet4_Pool_size_raw_values.tsv", 14400),
  check_table(13, 5, "TableS13_sheet5_Pool_size_summary.tsv", 144),
  check_table(13, 6, "TableS13_sheet6_Pool_size_matched_contrasts.tsv", 16),
  check_table(13, 7, "TableS13_effect_sizes.csv", 5),
  check_table(14, 2, "TableS14_sheet2_full_bin_contributions.tsv", 3750),
  check_table(14, 3, "TableS14_sheet3_bin_statistics_by_treatment.tsv", 6),
  check_table(14, 4, "TableS14_sheet4_bin_taxonomy.tsv", 125)
)
write.table(checks, file.path(OUT, "check_tables.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

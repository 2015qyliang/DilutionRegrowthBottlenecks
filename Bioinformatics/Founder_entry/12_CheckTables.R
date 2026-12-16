############################################################################
# Check the output against the revised supplementary workbooks.

library(readxl)
library(data.table)

sheet = function(n, i, range) {
  as.data.frame(read_excel(file.path(paste0("Table_S", n), paste0("Table_S", n, ".xlsx")),
                           sheet = i, range = range, col_types = "text",
                           col_names = FALSE, .name_repair = "minimal"))
}

audit = list()
check = function(name, actual, expected, tolerance = 1e-8) {
  actual = as.data.frame(actual)
  stopifnot(identical(dim(actual), dim(expected)))
  for (j in seq_len(ncol(actual))) {
    x = actual[[j]]
    y = expected[[j]]
    if (is.numeric(x)) {
      goal = suppressWarnings(as.numeric(y))
      ok = (is.na(x) & is.na(y)) |
           (!is.na(goal) & !is.na(x) & abs(x - goal) <= tolerance * pmax(1e-300, abs(goal)))
    } else {
      x = as.character(x)
      ok = (is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & x == y)
    }
    if (!all(ok)) {
      i = which(!ok)[1]
      stop(sprintf("%s: row %s, column %s: %s vs %s", name, i, j, x[i], y[i]))
    }
  }
  audit[[name]] <<- data.frame(Block = name, Rows = nrow(actual), Columns = ncol(actual), Status = "PASS")
  message(name, " verified (", nrow(actual), " rows).")
}

tab = function(f) fread(file.path(OUT, f), na.strings = c("", "NA"), encoding = "UTF-8")
rad0 = tab("TableS2_D0pool.tsv")[n_OTUs == 2347]
source("Table_S2/Model_comparison.R", encoding = "UTF-8")
source("Table_S3/Entry_scenarios.R", encoding = "UTF-8")
codes = sheet(3, 1, "A2:A8")[[1]]
stopifnot(identical(codes, paste0("C", 1:7)))
for (pool_data in entry) {
  for (dl in DL) {
    stopifnot(identical(names(pool_data[[dl]]), codes), all(sapply(pool_data[[dl]], ncol) == 100))
  }
}

s4files = sort(list.files(OUT, pattern = "^TableS4_sheet.*[.]tsv$"))
stopifnot(length(s4files) == 4)
for (i in seq_along(s4files)) {
  cells = c("A2:O36", "A2:N36", "A2:L11", "A2:N36")[i]
  check(paste("S4", i), tab(s4files[i]), sheet(4, i, cells))
}

fate = tab("Fig2D_OTU_treatment_summary.csv")
source("Table_S5/Abundance_occupancy.R", encoding = "UTF-8")
fate[, retained := ifelse(retained, "Retained", "Not detected")]
expected = sheet(5, 3, "A2:K14083")
idx = match(paste(expected[[1]], expected[[3]]), paste(fate$OTUID, fate$Treatment))
stopifnot(!anyNA(idx), !anyDuplicated(idx))
check("S5 fate", fate[idx], expected)
fwrite(fate, file.path(OUT, "TableS5_sheet3_fate.tsv"), sep = "\t")
check("S5 effective founder number", tab("TableS5_sheet4_Effective_founder_number.tsv"), sheet(5, 4, "A2:K11"))
check("S5 fate statistics", tab("TableS5_sheet5_ASV_fate.tsv"), sheet(5, 5, "A2:R31"))
check("S5 read shares", tab("TableS5_sheet6_ASV_read_shares.tsv"), sheet(5, 6, "A2:N91"))
check("S5 correspondence", tab("TableS5_sheet7_OTU_ASV_correspondence.tsv"), sheet(5, 7, "A2:F7"))

pa = tab("Figure2E_OTU_treatment_presence_absence.csv")
source("Table_S6/Intersection_membership.R", encoding = "UTF-8")
source("Table_S7/Check_common_n.R", encoding = "UTF-8")
check("S7 intersections", tab("TableS7_ASV_intersections.tsv"), sheet(7, 13, "A2:L7"))
check("S8 dispersion", tab("TableS8_ASV_overdispersion.tsv"), sheet(8, 4, "A2:G37"))
if (resample) {
  for (nm in c("Summary_framework_by_treatment.csv", "Summary_framework_contrast.csv")) {
    check(paste("Fate", nm), tab(file.path("Fate", nm)), fread(file.path(DATA, nm)))
  }
  for (nm in c("Equalized_replicate_summary.csv", "Occupancy_threshold_summary.csv")) {
    check(paste("Intersections", nm), tab(nm), fread(file.path(DATA, nm)))
  }
}


fwrite(rbindlist(audit), file.path(OUT, "Founder_entry_checks.tsv"), sep = "\t")

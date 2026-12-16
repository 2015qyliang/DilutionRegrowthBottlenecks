# Table S12. Recompute the 2,400 common-n Monte Carlo fits.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

###############################################################################
## Common-n subsampling sensitivity analysis for zeta diversity
## Related to Fig. S3D-G
##
## Main logic:
## - All dilution treatments are covered at common n = 8, 10, 12, 14.
## - n = 14 is the primary narrative setting because it is the largest
##   replicate number shared by all treatments.
## - n = 8, 10 and 12 are used as trend-consistency checks.
###############################################################################

library(zetadiv)
library(tidyverse)
library(ggplot2)
library(ggsci)

set.seed(123)

treat_levels = c("D0", "D1", "D3", "D5", "D6", "D7")
dilution_rank = c(D0 = 0, D1 = 1, D3 = 3, D5 = 5, D6 = 6, D7 = 7)

n_grid = c(8, 10, 12, 14)

## Outer subsampling iterations.
n_iter = 100

## Monte Carlo samples inside Zeta.decline.mc.
## This follows the original Fig. S3D-G script.
zeta_sam = 1000
confint.level = 0.95

## The original calculation used parallel L'Ecuyer streams. Use the same
## generator before each per-task seed in the serial version.
RNGkind("L'Ecuyer-CMRG")
outdir = "Zeta"
dir.create(outdir, showWarnings = FALSE)
###############################################################################
## 1. Read and binarize OTU table

otu = read.table(file.path(input, "OTUtable.txt"),
                 header = TRUE, sep = "\t",
                 row.names = 1,
                 check.names = FALSE,
                 stringsAsFactors = FALSE)

data.spec = as.matrix(t(otu))
data.spec[data.spec != 0] = 1

sample_groups = lapply(treat_levels, function(g) {
  grep(paste0("^", g), rownames(data.spec), value = TRUE)
})
names(sample_groups) = treat_levels

sample_n = tibble(
  Group = names(sample_groups),
  Original_replicates = sapply(sample_groups, length)
)

print(sample_n)

if (min(sample_n$Original_replicates) < max(n_grid)) {
  stop("At least one treatment has fewer replicates than max(n_grid).")
}

###############################################################################
## 2. Helper functions

qfun = function(x, p) quantile(x, p, na.rm = TRUE)

extract_aic = function(zobj) {
  out = tibble(Model = c("Exponential", "PowerLaw"), AIC = NA_real_)

  if (!is.null(zobj$aic)) {
    aic_val = NULL
    if (is.data.frame(zobj$aic) && "AIC" %in% colnames(zobj$aic)) {
      aic_val = zobj$aic$AIC
    } else if (is.matrix(zobj$aic) && "AIC" %in% colnames(zobj$aic)) {
      aic_val = zobj$aic[, "AIC"]
    } else if (is.vector(zobj$aic)) {
      aic_val = as.numeric(zobj$aic)
    }
    if (!is.null(aic_val) && length(aic_val) >= 2) {
      out$AIC = as.numeric(aic_val[1:2])
    }
  }
  out
}

calc_curve_metrics = function(zeta_values, orders) {
  df = tibble(Order = orders, Zeta = zeta_values) %>%
    filter(!is.na(Zeta), Zeta > 0)

  if (nrow(df) < 3) {
    return(tibble(
      Exp_slope = NA_real_,
      Power_slope = NA_real_,
      Zeta_order1 = NA_real_,
      Zeta_order2 = NA_real_,
      Zeta_order3 = NA_real_,
      Zeta_last = NA_real_,
      Zeta_half_order = NA_real_,
      Last_over_first = NA_real_
    ))
  }

  exp_fit = try(lm(log(Zeta) ~ Order, data = df), silent = TRUE)
  power_fit = try(lm(log(Zeta) ~ log(Order), data = df), silent = TRUE)

  exp_slope = if (inherits(exp_fit, "try-error")) NA_real_ else coef(exp_fit)[["Order"]]
  power_slope = if (inherits(power_fit, "try-error")) NA_real_ else coef(power_fit)[["log(Order)"]]

  half_order = floor(max(orders) / 2)

  tibble(
    Exp_slope = exp_slope,
    Power_slope = power_slope,
    Zeta_order1 = zeta_values[orders == 1][1],
    Zeta_order2 = zeta_values[orders == 2][1],
    Zeta_order3 = zeta_values[orders == 3][1],
    Zeta_last = zeta_values[orders == max(orders)][1],
    Zeta_half_order = zeta_values[orders == half_order][1],
    Last_over_first = zeta_values[orders == max(orders)][1] / zeta_values[orders == 1][1]
  )
}

run_zeta_one = function(data_bin, orders, zeta_sam = 1000) {
  ## Remove all-zero OTUs within sampled subset
  data_bin = data_bin[, colSums(data_bin) > 0, drop = FALSE]
  data_df = as.data.frame(data_bin)

  Zeta.decline.mc(data_df,
                  xy = NULL,
                  orders = orders,
                  sam = zeta_sam,
                  confint.level = confint.level,
                  rescale = TRUE,
                  normalize = TRUE,
                  empty.row = "empty",
                  plot = FALSE)
}

summarise_one_zeta = function(zobj, group, common_n, iteration) {
  orders = seq_along(zobj$zeta.val)

  ## In zetadiv::Zeta.decline.mc(), zeta.val has length equal to the
  ## number of orders, whereas ratio usually has length (number of orders - 1),
  ## because it represents decline between consecutive zeta orders.
  ## To store zeta and ratio in one long table, we pad ratio to the same length.
  ## Here Ratio at Order = k is interpreted as the decline ratio from order
  ## k - 1 to order k; therefore Order = 1 has no ratio and is set to NA.
  ratio_raw = as.numeric(zobj$ratio)
  if (length(ratio_raw) == length(orders) - 1) {
    ratio_pad = c(NA_real_, ratio_raw)
  } else if (length(ratio_raw) == length(orders)) {
    ratio_pad = ratio_raw
  } else {
    warning("Unexpected ratio length: zeta length = ", length(orders),
            ", ratio length = ", length(ratio_raw),
            ". Ratio will be padded/truncated to match zeta orders.")
    ratio_pad = rep(NA_real_, length(orders))
    keep_n = min(length(ratio_raw), length(orders))
    ratio_pad[seq_len(keep_n)] = ratio_raw[seq_len(keep_n)]
  }

  curve_df = tibble(
    Common_n = common_n,
    Iteration = iteration,
    Group = group,
    Order = orders,
    Zeta = as.numeric(zobj$zeta.val),
    Ratio = ratio_pad
  )

  aic_df = extract_aic(zobj) %>%
    mutate(Common_n = common_n,
           Iteration = iteration,
           Group = group)

  metrics_df = calc_curve_metrics(as.numeric(zobj$zeta.val), orders) %>%
    mutate(Common_n = common_n,
           Iteration = iteration,
           Group = group)

  delta = NA_real_
  if (all(!is.na(aic_df$AIC))) {
    delta = aic_df$AIC[aic_df$Model == "Exponential"] -
      aic_df$AIC[aic_df$Model == "PowerLaw"]
  }

  metrics_df = metrics_df %>%
    mutate(DeltaAIC_ExpMinusPower = delta,
           PowerLaw_better = ifelse(is.na(delta), NA, delta > 0))

  list(curve = curve_df, aic = aic_df, metrics = metrics_df)
}

###############################################################################
## 3. Run common-n subsampling zeta analysis
## Each task = one common-n x iteration x treatment zeta calculation.

run_one_task = function(task_row) {
  common_n = as.integer(task_row$Common_n)
  iter = as.integer(task_row$Iteration)
  g = as.character(task_row$Group)

  ## Deterministic seed for reproducible subsampling independent of worker order.
  seed_i = 1000000 + common_n * 10000 + iter * 100 + match(g, treat_levels)
  set.seed(seed_i)

  sample_ids = sample(sample_groups[[g]], size = common_n, replace = FALSE)
  data_g = data.spec[sample_ids, , drop = FALSE]

  zobj = try(
    run_zeta_one(data_g, orders = seq_len(common_n), zeta_sam = zeta_sam),
    silent = TRUE
  )

  if (inherits(zobj, "try-error")) {
    err = tibble(
      Common_n = common_n,
      Iteration = iter,
      Group = g,
      Error = as.character(zobj)
    )
    return(list(curve = NULL, aic = NULL, metrics = NULL, error = err))
  }

  one = summarise_one_zeta(zobj, g, common_n, iter)
  one$error = NULL
  return(one)
}

for (common_n in n_grid) {
  message("===== Common n = ", common_n, " =====")

  task_grid_n = tibble(
    Common_n = common_n,
    Iteration = rep(seq_len(n_iter), each = length(treat_levels)),
    Group = rep(treat_levels, times = n_iter)
  )

  ## Split into row-wise task objects. This avoids nested loops and makes checkpointing easy.
  tasks = split(task_grid_n, seq_len(nrow(task_grid_n)))

    res_n = lapply(seq_along(tasks), function(i) {
      if (i %% 50 == 0 || i == 1) {
        message("Running task ", i, " / ", length(tasks), " for common n = ", common_n)
      }
      run_one_task(tasks[[i]])
    })

  curve_n = bind_rows(lapply(res_n, `[[`, "curve"))
  aic_n = bind_rows(lapply(res_n, `[[`, "aic"))
  metrics_n = bind_rows(lapply(res_n, `[[`, "metrics"))
  error_n = bind_rows(lapply(res_n, `[[`, "error"))
  if(nrow(error_n)) stop("Zeta calculation failed for ", nrow(error_n), " tasks")
  stopifnot(nrow(metrics_n) == n_iter * length(treat_levels))
  write.csv(curve_n, file.path(outdir, paste0("curve_common_n", common_n, ".csv")), row.names = FALSE)
  write.csv(aic_n, file.path(outdir, paste0("aic_common_n", common_n, ".csv")), row.names = FALSE)
  write.csv(metrics_n, file.path(outdir, paste0("metrics_common_n", common_n, ".csv")), row.names = FALSE)
}

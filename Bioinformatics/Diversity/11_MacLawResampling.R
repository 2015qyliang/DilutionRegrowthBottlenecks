# Fig. S3A. Sensitivity of the three macroecological parameters to sample number.
# Run with Rscript Bioinformatics/Diversity/pipeline.R from the repository root.

## Subsampling robustness of macroecological abundance patterns
## underlying Fig. 3B

library(tidyverse)
library(pracma)
library(ggplot2)
library(patchwork)

## 1. Basic settings
otu_file = file.path(input, "OTUtable.txt")
treatment_order = c("D0", "D1", "D3", "D5", "D6", "D7")

n_iter = 1000

set.seed(123)

## 2. Read OTU table
otudf = read.table( otu_file, header = T, sep = "\t", row.names = 1, check.names = F )

sample_groups = list(D0 = grep("^D0", colnames(otudf), value = T),
                     D1 = grep("^D1", colnames(otudf), value = T),
                     D3 = grep("^D3", colnames(otudf), value = T),
                     D5 = grep("^D5", colnames(otudf), value = T),
                     D6 = grep("^D6", colnames(otudf), value = T),
                     D7 = grep("^D7", colnames(otudf), value = T) )
print(sapply(sample_groups, length))
target_n = min(sapply(sample_groups, length))

## 3. Function: create MacLaw-like long table
make_maclaw = function(otu_table, selected_samples) {

  sub_otu = otu_table[, selected_samples, drop = F]
  nreads = colSums(sub_otu)

  lawdf = sub_otu %>%
    as.data.frame() %>%
    rownames_to_column("otu_id") %>%
    pivot_longer( cols = -otu_id, names_to = "sample_id", values_to = "count" ) %>%
    filter(count != 0) %>%
    mutate( run_id = sample_id, project_id = substr(sample_id, 1, 2), classification = project_id )

  dfcount = data.frame( sample_id = names(nreads), nreads = as.numeric(nreads) )

  lawdf = merge(lawdf, dfcount, by = "sample_id", all.x = T)
  lawdf = lawdf[, c("otu_id", "count", "project_id", "sample_id","run_id", "nreads", "classification"  )]

  return(lawdf)
}

## 4. Functions from Figure 3B scripts
fun_erf = function(mu, c, m1, m2) {
  sigma = sqrt(-c * m1 + m2 + c * mu - m1 * mu)
  x = (c - mu) / sigma / sqrt(2)
  f = (mu - m1) * erfc(x) + exp(-x^2) * sqrt(2 / pi) * sigma
  return(f)
}

estimate_mean_f_safe = function(c, m1, m2) {
  out = tryCatch({
    mumin = (c * m1 - m2) / (c - m1)
    uniroot(
      fun_erf,
      c = c,
      m1 = m1,
      m2 = m2,
      interval = c(-50, mumin - 0.001),
      tol = 0.0001
    )$root
  }, error = function(e) {
    NA_real_
  })
  return(out)
}

## 5. Function: calculate macroecological parameters
calc_macro_params = function(lawdf) {

  summarydata = lawdf %>%
    group_by(project_id, classification) %>%
    summarise(n_of_runs = n_distinct(run_id),
              mean_nreads = mean(nreads),
              .groups = "drop" ) %>%
    filter(n_of_runs > 0) %>%
    mutate(idall = paste(project_id, classification))

  shortnames = data.frame( idall = summarydata$idall, sname = summarydata$project_id, scat = summarydata$project_id )

  proj = lawdf %>%
    group_by(project_id, classification, otu_id) %>%
    mutate(tf = mean(count / nreads),
           o = n(),
           tvpf = mean((count^2 - count) / nreads^2) ) %>%
    ungroup() %>%
    group_by(project_id, classification) %>%
    mutate(o = o / n_distinct(run_id)) %>%
    mutate( f = o * tf,  vf = o * tvpf ) %>%
    mutate(vf = vf - f^2) %>%
    ungroup() %>%
    mutate(idall = paste(project_id, classification)) %>%
    select(-tf, -tvpf) %>%
    left_join(shortnames, by = "idall")

  gamma_pars = proj %>%
    select(idall, sname, otu_id, o, f, vf) %>%
    mutate(cv = sqrt(vf / f^2)) %>%
    distinct() %>%
    mutate( beta = 1 / cv^2, theta = f / beta )

  ## ---------- AFD / Gamma shape ----------
  afd_raw = proj %>%
    filter(o > 0.9) %>%
    mutate(relative_abundance = count / nreads) %>%
    group_by(sname, otu_id) %>%
    mutate(otu_mean_relative_abundance = mean(relative_abundance, na.rm = T),
      normalized_fluctuation = relative_abundance / otu_mean_relative_abundance ) %>%
    ungroup() %>%
    filter(is.finite(normalized_fluctuation), normalized_fluctuation > 0 )

  afd_param = afd_raw %>%
    group_by(sname) %>%
    summarise(`AFD Gamma shape` = mean(normalized_fluctuation, na.rm = T)^2 / var(normalized_fluctuation, na.rm = T),
              `No. AFD observations` = n(),
              `No. AFD OTUs` = n_distinct(otu_id),
              .groups = "drop"  )

  ## ---------- Taylor's law slope ----------
  nbins = 20

  taylor_binned = gamma_pars %>%
    filter(f > 0, vf > 0) %>%
    group_by(idall, sname) %>%
    mutate(lf = log(f), dlf = (max(lf) - min(lf)) / nbins ) %>%
    mutate(b = as.integer((lf - min(lf)) / dlf)) %>%
    ungroup() %>%
    group_by(idall, sname, b) %>%
    summarise(vf = mean(vf, na.rm = T), f = mean(f, na.rm = T), .groups = "drop") %>%
    filter(f > 0, vf > 0) %>%
    mutate( log10_mean = log10(f),log10_variance = log10(vf)  )

  taylor_param = taylor_binned %>%
    group_by(sname) %>%
    group_modify(~ {
      fit = lm(log10_variance ~ log10_mean, data = .x)
      fit_sum = summary(fit)
      tibble(`Taylor slope` = coef(fit)[2],
             `Taylor intercept` = coef(fit)[1],
             `Taylor R2` = fit_sum$r.squared,
             `No. Taylor bins` = nrow(.x)    )  }) %>%
    ungroup()

  ## ---------- MAD / lognormal sigma ----------
  cutoffs = data.frame(
    sname = treatment_order,
    c = rep(-18, length(treatment_order))
  )

  mean_pars = gamma_pars %>%
    mutate(lf = log(f)) %>%
    left_join(cutoffs, by = "sname") %>%
    filter(lf > c) %>%
    group_by(idall, sname) %>%
    summarise(c = mean(c),
              m1 = mean(lf),
              m2 = mean(lf^2),
              ns_obs = n_distinct(otu_id),
              nf = sum(f),
              .groups = "drop"    ) %>%
    rowwise() %>%
    mutate(mu = estimate_mean_f_safe(c, m1, m2)) %>%
    mutate(sigma = sqrt(-c * m1 + m2 + c * mu - m1 * mu)) %>%
    ungroup() %>%
    mutate(stot = 2 * ns_obs / erfc((c - mu) / sigma / sqrt(2)) )

  mad_param = mean_pars %>%
    transmute(sname,
              `MAD meanlog` = mu,
              `MAD sdlog` = sigma,
              `MAD estimated species total` = stot,
              `No. MAD OTUs` = ns_obs )

  out = afd_param %>%
    full_join(taylor_param, by = "sname") %>%
    full_join(mad_param, by = "sname") %>%
    mutate(sname = factor(sname, levels = treatment_order) ) %>%
    arrange(sname)

  return(out)
}

## 6. Observed full-data parameters

all_samples = unlist(sample_groups)

law_observed = make_maclaw( otu_table = otudf, selected_samples = all_samples )

observed_params = calc_macro_params(law_observed) %>%
  mutate(Analysis = "Observed full data")

## Use the same corrected moments as calc_macro_params(), without rebuilding
## a long table for each of the 1,000 draws. Each column represents one bottle.
macro_by_group = function(g, cols) {
  count = as.matrix(otudf[, cols, drop = FALSE])
  count = count[rowSums(count) > 0, , drop = FALSE]
  nreads = colSums(count)
  occ = rowMeans(count > 0)
  p = sweep(count, 2, nreads, "/")
  x = p[occ > 0.9, , drop = FALSE]
  x = x / (rowSums(x) / rowSums(x > 0))
  x = x[x > 0]
  gamma = mean(x)^2 / var(x)

  f = rowMeans(p)
  vf = rowMeans(sweep(count^2 - count, 2, nreads^2, "/")) - f^2
  keep = f > 0 & vf > 0
  lf = log(f[keep])
  b = as.integer((lf - min(lf)) / (diff(range(lf)) / 20))
  x1 = log10(tapply(f[keep], b, mean))
  x2 = log10(tapply(vf[keep], b, mean))
  slope = cov(x1, x2) / var(x1)

  lf = log(f)
  lf = lf[lf > -18]
  m1 = mean(lf)
  m2 = mean(lf^2)
  mu = estimate_mean_f_safe(-18, m1, m2)
  sdlog = sqrt(18 * m1 + m2 - 18 * mu - m1 * mu)
  data.frame(sname = g, gamma, slope, sdlog)
}
metrics = c("AFD Gamma shape", "Taylor slope", "MAD sdlog")
calc_by_matrix = function(groups) {
  ans = do.call(rbind, Map(macro_by_group, names(groups), groups))
  colnames(ans)[2:4] = metrics
  ans
}
same_estimates = function(a,b) {
  stopifnot(isTRUE(all.equal(as.matrix(a[,metrics]), as.matrix(b[,metrics]),
                             check.attributes = FALSE, tolerance = 1e-8)))
}
same_estimates(calc_by_matrix(sample_groups), observed_params)
subsampled_list = vector("list", n_iter)
for(i in seq_len(n_iter)) {
  selected = lapply(sample_groups, sample, size = target_n, replace = FALSE)
  pars_i = calc_by_matrix(selected)
  if(i == 1) {
    original = calc_macro_params(make_maclaw(otudf, unlist(selected)))
    same_estimates(pars_i, original)
  }
  subsampled_list[[i]] = mutate(pars_i, Iteration = i)
}
subsampled_params = bind_rows(subsampled_list)
stopifnot(nrow(subsampled_params) == 6000L,
          all(table(subsampled_params$Iteration, subsampled_params$sname) == 1L))
write.csv(subsampled_params, "Sup_Fig_S3_Macro_iterations.csv", row.names = FALSE)

## 8. Summarise subsampling results
metrics_to_plot = c( "AFD Gamma shape", "Taylor slope", "MAD sdlog" )

sub_long = subsampled_params %>%
  select(sname, Iteration, all_of(metrics_to_plot)) %>%
  pivot_longer(cols = all_of(metrics_to_plot),
               names_to = "Metric",
               values_to = "Value"   )

obs_long = observed_params %>%
  select(sname, all_of(metrics_to_plot)) %>%
  pivot_longer(cols = all_of(metrics_to_plot),
               names_to = "Metric",
               values_to = "Observed value"   )

summary_sub = sub_long %>%
  group_by(sname, Metric) %>%
  summarise(Mean = mean(Value, na.rm = T),
            SD = sd(Value, na.rm = T),
            Median = median(Value, na.rm = T),
            `2.5% quantile` = quantile(Value, 0.025, na.rm = T),
            `97.5% quantile` = quantile(Value, 0.975, na.rm = T),
            .groups = "drop" ) %>%
  left_join(obs_long, by = c("sname", "Metric")) %>%
  mutate(`Observed within 95% interval` = `Observed value` >= `2.5% quantile` - 1e-12 & `Observed value` <= `97.5% quantile` + 1e-12,
    sname = factor(sname, levels = treatment_order),
    Metric = factor(Metric, levels = metrics_to_plot,
                    labels = c( "AFD: Gamma shape", "Taylor's law: slope", "MAD: lognormal sdlog" )
                    )
  )


source(file.path(root, "Supplementary_Fig_S3/FigS3A_MacLaw.R"), local = TRUE, encoding = "UTF-8")

write.csv(summary_sub, "Sup_Fig_S3_MacroRobustness.csv", row.names = FALSE)

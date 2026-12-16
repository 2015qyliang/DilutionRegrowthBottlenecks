############################################################################
# Supplementary Figure S1B-D. Subsampling and threshold checks

FATE = if (resample) file.path(OUT, "Fate") else DATA
INTS = if (resample) OUT else DATA
# Supply each panel with the exact source rows used for the rendered version.
for (nm in c("Summary_framework_by_treatment.csv", "Summary_framework_contrast.csv"))
  stopifnot(file.copy(file.path(FATE, nm), OUT, overwrite = TRUE))
if (!resample) for (nm in c("Equalized_replicate_summary.csv", "Occupancy_threshold_summary.csv"))
  stopifnot(file.copy(file.path(INTS, nm), OUT, overwrite = TRUE))

library(tidyverse)
library(ggplot2)
library(scales)
library(patchwork)

############################################################################
# Sensitivity plots

framework_treatment_summary = read.csv(file.path(FATE, "Summary_framework_by_treatment.csv"))

n_grid = c(8, 10, 12, 14)
treat_levels = c("D0", "D1", "D3", "D5", "D6", "D7")

# dilution_numeric = c("D0" = 0, "D1" = 1, "D3" = 3, "D5" = 5, "D6" = 6, "D7" = 7)
# diluted_treatments = c("D1", "D3", "D5", "D6", "D7")
# strong_treatments = c("D3", "D5", "D6", "D7")

dominance_cutoffs = c("0.01%" = 0.0001,
                      "0.1%"  = 0.001,
                      "1%"    = 0.01)
main_cutoff_label = "0.1%"

theme_pub = theme_bw() +
  theme(panel.background = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(face = "bold", size = 10, hjust = 0),
        axis.text = element_text(color = "black", size = 8),
        axis.title = element_text(color = "black", size = 8),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 8),
        legend.position = "bottom",
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 8))

isme_cols = c(
  "8"  = "#3A7D6B",   # muted teal-green
  "10" = "#D4943A",   # warm orange
  "12" = "#6E84B7",   # muted blue
  "14" = "#B85C74"    # muted rose  "#C05A78"
)

############################################################################
############################################################################
## treatment-level metrics under the original 0.1% cutoff.

plot_treat_main = framework_treatment_summary %>%
  filter(Cutoff_label == main_cutoff_label) %>%
  mutate(n_subsample = factor(n_subsample, levels = n_grid),
         Treatment = factor(Treatment, levels = treat_levels))

p_retgap = ggplot(plot_treat_main,
                  aes(x = Treatment,
                      y = retention_gap_Median,
                      ymin = retention_gap_Q2.5,
                      ymax = retention_gap_Q97.5,
                      color = n_subsample,
                      group = n_subsample)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.45), linewidth = 0.35, size = 0.3, shape = 16, alpha = 0.8) +
  scale_color_manual(values = isme_cols, breaks = names(isme_cols) ) +
  labs(title = "i. Retention gap: abundant - rare",
       x = NULL,
       y = "Difference in\nretained proportion",
       color = "Common n") +
  theme_pub

p_rareTL = ggplot(plot_treat_main,
                  aes(x = Treatment,
                      y = rare_transient_lost_Median,
                      ymin = rare_transient_lost_Q2.5,
                      ymax = rare_transient_lost_Q97.5,
                      color = n_subsample,
                      group = n_subsample)) +
  geom_pointrange(position = position_dodge(width = 0.45), linewidth = 0.35, size = 0.3, shape = 16, alpha = 0.8) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  scale_color_manual(values = isme_cols, breaks = names(isme_cols) ) +
  labs(title = "ii. Rare OTUs in transient/lost states",
       x = NULL,
       y = "Proportion of\nrare OTUs",
       color = "Common n") +
  theme_pub

p_shift_abund = ggplot(plot_treat_main %>% filter(Treatment != "D0"),
                       aes(x = Treatment,
                           y = abundant_shift_Median,
                           ymin = abundant_shift_Q2.5,
                           ymax = abundant_shift_Q97.5,
                           color = n_subsample,
                           group = n_subsample)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(position = position_dodge(width = 0.45), linewidth = 0.35, size = 0.3, shape = 16, alpha = 0.8) +
  scale_color_manual(values = isme_cols, breaks = names(isme_cols) ) +
  labs(title = "iii. Abundant OTU shift among retained OTUs",
       x = "Dilution treatment",
       y = expression(Median~Delta~log[10]~RA~vs~D0),
       color = "Common n") +
  theme_pub

fig_commonN_main = (p_retgap / p_rareTL / p_shift_abund) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(OUT, "FigS1B.pdf"), fig_commonN_main, width = 4, height = 5)

############################################################################
############################################################################
## threshold × n framework summaries.

framework_contrast_summary = read.csv(file.path(FATE, "Summary_framework_contrast.csv"))

selected_framework_metrics = c(
  "Mean retention gap: abundant minus rare, D1-D7",
  "Mean retention gap: abundant minus rare, D3-D7",
  "Mean rare-minus-abundant transient/lost gap, D3-D7",
  "Spearman rho: rare retained proportion vs dilution rank",
  "Mean abundant median log10 shift vs D0, D1-D7"
)

plot_framework = framework_contrast_summary %>%
  filter(Metric %in% selected_framework_metrics) %>%
  mutate(Cutoff_label = factor(Cutoff_label, levels = names(dominance_cutoffs)),
         n_subsample = factor(n_subsample, levels = n_grid),
         Metric = factor(Metric, levels = selected_framework_metrics))

cutoff_cols = c(
  "0.01%" = "#5B5B5B",   # charcoal grey
  "0.1%"  = "#7A5C99",   # muted purple; main cutoff
  "1%"    = "#8C7A3A"    # muted olive-brown
)

p_framework = ggplot(plot_framework,
                     aes(x = n_subsample,
                         y = Median,
                         ymin = Q2.5,
                         ymax = Q97.5,
                         color = Cutoff_label,
                         group = Cutoff_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey65") +
  geom_pointrange(position = position_dodge(width = 0.45), linewidth = 0.35, size = 0.5, shape = 17, alpha = 0.8) +
  scale_color_manual(values = cutoff_cols, breaks = names(cutoff_cols) ) +
  facet_wrap(~ Metric, scales = "free_y", ncol = 1) +
  labs( #title = "Threshold × common-n sensitivity of Fig. 2D framework metrics",
       x = "Common replicate number per treatment",
       y = "Median across subsampling iterations",
       color = "D0 cutoff") +
  theme_pub +
  theme(axis.title.y = element_text(size = 10),
        strip.text = element_text(size = 8, face = "bold"))

ggsave(file.path(OUT, "FigS1C.pdf"), p_framework, width = 4, height = 5)

############################################################################
# Figure S1D uses the original n = 14 run, with its own seed reset.
eq = read_csv(file.path(INTS, "Equalized_replicate_summary.csv"), show_col_types = FALSE)
occ = read_csv(file.path(INTS, "Occupancy_threshold_summary.csv"), show_col_types = FALSE)
## 2. Clean column names

clean_names_simple = function(x) {
  x %>%
    str_replace_all("%", "percent") %>%
    str_replace_all("[^A-Za-z0-9]+", "_") %>%
    str_replace_all("^_|_$", "") %>%
    str_to_lower()
}

names(eq) = clean_names_simple(names(eq))
names(occ) = clean_names_simple(names(occ))

## Expected columns after cleaning:
## Equalized_replicate_summary:
## analysis, no_replicates_per_treatment, metric, mean, sd, median,
## 2_5percent_quantile, 97_5percent_quantile, observed_value,
## observed_within_95percent_interval

## Occupancy_threshold_summary:
## metric, value, analysis, threshold_type, observed_value,
## relative_to_original

## 3. Select key metrics shown or discussed in Fig. 2E

selected_metrics = c(
  "Total OTUs in D1",
  "Intersection: D1 only",
  "Intersection: D0&D1",
  "Intersection: D0&D1&D3&D5&D6&D7",
  "Intersection: D1&D3&D5&D6&D7",
  "Intersection: D3&D5&D6&D7",
  "Total OTUs in D6",
  "Total OTUs in D7" )

metric_labels = c(
  "Total OTUs in D1" = "Total OTUs in D1",
  "Intersection: D1 only" = "D1-specific",
  "Intersection: D0&D1" = "D0 ∩ D1",
  "Intersection: D0&D1&D3&D5&D6&D7" = "All-treatment shared",
  "Intersection: D1&D3&D5&D6&D7" = "D1 ∩ D3 ∩ D5 ∩ D6 ∩ D7",
  "Intersection: D3&D5&D6&D7" = "D3 ∩ D5 ∩ D6 ∩ D7",
  "Total OTUs in D6" = "Total OTUs in D6",
  "Total OTUs in D7" = "Total OTUs in D7" )

selected_metrics = intersect(selected_metrics, unique(eq$metric))

eq_plot = eq %>%
  filter(metric %in% selected_metrics) %>%
  mutate(
    Metric_label = recode(metric, !!!metric_labels),
    Metric_label = factor(
      Metric_label,
      levels = rev(metric_labels[selected_metrics])
    )
  )

occ_plot = occ %>%
  filter(metric %in% selected_metrics) %>%
  mutate(
    Metric_label = recode(metric, !!!metric_labels),
    Metric_label = factor(
      Metric_label,
      levels = rev(metric_labels[selected_metrics])
    ),
    threshold_type = factor(
      threshold_type,
      levels = c( ">=1 replicate", ">=2 replicates", ">=5% replicates", ">=10% replicates" ),
      labels = c( "\u22651 rep.", "\u22652 reps.", "\u22655% reps.", "\u226510% reps." )
    )
  )

## 4. Panel A: equalized replicate-number sensitivity

pA = ggplot(eq_plot, aes(y = Metric_label)) +

  ## 95% interval from random subsampling
  geom_segment(aes(x = `2_5percent_quantile`, xend = `97_5percent_quantile`,yend = Metric_label ),
               linewidth = 0.55,  color = "grey40" ) +

  ## mean after equalized subsampling
  geom_point(aes(x = mean), shape = 21, size = 3.0,
             fill = "#4C78A8", alpha = 0.5,
             color = "black", stroke = 1  ) +

  ## observed value from original Fig. 2E
  geom_point(aes(x = observed_value), shape = 2, size = 3.0, color = "orange", stroke = 1  ) +

  labs( x = "OTU count", y = NULL, title = "i. Equalized replicate-number sensitivity"  ) +

  theme_bw() +
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        # panel.grid = element_blank(),
        plot.title = element_text( face = "bold", size = 10, color = "black" ),
        axis.text.x = element_text( color = "black", size = 8 ),
        axis.text.y = element_text( color = "black", size = 10 ),
        axis.title.x = element_text( color = "black", size = 10 ),
        plot.margin = margin(3, 3, 3, 3, unit = "mm")   )

## 5. Panel B: occupancy-threshold sensitivity

pB = ggplot(occ_plot, aes(x = threshold_type,y = Metric_label,fill = relative_to_original )) +
  geom_tile( color = "white", linewidth = 0.35  ) +
  geom_text( aes(label = value), size = 2.5, color = "black"  ) +
  scale_fill_gradient2( low = "#6BAED6", mid = "#F7F7F7", high = "#CB6A4A",
                        midpoint = 1, name = "Relative to\noriginal"  ) +

  labs( x = "Treatment-level presence threshold", y = NULL, title = "ii. Occupancy-threshold sensitivity"  ) +
  theme_bw() +
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        plot.title = element_text( face = "bold", size = 10, color = "black" ),
        axis.text.x = element_text( color = "black", size = 8, angle = 35, hjust = 1 ),
        axis.text.y = element_blank(),
        # axis.ticks.y = element_blank(),
        axis.title.x = element_text( color = "black", size = 10 ),
        legend.title = element_text( size = 8 ),
        legend.text = element_text(size = 7),
        plot.margin = margin(3, 3, 3, 3, unit = "mm")   )

## 6. Combine panels

figS1D = pA + pB +  plot_layout( widths = c(1.35, 1)  )

ggsave( file.path(OUT, "FigS1D.pdf"), figS1D, width = 8, height = 3, device = cairo_pdf )

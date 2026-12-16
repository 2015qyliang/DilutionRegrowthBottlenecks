# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

plot_metrics = c("Fraction_nonuniform_P", "Fraction_nonuniform_Q", "Median_VMR", "Fraction_low_occupancy")
metric_labs = c(Fraction_nonuniform_P = '"Non-uniform OTUs (" * italic(P) * ")"',           # italic P and q (R2m7)
                 Fraction_nonuniform_Q = '"Non-uniform OTUs (FDR " * italic(q) * ")"',
                 Median_VMR = '"Median variance-to-mean ratio"', Fraction_low_occupancy = '"Low-occupancy OTUs"')
isme_cols = c("8" = "#3A7D6B", "10" = "#D4943A", "12" = "#6E84B7", "14" = "#B85C74")
plot_df = quant %>% filter(Metric %in% plot_metrics) %>%
  mutate(Metric = factor(Metric, levels = plot_metrics), Group = factor(Group, levels = TR))
p_s2 = ggplot(plot_df, aes(x = Group, y = Median, color = factor(Common_n))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(ymin = Q2.5, ymax = Q97.5), width = 0.15, alpha = 0.6, linewidth = 0.35, position = position_dodge(width = 0.45)) +
  geom_point(size = 1, shape = 16, alpha = 0.8, position = position_dodge(width = 0.45)) +
  facet_wrap(~ Metric, scales = "free_y", ncol = 2, labeller = as_labeller(metric_labs, label_parsed)) +
  scale_color_manual(values = isme_cols, breaks = names(isme_cols)) +
  labs(x = "Dilution treatments", y = "Median across subsampling iterations", color = "Common n") +
  theme_bw() +
  theme(panel.background = element_blank(), plot.background = element_blank(), panel.grid = element_blank(),
        strip.background = element_blank(), axis.title = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 8, color = "black"), axis.text.y = element_text(size = 8, color = "black"),
        legend.position = "bottom")
ggsave(file.path(FIG, "Supplementary_Fig_S2.pdf"), p_s2, width = 5.5, height = 3.8, device = cairo_pdf)
ggsave(file.path(FIG, "Supplementary_Fig_S2.png"), p_s2, width = 5.5, height = 3.8, dpi = 300, device = ragg::agg_png, bg = "white")
say("Wrote Table S8 sheet TSVs, Fig3A_panel and Supplementary_Fig_S2 (PDF and PNG)")

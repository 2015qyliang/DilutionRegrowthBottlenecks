# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

###############################################################################
## 8. Plotting

mycols = pal_nejm()(6)

theme_zeta = theme_bw() +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        plot.background = element_blank(),
        strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold", size = 8, color = "black"),
        axis.text.x = element_text(size = 8, color = "black"),
        axis.text.y = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 9, color = "black"),
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        plot.title = element_text(size = 10))

plot_n14 = curve_summary %>% filter(Common_n == 14)

p_zeta_n14 = ggplot(plot_n14, aes(x = Order, y = Median_Zeta, color = Group, fill = Group, group = Group)) +
  geom_ribbon(aes(ymin = Q2.5_Zeta, ymax = Q97.5_Zeta), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = mycols, breaks = treat_levels) +
  scale_fill_manual(values = mycols, breaks = treat_levels) +
  labs(x = "Order", y = "Zeta diversity", title = "i. Zeta decay (n = 14)") +
  theme_zeta

p_ratio_n14 = ggplot(plot_n14, aes(x = Order, y = Median_Ratio, color = Group, fill = Group, group = Group)) +
  geom_ribbon(aes(ymin = Q2.5_Ratio, ymax = Q97.5_Ratio), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = mycols, breaks = treat_levels) +
  scale_fill_manual(values = mycols, breaks = treat_levels) +
  labs(x = "Order", y = "Zeta diversity ratio", title = "ii. Zeta ratio (n = 14)") +
  theme_zeta

aic_plot_n14 = aic_summary %>%
  filter(Common_n == 14) %>%
  mutate(Model = factor(Model, levels = c("Exponential", "PowerLaw")))

p_aic_n14 = ggplot(aic_plot_n14, aes(x = Group, y = Median_AIC, fill = Model)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_errorbar(aes(ymin = Q2.5_AIC, ymax = Q97.5_AIC),
                position = position_dodge(width = 0.75), width = 0.15, linewidth = 0.3) +
  scale_fill_manual(values = c("Exponential" = "#9DBA55", "PowerLaw" = "#44A9BD")) +
  labs(x = "Dilution treatment", y = "AIC", title = "iii. Model fits (n = 14)") +
  theme_zeta

if (requireNamespace("patchwork", quietly = TRUE)) {
  fig_primary = p_zeta_n14 + p_ratio_n14 + p_aic_n14 + patchwork::plot_layout(nrow = 1, guides = "collect")
  ggsave(file.path(outdir, "FigS_Zeta_commonN_primary_n14.pdf"), fig_primary, width = 9, height = 3)
}

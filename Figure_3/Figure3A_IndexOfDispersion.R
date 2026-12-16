# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

## Fig. 3A: one row (the normality row removed), y = log10 VMR, dashed line at the chi-square critical value
crit = data.frame(Group = factor(TR, levels = TR), n = unname(lengths(sample_groups))) %>%
  mutate(y = log10(qchisq(0.95, n - 1) / (n - 1)))
say("Critical VMR: %s", paste(sprintf("n = %d: %.2f", crit$n, 10^crit$y), collapse = "; "))
LAB_NO = "Not over-dispersed"; LAB_OD = "Over-dispersed (P \u2264 0.05)"
pd = full %>% filter(VMR > 0) %>% mutate(Result = factor(ifelse(P <= 0.05, LAB_OD, LAB_NO), levels = c(LAB_NO, LAB_OD)))
p3a = ggplot(pd, aes(x = fN, y = log10VMR, color = Result)) +
  geom_point(shape = 16, alpha = 0.2, size = 0.5) +
  geom_hline(data = crit, aes(yintercept = y), linetype = "dashed", linewidth = 0.35, colour = "grey15") +
  scale_color_manual(values = setNames(c("#f36e42", "#2e8abf"), c(LAB_NO, LAB_OD)), breaks = c(LAB_NO, LAB_OD),
                     labels = c(expression("Not over-dispersed" * phantom("()")),          # phantom: same height, aligned
                                expression("Over-dispersed (" * italic(P) <= "0.05)"))) +   # italic P (R2m7)
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2))) +
  labs(x = "Occurrence (bottles)", y = "Log10 (variance-to-mean ratio)", colour = NULL) +
  facet_grid(. ~ Group, scales = "free_x") +
  theme_bw() +
  theme(plot.background = element_blank(), panel.grid = element_blank(), strip.background = element_blank(),
        strip.text.x = element_text(size = 10, color = "black"), legend.position = "bottom",
        legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 9),
        axis.title = element_text(size = 10, color = "black"),
        axis.text = element_text(size = 6, color = "black"))
ggsave(file.path(FIG, "Fig3A_panel.pdf"), p3a, width = 6, height = 2.6, device = cairo_pdf)
ggsave(file.path(FIG, "Fig3A_panel.png"), p3a, width = 6, height = 2.6, dpi = 300, device = ragg::agg_png, bg = "white")

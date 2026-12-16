## ------------------------------------------------------------------ figure
fmt_p_pm = function(x) {
  if (x >= 0.001) return(sprintf('"%s"', formatC(signif(x, 2), format = "fg", digits = 2)))
  e = floor(log10(x)); mm = round(x / 10^e, 1)
  if (mm >= 10) { mm = mm / 10; e = e + 1 }
  sprintf('"%.1f" %%*%% 10^%d', mm, e)
}
pm = function(s) parse(text = s)[[1]]

theme_s6 = theme_bw() +
  theme(panel.grid = element_blank(), plot.background = element_blank(),
        plot.subtitle = element_text(size = 8), plot.tag = element_text(size = 11, face = "bold"),
        axis.text = element_text(size = 8, color = "black"), axis.title = element_text(size = 9),
        axis.title.x = element_blank(), strip.background = element_blank(),
        strip.text = element_text(size = 7, color = "black"), legend.position = "none")
box_layers = list(geom_boxplot(outlier.shape = NA, alpha = 0.6, linewidth = 0.2),
                   scale_fill_manual(values = group_pal, breaks = group_levels, drop = FALSE))

pA = ggplot(coverage_df, aes(x = Group, y = Coverage, fill = Group)) +
  box_layers +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1),
             size = 0.6, alpha = 0.55, shape = 16, colour = "grey15") +
  theme_s6 +
  labs(y = "Annotation coverage\n(fraction of reads)",
       subtitle = pm(sprintf('"Kruskal-Wallis:" ~ italic(H) == "%.1f" * "," ~ italic(P) == %s * "," ~ eta[H]^2 == "%.2f"',
                             H, fmt_p_pm(kw$p.value), eta2H)))

pB = ggplot(data.frame(PCoA1 = pc$points[, 1], PCoA2 = pc$points[, 2], Group = meta_func$Group),
             aes(x = PCoA1, y = PCoA2, color = Group)) +
  geom_point(size = 0.9, alpha = 0.6) +
  stat_ellipse(level = 0.95, linewidth = 0.3) +
  scale_colour_manual(values = group_pal, breaks = group_levels, drop = FALSE) +
  theme_s6 + theme(axis.title.x = element_text(size = 9)) +
  labs(x = sprintf("PCoA1 (%.1f%%)", pct[1]), y = sprintf("PCoA2 (%.1f%%)", pct[2]))

long = data.frame(Group = rep(meta_func$Group, length(focal_levels)),
                   Function = factor(rep(focal_levels, each = nrow(func_mat)), levels = focal_levels),
                   Abundance = unlist(func_mat[, focal_levels], use.names = FALSE))
pC = ggplot(long, aes(x = Group, y = Abundance, fill = Group)) +
  box_layers +
  facet_wrap(~ Function, scales = "free_y", ncol = 3, labeller = as_labeller(focal_names)) +
  theme_s6 + theme(strip.text = element_text(size = 8, color = "black")) +
  labs(y = "Functional abundance (% of all reads)")

figS6 = pA + pB + pC + plot_layout(design = "AC\nBC", widths = c(1, 2.3)) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUT, "Supplementary_Fig_S6.pdf"), figS6, width = 9.5, height = 5.4, device = cairo_pdf)

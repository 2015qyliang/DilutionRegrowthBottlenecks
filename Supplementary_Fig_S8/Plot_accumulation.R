# Plot Fig. S8 with the exact expectations and subsampling intervals.

pal <- setNames(ggsci::pal_nejm()(6), TR)
pA_d <- acc[, .(Group = factor(Group, TR), n, y = E_det, lo = det_lo, hi = det_hi)]
pB_d <- acc[n >= 8, .(Group = factor(Group, TR), n, y = E_8, lo = el8_lo, hi = el8_hi)]
panel <- function(d, ylab) {
  ggplot(d, aes(n, y, colour = Group, fill = Group)) +
    geom_vline(xintercept = 14, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.18, show.legend = FALSE) +
    geom_line(linewidth = 0.55) +
    geom_point(data = d[, .SD[which.max(n)], by = Group], size = 1.3, shape = 16) +
    scale_colour_manual(values = pal, breaks = TR, name = "Dilution treatment") +
    scale_fill_manual(values = pal, breaks = TR, guide = "none") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.7, size = 1.3))) +
    scale_x_continuous(breaks = c(1, 8, 14, 20, 30, 40), limits = c(1, 40), expand = expansion(mult = c(0.01, 0.03))) +
    scale_y_continuous(labels = scales::label_comma(), limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Number of samples", y = ylab) +
    theme_bw() +
    theme(panel.background = element_blank(), plot.background = element_blank(), panel.grid = element_blank(),
          axis.title = element_text(size = 10, colour = "black"), axis.text = element_text(size = 8, colour = "black"),
          legend.title = element_text(size = 9), legend.text = element_text(size = 8),
          legend.key.width = unit(16, "pt"), legend.key.height = unit(8, "pt"))
}
pA <- panel(pA_d, "Detected OTUs")
pB <- panel(pB_d, "OTUs present in \u2265 8 samples")
p <- (pA | pB) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), plot.tag = element_text(size = 11, face = "bold"))
ggsave(file.path(FIG, "Supplementary_Fig_S8.pdf"), p, width = 6.8, height = 3.1, device = cairo_pdf)
ggsave(file.path(FIG, "Supplementary_Fig_S8.png"), p, width = 6.8, height = 3.1, dpi = 300,
       device = ragg::agg_png, bg = "white")
say("Wrote TableS15_sheet6_OTU_accumulation.tsv (%d rows), R2M3_endpoint_summary.tsv, R2M3_MENA_majority_check.tsv and figures/Supplementary_Fig_S8 (PDF, PNG)", nrow(tab))

############################################################################
# Figure S1A. Use the alternative pool archived for the original ordinations.
SC = list()
for (dl in DL) {
  v = merged(dl, "all")
  # Binary Jaccard from intersections and union sizes, equivalent to
  # vegan::vegdist(v$m, "jaccard", binary = TRUE) for these nonempty rows.
  n = rowSums(v$m)
  overlap = tcrossprod(v$m)
  d = as.dist((outer(n, n, "+") - 2 * overlap) / (outer(n, n, "+") - overlap))
  pc = ape::pcoa(d)
  SC[["jaccard"]][[dl]] = data.frame(PCoA1 = pc$vectors[, 1], PCoA2 = pc$vectors[, 2],
                                      gps = factor(gsub("Obs", "Aobs", v$g)))
}
scores = bind_rows(SC[["jaccard"]], .id = "Treatment")
write_csv(scores, file.path(OUT, "FigS1A_coordinates.csv"))

LEG = c("Observed", "Random selection", "Observed probability", "Broken-stick", "Preemption",
         "Lognormal", "Zipf", "Zipf-Mandelbrot")
corner_for_label = function(sc) {          # the corner farthest from all points, bottom-right preferred
  u <- (sc$PCoA1 - min(sc$PCoA1)) / diff(range(sc$PCoA1)) * 0.9 + 0.05
  w <- (sc$PCoA2 - min(sc$PCoA2)) / diff(range(sc$PCoA2)) * 0.9 + 0.05
  cs <- list(br = c(1, 0), tr = c(1, 1), bl = c(0, 0), tl = c(0, 1))
  clear <- sapply(cs, function(cc) min(pmax(abs(u - cc[1]) / 0.30, abs(w - cc[2]) / 0.22)))
  if (clear["br"] >= 1) "br" else names(which.max(clear))
}
nice_pcoa = function(sc, dl) {
  cn <- corner_for_label(sc)
  ggplot(sc, aes(x = PCoA1, y = PCoA2, color = gps)) +
    geom_point(size = 0.75, alpha = 0.5, shape = 16) +
    geom_hline(yintercept = 0, colour = "#000000", linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "#000000", linetype = "dashed", linewidth = 0.4) +
    annotate("text", label = dl, size = 3.6,
             x = if (substr(cn, 2, 2) == "r") Inf else -Inf, y = if (substr(cn, 1, 1) == "b") -Inf else Inf,
             hjust = if (substr(cn, 2, 2) == "r") 1.35 else -0.35, vjust = if (substr(cn, 1, 1) == "b") -0.6 else 1.5) +
    scale_color_d3(labels = LEG, drop = FALSE) +
    scale_x_continuous(breaks = breaks_pretty(n = 3), labels = label_number(style_negative = "minus")) +
    scale_y_continuous(breaks = breaks_pretty(n = 3), labels = label_number(style_negative = "minus")) +
    guides(colour = guide_legend(nrow = 2, byrow = FALSE, override.aes = list(size = 2.4, alpha = 1))) +
    theme(aspect.ratio = 1,
          panel.background = element_rect(fill = "white", color = "black", linewidth = 0.6),
          panel.grid = element_blank(),
          axis.title = element_text(size = 10, color = "black"),
          axis.text.y = element_text(size = 8, hjust = 0.5, vjust = 0.5, color = "black", angle = 90),
          axis.text.x = element_text(size = 8, hjust = 0.5, color = "black"),
          axis.ticks = element_line(colour = "black", linewidth = 0.3),
          legend.title = element_blank(),
          legend.text = element_text(size = 9, color = "black", margin = margin(l = 1, r = 8)),
          legend.key = element_blank(),
          legend.key.size = unit(3.2, "mm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.position = "bottom")
}
row_of = function(method) wrap_plots(lapply(DL, function(dl) nice_pcoa(SC[[method]][[dl]], dl)), nrow = 1)
s1a = row_of("jaccard") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(OUT, "FigS1A_panel.pdf"), s1a, width = 8, height = 2.05, device = cairo_pdf)


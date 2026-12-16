p = ggplot() +
  geom_ribbon(data = d0c, aes(pool_size, ymin = 100 * lo, ymax = 100 * hi, fill = method), alpha = 0.18) +
  geom_line(data = d0c, aes(pool_size, 100 * med, colour = method), linewidth = 0.6) +
  geom_point(data = d0c, aes(pool_size, 100 * med, colour = method), size = 1.2) +
  geom_errorbar(data = trt, aes(x, ymin = 100 * lo, ymax = 100 * hi), width = 25, linewidth = 0.4, colour = "grey20") +
  geom_point(data = trt, aes(x, 100 * med), shape = 21, size = 2.2, fill = "white", colour = "grey20", stroke = 0.6) +
  geom_text(data = trt, aes(x, 100 * hi, label = Group), vjust = -0.7, size = 2.6, colour = "grey20") +
  annotate("point", x = 2347, y = D0_FULL, shape = 23, size = 2.2, fill = "grey55", colour = "grey20") +
  annotate("text", x = 2347, y = D0_FULL, label = "D0, all\n2,347 OTUs", hjust = 0.5, vjust = -0.6, size = 2.3, colour = "grey20", lineheight = 0.9) +
  scale_colour_manual(values = COL, labels = c(Random = "random draws", Weight = "abundance-weighted draws"), name = "D0, pool reduced:") +
  scale_fill_manual(values = COL, guide = "none") +
  scale_x_continuous(breaks = c(547, 847, 1147, 1447, 1747, 2047, 2347), limits = c(500, 2420)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), labels = function(x) paste0(x, "%")) +
  labs(x = "D0 OTU pool size (or total OTU richness of the diluted treatment)",
       y = "Deterministic contribution (HoS + HeS, %)") +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        legend.position = "top", legend.title = element_text(size = 7))
ggsave(file.path(OUT, "Supplementary_Fig_S5C.pdf"), p, width = 7, height = 3.2)

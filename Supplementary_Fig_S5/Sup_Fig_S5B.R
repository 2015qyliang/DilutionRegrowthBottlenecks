s1.blue = "#0072B2"
s1.orange = "#D55E00"

group.cols = c(D0 = "#A65E43",
               D1 = "#56B4E9",
               D3 = "#E69F00",
               D5 = "#009E73",
               D6 = "#7B3294",
               D7 = "#6A9FB5")
group.shapes = c(D0 = 24, D1 = 21, D3 = 21,
                 D5 = 21, D6 = 21, D7 = 21)

plot.df = state.summary
plot.df$Group = factor(plot.df$Group, levels = groups.order)
plot.df$N_label = factor(paste0("n = ", plot.df$N),
                         levels = paste0("n = ", n.grid))
plot.df$Stochastic_percent = plot.df$Stochastic_median * 100
plot.df$Stochastic_CI2.5_percent = plot.df$Stochastic_CI2.5 * 100
plot.df$Stochastic_CI97.5_percent = plot.df$Stochastic_CI97.5 * 100
plot.df$Deterministic_percent = plot.df$Deterministic_median * 100
plot.df$Deterministic_CI2.5_percent = plot.df$Deterministic_CI2.5 * 100
plot.df$Deterministic_CI97.5_percent = plot.df$Deterministic_CI97.5 * 100

region.df = do.call(rbind, lapply(levels(plot.df$N_label), function(nn){
  data.frame(
    N_label = nn,
    Region = rep(c("Deterministic-enriched", "Stochastic-dominated"), each = 3),
    x = c(0, 0, 85, 0, 85, 85),
    y = c(0, 85, 85, 0, 0, 85),
    stringsAsFactors = FALSE
  )
}))
region.df$N_label = factor(region.df$N_label, levels = levels(plot.df$N_label))

state.plot = ggplot() +
  geom_polygon(data = region.df,
               aes(x = x, y = y, group = Region, fill = Region),
               alpha = 0.08, color = NA, show.legend = FALSE) +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", linewidth = 0.55, color = "gray30") +
  geom_segment(data = plot.df,
               aes(x = Stochastic_CI2.5_percent,
                   xend = Stochastic_CI97.5_percent,
                   y = Deterministic_percent,
                   yend = Deterministic_percent,
                   color = Group),
               linewidth = 0.55, show.legend = FALSE) +
  geom_segment(data = plot.df,
               aes(x = Stochastic_percent,
                   xend = Stochastic_percent,
                   y = Deterministic_CI2.5_percent,
                   yend = Deterministic_CI97.5_percent,
                   color = Group),
               linewidth = 0.55, show.legend = FALSE) +
  geom_point(data = plot.df,
             aes(x = Stochastic_percent,
                 y = Deterministic_percent,
                 color = Group, fill = Group, shape = Group),
             size = 3.0, stroke = 0.75) +
  ggrepel::geom_text_repel(data = plot.df,
            aes(x = Stochastic_percent, y = Deterministic_percent, label = Group),
            size = 3, color = "gray15", seed = 12, max.overlaps = Inf,
            box.padding = 0.32, point.padding = 0.5, max.time = 3,
            max.iter = 5000, min.segment.length = 0, segment.size = 0.25) +
  facet_wrap(~ N_label, ncol = 2) +
  coord_fixed(xlim = c(0, 85), ylim = c(0, 85), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 80, 20)) +
  scale_y_continuous(breaks = seq(0, 80, 20)) +
  scale_fill_manual(values = c("Deterministic-enriched" = s1.blue,
                               "Stochastic-dominated" = s1.orange,
                               group.cols),
                    breaks = groups.order) +
  scale_color_manual(values = c(group.cols,
                                deterministic_label = s1.blue,
                                stochastic_label = s1.orange),
                     breaks = groups.order) +
  scale_shape_manual(values = group.shapes, breaks = groups.order) +
  labs(

    x = "Stochastic / dispersal-related contribution\n(DL + HD + DR, %)",
    y = "Deterministic contribution\n(HoS + HeS, %)",
    color = NULL,
    fill = NULL,
    shape = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.55),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    legend.position = "top",
    legend.justification = "center",
    legend.key = element_blank(),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    axis.title = element_text(size = 11),
    axis.text = element_text(color = "black")
  )

ggsave(file.path(OUT, "Supplementary_Fig_S5B.pdf"),
       plot = state.plot, width = 7, height = 7.5, units = "in")

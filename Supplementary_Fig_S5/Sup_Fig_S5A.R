library(patchwork)
axis_max_s5 = max(c(state_dat_s5_all$X + state_dat_s5_all$SE_X,
                     state_dat_s5_all$Y + state_dat_s5_all$SE_Y), na.rm = T)

axis_max_s5 = ceiling(axis_max_s5 / 10) * 10
axis_max_s5 = max(axis_max_s5, 80)


########################################################################################
## A small plotting function using the same visual logic as Figure 4C

plot_state_space = function(plotdf, xlab, ylab, titlelab) {

  ggplot(plotdf, aes(x = X, y = Y)) +

    annotate("polygon", x = c(0, 0, axis_max_s5),
             y = c(0, axis_max_s5, axis_max_s5),
             fill = "#DEEBF7", alpha = 0.45) +

    annotate("polygon", x = c(0, axis_max_s5, axis_max_s5),
             y = c(0, 0, axis_max_s5),
             fill = "#FEE8C8", alpha = 0.35) +

    geom_abline(intercept = 0, slope = 1,
                linetype = "dashed", linewidth = 0.55,
                color = "grey30") +

    geom_errorbar(aes(ymin = Y - SE_Y,
                      ymax = Y + SE_Y),
                  width = 0, linewidth = 0.4, color = "grey35") +

    geom_errorbar(orientation = "y", aes(xmin = X - SE_X,
                       xmax = X + SE_X),
                   width = 0, linewidth = 0.4, color = "grey35") +

    geom_point(aes(color = Group),
               shape = 16, size = 3.5, alpha = 0.75) +

    geom_text_repel(aes(label = Group),
                    size = 3.3,
                    color = "black",
                    min.segment.length = 0,
                    box.padding = 0.25,
                    point.padding = 0.2,
                    max.overlaps = 20) +

    annotate("text",
             x = axis_max_s5 * 0.3,
             y = axis_max_s5 * 0.33,
             label = "Equal contribution",
             angle = 45,
             color = "grey25",
             size = 2.8) +

    scale_color_manual(values = pal_nejm()(6),
                       breaks = c("D0", "D1", "D3", "D5", "D6", "D7")) +

    scale_x_continuous(limits = c(0, axis_max_s5),
                       breaks = seq(0, axis_max_s5, by = 20),
                       expand = c(0, 0)) +

    scale_y_continuous(limits = c(0, axis_max_s5),
                       breaks = seq(0, axis_max_s5, by = 20),
                       expand = c(0, 0)) +

    coord_fixed() +

    labs(x = xlab,
         y = ylab,
         title = titlelab) +

    theme_bw() +
    theme(plot.background = element_blank(),
          panel.background = element_blank(),
          panel.grid = element_blank(),
          plot.title = element_text(size = 10, face = "bold", color = "black"),
          axis.title = element_text(color = "black", size = 9),
          axis.text = element_text(color = "black", size = 8),
          legend.position = "none")
}


########################################################################################
pS5a = plot_state_space(
  state_dat_s5a,
  xlab = "DL + DR (%)",
  ylab = "HoS (%)",
  titlelab = "i. HoS vs DL + DR"
)

pS5b = plot_state_space(
  state_dat_s5b,
  xlab = "DR (%)",
  ylab = "HoS (%)",
  titlelab = "ii. HoS vs DR"
)

pS5 = pS5a + pS5b + patchwork::plot_layout(nrow = 1)
ggsave(file.path(OUT, "Supplementary_Fig_S5A.pdf"), pS5, width = 6.8, height = 3.6)

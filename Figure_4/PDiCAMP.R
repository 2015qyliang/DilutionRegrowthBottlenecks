# Plot the summaries produced by Bioinformatics/Assembly/02_ProcessFractions.R.
## ---------------------------------------------------------
## 4. Color palette

process_cols = c(
  "Homogeneous selection"   = "#E66101",  # orange
  "Heterogeneous selection" = "#FDB863",  # light orange
  "Dispersal limitation"    = "#1B9E77",  # teal
  "Homogenizing dispersal"  = "#7570B3",  # purple
  "Drift"                  = "#2166AC"   # blue
)

## ---------------------------------------------------------
## 5. Panel A: stacked barplot

pA = ggplot(process_summary, aes(x = Group, y = Mean_percent, fill = Process)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.35, alpha = 0.6  ) +
  scale_fill_manual(values = process_cols, labels = c("HoS","HeS","DL","HD","DR"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative contribution (%)", title = NULL) +
  theme_bw() +
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black", size = 8),
        axis.title = element_text(color = "black", size = 8),
        legend.key.height = unit(2, 'mm'),
        legend.key.width = unit(2, 'mm'),
        legend.position = "right",
        legend.title = element_text(),
        legend.text = element_text(size = 6)  )

## ---------------------------------------------------------
## 6. Panel B: HoS, DR and DL trends

trend_dat = process_summary %>%
  filter(Process_code %in% c("HoS", "DR", "DL")) %>%
  mutate(
    Process_trend = recode(
      Process_code,
      HoS = "Homogeneous selection",
      DR  = "Drift",
      DL  = "Dispersal limitation"
    ),
    Process_trend = factor(
      Process_trend,
      levels = c("Homogeneous selection", "Drift", "Dispersal limitation")
    )
  )

trend_cols = c(
  "Homogeneous selection" = "#E66101",
  "Drift" = "#2166AC",
  "Dispersal limitation" = "#1B9E77"
)

pB = ggplot(trend_dat, aes(x = Group, y = Mean_percent, group = Process_trend, color = Process_trend ) ) +
  geom_line(linewidth = 0.85, alpha = 0.6) +
  geom_point(size = 2.4, alpha = 0.6) +
  geom_errorbar(aes(ymin = Mean_percent - SE_percent, ymax = Mean_percent + SE_percent ),
                width = 0.12, linewidth = 0.45  ) +
  scale_color_manual(values = trend_cols, labels = c("HoS", "DR", "DL"), name = NULL) +
  scale_y_continuous(limits = c(0, 90), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0.02, 0.05))  ) +
  labs(x = NULL, y = "Relative contribution (%)", title = NULL) +
  theme_bw() +
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black", size = 8),
        axis.title = element_text(color = "black", size = 10),
        legend.key.height = unit(2, 'mm'),
        legend.key.width = unit(2, 'mm'),
        legend.position = "top",
        legend.title = element_text(),
        legend.text = element_text(size = 8)  )

## Axis upper limit
axis_max = max(c(state_dat$Deterministic + state_dat$SE_Deterministic,
                 state_dat$Stochastic + state_dat$SE_Stochastic),  na.rm = T )

axis_max = ceiling(axis_max / 10) * 10
axis_max = max(axis_max, 80)

pC = ggplot(state_dat,  aes(x = Stochastic,y = Deterministic  ) ) +

  ## Region above the 1:1 balance line

  annotate("polygon", x = c(0, 0, axis_max), y = c(0, axis_max, axis_max),
           fill = "#DEEBF7", alpha = 0.45  ) +

  ## Region below the 1:1 line
  annotate( "polygon", x = c(0, axis_max, axis_max), y = c(0, 0, axis_max),
            fill = "#FEE8C8", alpha = 0.35  ) +

  ## Balance line: deterministic = stochastic
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.6, color = "grey30"  ) +

  ## Trajectory along dilution order

  ## Error bars
  geom_errorbar(aes(ymin = Deterministic - SE_Deterministic,
                    ymax = Deterministic + SE_Deterministic),
                width = 0, linewidth = 0.45, color = "grey35" ) +

  geom_errorbar(orientation = "y", aes(xmin = Stochastic - SE_Stochastic, xmax = Stochastic + SE_Stochastic),
                 width = 0, linewidth = 0.45, color = "grey35"  ) +

  ## Points
  geom_point(aes(color = Group), shape = 16, size = 4,alpha = 0.7) +

  ## Labels
  geom_text_repel(aes(label = Group), size = 3.8,
                  color = "black", min.segment.length = 0,
                  box.padding = 0.3, point.padding = 0.25, max.overlaps = 20 ) +

  annotate("text",  x = axis_max * 0.31, y = axis_max * 0.34,
           label = "Deterministic = stochastic",
           angle = 45, color = "grey25", size = 3  ) +

  scale_color_manual(values = pal_nejm()(6), breaks = c('D0', 'D1', 'D3', 'D5', 'D6', 'D7')) +
  scale_x_continuous(limits = c(0, axis_max), breaks = seq(0, axis_max, by = 20), expand = c(0, 0) ) +
  scale_y_continuous(limits = c(0, axis_max), breaks = seq(0, axis_max, by = 20), expand = c(0, 0) ) +
  coord_fixed() +
  labs(x = "Stochastic / dispersal-related contribution\n(DL + HD + DR, %)",
       y = "Deterministic contribution\n(HoS + HeS, %)",
       title = NULL  ) +
  theme_bw() +
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.title = element_text(color = "black", size = 10 ),
        axis.text = element_text(color = "black", size = 8   ),
        legend.position = "none"   )

pD = ggplot(binConDF.filtCut, aes(x = Family, y = value.mean, fill = Process)) +
  geom_col(width = 0.7, alpha = 0.6, position = 'stack') +
  scale_fill_manual(values = c('#1B9E77', '#2166AC',  '#E66101'),
                    breaks = c('DL', 'DR', 'HoS')) +
  facet_grid(Group~., scales = 'free', space = 'free') +
  labs(x = NULL, y = 'log10(Relative importance\nof ecological process)') +
  theme_bw() +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        plot.background = element_blank(),
        strip.background = element_blank(),
        legend.position = 'top', legend.title = element_blank(),
        axis.title.x = element_text(size = 8,  color = 'black'),
        axis.text.y = element_text(size = 8,face = 'italic', color = 'black',
                                   hjust = 1, vjust = 0.5 ),
        axis.text.x = element_text(size = 8, color = 'black') )  + coord_flip()

ggsave(file.path(OUT, 'Figure4A.pdf'), pA, width = 3.5, height = 2.2 )
ggsave(file.path(OUT, 'Figure4B.pdf'), pB, width = 3.6, height = 2.65 )
ggsave(file.path(OUT, 'Figure4C.pdf'), pC, width = 4.6, height = 3.6 )
ggsave(file.path(OUT, 'Figure4D_TopBins_RelativeImportance.pdf'), pD, width = 4.3, height = 6.8 )

##############################################

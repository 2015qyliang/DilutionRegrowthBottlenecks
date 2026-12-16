# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

## 9. Plot Supplementary Fig. S3A

pS3A = ggplot(summary_sub, aes(x = sname)) +
  geom_linerange(aes( ymin = `2.5% quantile`, ymax = `97.5% quantile`), color = "grey45", linewidth = 0.55) +
  geom_point( aes(y = Mean), shape = 21, size = 3.0,
              fill = "#4C78A8", alpha = 0.5,
              color = "black", stroke = 1) +
  geom_point( aes(y = `Observed value`), shape = 2, size = 3.0, color = "orange", stroke = 1) +
  facet_wrap( ~ Metric, scales = "free_y", nrow = 1  ) +
  labs( x = "Dilution treatment", y = "Macroecological parameter value"  ) +
  # theme_classic(base_size = 10) +
  theme_bw() +
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        axis.text.x = element_text(color = "black", size = 9),
        axis.text.y = element_text(color = "black", size = 8),
        axis.title = element_text(color = "black", size = 10),
        # panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        plot.margin = margin(3, 3, 3, 3, unit = "mm")   )

pS3A

ggsave( "Sup_Fig_S3_MacroRobustness.pdf", pS3A, width = 7.2, height = 2.8 )

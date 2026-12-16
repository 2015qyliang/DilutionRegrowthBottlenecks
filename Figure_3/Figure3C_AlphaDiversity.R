# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

##############################################################################

unique(DFalpha.melt$Measure)

alphaDF = DFalpha.melt[DFalpha.melt$Measure %in% c('Observed', 'Simpson', 'Shannon', 'PD'), ]
alphaDF$Measure = factor(alphaDF$Measure, levels = c('Observed', 'Simpson', 'Shannon', 'PD'))

# boxcols = colorRampPalette(pal_npg(alpha = 0.75)(8))(length(unique(alphaDF$Group)))
set.seed(123)
p = ggplot(alphaDF, aes(x = Group, y = Value, fill = Group)) +
  geom_boxplot(alpha = 0.9, size = 0.1,
               outlier.color = 'grey50', outlier.size = 0.3) +
  geom_jitter(size = 1, alpha = 0.4, width = 0.24, shape = 16, color = 'grey50') +
  facet_wrap(facets = .~Measure, nrow = 1, scales = 'free_y') +
  # scale_fill_manual(values = rev(boxcols)) +
  scale_fill_manual(values = pal_nejm()(6),
                    breaks = c('D0', 'D1', 'D3', 'D5', 'D6', 'D7')) +
  labs(x = "Dilution treatment", y = "") + theme_bw()+
  theme(panel.grid = element_blank(),
        plot.background = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_blank(),
        axis.text.y = element_text(size = 8, hjust = 1, vjust = 0.5,
                                   color = 'black', angle = 0),
        axis.text.x = element_text(size = 10, hjust = 1, vjust = 0.5,
                                   color = 'black', angle = 90),
        legend.position = "none")

ggsave("AlphaPlot.pdf", p, units = "in", width = 7, height = 2.2)

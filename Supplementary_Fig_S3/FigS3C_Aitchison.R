# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

ait.p = ggplot(ait.df, aes(x = PCoA1, y = PCoA2, color = dclass)) +
  geom_point(size = 1.5, alpha = 0.8, shape = 16) +
  labs(x = paste0('PCoA1 (', eig.percent[1], '%)'),
       y = paste0('PCoA2 (', eig.percent[2], '%)'),
       caption = paste0('CLR/Aitchison PCoA; pseudocount = ', pseudo.count)) +
  scale_colour_manual(values = mycols,
                      breaks = c('D0', 'D1', 'D3', 'D5', 'D6', 'D7')) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
  theme_bw() +
  theme(panel.background = element_rect(fill = "white", color = "black"),
        panel.grid = element_blank(),
        plot.caption = element_text(size = 8, color = 'black'),
        axis.title = element_text(size = 10, color = 'black'),
        axis.text.y = element_text(size = 8, hjust = 0.5, vjust = 0.5,
                                   angle = 90, color = 'black'),
        axis.text.x = element_text(size = 8, color = 'black'),
        legend.position = "none" )

ggsave('Sup_Fig_S3_C_PCoA_CLR_Aitchison.pdf',
       ait.p, units = 'in', width = 2.5, height = 2.5)

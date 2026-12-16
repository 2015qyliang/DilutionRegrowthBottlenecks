# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

## Fig. 3D
newdf = nmds_scores %>% rename(dclass = "Dilution treatment")
nmds.p = ggplot(newdf, aes(x = NMDS1, y = NMDS2, color = dclass)) +
  geom_point(size = 1.5, alpha = 0.8, shape = 16) +
  labs(caption = paste0('Stress: ',
                        paste(round(nmds$stress, digits = 2), collapse = ', '))) +
  scale_colour_manual(values = pal_nejm()(6),
                      breaks = c('D0', 'D1', 'D3', 'D5', 'D6', 'D7')) +
  geom_hline(yintercept=0, colour="grey60", linetype="dashed")+
  geom_vline(xintercept=0, colour="grey60", linetype="dashed")+
  theme(panel.background = element_rect(fill="white", color="black"),
        panel.grid = element_blank(),
        plot.caption =  element_text(size = 10, color = 'black'),
        axis.title = element_text(size = 10, color = 'black'),
        axis.text.y = element_text(size = 8, hjust = 0.5, vjust = 0.5,
                                   angle = 90, color = 'black'),
        axis.text.x = element_text(size = 8, color = 'black'),
        legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 8),
        legend.key = element_blank())
ggsave('Figure3D_NMDS.pdf',  nmds.p, units = 'in', width = 3, height = 2.5)

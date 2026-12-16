# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

################################################

distmelt = function(d){
  d.melt = d %>% as.matrix %>% as.data.frame %>% tibble::rownames_to_column() %>% melt()
  d.melt$variable = as.character(d.melt$variable)
  return(d.melt[d.melt$variable > d.melt$rowname, ])
}

# Better combined graphs
plot_dm = function(df, ylab){
  return(
    ggplot(df, aes(y = variable, x = rowname, fill = value)) + geom_raster() +
      theme(panel.background = element_rect(fill="white", color="white"),
            strip.background = element_blank(),
            axis.text = element_blank(),
            axis.ticks = element_blank(),
            axis.title.x = element_blank(),
            axis.title.y = element_text(size = 10),
            panel.grid = element_blank(),
            panel.border = element_blank(),
            legend.position = "right",
            plot.title = element_text(size = 10, hjust = 0.5),
            legend.background = element_blank(),
            legend.key.width = unit(1.5, 'mm'),
            legend.key = element_blank(),
            legend.title = element_text(size = 6),
            legend.text = element_text(size = 6)) +
      labs(y = ylab, fill = "Binary\nJaccard\nDistance") +
      facet_grid(var_cat ~ row_cat, scales = "free", switch = "y")
  )
}

###########################################################

# Add columns listing the categories that the samples are in. Match them using grep.
fix_rows = function(df){
  df$Type = factor(df$Type, levels = c("Total", "Nestedness", "Turnover"))
  df$row_cat = 'D0'
  df$row_cat[grepl("D1", df$rowname, fixed = T)] = 'D1'
  df$row_cat[grepl("D3", df$rowname, fixed = T)] = 'D3'
  df$row_cat[grepl("D5", df$rowname, fixed = T)] = 'D5'
  df$row_cat[grepl("D6", df$rowname, fixed = T)] = 'D6'
  df$row_cat[grepl("D7", df$rowname, fixed = T)] = 'D7'
  df$row_cat = factor(df$row_cat, levels = c('D0', 'D1', 'D3','D5','D6', 'D7'))
  df$var_cat = 'D0'
  df$var_cat[grepl("D1", df$variable, fixed = T)] = 'D1'
  df$var_cat[grepl("D3", df$variable, fixed = T)] = 'D3'
  df$var_cat[grepl("D5", df$variable, fixed = T)] = 'D5'
  df$var_cat[grepl("D6", df$variable, fixed = T)] = 'D6'
  df$var_cat[grepl("D7", df$variable, fixed = T)] = 'D7'
  df$var_cat = factor(df$var_cat, levels = rev(c('D0', 'D1', 'D3','D5','D6', 'D7')))
  return(df)
}

bp = readRDS('Figure3E-betaPart.rds')
jaccard.melt = bp$beta.jac %>% distmelt()
turnover.melt = bp$beta.jtu %>% distmelt()
nestedness.melt = bp$beta.jne %>% distmelt()

# Merge for combined graph
jaccard.melt$Type = "Total"
turnover.melt$Type = "Turnover"
nestedness.melt$Type = "Nestedness"
all.melt = rbind(jaccard.melt, turnover.melt, nestedness.melt)

all.melt = all.melt %>% fix_rows

panels = lapply(levels(all.melt$Type), function(type) {
  df = all.melt[all.melt$Type == type, ]
  plot_dm(df, ylab = if(type == "Total") "Dilutions" else NULL) +
    scale_fill_viridis(limits = c(0, 1)) + ggtitle(type)
})
p1 = patchwork::wrap_plots(panels, nrow = 1, guides = "collect")
ggsave('Figure3E-betapart.pdf', p1, width = 8, height = 2.6)

dfrandom = read.table('S10C-simuRandomDelt.txt', header = T, sep = '\t')
dfrandom$Type = 'Random'
dftarget = read.table('S10C-simuTargetDelt.txt', header = T, sep = '\t')
dftarget$Type = 'Target'
colnames(dfrandom)[1] = colnames(dftarget)[1] = 'removed'
randomDF = rbind(dfrandom, dftarget)
randomDF = randomDF[!(is.na(randomDF$network)), ]

p = ggplot(randomDF, aes(x = network, y = remain.mean, fill = Type)) +
  geom_col(position = 'dodge', alpha = 0.6) +
  geom_errorbar(aes(ymin=remain.mean-remain.sd, ymax=remain.mean+remain.sd), 
                width=0.2, position=position_dodge(.9)) + 
  scale_fill_manual(values = c('#2F5D50', '#B7C9D3'), 
                    breaks = c('Random', 'Target'))+ 
  labs(x= NULL, y = 'Robustness') +
  theme( panel.background = element_rect(fill = NA, color = 'black'), 
         plot.background = element_blank(), 
         panel.grid = element_blank(), 
         axis.text.x = element_text(size = 8, color = "black", 
                                    hjust = 0.5, vjust = 0.5),
         axis.text.y = element_text(size = 8, angle = 90, color = "black",
                                    hjust = 0.5, vjust = 0.5),
         axis.title.y = element_text(size = 10), 
         strip.background = element_blank(),
         strip.text = element_blank(),
         legend.position = 'none')

ggsave('S10C-Simulation.pdf', p, units = 'in', width = 1.6, height = 1.5)

#######################################################################################################

# S10C ii

vulDF = read.table('S10C-EffiVulnDF.txt', header = T, sep = '\t', stringsAsFactors = F)

p = ggplot(vulDF, aes(x = Group, y = vulnerability, fill = Group)) +
  geom_col(width = 0.6, alpha = 0.6) +
  scale_fill_manual(values = pal_nejm()(6), 
                    breaks = c('D0', 'D1', 'D3', 'D5', 'D6', 'D7')) + 
  labs(x= NULL, y = 'Vulnerability') +
  theme( panel.background = element_rect(fill = NA, color = 'black'), 
         plot.background = element_blank(), 
         panel.grid = element_blank(), 
         axis.text.x = element_text(size = 8, color = "black",),
         axis.text.y = element_text(size = 8, angle = 90, color = "black", 
                                    hjust = 0.5, vjust = 0.5),
         axis.title.y = element_text(size = 10), 
         legend.position = 'none')

ggsave('S10C-Vulnerability.pdf', p, width = 1.6, height = 1.5 )

p = ggplot(DFpersist, aes(x = Group, y = Persistence, fill = Group)) +
  geom_col(width = 0.6, alpha = 0.6) + 
  scale_fill_manual(values = pal_nejm()(6)[2:6], 
                    breaks = c('D1', 'D3', 'D5', 'D6', 'D7'))+
  labs(x= NULL, y = 'Persistence of nodes') +
  theme(panel.background = element_rect(fill = NA, color = 'black'),
        plot.background = element_blank(),  
        panel.grid = element_blank(), 
        axis.text.x = element_text(size = 8, color="black", 
                                   vjust = 0.5, hjust = 0.5),
        axis.text.y = element_text(size = 8, angle = 90, color="black", 
                                   vjust = 0, hjust = 0.5),
        axis.title.y = element_text(size = 10), 
        legend.position = 'none')

ggsave('S10C-PersistenceNodes.pdf', p, width = 1.6, height = 1.5)

####################################################################################################
# Fig. S10D. Use the same selected nodes as Table S16, sheet 2.
gini = read.delim("../Large_modules.tsv", stringsAsFactors=FALSE)
fams = setdiff(names(which(table(gini$Family)>5)),c("uncultured","uncultured__bacterium"))
gini.f = gini[gini$Family %in% fams, c("Group", "Family")]
gini.f$Count = 1
df = summaryBy(Count ~ Group + Family, gini.f, FUN = sum)
colnames(df)[3] = "Count"
stopifnot(nrow(gini) == 283, length(fams) == 10)
write.table(df, "S10D_families.tsv", sep="\t", row.names=FALSE, quote=FALSE)

df$bubble_size = rescale(sqrt(df$Count), to = c(3.2, 14.5))
df$label_size  = rescale(sqrt(df$Count), to = c(1.9, 4.7))

p = ggplot(df, aes(x = Group, y = Family, size = Count, label = Count)) +
  geom_point(aes(size = bubble_size), color = '#DDE7F0') +
  geom_text(size = 2.45, color = '#3A0D14') +
  theme_bw() + 
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        legend.position = 'none',
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_text(size = 8, color = 'black', face = 'italic',
                                   hjust = 1, vjust = 0.5),
        axis.text.x = element_text(size = 8, color = 'black' ))

ggsave('S10D-largeFamily.pdf', p, width = 3.65, height = 1.95)

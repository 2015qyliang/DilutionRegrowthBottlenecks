# Run from the repository root with Rscript --vanilla Bioinformatics/Diversity/pipeline.R
# The pipeline supplies the calculated data and writes the panel under results/_work/Diversity/.

## Fig. S4
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
TR = c("D0", "D1", "D3", "D5", "D6", "D7")
COL = c("Fixed depth (23,462 reads)" = "#0072B2", "Equal coverage (97.7%)" = "#E69F00")   # Okabe-Ito blue / orange

s = fread(file.path(D, "fig_data_per_sample.tsv"))
s[, q0 := as.numeric(q0)]
L = rbind(data.table::melt(s, id.vars = c("sample", "treatment"), measure.vars = c("q0", "q1", "q2"))[, std := names(COL)[1]],
           data.table::melt(s, id.vars = c("sample", "treatment"), measure.vars = c("e0", "e1", "e2"))[, std := names(COL)[2]])
L[, q := factor(sub("^[qe]", "q = ", variable), levels = c("q = 0", "q = 1", "q = 2"))]
L[, treatment := factor(treatment, levels = TR)][, std := factor(std, levels = names(COL))]
pH = ggplot(L, aes(treatment, value, colour = std)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, linewidth = 0.35, position = position_dodge(0.72), fill = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.72, seed = 1), size = 0.55, alpha = 0.55) +
  facet_wrap(~ q, scales = "free_y") +
  scale_y_log10() + scale_colour_manual(values = COL, name = NULL) +
  labs(x = "Dilution treatment", y = "Hill number per bottle (log scale)") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "top",
        strip.background = element_rect(fill = "grey95", colour = NA))
ggsave(file.path(D, "Supplementary_Fig_S4.pdf"), pH, width = 7, height = 2.9)

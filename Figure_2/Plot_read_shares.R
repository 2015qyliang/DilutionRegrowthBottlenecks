# Figure 2D(iii). Source table from 06_ReadShare.R.
HERE = OUT
REF = file.path(OUT, "Neutral_share_test_by_treatment.tsv")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ABUND = "#0072B2"

# ---- read share of the D0-abundant OTUs in each bottle (same steps as 03_neutral_share_test.R)
otu = as.matrix(read.table(file.path(IN, "OTUtable.txt"), header = TRUE, sep = "\t", row.names = 1))
grp = read.table(file.path(IN, "samplesGroup.txt"), header = TRUE, sep = "\t")
G = setNames(grp$Group, grp$SampleID)
stopifnot(all(colnames(otu) %in% names(G)))
RA = sweep(otu, 2, colSums(otu), "/")
p0 = rowMeans(RA[, names(G)[G == "D0"]])
A = names(p0)[p0 >= 0.001]
stopifnot(length(A) == 110)
e = sum(p0[A])                                         # D0 share = neutral expectation

lev = c("D0", "D1", "D3", "D5", "D6", "D7")
pb = data.table(sample = colnames(RA), treatment = factor(G[colnames(RA)], levels = lev), share = colSums(RA[A, ]))
sm = pb[, {
  tt <- t.test(share, mu = e)
  list(n_bottles = .N, mean_share = mean(share), ci95_lo = tt$conf.int[1], ci95_hi = tt$conf.int[2],
       median_share = median(share), pct_bottles_below = 100 * mean(share < e),
       t_P = if (as.character(.BY$treatment) == "D0") NA_real_ else tt$p.value)
}, by = treatment][order(treatment)]

# ---- the numbers must be those of the share test (Table S5 sheet 6)
ref = fread(REF)[OTU_set == "D0-abundant (>=0.1%, 110 OTUs)"]
chk = merge(sm, ref[, .(treatment, ref_n = n_bottles, ref_mean = mean_share, ref_P = t_P)], by = "treatment")
stopifnot(nrow(chk) == 6, abs(round(e, 4) - ref$D0_share_expected[1]) < 1e-9, all(chk$n_bottles == chk$ref_n),
          all(abs(round(chk$mean_share, 4) - chk$ref_mean) < 1e-9),
          all(is.na(chk$ref_P) | abs(signif(chk$t_P, 3) / chk$ref_P - 1) < 1e-6))
out = copy(sm)[, D0_share := e]
num = c("D0_share", "mean_share", "ci95_lo", "ci95_hi", "median_share")
out[, (num) := lapply(.SD, round, 4), .SDcols = num]
out[, `:=`(pct_bottles_below = round(pct_bottles_below, 1), t_P = signif(t_P, 3))]
out = out[, .(treatment, n_bottles, D0_share, mean_share, ci95_lo, ci95_hi, median_share, pct_bottles_below, t_P)]
fwrite(out, file.path(HERE, "Fig2Diii_share_summary.tsv"), sep = "\t")
print(out)

# ---- legend keys: a dot for bottles, a dot with a bar for mean +/- 95% CI
key_bottle_mean = function(data, params, size) {
  if (identical(data$colour[1], "black")) {
    grid::grobTree(
      grid::segmentsGrob(0.5, 0.1, 0.5, 0.9, gp = grid::gpar(col = "black", lwd = 0.45 * .pt, lineend = "butt")),
      draw_key_point(transform(data, size = 1.7, alpha = 1, shape = 16, stroke = 0.5), params, size))
  } else {
    draw_key_point(transform(data, size = 1.1, alpha = 0.55, shape = 16, stroke = 0.5), params, size)
  }
}
keys = data.frame(treatment = factor("D0", levels = lev), share = NA_real_,
                   key = factor(c("Bottles", "Mean \u00b1 95% CI"), levels = c("Bottles", "Mean \u00b1 95% CI")))
expect = data.frame(yintercept = e, lab = "Neutral expectation")

theme_pub = theme_classic(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0, margin = margin(b = 1)),
        axis.text = element_text(color = "black", size = 8),
        axis.title = element_text(color = "black", size = 8),
        axis.title.y = element_text(color = "black", size = 10),
        legend.position = "top", legend.justification = "left", legend.direction = "horizontal",
        legend.box = "horizontal", legend.box.just = "left", legend.title = element_blank(),
        legend.text = element_text(size = 8, margin = margin(l = 2, r = 9)),
        legend.key.width = unit(9, "pt"), legend.key.height = unit(9, "pt"), legend.key.spacing.x = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -3, -4), legend.box.spacing = unit(2, "pt"),
        legend.spacing.x = unit(0, "pt"),
        panel.widths = unit(234.6, "pt"), panel.heights = unit(77.7, "pt"))

p = ggplot(pb, aes(treatment, share)) +
  geom_hline(data = expect, aes(yintercept = yintercept, linetype = lab), colour = "grey40", linewidth = 0.4) +
  geom_point(position = position_jitter(width = 0.16, height = 0, seed = 1), colour = ABUND, alpha = 0.45,
             size = 0.8, shape = 16) +
  geom_errorbar(data = sm, aes(x = treatment, ymin = ci95_lo, ymax = ci95_hi), inherit.aes = FALSE,
                width = 0.22, linewidth = 0.45, colour = "black") +
  geom_point(data = sm, aes(x = treatment, y = mean_share), inherit.aes = FALSE, colour = "black", size = 1.7) +
  geom_point(data = keys, aes(treatment, share, colour = key), na.rm = TRUE, key_glyph = key_bottle_mean) +
  scale_colour_manual(values = c("Bottles" = ABUND, "Mean \u00b1 95% CI" = "black")) +
  scale_linetype_manual(values = c("Neutral expectation" = "dashed")) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = c("0", "25", "50", "75", "100"),
                     expand = expansion(mult = c(0.02, 0.05))) +
  guides(colour = guide_legend(order = 1),
         linetype = guide_legend(order = 2, theme = theme(legend.key.width = unit(17, "pt")))) +
  labs(title = "iii. Read share of D0-abundant OTUs", x = NULL, y = "Read share (%)") +
  theme_pub

pdf(NULL)                                                 # measure the plot without writing Rplots.pdf
gt = ggplotGrob(p)
invisible(dev.off())
W = grid::convertWidth(sum(gt$widths), "in", valueOnly = TRUE)
H = grid::convertHeight(sum(gt$heights), "in", valueOnly = TRUE)
cat(sprintf("page %.3f x %.3f in (%.1f x %.1f pt)\n", W, H, 72 * W, 72 * H))
ggsave(file.path(HERE, "Fig2Diii_share_D0abundant.pdf"), p, width = W, height = H, units = "in", useDingbats = FALSE)

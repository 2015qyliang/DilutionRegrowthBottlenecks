##########################################################################
# S5C open circles summarize all runs. The table contrasts use matched sizes.
L[, Det := deterministic]
D0_FULL = state_dat$Deterministic[state_dat$Group == "D0"]
COL = c(Random = "#0072B2", Weight = "#D55E00")
d0c = L[Group == "D0", .(med = median(Det), lo = q(Det, .025), hi = q(Det, .975)), by = .(method, pool_size)]
trt = L[Group %in% c("D3", "D5", "D6", "D7"), .(med = median(Det), lo = q(Det, .025), hi = q(Det, .975)), by = Group]
trt[, x := RICH[Group]]

fwrite(trt, file.path(OUT, "Supplementary_Fig_S5C_diluted.tsv"), sep = "\t")
fwrite(d0c, file.path(OUT, "Supplementary_Fig_S5C_pool.tsv"), sep = "\t")
stopifnot(nrow(d0c) == 24L, nrow(trt) == 4L, length(D0_FULL) == 1L)

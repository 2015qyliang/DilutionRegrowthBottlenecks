############################################################################
# Figure 2B. Sequential entry scenarios, main and alternative source pools

library(vegan)
library(dplyr)

# Each column in a saved scenario represents one sequential replicate.
# The alternative pool uses the archived weights after the original text export.
# Both analyses simulate entry only.
otudf = read.table(file.path(IN, "OTUtable.txt"), header = TRUE, sep = "\t", row.names = 1)
zero = otudf[, grepl("D0", colnames(otudf)), drop = FALSE]
stopifnot(ncol(zero) == 14, nrow(otudf) == 3483)
rs = rowSums(zero)
rs = rs[rs > 0]
stopifnot(length(rs) == 2347)

# D0 profile in rank order (stable for ties, as sort() in the original scripts)
ord = order(rs, decreasing = TRUE, method = "radix")
ids = names(rs)[ord]
abund = as.integer(rs[ord] / ncol(zero))
abund[abund == 0] <- 1L

fit = data.frame(OTUID       = ids,
                  observed    = abund,
                  Brokenstick = as.numeric(rad.null(abund)$fitted.values),
                  preemption  = as.numeric(rad.preempt(abund)$fitted.values),
                  lognormal   = as.numeric(rad.lognormal(abund)$fitted.values),
                  zipf        = as.numeric(rad.zipf(abund)$fitted.values),
                  Mandelbrot  = as.numeric(rad.zipfbrot(abund)$fitted.values))

write.table(fit, file.path(OUT, "RankAbundanceFit_D0pool.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
entry = readRDS(file.path(DATA, "EntryScenarios.rds"))
stopifnot(length(entry) == 2, all(sapply(entry, length) == 5))

if (redraw) {
  for (poolname in c("D0", "all")) {
    if (poolname == "all") {
      fit = read.table(file.path(DATA, "RankAbundanceFit_all.txt"), header = TRUE, sep = "\t")
      # The archived draws tie source totals of zero and one in the input order.
      # This effective order was recovered from the archived C1 memberships.
      ids = rownames(zero)[order(pmax(rowSums(zero), 1), decreasing = TRUE, method = "radix")]
      fit$OTUID = ids
      stopifnot(length(ids) == 3483, setequal(ids, rownames(otudf)))
    }
    for (code in paste0("C", 1:7)) {
      cols <- c(C2 = "observed", C3 = "Brokenstick", C4 = "preemption", C5 = "lognormal", C6 = "zipf", C7 = "Mandelbrot")
      if (code == "C1") {
        w <- NULL
      } else {
        stopifnot(code %in% names(cols))
        w <- fit[[cols[[code]]]]
        w <- setNames(w / sum(w), fit$OTUID)
      }

      draw <- function(names_vec, times, frac, seed) {
        otuSeeds1 <- rep(names_vec, times = times)
        set.seed(seed)
        if (is.null(w)) {
          smpdf <- sample_frac(data.frame(otuSeeds1), size = frac, replace = FALSE)
        } else {
          otuSeeds.freq1 <- rep(w[names_vec], times = times)
          smpdf <- sample_frac(data.frame(otuSeeds1), weight = otuSeeds.freq1, size = frac, replace = FALSE)
        }
        sort(unique(as.character(smpdf$otuSeeds1)))
      }

      rdcount <- 100
      res <- list(`1` = list(), `3` = list(), `5` = list(), `6` = list(), `7` = list())
      t0 <- Sys.time()
      for (i in 1:rdcount) {
        r1 <- draw(ids, 10, 0.1, i)
        r3 <- draw(r1, 100, 0.01, i + rdcount * 2)
        r5 <- draw(r3, 100, 0.01, i + rdcount * 3)
        r6 <- draw(r5, 10, 0.1, i + rdcount * 4)
        r7 <- draw(r6, 10, 0.1, i + rdcount * 5)
        res[["1"]][[i]] <- r1; res[["3"]][[i]] <- r3; res[["5"]][[i]] <- r5; res[["6"]][[i]] <- r6; res[["7"]][[i]] <- r7
      }

      for (dilu in names(res)) {
        otulist <- res[[dilu]]
        allotu <- sort(unique(unlist(otulist)))
        m <- matrix(0L, nrow = length(allotu), ncol = rdcount, dimnames = list(allotu, paste0("R", 1:rdcount)))
        for (i in 1:rdcount) m[otulist[[i]], i] <- 1L
        # Compare as sets: matrix row order and rows containing only zeros have no effect.
        dl = paste0("D", dilu)
        archived = entry[[poolname]][[dl]][[code]]
        stopifnot(setequal(rownames(archived), allotu), all(m[rownames(archived), ] == archived))
        entry[[poolname]][[dl]][[code]] = m
      }
      message(poolname, " ", code, " checked")
    }
  }
  saveRDS(entry, file.path(OUT, "EntryScenarios.rds"))
}

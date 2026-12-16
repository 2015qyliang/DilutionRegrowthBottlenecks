# This is a design table. Check the names and count archived draws from each scenario.
scenarios = data.table(Code = names(entry[["D0"]][["D1"]]),
                       Strategy = c("Random select", "Obs. prob.", "Broken-stick", "Preemption",
                                    "Lognormal", "Zipf", "Mandelbrot"),
                       Weight = c("Equal probability", "D0 mean counts", "vegan::rad.null",
                                  "vegan::rad.preempt", "vegan::rad.lognormal",
                                  "vegan::rad.zipf", "vegan::rad.zipfbrot"))
check("S3 scenario codes and strategies", scenarios[, .(Code, Strategy)], sheet(3, 1, "A2:B8"))
stages = data.table(Source = c("D0", "D1", "D3", "D5", "D6"),
                    Treatment = c("D1", "D3", "D5", "D6", "D7"),
                    Copies_per_OTU = c(10L, 100L, 100L, 10L, 10L),
                    Fraction = c(0.1, 0.01, 0.01, 0.1, 0.1),
                    Seed_offset = c(0, 200, 300, 400, 500))
draws = rbindlist(lapply(names(entry), function(pool_name) {
  rbindlist(lapply(stages$Treatment, function(group) {
    m = entry[[pool_name]][[group]]
    data.table(Pool = pool_name, Treatment = group, Code = names(m),
               Draws = vapply(m, ncol, integer(1)), Pooled_OTUs = vapply(m, nrow, integer(1)))
  }))
}))
stopifnot(nrow(draws) == 70, all(draws$Draws == 100))
scenarios[, Draws_per_treatment := draws[Pool == "D0" & Treatment == "D1", Draws]]
scenarios[, Total_subsets := draws[Pool == "D0", sum(Draws), by = Code]$V1]
simulation_counts = paste(scenarios$Draws_per_treatment, "simulations per dilution level;",
                          scenarios$Total_subsets, "simulated subsets per strategy")
check("S3 simulation totals", data.frame(counts = simulation_counts), sheet(3, 1, "E2:E8"))
fwrite(scenarios, file.path(OUT, "TableS3_scenarios.tsv"), sep = "\t")
fwrite(stages, file.path(OUT, "TableS3_sampling_stages.tsv"), sep = "\t")
fwrite(draws, file.path(OUT, "TableS3_draw_counts.tsv"), sep = "\t")

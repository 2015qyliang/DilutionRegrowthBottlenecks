# Main-pool fit. Match the parameter rounding of the first data block in S2.
model_summary = copy(rad0[, .(model, par1, par2, par3, deviance, AIC, BIC)])
model_summary[model == "Null", model := "Null / broken-stick"]
model_summary[model == "Mandelbrot", model := "Zipf-Mandelbrot"]
for (nm in c("par1", "par2", "par3"))
  set(model_summary, j = nm, value = signif(model_summary[[nm]], 5))
for (nm in c("deviance", "AIC", "BIC"))
  set(model_summary, j = nm, value = round(model_summary[[nm]], 2))
target = sheet(2, 1, "A2:G6")
for (j in 2:4) target[[j]][target[[j]] == "—"] = NA_character_
check("S2 model fit", model_summary, target)
fwrite(model_summary, file.path(OUT, "TableS2_model_comparison.tsv"), sep = "\t", na = "—")

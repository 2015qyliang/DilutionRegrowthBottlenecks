# Class sizes from the treatment-level fate table and explicit occupancy definitions.
classes = fate[Treatment == "D0", .(OTUs = uniqueN(OTUID)), by = OTU_group][order(OTU_group)]
classes[, Definition := paste("D0-detected OTUs with D0 relative abundance", c(">=", "<"), dominance_cutoff)]
classes[, Figure := "Fig. 2D"]
setcolorder(classes, c("OTU_group", "Definition", "OTUs", "Figure"))
check("S5 abundance classes", classes, sheet(5, 1, "A2:D3"))
cutoffs = data.table(Occupancy = c("occupancy = 1", "0.5 < occupancy < 1",
                                 "0.25 < occupancy <= 0.5", "0 < occupancy <= 0.25", "occupancy = 0"),
                     Class = c("Persistent", "High", "Intermediate", "Transient", "Lost"))
check("S5 occupancy classes", cutoffs, sheet(5, 2, "A2:B6"))
fwrite(classes, file.path(OUT, "TableS5_sheet1_definition.tsv"), sep = "\t")
fwrite(cutoffs, file.path(OUT, "TableS5_sheet2_occupancy.tsv"), sep = "\t")

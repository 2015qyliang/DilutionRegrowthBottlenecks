# S6 orders ties by decreasing degree, then by the six binary indicators.
# The plot ranks only by intersection size. Its inset IDs are local to the plot.
groups = c("D0", "D1", "D3", "D5", "D6", "D7")
ints = tab("Figure2E_all_intersections.csv")
ints[, OTUs := NULL]
setorderv(ints, c("Intersection_size", "Degree", groups), c(-1L, -1L, rep(1L, 6)))
ints[Unique_to_one == TRUE, Intersection_label := paste(Intersection_label, "only")]
ints[, Intersection_ID := sprintf("I%03d", .I)]
setcolorder(ints, c("Intersection_ID", groups, "Intersection_size", "Degree",
                    "Intersection_label", "Shared_by_all", "Unique_to_one"))
check("S6 intersections", ints, sheet(6, 1, "A2:L61"))
membership = merge(pa, ints, by = groups, sort = FALSE)
membership[, Type := fifelse(Shared_by_all, "All-treatment shared",
                     fifelse(Unique_to_one, "Treatment-specific", "Multi-treatment shared"))]
membership[, Intersection_size := NULL]
setcolorder(membership, c("OTUID", groups, "Intersection_ID", "Intersection_label",
                          "Degree", "Type", "Shared_by_all", "Unique_to_one"))
setorder(membership, OTUID)
check("S6 OTU memberships", membership, sheet(6, 2, "A2:M3484"))
taxonomy = fread(file.path("Bioinformatics", "Diversity", "Data", "OTUTax.txt"),
                 colClasses = "character", na.strings = NULL)
stopifnot(setequal(taxonomy$OTUID, membership$OTUID), !anyDuplicated(taxonomy$OTUID))
check("S6 archived taxonomy", taxonomy, sheet(6, 3, "A2:G3484"))
fwrite(ints, file.path(OUT, "TableS6_sheet1_intersections.tsv"), sep = "\t")
fwrite(membership, file.path(OUT, "TableS6_sheet2_memberships.tsv"), sep = "\t")
fwrite(taxonomy, file.path(OUT, "TableS6_sheet3_taxonomy.tsv"), sep = "\t")

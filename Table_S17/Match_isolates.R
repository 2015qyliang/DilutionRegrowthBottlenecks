# Table S17. Compare the reconstructed membership, assignments and family counts with the workbook.
stopifnot(nrow(allstrains) == 3112, nrow(s17[[1]]) == 3112,
          all(!is.na(s17[[1]][, 9])), sum(s17[[1]][, 6] != "Not collected") == 196)
stopifnot(identical(sort(paste(allstrains$Group, allstrains$Strains)),
                    sort(paste(s17[[1]][, 1], s17[[1]][, 2]))))
target = s17[[2]]
stopifnot(nrow(matchTab)==nrow(target))
for (i in seq_len(4)) stopifnot(all(matchTab[[i]] == target[[i]]))
write.table(allstrains,"Isolate_records.tsv",sep="\t",quote=FALSE,row.names=FALSE)
hits = read.delim(file.path(dataPath, "Blast2Cultured.txt"), header = FALSE)
stopifnot(!anyDuplicated(hits$V1))
ids = match(matchTab[[1]], hits$V1)
# The retained historical mapping is the analysis checkpoint.
# A threshold-only reclassification is exported separately for the authors to reconcile.
stopifnot(!anyDuplicated(kept$V1))
pass = matchTab[[1]] %in% kept$V1
rule85 = !is.na(ids) & hits$V3[ids] >= 85
stopifnot(all(!is.na(ids[pass])), all(hits$V2[ids[pass]] == kept$V2[match(matchTab[[1]][pass], kept$V1)]))
audit = data.frame(OTU = matchTab[[1]], Group = matchTab[[3]], Best = hits$V2[ids],
                   PercentIdentity = hits$V3[ids], HistoricalMatch = pass, Meets85 = rule85)
write.table(audit, "Similarity_rule_audit.tsv", sep = "\t", na = "", quote = FALSE, row.names = FALSE)
cat("CHECK historical hits:", sum(pass), " 85% alone:", sum(rule85), "discordant node records:", sum(pass != rule85), "\n")
assigned = ifelse(pass, hits$V2[ids], "Not detected")
identity = ifelse(pass, hits$V3[ids], NA_real_)
stopifnot(length(assigned) == 209, length(unique(matchTab[[1]])) == 196, sum(pass) == 96,
          sum(identity >= 97, na.rm = TRUE) == 15,
          all(assigned == target[[5]]), all(identity[pass] == as.numeric(target[pass, 6])))
write.table(data.frame(OTU = matchTab[[1]], Module = matchTab[[2]], Group = matchTab[[3]],
                       Taxonomy=matchTab[[4]], Isolate = assigned, Identity = identity), "Node_mapping.tsv",
            sep = "\t", na = "Not detected", quote = FALSE, row.names = FALSE)
z = s17[[3]]
key = match(paste(z[, 1], z[, 2]), paste(plot_dat$Family, plot_dat$Group))
stopifnot(length(key) == 90, !anyNA(key), all(plot_dat$Count.sum[key] == as.numeric(z[, 3])),
          all(plot_dat$Total_isolates[key] == as.numeric(z[, 4])))
stopifnot(all(tolower(z[,5])==tolower(as.character(plot_dat$Candidate_responder[key]))),
          all(z[,6]==plot_dat$Family_label[key]))
cat("PASS S17. 3112 isolates, 209 node records, 96 archived matches, 15 at >=97%, 90 family-treatment cells.\n")

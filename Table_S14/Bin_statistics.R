# coding: utf-8
##########################################################################
# Table S14. The main bin assignment is fixed across all treatments.
# Occupancy uses the detected OTUs before missing values are filled.
##########################################################################

library(data.table)
tb = fread(file.path(IN, "PD.Taxon_Bin.csv"))
otu = as.matrix(read.table("Bioinformatics/Data/OTUtable.txt", header = TRUE,
                           sep = "\t", row.names = 1, check.names = FALSE))
grp = read.delim("Bioinformatics/Data/samplesGroup.txt")
G   = setNames(grp$Group, grp$SampleID)
binof = setNames(tb$Bin, tb[[1]])
stopifnot(nrow(tb) == 3483, uniqueN(tb$Bin) == 125, all(rownames(otu) %in% names(binof)))
TR  = c("D0", "D1", "D3", "D5", "D6", "D7")

s2 = rbindlist(lapply(TR, function(g) {
  X   = otu[, names(G)[G == g]] > 0
  det = rownames(X)[rowSums(X) > 0]
  nb  = table(binof[det])
  per = apply(X, 2, function(v) { b = table(binof[rownames(X)[v]]); c(length(b), mean(b)) })
  data.table(Treatment = g, Bottles = ncol(X), `OTUs detected` = length(det), `Bins (shared)` = 125L,
             `Bins occupied` = length(nb),
             `OTUs per occupied bin, mean` = round(mean(nb), 1),
             `OTUs per occupied bin, median (range)` = sprintf("%g (%d-%d)", median(nb), min(nb), max(nb)),
             `Bins occupied per bottle, mean` = round(mean(per[1, ]), 1),
             `OTUs per occupied bin per bottle, mean` = round(mean(per[2, ]), 1))
}))
fwrite(s2, file.path(OUT, "TableS14_sheet3_bin_statistics_by_treatment.tsv"), sep = "\t")

bins = unique(tb$Bin); bins = bins[order(as.integer(sub("\\D+", "", bins)))]
s3 = data.table(Bins = bins, `No. OTUs` = as.integer(table(tb$Bin)[bins]))
for (g in TR) {
  det = rownames(otu)[rowSums(otu[, names(G)[G == g]] > 0) > 0]
  s3[, (paste0("OTUs detected in ", g)) := as.integer(table(factor(binof[det], levels = bins))[bins])]
}

##########################################################################
# Join iCAMP outputs by bin and process. This retains the recorded Ptk
# precision and uses the original OTU counts for Binwt (SM lines 478-483).
stopifnot(identical(colnames(otu), names(G)), all(colSums(otu) > 0))
relative = sweep(otu, 2, colSums(otu), FUN = "/")
bin_freq = rowsum(relative, binof[rownames(relative)])[bins, ]
tax = fread(file.path(IN, "PD.Bin_TopTaxon.csv"))
s3 = cbind(s3[, 1:2], tax[match(bins, Bin), .(
  BinRA, TopTaxonID, TopTaxonRAinBin, TopTaxon.Phylum, TopTaxon.Family, TopTaxon.Genus,
  Family.maxNamed, Family.maxNamed.Percent, Genus.maxNamed, Genus.maxNamed.Percent)],
  s3[, 3:8])
fwrite(s3, file.path(OUT, "TableS14_sheet4_bin_taxonomy.tsv"), sep = "\t")

bpt = read.csv(file.path(IN, "PD.BinContributeToProcess_EachGroup.csv"))
pt = read.csv(file.path(IN, "PD.ProcessImportance_EachBin_EachGroup.csv"))
stopifnot(identical(names(pt)[5:129], tolower(bins)),
          identical(names(bpt)[5:129], tolower(bins)))
procs = c("HoS", "HeS", "DL", "HD", "DR")
selected = unique(as.character(binConDF.filtCut$Bins))

s1 = rbindlist(lapply(TR, function(g) {
  wt = rowMeans(bin_freq[, G == g])
  dom = as.character(unlist(pt[pt$Group == g & pt$Index == "DominantProcess", 5:129]))
  dom[wt == 0] = "Bin absent"
  rbindlist(lapply(procs, function(pr) {
    bp = as.numeric(unlist(bpt[bpt$Group == g & bpt$Process == pr, 5:129]))
    pk = as.numeric(unlist(pt[pt$Group == g & pt$Index == pr, 5:129]))
    pk[wt == 0] = NA_real_
    stopifnot(length(pk) == length(wt), length(bp) == length(wt),
              all(abs(wt[wt > 0] * pk[wt > 0] - bp[wt > 0]) < 1e-8))
    r = data.table(Bins = bins, Group = g, Process = pr, BPtk = bp,
                   Binwt = unname(wt), Ptk = pk, Dominant = dom,
                   Family = s3$TopTaxon.Family, Phylum = s3$TopTaxon.Phylum,
                   Genus = s3$TopTaxon.Genus, Rank = rank(-bp, ties.method = "min"),
                   Selected = ifelse(bins %in% selected & pr %in% c("DL","DR","HoS"), "Yes", "No"))
    r[order(Rank)]
  }))
}))
stopifnot(nrow(s1) == 3750, length(selected) > 0L)
fwrite(s1, file.path(OUT, "TableS14_sheet2_full_bin_contributions.tsv"), sep = "\t")

##########################################################################
# Suggestion 1. Within each process use the share attributable to the named bins.
shares = s1[Process %in% c("HoS", "HeS"), {
  target = if (Process[1] == "HoS") c("Bin75", "Bin100") else c("Bin93", "Bin75")
  list(Bins = paste(target, collapse = "+"), Share_percent = 100 * sum(BPtk[Bins %in% target]) / sum(BPtk))
}, by = .(Group, Process)]
fwrite(shares, file.path(OUT, "Figure4D_process_shares.tsv"), sep = "\t")

# Suggestion 2. Correlate expansion with Ptk, not with BPtk, which includes abundance.
expansion = rbindlist(lapply(TR[-1], function(g){
  ab = s1[Group == g & Process == "HoS" & Binwt > 0.001]
  d0 = s1[Group == "D0" & Process == "HoS"]
  change = log10((ab$Binwt + 1e-4) / (d0$Binwt[match(ab$Bins, d0$Bins)] + 1e-4))
  test = cor.test(change, ab$Ptk, method = "spearman", exact = FALSE)
  data.table(Group = g, N_bins = nrow(ab), Spearman_rho = unname(test$estimate), P = test$p.value)
}))
fwrite(expansion, file.path(OUT, "Figure4D_expansion.tsv"), sep = "\t")
print(expansion)

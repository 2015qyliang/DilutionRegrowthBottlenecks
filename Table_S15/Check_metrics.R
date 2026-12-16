####################################################################################################
# Reconcile the five generated tables with the submitted supplemental data.
out = "results/_work/Networks"
compare = function(a, b) {
    missing = function(x) is.na(x) | x %in% c("", "-", "NA")
    if (!all(missing(a) == missing(b))) return(FALSE)
    a = a[!missing(a)]
    b = b[!missing(b)]
    if (all(a == b)) return(TRUE)
    aa = suppressWarnings(as.numeric(a))
    bb = suppressWarnings(as.numeric(b))
    isTRUE(all(abs(aa - bb) < 1e-7))
}
for (i in 2:6) {
    name = list.files(out, pattern = paste0("^TableS15_sheet", i, "_"), full.names = TRUE)
    stopifnot(length(name) == 1)
    x = fread(name, colClasses = "character", na.strings = "")
    y = read_excel("Table_S15/Table_S15.xlsx", sheet = i, col_types = "text", n_max = nrow(x))
    stopifnot(all(dim(x) == dim(y)), nrow(x) == c(24, 48, 48, 42, 148)[i-1])
    for (j in seq_len(ncol(x))) if (!compare(x[[j]], y[[j]]))
        stop("Mismatch in S15 sheet ", i, ", column ", j)
}
cat("PASS S15 sheets 2-6, all numeric and text entries.\n")

####################################################################################################

ses_source = read.delim("Bioinformatics/Networks/Data/Full_networks.tsv",colClasses="character",check.names=FALSE)
workbook = read_excel("Table_S15/Table_S15.xlsx", 1, col_types = "text", n_max=20)
stopifnot(nrow(workbook) == 20, identical(names(workbook)[3:8],names(ses_source)[3:8]))
for (j in 3:8) for (i in 1:20) {
    if (!compare(ses_source[i,j],workbook[[j]][i])) stop("Mismatch S15 sheet 1, row ", i+1, ", column ", j)
}
fwrite(ses_source,file.path(out,"TableS15_sheet1_network_metrics.tsv"),sep="\t")
cat("PASS S15 sheet 1 metric entries against the archived source.\n")

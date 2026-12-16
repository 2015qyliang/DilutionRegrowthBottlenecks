# Record the analysis environment or install missing packages in a project-local library.
# Rscript --vanilla environment.R [--install] [--panels] [--record]
args = commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--install", "--panels", "--record")))
base = c("data.table", "digest", "readxl", "tidyverse", "dplyr", "readr", "tidyr", "tibble",
         "stringr", "ggplot2", "ggrepel", "ggsci", "patchwork", "scales", "ragg",
         "RColorBrewer", "reshape2", "gridExtra", "viridis", "ape", "vegan", "microeco",
         "GUniFrac", "iNEXT", "pracma", "doBy", "igraph")
panels = c("ggraph", "packcircles", "jcolors")
optional = c("SpiecEasi", "jsonlite", "pulsar", "iCAMP", "NST", "betapart", "zetadiv", "dada2", "randomForest")
local = ".R-library"
if ("--install" %in% args) dir.create(local, showWarnings = FALSE)
if (dir.exists(local)) .libPaths(c(normalizePath(local), .libPaths()))
needed = if ("--panels" %in% args) c(base, panels) else base
installed = installed.packages()
missing = setdiff(needed, rownames(installed))
if (length(missing) && "--install" %in% args) {
    install.packages(missing, repos = "https://cloud.r-project.org", lib = normalizePath(local))
    installed = installed.packages(noCache = TRUE)
    missing = setdiff(needed, rownames(installed))
}
if ("--record" %in% args) {
    pkgs = unique(c(base, panels, optional))
    ver = installed[match(pkgs, rownames(installed)), "Version"]
    record = data.frame(Package = pkgs, Version = unname(ver),
                        Use = ifelse(pkgs %in% base, "default", ifelse(pkgs %in% panels, "network panels", "optional")))
    write.table(record, "R_packages.tsv", sep = "\t", na = "", row.names = FALSE, quote = FALSE)
}
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
if (!capabilities("cairo")) stop("Install R with Cairo graphics support.")
cat(R.version.string, "\n")
cat("Required packages available. Compare versions with R_packages.tsv.\n")

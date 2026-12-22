#!/usr/bin/env Rscript
# GSE150910: human lung tissue, controls (control) vs idiopathic pulmonary
# fibrosis (case). The study's third group, chronic hypersensitivity pneumonitis
# (chp), is left out.
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  d <- file.path(dirname(normalizePath(f[1])), "R")
  for (s in "common.R") source(file.path(d, s))
})
suppressPackageStartupMessages(library(data.table))

opt <- parse_data_args("ipf")

path <- fetch(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE150nnn/GSE150910/suppl/",
                     "GSE150910_gene-level_count_file.csv.gz"),
              "11fae746112d7cf1d442f4df796c55bc")
tab <- fread(cmd = paste("gzip -dc", shQuote(path)))
counts <- as.matrix(tab[, -1])
rownames(counts) <- tab[[1]]

# Sample names are `<group>_NN`.
group <- sub("_.*", "", colnames(counts))
if (!all(group %in% c("control", "ipf", "chp"))) stop("Unrecognised sample names")
keep <- group != "chp"

write_dataset(opt, counts[, keep],
              condition = ifelse(group[keep] == "control", "control", "case"),
              group = group[keep])

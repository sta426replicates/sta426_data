#!/usr/bin/env Rscript
# Schurch et al. (2016): S. cerevisiae wild type (control) vs snf2 knockout (case).
#
# Source: Bioconductor HighlyReplicatedRNASeq::Schurch16() (ExperimentHub EH3315),
# built from https://github.com/bartongroup/profDGE48.
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  d <- file.path(dirname(normalizePath(f[1])), "R")
  for (s in "common.R") source(file.path(d, s))
})
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(HighlyReplicatedRNASeq)
})

opt <- parse_data_args("schurch2016")

counts <- assay(HighlyReplicatedRNASeq::Schurch16(), "counts")

# Sample names are `wildtype_NN` / `knockout_NN`.
prefix <- sub("_.*", "", colnames(counts))
if (!all(prefix %in% c("wildtype", "knockout"))) stop("Unrecognised sample names")

write_dataset(opt, counts,
              condition = ifelse(prefix == "wildtype", "control", "case"),
              group = ifelse(prefix == "wildtype", "WT", "snf2"),
              replicate = as.integer(sub(".*_", "", colnames(counts))))

#!/usr/bin/env Rscript
# Data stage: Schurch et al. (2016) S. cerevisiae WT vs snf2 counts.
#
# Source: Bioconductor HighlyReplicatedRNASeq::Schurch16() (ExperimentHub EH3315),
# built from https://github.com/bartongroup/profDGE48.
#
# Outputs (at --output ID=PATH, or in --output_dir):
#   counts.tsv.gz  first column `gene`, then one column per sample; raw integer counts
#   coldata.tsv    sample, condition (WT | snf2), replicate

suppressPackageStartupMessages({
  library(optparse)
  library(SummarizedExperiment)
  library(HighlyReplicatedRNASeq)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--output_dir", type = "character", help = "Output directory"),
  make_option("--output", type = "character", action = "append",
              help = "ID=PATH, one per stage output (omnibenchmark api >= 0.8.0)"),
  make_option("--name", type = "character", default = "schurch2016", help = "Module id")
)))
stopifnot(!is.null(opt$output_dir))
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)

# Path for output `id`: the one given as --output id=path (api >= 0.8.0), else
# `file` in --output_dir. `--output` must stay declared: optparse would otherwise
# read it as an abbreviation of --output_dir.
output_path <- function(opt, id, file) {
  hit <- opt$output[startsWith(as.character(opt$output), paste0(id, "="))]
  if (length(hit) > 1) stop("--output given more than once for ", id)
  path <- if (length(hit)) substring(hit, nchar(id) + 2) else file.path(opt$output_dir, file)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

se <- HighlyReplicatedRNASeq::Schurch16()
counts <- assay(se, "counts")
samples <- colnames(counts)

# Sample names are `wildtype_NN` / `knockout_NN`.
condition <- ifelse(grepl("^wildtype", samples), "WT",
             ifelse(grepl("^knockout", samples), "snf2", NA))
if (anyNA(condition)) {
  stop("Unrecognised sample names: ", paste(samples[is.na(condition)], collapse = ", "))
}
replicate <- as.integer(sub(".*_", "", samples))

if (any(counts < 0) || any(counts != round(counts))) stop("Counts are not non-negative integers")
storage.mode(counts) <- "integer"

coldata <- data.frame(sample = samples, condition = condition, replicate = replicate)

con <- gzfile(output_path(opt, "data.counts", "counts.tsv.gz"), "w")
write.table(data.frame(gene = rownames(counts), counts, check.names = FALSE),
            con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
write.table(coldata, output_path(opt, "data.coldata", "coldata.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf("%s: %d genes, %d WT + %d snf2 samples",
                opt$name, nrow(counts), sum(condition == "WT"), sum(condition == "snf2")))

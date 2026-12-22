#!/usr/bin/env Rscript
# SRP035988 / GSE54456: human skin, normal (control) vs lesional psoriatic (case).
# Counts from recount3. Runs of the same biological sample are summed.
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  d <- file.path(dirname(normalizePath(f[1])), "R")
  for (s in c("common.R", "recount3.R")) source(file.path(d, s))
})

opt <- parse_data_args("psoriasis")

base <- file.path(RECOUNT3, "sra")
meta <- read_recount3_table(file.path(base, "metadata/88/SRP035988/sra.sra.SRP035988.MD.gz"),
                            "20fe218c9b43bc76ab6c1f6064b1c25f")
qc <- read_recount3_table(file.path(base, "metadata/88/SRP035988/sra.recount_qc.SRP035988.MD.gz"),
                          "dcfe08aa5f576cc7caf3852472fc5a52")
runs <- read_recount3_counts(
  file.path(base, "gene_sums/88/SRP035988/sra.gene_sums.SRP035988.G026.gz"),
  "a68460987111ef1086ce6bf1bed584f7", qc, meta$external_id)

counts <- t(rowsum(t(runs), meta$sample_acc))
attributes <- meta$sample_attributes[match(colnames(counts), meta$sample_acc)]
group <- ifelse(grepl("lesional psoriatic skin", attributes, fixed = TRUE), "psoriasis",
         ifelse(grepl("normal skin", attributes, fixed = TRUE), "normal", NA))
if (anyNA(group)) stop("Unrecognised sample attributes")

write_dataset(opt, counts[rowSums(counts) > 0, ],
              condition = ifelse(group == "normal", "control", "case"), group = group)

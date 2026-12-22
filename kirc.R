#!/usr/bin/env Rscript
# TCGA-KIRC: human kidney, adjacent normal tissue (control) vs primary clear cell
# renal carcinoma (case). Counts from recount3.
#
# The benchmarked methods run unpaired, so no patient may be in both groups: all
# normal samples are used, and tumours come only from patients without one. Tumours
# are drawn down to the number of normals (fixed seed) to keep the reference balanced.
local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  d <- file.path(dirname(normalizePath(f[1])), "R")
  for (s in c("common.R", "recount3.R")) source(file.path(d, s))
})

opt <- parse_data_args("kirc")

base <- file.path(RECOUNT3, "tcga")
meta <- read_recount3_table(file.path(base, "metadata/RC/KIRC/tcga.tcga.KIRC.MD.gz"),
                            "906341c18015df21a32b3e86fbf0836b")
qc <- read_recount3_table(file.path(base, "metadata/RC/KIRC/tcga.recount_qc.KIRC.MD.gz"),
                          "0253ea6def45b12c978ed7f6978e054a")

type <- meta[["gdc_cases.samples.sample_type"]]
patient <- meta[["gdc_cases.submitter_id"]]
first <- !duplicated(paste(patient, type))   # one sample per patient and tissue
normal <- which(type == "Solid Tissue Normal" & first)
tumour <- which(type == "Primary Tumor" & first & !patient %in% patient[normal])
tumour <- tumour[order(meta$external_id[tumour])]
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(1)
tumour <- sort(sample(tumour, length(normal)))

idx <- c(normal, tumour)
counts <- read_recount3_counts(
  file.path(base, "gene_sums/RC/KIRC/tcga.gene_sums.KIRC.G026.gz"),
  "d7b7ec5a049744ca401113dba259b41f", qc, meta$external_id[idx])
colnames(counts) <- paste(patient[idx], rep(c("N", "T"), c(length(normal), length(tumour))), sep = "_")

write_dataset(opt, counts[rowSums(counts) > 0, ],
              condition = rep(c("control", "case"), c(length(normal), length(tumour))),
              group = rep(c("normal", "tumour"), c(length(normal), length(tumour))))

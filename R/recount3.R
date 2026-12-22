# Reading gene counts from the recount3 release (https://rna.recount.bio), human,
# GENCODE v26 annotation. Source after common.R.

suppressPackageStartupMessages(library(data.table))

RECOUNT3 <- "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources"

read_recount3_table <- function(url, md5) {
  fread(cmd = paste("gzip -dc", shQuote(fetch(url, md5))), quote = "")
}

# Gene x run matrix of read counts for the runs in `ids`. recount3 stores summed
# per-base coverage; dividing by the average mapped length gives read counts, as
# recount3::compute_read_counts() does.
read_recount3_counts <- function(url, md5, qc, ids) {
  tab <- fread(cmd = paste("gzip -dc", shQuote(fetch(url, md5)), "| grep -v '^##'"),
               select = c("gene_id", ids), integer64 = "numeric")
  len <- qc$star.average_mapped_length[match(ids, qc$external_id)]
  if (anyNA(len) || any(len <= 0)) stop("Missing average mapped length")
  counts <- as.matrix(tab[, ids, with = FALSE])
  rownames(counts) <- tab$gene_id
  round(sweep(counts, 2, len, "/"))
}

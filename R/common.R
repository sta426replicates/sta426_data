# Shared handling for the dataset entrypoints.
#
# Every dataset script fetches its own data and ends with write_dataset(), which
# checks it and writes the format that truth, subsample and de rely on:
#   counts.tsv.gz  `gene`, then one column per sample; raw integer counts
#   coldata.tsv    sample, condition (control | case), replicate, group
#
# `group` keeps the dataset's own label (e.g. WT, snf2); `condition` is what
# downstream stages use, with fold changes reported as case / control.

suppressPackageStartupMessages(library(optparse))

parse_data_args <- function(name) {
  opt <- parse_args(OptionParser(option_list = list(
    make_option("--output_dir", type = "character", help = "Output directory"),
    make_option("--output", type = "character", action = "append",
                help = "ID=PATH, one per stage output (omnibenchmark api >= 0.8.0)"),
    make_option("--name", type = "character", default = name, help = "Module id")
  )))
  if (is.null(opt$output_dir)) stop("Missing required argument: output_dir")
  dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
  opt
}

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

# Download `url` to a temporary file and check it against a known md5, so that a
# changed or truncated file stops the run instead of changing the results.
fetch <- function(url, md5) {
  options(timeout = max(1800, getOption("timeout")))
  dest <- tempfile(fileext = ".gz")
  download.file(url, dest, mode = "wb", quiet = TRUE)
  got <- unname(tools::md5sum(dest))
  if (!identical(got, md5)) stop("md5 mismatch for ", url, ": expected ", md5, ", got ", got)
  dest
}

# counts: gene x sample matrix with dimnames. condition: control/case per column.
write_dataset <- function(opt, counts, condition, group, replicate = NULL) {
  stopifnot(length(condition) == ncol(counts), length(group) == ncol(counts),
            condition %in% c("control", "case"), all(c("control", "case") %in% condition),
            !is.null(rownames(counts)), !anyDuplicated(rownames(counts)),
            !is.null(colnames(counts)), !anyDuplicated(colnames(counts)))
  if (anyNA(counts) || any(counts < 0) || any(counts != round(counts))) {
    stop("Counts are not non-negative integers")
  }
  if (max(counts) > .Machine$integer.max) stop("Counts exceed the integer range")
  storage.mode(counts) <- "integer"
  if (is.null(replicate)) replicate <- ave(seq_along(condition), condition, FUN = seq_along)

  con <- gzfile(output_path(opt, "data.counts", "counts.tsv.gz"), "w")
  write.table(data.frame(gene = rownames(counts), counts, check.names = FALSE),
              con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  write.table(data.frame(sample = colnames(counts), condition = condition,
                         replicate = replicate, group = group),
              output_path(opt, "data.coldata", "coldata.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  message(sprintf("%s: %d genes, %d control + %d case samples", opt$name, nrow(counts),
                  sum(condition == "control"), sum(condition == "case")))
}

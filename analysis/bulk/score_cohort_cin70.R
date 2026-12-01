#!/usr/bin/env Rscript

# Cohort-specific CIN70 scoring from preprocessed log expression.

read_signature <- function(path) {
  genes <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(genes)) genes[1L] <- sub("^\ufeff", "", genes[1L])
  if (length(genes) != 70L || anyDuplicated(genes) ||
      any(!nzchar(genes) | grepl("[[:space:]]", genes))) {
    stop("Expected exactly 70 unique gene symbols, one per line", call. = FALSE)
  }
  genes
}

read_expression <- function(path, genes) {
  con <- if (endsWith(path, ".gz")) gzfile(path, "rt", encoding = "UTF-8") else
    file(path, "rt", encoding = "UTF-8")
  on.exit(close(con))
  tab <- read.delim(con, colClasses = "character", check.names = FALSE,
                    row.names = NULL, fill = FALSE, comment.char = "",
                    na.strings = NULL)
  header <- names(tab)
  if (length(header)) header[1L] <- sub("^\ufeff", "", header[1L])
  if (!length(header) || !header[1L] %in% c("gene", "current_symbol")) {
    stop("The first expression column must be named gene or current_symbol", call. = FALSE)
  }
  samples <- header[-1L]
  if (length(samples) < 2L || anyNA(samples) || anyDuplicated(samples) ||
      any(!nzchar(samples) | samples != trimws(samples))) {
    stop("Expected at least two unique sample IDs without edge whitespace", call. = FALSE)
  }
  symbols <- tab[[1L]]
  if (anyNA(symbols) || anyDuplicated(symbols) ||
      any(!nzchar(symbols) | symbols != trimws(symbols))) {
    stop("Expression gene identifiers must be unique and non-empty", call. = FALSE)
  }
  rows <- match(genes, symbols)
  if (anyNA(rows)) {
    stop("Missing signature genes: ", paste(genes[is.na(rows)], collapse = ", "), call. = FALSE)
  }
  values <- as.matrix(tab[rows, -1L, drop = FALSE])
  suppressWarnings(storage.mode(values) <- "double")
  if (any(!is.finite(values))) {
    bad <- genes[rowSums(!is.finite(values)) > 0L]
    stop("Non-numeric or non-finite expression for signature genes: ",
         paste(bad, collapse = ", "), call. = FALSE)
  }
  colnames(values) <- samples
  values
}

score_cohort_cin70 <- function(values) {
  centred_sums <- colSums(sweep(values, 1L, rowMeans(values), FUN = "-"))
  score <- centred_sums / 70
  if (any(!is.finite(score))) stop("CIN70 scores must be finite", call. = FALSE)
  sample_sd <- sd(score)
  if (!is.finite(sample_sd) || sample_sd <= 0) {
    stop("CIN70 sample standard deviation must be positive and finite", call. = FALSE)
  }
  cutoff <- median(score)
  data.frame(
    sample_id = colnames(values),
    CIN70_gene_count = 70L,
    CIN70_raw_log_mean = colMeans(values),
    CIN70_centered_sum = centred_sums,
    CIN70_score = score,
    CIN70_z = (score - mean(score)) / sample_sd,
    CIN70_TNBC_median_cut = cutoff,
    CIN70_group_TNBC_median = ifelse(score > cutoff, "CIN-high", "CIN-low"),
    row.names = NULL
  )
}

write_scores <- function(scores, path) {
  staged <- tempfile(".cin70-", tmpdir = dirname(path))
  on.exit(unlink(staged))
  numeric <- vapply(scores, is.numeric, logical(1L))
  scores[numeric] <- lapply(scores[numeric], function(column) sprintf("%.17g", column))
  write.table(scores, staged, sep = "\t", quote = which(!numeric),
              row.names = FALSE, qmethod = "double")
  if (!suppressWarnings(file.link(staged, path))) {
    stop("Could not create output file: ", path, call. = FALSE)
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) {
    stop("Usage: Rscript score_cohort_cin70.R EXPRESSION.tsv[.gz] FEATURES.txt OUT.tsv", call. = FALSE)
  }
  if (file.exists(args[[3L]])) stop("Output already exists", call. = FALSE)
  features <- read_signature(args[[2L]])
  write_scores(score_cohort_cin70(read_expression(args[[1L]], features)), args[[3L]])
}

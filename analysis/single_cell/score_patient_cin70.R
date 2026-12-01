#!/usr/bin/env Rscript

# Score an already defined cell set from its log-normalized RNA expression.

validate_ids <- function(ids, label) {
  if (!is.character(ids) || !length(ids) || anyNA(ids) ||
      any(!nzchar(ids)) || any(ids != trimws(ids)) || anyDuplicated(ids)) {
    stop(label, " must contain unique, non-empty identifiers", call. = FALSE)
  }
}

read_table <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  read.delim(con, check.names = FALSE, colClasses = "character", fill = FALSE,
             stringsAsFactors = FALSE, na.strings = "NA")
}

score_patient_cin70 <- function(expression, members, catalog, feature_ids) {
  validate_ids(feature_ids, "CIN70 features")
  if (length(feature_ids) != 70L || ncol(expression) != 71L ||
      !identical(names(expression)[1L], "cell_id") ||
      !setequal(names(expression)[-1L], feature_ids)) {
    stop("Expression must start with cell_id and contain the exact 70 signature features", call. = FALSE)
  }
  if (!all(c("cell_id", "patient_key") %in% names(members)) ||
      !"patient_key" %in% names(catalog) ||
      anyDuplicated(names(members)) || anyDuplicated(names(catalog))) {
    stop("Check the membership and patient catalog columns", call. = FALSE)
  }
  validate_ids(expression$cell_id, "Expression cell IDs")
  validate_ids(members$cell_id, "Membership cell IDs")
  validate_ids(catalog$patient_key, "Catalog patient IDs")
  if (!setequal(expression$cell_id, members$cell_id) ||
      anyNA(members$patient_key) || !all(members$patient_key %in% catalog$patient_key)) {
    stop("Cell membership and catalog must match the expression and patient IDs", call. = FALSE)
  }

  x <- t(as.matrix(expression[match(members$cell_id, expression$cell_id), feature_ids, drop = FALSE]))
  if (is.character(x)) storage.mode(x) <- "double"
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0)) {
    stop("Expected finite, non-negative log-normalized RNA expression", call. = FALSE)
  }
  cell_score <- colMeans(x)
  patient_cells <- split(seq_len(ncol(x)), factor(members$patient_key, levels = catalog$patient_key))
  n_cells <- lengths(patient_cells)
  scored <- n_cells > 0L
  raw <- rep(NA_real_, length(n_cells))
  patient_gene_mean <- matrix(NA_real_, nrow = 70L, ncol = length(n_cells))
  for (i in which(scored)) {
    cells <- patient_cells[[i]]
    raw[i] <- mean(cell_score[cells])
    patient_gene_mean[, i] <- rowMeans(x[, cells, drop = FALSE])
  }
  offset <- mean(rowMeans(patient_gene_mean[, scored, drop = FALSE]))
  cutoff <- median(raw[scored])
  group <- rep("NOT_EVALUABLE", length(raw))
  group[scored] <- ifelse(raw[scored] > cutoff, "High", "Low")

  data.frame(
    patient_key = catalog$patient_key,
    n_scored_malignant = unname(n_cells),
    CIN70_patient_raw = raw,
    CIN70_patient_centered = raw - offset,
    CIN70_group = group,
    primary_cutoff_raw = cutoff,
    primary_cutoff_centered = cutoff - offset,
    at_primary_median = ifelse(scored, raw == cutoff, NA)
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 5L) {
    stop("Usage: Rscript score_patient_cin70.R EXPRESSION.tsv MEMBERS.tsv PATIENTS.tsv FEATURES.txt OUT.tsv",
         call. = FALSE)
  }
  if (file.exists(args[[5L]])) stop("Output already exists", call. = FALSE)
  result <- score_patient_cin70(
    read_table(args[[1L]]),
    read_table(args[[2L]]),
    read_table(args[[3L]]),
    readLines(args[[4L]], warn = FALSE)
  )
  write.table(result, args[[5L]], sep = "\t", quote = TRUE, row.names = FALSE, na = "NA")
}

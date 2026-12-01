#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript plot_patient_cin70.R PATIENT_SCORES.tsv OUT.pdf", call. = FALSE)
}
if (file.exists(args[[2L]])) stop("Output already exists", call. = FALSE)

scores <- read.delim(args[[1L]], stringsAsFactors = FALSE,
                     colClasses = c(patient_key = "character"), check.names = FALSE)
required <- c("patient_key", "CIN70_group", "CIN70_patient_centered", "primary_cutoff_centered")
if (!all(required %in% names(scores)) || !nrow(scores) ||
    anyNA(scores$patient_key) || any(!nzchar(scores$patient_key)) || anyDuplicated(scores$patient_key) ||
    anyNA(scores$CIN70_group) || !all(scores$CIN70_group %in% c("High", "Low", "NOT_EVALUABLE"))) {
  stop("Expected one score row per patient with valid group labels", call. = FALSE)
}

scored <- scores[scores$CIN70_group != "NOT_EVALUABLE", , drop = FALSE]
threshold <- unique(scores$primary_cutoff_centered)
if (!nrow(scored) || !is.numeric(scored$CIN70_patient_centered) ||
    any(!is.finite(scored$CIN70_patient_centered)) || !is.numeric(threshold) ||
    length(threshold) != 1L || !is.finite(threshold) ||
    any(!is.na(scores$CIN70_patient_centered[scores$CIN70_group == "NOT_EVALUABLE"]))) {
  stop("Expected finite scores and one shared cutoff for the scored patients", call. = FALSE)
}
scored <- scored[order(scored$CIN70_patient_centered, scored$patient_key), , drop = FALSE]
colours <- c(Low = "#52798B", High = "#A35563")
symbols <- c(Low = 16L, High = 17L)
rank_index <- seq_len(nrow(scored))

grDevices::pdf(args[[2L]], width = 5.25, height = 3.7, family = "Helvetica", useDingbats = FALSE)
par(mar = c(4, 4, .9, .9), las = 1, bty = "l", cex.lab = .95)
plot(rank_index, scored$CIN70_patient_centered, type = "n",
     xlab = "Patient rank", ylab = "Centred CIN70 score", xaxt = "n",
     ylim = range(c(scored$CIN70_patient_centered, threshold)))
axis(1L, at = pretty(rank_index)[pretty(rank_index) %in% rank_index])
abline(h = threshold, col = "#677176", lty = 2)
points(rank_index, scored$CIN70_patient_centered, col = colours[scored$CIN70_group],
       pch = symbols[scored$CIN70_group], cex = 1.05)
legend("topleft", legend = c("Low", "High", "Median cutoff"),
       col = c(colours, "#677176"), pch = c(symbols, NA), lty = c(NA, NA, 2L),
       bty = "n", cex = .86)
invisible(grDevices::dev.off())

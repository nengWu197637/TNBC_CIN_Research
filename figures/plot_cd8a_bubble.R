#!/usr/bin/env Rscript
# Plot CD8A expression and detection from patient-equal summaries.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript plot_cd8a_bubble.R CD8A_SUMMARY.tsv OUT.pdf", call. = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

data <- read_figure_tsv(args[1],
  c("scope", "CIN_group", "patient_equal_mean_log_expression", "patient_equal_pct_detected"))
scopes <- c("Endothelial", "Pericyte_SMC", "Fibroblast", "T_NK", "Myeloid", "B_Plasma", "Epithelial")
scope_labels <- c("Endothelial", "Pericyte / SMC", "Fibroblast", "T / NK", "Myeloid", "B / Plasma", "Epithelial")
groups <- c("High", "Low")
keys <- function(group, scope) paste(group, scope, sep = "/")
expected <- as.vector(outer(groups, c(scopes, "Unknown"), keys))
require_figure(!anyDuplicated(data[c("CIN_group", "scope")]) && setequal(keys(data$CIN_group, data$scope), expected),
               "Expected one CD8A summary for each CIN group and lineage, including the archived Unknown rows")
expression <- data$patient_equal_mean_log_expression
detected <- data$patient_equal_pct_detected
require_figure(valid_number(expression) && all(expression >= 0) &&
                 valid_number(detected) && all(detected >= 0 & detected <= 100) &&
                 max(expression) > 0 && max(detected) > 0,
               "Expected finite non-negative expression and detection percentages between zero and 100")
# Unknown contributes to the archived display scales and is omitted from the displayed matrix.
shown <- data$scope != "Unknown"
x <- setNames(c(45.75, 67.25), groups)
y <- setNames(78 - (seq_along(scopes) - .5) * 67 / length(scopes), scopes)
colour_scale <- scales::gradient_n_pal(c("#D0D0CC", "#F4DAB8", "#E59172", "#B82226"), space = "Lab")
radius <- function(value) 4.30 * sqrt(value / max(detected))
circle <- function(x, y, value, fill, border = NA) {
  grid::grid.circle(mm(x), mm(y), r = mm(radius(value)),
                    gp = grid::gpar(fill = fill, col = border, lwd = .47))
}

draw <- function() {
  grid::grid.newpage()
  line_mm(c(56.5, 56.5), c(11, 78), .20, "#D8DDE2")
  circle(x[data$CIN_group[shown]], y[data$scope[shown]], detected[shown],
         colour_scale(expression[shown] / max(expression)), "#7B7E82")
  rect_mm(35, 11, 43, 67, NA, "#262B31", .32)
  for (i in seq_along(scopes)) line_mm(c(33.8, 35), rep(y[i], 2L), .22)
  for (i in seq_along(groups)) line_mm(rep(x[i], 2L), c(9.8, 11), .22)
  label_mm(scope_labels, 33.3, y, just = "right")
  label_mm(paste0("CIN-", groups), x, 7.5, 8.5)
  label_mm("Detected (%)", 83.5, 75, 7.5, just = "left")
  legend_values <- c(5, 10, 20)
  legend_y <- c(66, 56, 45.5)
  circle(88.5, legend_y, legend_values, "#45494F")
  label_mm(legend_values, 95.5, legend_y, 7.2, just = "left")
  label_mm("Mean log\nexpression", 83.5, 33, 7.5, just = "left")
  levels <- seq_len(256L)
  rect_mm(84, 10 + (levels - 1) * 18 / 256, 3, 18 / 256 + .002,
          colour_scale((levels - .5) / 256))
  rect_mm(84, 10, 3, 18, NA, "#94999E")
  value_ticks <- seq(0, floor(max(expression) * 10) / 10, .1)
  tick_y <- 10 + 18 * value_ticks / max(expression)
  for (v in tick_y) line_mm(c(87, 87.8), rep(v, 2L), .12, "#7F858C")
  label_mm(sprintf("%.1f", value_ticks), 89, tick_y, 6.8, just = "left")
}
write_figure_pdf(args[2], 112, 88, draw)

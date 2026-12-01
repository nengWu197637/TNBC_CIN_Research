#!/usr/bin/env Rscript
# Draw one archived cell-score distribution per patient.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript plot_patient_cin70_distributions.R BOXES.tsv OUTLIERS.tsv.gz OUT.pdf",
       call. = FALSE)
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

box_fields <- c("patient_key", "sample_label", "group", "plot_row", "n", "Q1", "median", "Q3",
                "fence_low", "fence_high", "whisker_low", "whisker_high", "outliers")
point_fields <- c("cell_id", "patient_key", "score", "patient_group_from_malignant_mean", "x_mm", "y_mm")
boxes <- read_figure_tsv(args[[1L]], box_fields, c("patient_key", "sample_label", "group"))
outliers <- read_figure_tsv(args[[2L]], point_fields, c("cell_id", "patient_key"))

colour <- c(High = "#A87545", Low = "#3F667A")
boxes <- boxes[order(boxes$plot_row), , drop = FALSE]
require_figure(
  nrow(boxes) == 15L && setequal(boxes$plot_row, seq_len(15L)) &&
    !anyNA(boxes$patient_key) && all(nzchar(boxes$patient_key)) && !anyDuplicated(boxes$patient_key) &&
    !anyNA(boxes$sample_label) && all(nzchar(boxes$sample_label)) &&
    all(boxes$group %in% names(colour)) &&
    all(vapply(boxes[setdiff(box_fields, c("patient_key", "sample_label", "group"))], valid_number, logical(1))) &&
    all(boxes$n > 0 & boxes$n == floor(boxes$n) & boxes$outliers >= 0 &
        boxes$outliers == floor(boxes$outliers) & boxes$outliers <= boxes$n) &&
    all(boxes$whisker_low >= 0 & boxes$whisker_low <= boxes$Q1 & boxes$Q1 <= boxes$median &
        boxes$median <= boxes$Q3 & boxes$Q3 <= boxes$whisker_high & boxes$whisker_high <= 1.1),
  "Expected the 15 ordered patient box summaries with valid group, counts and quantiles"
)

left <- 25
right <- 117
row_y <- 86 - (seq_len(nrow(boxes)) - 1) * 4.65
point_patient <- match(outliers$patient_key, boxes$patient_key)
map_x <- function(score) left + score * (right - left) / 1.1
require_figure(
  !anyNA(point_patient) && !anyNA(outliers$cell_id) && all(nzchar(outliers$cell_id)) &&
    !anyDuplicated(outliers$cell_id) &&
    all(vapply(outliers[c("score", "x_mm", "y_mm")], valid_number, logical(1))) &&
    all(outliers$score >= 0 & outliers$score <= 1.1) &&
    all(outliers$score < boxes$fence_low[point_patient] | outliers$score > boxes$fence_high[point_patient]) &&
    all(outliers$patient_group_from_malignant_mean == boxes$group[point_patient]) &&
    all(tabulate(point_patient, nbins = nrow(boxes)) == boxes$outliers) &&
    all(abs(outliers$x_mm - map_x(outliers$score)) < 1e-8) &&
    all(abs(outliers$y_mm - row_y[point_patient]) <= .420001),
  "Outlier geometry does not match the score scale, group or patient box summaries"
)

draw <- function() {
  grid::grid.newpage()
  legend_x <- c(68, 97)
  rect_mm(legend_x - 1.05, 94.2 - 1.05, 2.1, 2.1, unname(colour))
  label_mm(c("CIN-High", "CIN-Low"), legend_x + 2.3, 94.2, just = "left")
  axis_y <- 14.5
  for (score in c(0, .25, .5, .75, 1)) {
    x <- rep(map_x(score), 2L)
    line_mm(x, c(tail(row_y, 1L) - 2, row_y[1L] + 2), .15, "#EDF0F2")
    line_mm(x, c(axis_y, axis_y - 1), .22)
    label_mm(if (score == 0) "0" else sprintf("%.2f", score), x[1L], axis_y - 3.4)
  }
  box_height <- 2.65
  for (i in seq_len(nrow(boxes))) {
    b <- boxes[i, ]
    y <- row_y[i]
    ink <- colour[[b$group]]
    line_mm(map_x(c(b$whisker_low, b$Q1)), c(y, y), .33, ink)
    line_mm(map_x(c(b$Q3, b$whisker_high)), c(y, y), .33, ink)
    for (score in c(b$whisker_low, b$whisker_high)) {
      line_mm(rep(map_x(score), 2L), y + c(-.75, .75), .33, ink)
    }
    rect_mm(map_x(b$Q1), y - box_height / 2, diff(map_x(c(b$Q1, b$Q3))),
            box_height, grDevices::adjustcolor(ink, alpha.f = .27), ink, .38)
    line_mm(rep(map_x(b$median), 2L), y + c(-.5, .5) * box_height, .65, ink)
    label_mm(b$sample_label, left - 2.4, y, just = "right")
  }
  grid::grid.circle(mm(outliers$x_mm), mm(outliers$y_mm), r = mm(.12),
                    gp = grid::gpar(fill = grDevices::adjustcolor(
                      unname(colour[outliers$patient_group_from_malignant_mean]), alpha.f = .4), col = NA))
  line_mm(c(left, right), rep(axis_y, 2L))
  label_mm("CIN70 score", (left + right) / 2, 5.7, 8.5)
}

write_figure_pdf(args[[3L]], 121, 100, draw)

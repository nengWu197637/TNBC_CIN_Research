#!/usr/bin/env Rscript
# Draw each sample's primary malignant members and its remaining atlas cells.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript plot_malignant_cell_proportions.R SAMPLE_COUNTS.tsv OUT.pdf",
       call. = FALSE)
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

fields <- c("sample_label", "n_total", "n_malignant", "plot_order")
samples <- read_figure_tsv(args[[1L]], fields, character_columns = "sample_label")
require_figure(all(!is.na(samples$sample_label) & nzchar(samples$sample_label)) &&
                 !anyDuplicated(samples$sample_label),
               "Sample labels must be unique and nonempty")
require_figure(all(vapply(samples[-1L], valid_number, logical(1))) &&
                 all(samples$n_total > 0 & samples$n_total == floor(samples$n_total)) &&
                 all(samples$n_malignant >= 0 & samples$n_malignant <= samples$n_total &
                       samples$n_malignant == floor(samples$n_malignant)) &&
                 all(sort(samples$plot_order) == seq_len(nrow(samples))),
               "Expected integer counts and one display-order rank per sample")
samples <- samples[order(samples$plot_order), ]
fractions <- samples$n_malignant / samples$n_total

left <- 25
width <- 92
bar_height <- 2.9
axis_y <- 11.4
row_y <- 17.6 + 4.4 * rev(seq_len(nrow(samples)) - 1)
canvas_height <- max(row_y) + 13
ink <- "#30373D"
primary_colour <- "#A87545"
other_colour <- "#4F7184"

draw <- function() {
  grid::grid.newpage()
  key_y <- canvas_height - 3.7
  rect_mm(48 - 1.05, key_y - 1.05, 2.1, 2.1, primary_colour)
  rect_mm(79 - 1.05, key_y - 1.05, 2.1, 2.1, other_colour)
  label_mm("Primary malignant", 50.3, key_y, 8, just = "left", ink = ink)
  label_mm("Other atlas cells", 81.3, key_y, 8, just = "left", ink = ink)

  ticks <- seq(0, 100, 25)
  for (tick in ticks) {
    x <- left + width * tick / 100
    line_mm(rep(x, 2L), c(14.5, max(row_y) + 2), .16, "#E7EBEE")
    line_mm(rep(x, 2L), c(axis_y, axis_y - 1), .22, ink)
    label_mm(as.character(tick), x, axis_y - 3.4, 8, ink = ink)
  }
  for (i in seq_len(nrow(samples))) {
    primary_width <- width * fractions[i]
    bottom <- row_y[i] - bar_height / 2
    if (primary_width > 0) rect_mm(left, bottom, primary_width, bar_height, primary_colour)
    if (primary_width < width) {
      rect_mm(left + primary_width, bottom, width - primary_width, bar_height, other_colour)
    }
    label_mm(samples$sample_label[i], left - 2.4, row_y[i], 8, just = "right", ink = ink)
  }
  line_mm(c(left, left + width), rep(axis_y, 2L), .25, ink)
  label_mm("Cells (%)", left + width / 2, 2.8, 8.5, ink = ink)
}

write_figure_pdf(args[[2L]], 121, canvas_height, draw)

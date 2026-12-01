#!/usr/bin/env Rscript
# Plot the supplied patient-equal fractions by T/NK state and CIN group.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript plot_tnk_composition.R FRACTIONS.tsv STATES.tsv OUT.pdf", call. = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

fractions <- read_figure_tsv(args[1], c("CIN_group", "cluster_id", "ratio"), "cluster_id")
states <- read_figure_tsv(args[2],
  c("cluster_id", "identity_state_label", "color_hex", "stack_order_top_to_bottom"), "cluster_id")
groups <- c("High", "Low")
require_figure(nrow(states) == 13L && !anyNA(states$cluster_id) && !anyDuplicated(states$cluster_id) &&
                 all(!is.na(states$identity_state_label) & nzchar(states$identity_state_label)) &&
                 valid_hex(states$color_hex) && setequal(states$stack_order_top_to_bottom, seq_len(13L)),
               "Expected 13 unique state IDs with labels, colours and explicit stack ranks")
key <- function(group, id) paste(group, id, sep = "/")
require_figure(!anyDuplicated(fractions[c("CIN_group", "cluster_id")]) &&
                 setequal(key(fractions$CIN_group, fractions$cluster_id), as.vector(outer(groups, states$cluster_id, key))) &&
                 valid_number(fractions$ratio) && all(fractions$ratio >= 0 & fractions$ratio <= 1) &&
                 all(abs(tapply(fractions$ratio, fractions$CIN_group, sum) - 1) < 1e-10),
               "Expected one fraction per state and CIN group. Each group must sum to one")
states <- states[order(states$stack_order_top_to_bottom), ]
stack <- rev(seq_len(nrow(states)))
y <- function(v) 11 + v / 1.04 * 70

draw <- function() {
  grid::grid.newpage()
  centre <- c(26, 49.5)
  for (i in seq_along(groups)) {
    rows <- match(key(groups[i], states$cluster_id[stack]), key(fractions$CIN_group, fractions$cluster_id))
    top <- cumsum(fractions$ratio[rows])
    bottom <- c(0, head(top, -1L))
    rect_mm(centre[i] - 6.5, y(bottom), 13, y(top) - y(bottom), states$color_hex[stack], "#626970")
  }
  rect_mm(14, 11, 47.5, 70, NA, "#262B31", .30)
  tick_values <- seq(0, 1, .25)
  for (value in tick_values) line_mm(c(12.9, 14), rep(y(value), 2L))
  for (xx in centre) line_mm(rep(xx, 2L), c(9.9, 11))
  label_mm(sprintf("%.2f", tick_values), 12, y(tick_values), just = "right")
  label_mm("Ratio", 3.8, mean(y(c(0, 1))), 9, rot = 90)
  label_mm(paste0("CIN-", groups), centre, 7.8, 8.5)
  legend_y <- seq(77, 17, length.out = 13L)
  rect_mm(65, legend_y - 1.3, 2.6, 2.6, states$color_hex, "#626970", .15)
  label_mm(states$identity_state_label, 70, legend_y, just = "left")
}
write_figure_pdf(args[3], 130, 86, draw)

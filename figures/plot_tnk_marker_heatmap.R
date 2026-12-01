#!/usr/bin/env Rscript
# Render a prepared T/NK marker Z-score matrix with state and marker key strips.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript plot_tnk_marker_heatmap.R TILES.tsv MARKERS.tsv STATES.tsv OUT.pdf",
       call. = FALSE)
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

tiles <- read_figure_tsv(args[[1L]], c("cluster_id", "gene", "value", "x", "y", "width", "height", "fill"))
genes <- read_figure_tsv(args[[2L]], c("gene", "marker_cluster", "marker_order", "colour", "x_mm", "width_mm"))
states <- read_figure_tsv(args[[3L]], c("cluster_id", "display_name", "colour"))
key <- function(cluster, gene) paste(cluster, gene, sep = "::")

require_figure(
  nrow(states) == 13L && setequal(states$cluster_id, 0:12) && !anyNA(states$display_name) &&
    all(nzchar(states$display_name)) && valid_hex(states$colour) &&
    nrow(genes) == 39L && setequal(genes$marker_order, seq_len(39L)) &&
    !anyNA(genes$gene) && all(nzchar(genes$gene)) && !anyDuplicated(genes$gene) &&
    all(genes$marker_cluster %in% states$cluster_id) &&
    all(tabulate(match(genes$marker_cluster, states$cluster_id), nbins = 13L) == 3L) &&
    valid_hex(genes$colour) && valid_number(genes$x_mm) && valid_number(genes$width_mm),
  "Expected 13 keyed states and three ordered marker genes per state"
)
genes <- genes[order(genes$marker_order), , drop = FALSE]
states <- states[order(states$cluster_id), , drop = FALSE]
expected_keys <- as.vector(outer(states$cluster_id, genes$gene, key))
require_figure(
  nrow(tiles) == 507L && !anyDuplicated(tiles[c("cluster_id", "gene")]) &&
    setequal(key(tiles$cluster_id, tiles$gene), expected_keys) && valid_hex(tiles$fill) &&
    all(vapply(tiles[c("value", "x", "y", "width", "height")], valid_number, logical(1))),
  "Expected one numeric tile with a display colour per gene and state"
)

bottom <- 15
row_height <- 3.6
row_y <- bottom + rev(seq_len(nrow(states)) - 1L) * row_height
state_index <- match(tiles$cluster_id, states$cluster_id)
gene_index <- match(tiles$gene, genes$gene)
limit <- max(abs(tiles$value))
palette <- grDevices::colorRamp(c("#3F6B86", "#F5F2EC", "#B65349"), space = "Lab")
fill_for <- function(value) {
  rgb <- palette((value + limit) / (2 * limit)) / 255
  grDevices::rgb(rgb[, 1L], rgb[, 2L], rgb[, 3L])
}
require_figure(
  limit >= 3 && all(genes$width_mm > 0) && all(genes$x_mm >= 48) &&
    all(genes$x_mm + genes$width_mm <= 167 + 1e-8) &&
    all(genes$x_mm[-1L] >= head(genes$x_mm + genes$width_mm, -1L) - 1e-8) &&
    all(genes$colour == states$colour[match(genes$marker_cluster, states$cluster_id)]) &&
    all(abs(tiles$x - genes$x_mm[gene_index]) < 1e-8) &&
    all(abs(tiles$width - genes$width_mm[gene_index]) < 1e-8) &&
    all(abs(tiles$y - row_y[state_index]) < 1e-8) && all(abs(tiles$height - row_height) < 1e-8) &&
    identical(toupper(tiles$fill), fill_for(tiles$value)),
  "Tile positions or colours disagree with the archived display map"
)

draw <- function() {
  grid::grid.newpage()
  rect_mm(tiles$x, tiles$y, tiles$width, tiles$height, tiles$fill, "white", .065)
  rect_mm(45, row_y + .1, 1.35, row_height - .2, states$colour)
  label_mm(states$display_name, 43.4, row_y + row_height / 2, 6.5, just = "right", ink = "#30363C")
  rect_mm(genes$x_mm, bottom + 13 * row_height + .8, genes$width_mm, 1.05, genes$colour)
  for (i in seq_len(nrow(genes))) {
    label <- genes$gene[i]
    grob <- grid::textGrob(label, gp = grid::gpar(fontsize = 6.3, fontface = "italic"))
    label_width <- grid::convertWidth(grid::grobWidth(grob), "mm", valueOnly = TRUE)
    label_mm(label, genes$x_mm[i] + genes$width_mm[i] / 2, bottom - .65 - label_width / 2,
             6.3, rot = 90, italic = TRUE, ink = "#30363C")
  }
  index <- seq_len(256L)
  rect_mm(171, 26 + (index - 1) * 26 / 256, 2.2, 26 / 256 + .002,
          fill_for(-limit + (index - .5) * 2 * limit / 256))
  ticks <- c(-3, 0, 3)
  tick_y <- 26 + (ticks + limit) / (2 * limit) * 26
  for (y in tick_y) line_mm(c(173.4, 174), rep(y, 2L), .12, "#30363C")
  label_mm(as.character(ticks), 175.8, tick_y, 6.3, just = "left", ink = "#30363C")
  label_mm("Z-score", 170.6, 55.5, 6.3, just = "left", ink = "#30363C")
}

write_figure_pdf(args[[4L]], 183, 68, draw)

#!/usr/bin/env Rscript
# Plot lineage marker tiles on the supplied Z-score scale.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: Rscript plot_lineage_marker_heatmap.R TILES.tsv MARKERS.tsv LINEAGES.tsv OUT.pdf",
                             call. = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

tiles <- read_figure_tsv(args[1], c("group", "gene", "value"))
genes <- read_figure_tsv(args[2], c("approved_symbol", "marker_order", "diagnostic_family_order"))
lineages <- read_figure_tsv(args[3], c("L1_working", "group_order", "group_display", "hex"))
key <- function(group, gene) paste(group, gene, sep = "/")
require_figure(nrow(genes) == 28L && !anyNA(genes$approved_symbol) && !anyDuplicated(genes$approved_symbol) &&
                 setequal(genes$marker_order, seq_len(28L)) && valid_number(genes$diagnostic_family_order) &&
                 nrow(lineages) == 7L && setequal(lineages$group_order, seq_len(7L)) &&
                 !anyNA(lineages$L1_working) && !anyDuplicated(lineages$L1_working) &&
                 !anyNA(lineages$group_display) && valid_hex(lineages$hex),
               "Expected the 28 ordered marker genes and seven displayed lineages")
require_figure(nrow(tiles) == 196L && !anyDuplicated(tiles[c("group", "gene")]) &&
                 setequal(key(tiles$group, tiles$gene), as.vector(outer(lineages$L1_working, genes$approved_symbol, key))) &&
                 valid_number(tiles$value) && all(abs(tiles$value) <= 2 + 1e-10),
               "Expected one display-scale Z-score in [-2, 2] per lineage and marker")
genes <- genes[order(genes$marker_order), ]
lineages <- lineages[order(lineages$group_order), ]
gap_index <- c(0, cumsum(diff(genes$diagnostic_family_order) != 0))
cell_width <- (129 - max(gap_index) * .65) / 28
tile_x <- 31 + (seq_len(28L) - 1) * cell_width + gap_index * .65
tile_y <- 15 + (7L - seq_len(7L)) * 4.6
palette <- grDevices::colorRamp(c("#3F6B86", "#F5F2EC", "#B65349"), space = "Lab")
tile_colour <- function(value) {
  rgb <- palette((value + 2) / 4) / 255
  grDevices::rgb(rgb[, 1], rgb[, 2], rgb[, 3])
}

draw <- function() {
  grid::grid.newpage()
  for (i in seq_len(7L)) {
    rows <- match(key(lineages$L1_working[i], genes$approved_symbol), key(tiles$group, tiles$gene))
    rect_mm(tile_x, tile_y[i], cell_width, 4.6, tile_colour(tiles$value[rows]), "white", .08)
  }
  rect_mm(28.3, tile_y + .12, 1.35, 4.36, lineages$hex)
  label_mm(lineages$group_display, 26.8, tile_y + 2.3, 6.6, just = "right", ink = "#30363C")
  for (i in seq_len(28L)) {
    name <- genes$approved_symbol[i]
    grob <- grid::textGrob(name, gp = grid::gpar(fontsize = 6.5, fontface = "italic"))
    length_mm <- grid::convertWidth(grid::grobWidth(grob), "mm", valueOnly = TRUE)
    label_mm(name, tile_x[i] + cell_width / 2, 14.35 - length_mm / 2, 6.5,
             rot = 90, italic = TRUE, ink = "#30363C")
  }
  index <- seq_len(256L)
  rect_mm(166, 18 + (index - 1) * 26 / 256, 2.2, 26 / 256 + .002,
          tile_colour(-2 + (index - .5) * 4 / 256))
  for (v in c(18, 31, 44)) line_mm(c(168.4, 169), rep(v, 2L), .12, "#30363C")
  label_mm(c("-2", "0", "2"), 171, c(18, 31, 44), 6.3, just = "left", ink = "#30363C")
  label_mm("Z-score", 166, 48.7, 6.3, just = "left", ink = "#30363C")
}
write_figure_pdf(args[4], 183, 52, draw)

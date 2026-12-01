#!/usr/bin/env Rscript
# Draw prepared RNA-CNV display matrices on a supplied chromosome axis.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: Rscript plot_rna_cnv_heatmap.R MATRICES.rds BINS.tsv CHROMOSOMES.tsv COHORT_COLOURS.tsv OUT.pdf",
       call. = FALSE)
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

bins <- read_figure_tsv(args[[2L]], c("display_column", "source_column", "key", "chr",
                                     "x_start_mm", "width_mm"))
chromosomes <- read_figure_tsv(args[[3L]], c("chr", "x_start_mm", "width_mm", "label_x_mm"))
palette <- read_figure_tsv(args[[4L]], c("cohort", "colour"))
display <- readRDS(args[[1L]])
fields <- c("patient_key", "sample_short", "cohort", "n_primary", "render_rows",
            "height_mm", "top_offset_mm", "bottom_offset_mm")
require_figure(is.list(display) && is.data.frame(display$blocks) &&
                 all(fields %in% names(display$blocks)) && is.list(display$patients),
               "Expected an RDS with patient blocks and prepared display matrices")
blocks <- display$blocks[fields]

plot_left <- 36
plot_width <- 140
plot_bottom <- 12
plot_top <- 154
limit <- .30
missing_colour <- "#D8DADD"
colour_ramp <- grDevices::colorRamp(c("#3F6B86", "#F5F2EC", "#B65349"), space = "Lab")
map_colour <- function(values) {
  out <- rep(missing_colour, length(values))
  observed <- is.finite(values)
  if (any(observed)) {
    span <- pmin(pmax((values[observed] + limit) / (2 * limit), 0), 1)
    rgb <- colour_ramp(span) / 255
    out[observed] <- grDevices::rgb(rgb[, 1], rgb[, 2], rgb[, 3])
  }
  out
}

is_id <- function(x) is.character(x) && all(!is.na(x) & nzchar(x))
require_figure(is_id(palette$cohort) && !anyDuplicated(palette$cohort) &&
                 valid_hex(palette$colour),
               "Expected one valid colour for each dataset source")
require_figure(nrow(blocks) > 0L && is_id(blocks$patient_key) &&
                 !anyDuplicated(blocks$patient_key) && is_id(blocks$sample_short) &&
                 is_id(blocks$cohort) && all(blocks$cohort %in% palette$cohort) &&
                 !anyDuplicated(names(display$patients)) &&
                 setequal(names(display$patients), blocks$patient_key),
               "The sample blocks, patient matrices and dataset colours must agree")
offset_fields <- c("height_mm", "top_offset_mm", "bottom_offset_mm")
require_figure(all(vapply(blocks[c(offset_fields, "n_primary", "render_rows")],
                          valid_number, logical(1))) &&
                 all(blocks$top_offset_mm >= 0) &&
                 all(blocks$bottom_offset_mm <= plot_top - plot_bottom + 1e-8) &&
                 all(blocks$height_mm > 0) &&
                 all(abs(blocks$bottom_offset_mm - blocks$top_offset_mm - blocks$height_mm) < 1e-8) &&
                 all(head(blocks$bottom_offset_mm, -1L) <= tail(blocks$top_offset_mm, -1L)) &&
                 all(blocks$render_rows >= 1 & blocks$render_rows == floor(blocks$render_rows)) &&
                 all(blocks$n_primary >= blocks$render_rows & blocks$n_primary == floor(blocks$n_primary)) &&
                 !anyDuplicated(rle(blocks$cohort)$values),
               "The sample block offsets, row counts and cohort order are inconsistent")

keep <- !is.na(bins$source_column)
require_figure(valid_number(bins$display_column) &&
                 all(bins$display_column == seq_len(nrow(bins))) &&
                 valid_number(bins$source_column[keep]) && any(keep) &&
                 all(sort(bins$source_column[keep]) == seq_len(sum(keep))) &&
                 is_id(bins$key[keep]) && !anyDuplicated(bins$key[keep]) && is_id(bins$chr) &&
                 valid_number(bins$x_start_mm) && valid_number(bins$width_mm) &&
                 all(bins$width_mm > 0) && abs(bins$x_start_mm[1L]) < 1e-8 &&
                 all(abs(bins$x_start_mm[-1L] - head(bins$x_start_mm + bins$width_mm, -1L)) < 1e-8) &&
                 abs(tail(bins$x_start_mm + bins$width_mm, 1L) - plot_width) < 1e-8,
               "The bin table must map every matrix column once on the 140 mm display axis")
require_figure(is_id(chromosomes$chr) && !anyDuplicated(chromosomes$chr) &&
                 identical(rle(bins$chr)$values, chromosomes$chr) &&
                 all(vapply(chromosomes[c("x_start_mm", "width_mm", "label_x_mm")],
                            valid_number, logical(1))),
               "The chromosome table must match the ordered bins")
for (i in seq_len(nrow(chromosomes))) {
  x <- chromosomes[i, ]
  subset <- bins[bins$chr == x$chr, ]
  require_figure(abs(x$x_start_mm - subset$x_start_mm[1L]) < 1e-8 &&
                   abs(x$width_mm - sum(subset$width_mm)) < 1e-8 &&
                   x$label_x_mm >= x$x_start_mm && x$label_x_mm <= x$x_start_mm + x$width_mm,
                 "Chromosome boundaries and labels must align with the bin axis")
}

layer_width <- ceiling(plot_width * 600 / 25.4)
pixel_bin <- findInterval((seq_len(layer_width) - .5) / layer_width * plot_width,
                          bins$x_start_mm)
require_figure(setequal(pixel_bin, seq_len(nrow(bins))), "At least one bin is too narrow to render")
source_keys <- bins$key[keep][order(bins$source_column[keep])]

make_raster <- function(block) {
  patient <- display$patients[[block$patient_key]]
  values <- patient$matrix
  require_figure(is.matrix(values) && is.numeric(values) && !any(is.infinite(values)) &&
                   identical(colnames(values), source_keys) &&
                   nrow(values) == block$render_rows &&
                   is.data.frame(patient$rows) && nrow(patient$rows) == nrow(values) &&
                   valid_number(patient$rows$n_cells) &&
                   all(patient$rows$n_cells > 0 & patient$rows$n_cells == floor(patient$rows$n_cells)) &&
                   sum(patient$rows$n_cells) == block$n_primary,
                 "A sample matrix or its displayed cell counts do not match the axis and block")
  expanded <- matrix(NA_real_, nrow(values), nrow(bins))
  expanded[, keep] <- values[, bins$source_column[keep], drop = FALSE]
  colours <- matrix(map_colour(as.vector(expanded)), nrow(values), nrow(bins))
  rows_pixels <- max(nrow(values), ceiling(block$height_mm * 600 / 25.4))
  capture <- ragg::agg_capture(width = layer_width, height = rows_pixels, units = "px",
                               res = 600, background = "white")
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  grid::grid.raster(as.raster(colours[, pixel_bin, drop = FALSE]),
                    width = grid::unit(1, "npc"), height = grid::unit(1, "npc"),
                    interpolate = FALSE)
  capture(native = TRUE)
}

layers <- lapply(seq_len(nrow(blocks)), function(i) make_raster(blocks[i, ]))
ink <- "#30363C"
draw <- function() {
  grid::grid.newpage()
  for (i in seq_len(nrow(blocks))) {
    block <- blocks[i, ]
    bottom <- plot_top - block$bottom_offset_mm
    centre <- bottom + block$height_mm / 2
    grid::grid.raster(layers[[i]], x = mm(plot_left + plot_width / 2), y = mm(centre),
                      width = mm(plot_width), height = mm(block$height_mm), interpolate = FALSE)
    rect_mm(9.5, bottom, 1.6, block$height_mm, palette$colour[match(block$cohort, palette$cohort)])
    label_mm(block$sample_short, 25.5, centre, 6.5, just = "right", ink = ink)
    label_mm(format(block$n_primary, big.mark = ",", trim = TRUE, scientific = FALSE),
             33.1, centre, 6.3, just = "right", ink = ink)
  }
  for (i in seq_len(nrow(chromosomes))) {
    chromosome <- chromosomes[i, ]
    x <- plot_left + chromosome$x_start_mm
    rect_mm(x, 155, chromosome$width_mm, 1.2, c("#E9E4DC", "#D7DFE3")[1L + (i %% 2L)])
    label_mm(sub("^chr", "", chromosome$chr), plot_left + chromosome$label_x_mm, 158.9,
             6.3, ink = ink)
    if (i > 1L) line_mm(rep(x, 2L), c(plot_bottom, plot_top), .15, "#FFFFFF")
  }
  label_mm("Cells", 33.1, 158.9, 6.3, just = "right", ink = ink)
  for (cohort in unique(blocks$cohort)) {
    subset <- blocks[blocks$cohort == cohort, ]
    centre <- plot_top - (min(subset$top_offset_mm) + max(subset$bottom_offset_mm)) / 2
    label_mm(cohort, 4.6, centre, 6.5, rot = 90, ink = ink)
  }
  index <- seq_len(256L)
  rect_mm(78 + (index - 1L) * 43 / 256, 5.8, 43 / 256 + .002, 2,
          map_colour(-limit + (index - .5) * 2 * limit / 256))
  ticks <- 78 + c(0, .5, 1) * 43
  for (x in ticks) line_mm(rep(x, 2L), c(5.6, 5.1), .12, ink)
  label_mm(c("-0.3", "0", "0.3"), ticks, 3.4, 6.3, ink = ink)
  label_mm("log2 RNA-CNV", 78, 10, 6.3, just = "left", ink = ink)
}

write_figure_pdf(args[[5L]], 183, 162, draw)

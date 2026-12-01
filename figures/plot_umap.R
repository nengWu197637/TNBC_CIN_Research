#!/usr/bin/env Rscript
# Draw supplied UMAP coordinates and display label anchors.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L || !args[1L] %in% c("lineage", "tnk")) {
  stop("Usage: Rscript plot_umap.R lineage|tnk COORDINATES.tsv.gz LABELS.tsv OUT.pdf", call. = FALSE)
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script), "plot_canvas_helpers.R"))

global <- args[1L] == "lineage"
if (global) {
  fields <- c("UMAP_1", "UMAP_2", "figure_L1_display", "display_colour", "render_rank")
  classes <- c("T_NK", "B_Plasma", "Myeloid", "Epithelial", "Fibroblast", "Endothelial", "Pericyte_SMC")
  label_fields <- c("display_label", "x_mm", "y_mm", "fontsize_pt")
  width <- 183
  height <- 172
  origin <- c(11.5, 11)
  lower <- c(-17.3, -15.6)
  span <- c(35.3, 35.3)
  scale <- 160 / 35.3
  axis <- c(21.9249291784703, 21.6515580736544, 33.7096317280453, 33.4362606232295)
  axis_offset <- c(3.2, 3.1)
  halo <- .18
  ink <- "#28241E"
  axis_ink <- "#4B443D"
  sigma <- .30
  depth <- .65
  tip <- 1.35
} else {
  fields <- c("plot_x", "plot_y", "old_child_cluster", "state_colour", "plot_draw_rank")
  classes <- as.character(0:12)
  label_fields <- c("display_label", "x_mm", "y_mm", "fontsize_pt", "cluster_id", "hex")
  width <- 183
  height <- 170
  origin <- c(8.7, 11)
  lower <- c(-11, -8)
  span <- c(18.4, 16.4)
  scale <- 9
  axis <- c(14.1, 17.3, 27.15, 30.35)
  axis_offset <- c(3, 3)
  halo <- .22
  ink <- "#24252A"
  axis_ink <- "#38424B"
  sigma <- .50
  depth <- .85
  tip <- 1.25
}
coordinate_table <- read_figure_tsv(args[2L], c("cell_id", fields), c("cell_id", fields[3L]))
labels <- read_figure_tsv(args[3L], label_fields, if (global) NULL else "cluster_id")
names(coordinate_table) <- c("id", "x", "y", "group", "colour", "rank")
require_figure(all(!is.na(coordinate_table$id) & nzchar(coordinate_table$id)) &&
                 !anyDuplicated(coordinate_table$id) &&
                 setequal(coordinate_table$group, classes) &&
                 valid_number(coordinate_table$rank) && !anyDuplicated(coordinate_table$rank) &&
                 valid_number(coordinate_table$x) && valid_number(coordinate_table$y) &&
                 valid_hex(coordinate_table$colour) &&
                 all(coordinate_table$x > lower[1L] & coordinate_table$x < lower[1L] + span[1L]) &&
                 all(coordinate_table$y > lower[2L] & coordinate_table$y < lower[2L] + span[2L]),
               "Missing or invalid UMAP coordinates, display classes, colours, or draw ranks")
require_figure(nrow(labels) == if (global) 11L else 13L, "Unexpected number of label anchors")
require_figure(all(!is.na(labels$display_label) & nzchar(labels$display_label)) &&
                 valid_number(labels$x_mm) && all(labels$x_mm > 0 & labels$x_mm < width) &&
                 valid_number(labels$y_mm) && all(labels$y_mm > 0 & labels$y_mm < height) &&
                 valid_number(labels$fontsize_pt) && all(labels$fontsize_pt > 0),
               "Invalid display labels or anchors outside the canvas")
if (!global) {
  require_figure(!anyDuplicated(labels$cluster_id) && setequal(labels$cluster_id, classes),
                 "Expected the 13 archived T/NK state labels")
}
colours_by_class <- lapply(classes, function(group) unique(coordinate_table$colour[coordinate_table$group == group]))
require_figure(all(lengths(colours_by_class) == 1L), "Each displayed class must use one colour")
if (!global) {
  require_figure(identical(unlist(colours_by_class), labels$hex[match(classes, labels$cluster_id)]),
                 "T/NK state colours cannot differ between the coordinates and label map")
}
if (!requireNamespace("png", quietly = TRUE) || !requireNamespace("ragg", quietly = TRUE)) {
  stop("Rendering the archived clouds requires the png and ragg R packages", call. = FALSE)
}
x_mm <- origin[1L] + (coordinate_table$x - lower[1L]) * scale
y_mm <- origin[2L] + (coordinate_table$y - lower[2L]) * scale
draw_order <- order(coordinate_table$rank)

# Each real cell contributes one Gaussian brush. The common mapping creates a
# decorative cloud layer. The faint point trace uses the unchanged coordinates.
draw_cloud <- function() {
  dpi <- 300
  pixels_per_mm <- dpi / 25.4
  nx <- round(width * pixels_per_mm)
  ny <- round(height * pixels_per_mm)
  padded_x <- stats::nextn(nx)
  padded_y <- stats::nextn(ny)
  wrap_distance <- function(n) {
    offsets <- seq_len(n) - 1L
    pmin(offsets, n - offsets)
  }
  sigma_px <- sigma * pixels_per_mm
  support <- 2.8 * sigma_px
  dist2 <- outer(wrap_distance(padded_y)^2, wrap_distance(padded_x)^2, "+")
  kernel <- exp(-.5 * dist2 / sigma_px^2)
  kernel[dist2 > support^2] <- 0
  shifted_kernel <- stats::fft(kernel)
  rm(kernel, dist2)

  px <- as.integer(round(x_mm * pixels_per_mm)) + 1L
  py <- as.integer(round((height - y_mm) * pixels_per_mm)) + 1L
  require_figure(all(px > support + 1 & px < nx - support - 1 & py > support + 1 & py < ny - support - 1),
                 "Coordinates are too close to the canvas edge for this panel")
  index <- py + (px - 1L) * padded_y
  total <- matrix(0, ny, nx)
  red <- green <- blue <- total
  for (i in seq_along(classes)) {
    positions <- index[coordinate_table$group == classes[i]]
    impulse <- matrix(tabulate(positions, nbins = padded_x * padded_y), padded_y, padded_x)
    smoothed <- Re(stats::fft(stats::fft(impulse) * shifted_kernel, inverse = TRUE)) / (padded_x * padded_y)
    field <- pmax(smoothed[seq_len(ny), seq_len(nx)], 0) * depth
    colour <- grDevices::col2rgb(colours_by_class[[i]]) / 255
    total <- total + field
    red <- red + field * colour[1L]
    green <- green + field * colour[2L]
    blue <- blue + field * colour[3L]
    rm(impulse, smoothed, field)
  }

  # This seed controls pixel texture only.
  set.seed(170613)
  grain <- matrix(runif(nx * ny, min = .75, max = 1), ny, nx)
  opacity <- (1 - exp(-total))^5 * (1 - .035) * grain
  denom <- pmax(total, 1e-30)
  cloud <- array(1, c(ny, nx, 3L))
  cloud[, , 1L] <- (1 - opacity) + opacity * red / denom
  cloud[, , 2L] <- (1 - opacity) + opacity * green / denom
  cloud[, , 3L] <- (1 - opacity) + opacity * blue / denom
  cloud[cloud < 0] <- 0
  cloud[cloud > 1] <- 1

  tmp <- tempfile(fileext = ".png")
  on.exit(unlink(tmp), add = TRUE)
  ragg::agg_png(tmp, width = width, height = height, units = "mm", res = dpi, background = "white")
  tryCatch({
    grid::grid.newpage()
    grid::grid.raster(cloud, interpolate = FALSE)
    grid::grid.points(mm(x_mm[draw_order]), mm(y_mm[draw_order]), pch = 16, size = mm(.10),
                      gp = grid::gpar(col = grDevices::adjustcolor(coordinate_table$colour[draw_order], alpha.f = .15)))
  }, finally = invisible(grDevices::dev.off()))
  png::readPNG(tmp)
}

cloud <- draw_cloud()
draw <- function() {
  grid::grid.newpage()
  grid::grid.raster(cloud, interpolate = TRUE)
  for (angle in seq(0, 2 * pi, length.out = 17L)[-17L]) {
    label_mm(labels$display_label, labels$x_mm + halo * cos(angle), labels$y_mm + halo * sin(angle),
             labels$fontsize_pt, bold = TRUE, ink = "white")
  }
  label_mm(labels$display_label, labels$x_mm, labels$y_mm, labels$fontsize_pt, bold = TRUE, ink = ink)
  gp <- grid::gpar(col = axis_ink, fill = axis_ink, lwd = .40 * 96 / 25.4, lineend = "round")
  arrow <- grid::arrow(angle = 22, length = mm(tip), type = "closed")
  grid::grid.lines(mm(axis[c(1L, 3L)]), mm(rep(axis[2L], 2L)), gp = gp, arrow = arrow)
  grid::grid.lines(mm(rep(axis[1L], 2L)), mm(axis[c(2L, 4L)]), gp = gp, arrow = arrow)
  label_mm("UMAP 1", mean(axis[c(1L, 3L)]), axis[2L] - axis_offset[1L], 7.5, bold = TRUE, ink = ink)
  label_mm("UMAP 2", axis[1L] - axis_offset[2L], mean(axis[c(2L, 4L)]), 7.5, rot = 90, bold = TRUE, ink = ink)
}
write_figure_pdf(args[4L], width, height, draw)

#!/usr/bin/env Rscript
plot_script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(dirname(plot_script), "plot_table_helpers.R"))
args <- plot_args(c("POINTS.tsv", "DENSITIES.tsv", "BOXES.tsv", "TESTS.tsv", "OUTPUT.pdf"))

genes <- c("CHKA", "YBX1")
groups <- c("Low", "High")
point_values <- c("value", "x_mm")
density_values <- c("value", "half_width_mm", "centre_x_mm")
hinges <- c("low", "q1", "median", "q3", "high")
test_values <- c("n", "nHigh", "nLow", "p")
points <- read_plot_tsv(args[[1L]], c("gene", "patient_key", "group", point_values), point_values)
densities <- read_plot_tsv(args[[2L]], c("gene", "group", density_values), density_values)
boxes <- read_plot_tsv(args[[3L]], c("gene", "group", "n", "x_mm", hinges), c("n", "x_mm", hinges))
stats <- read_plot_tsv(args[[4L]], c("gene", "model", test_values), test_values)
# This release displays only the two axis component genes.
points <- points[points$gene %in% genes, , drop = FALSE]
densities <- densities[densities$gene %in% genes, , drop = FALSE]
boxes <- boxes[boxes$gene %in% genes, , drop = FALSE]
stats <- stats[stats$gene %in% genes, , drop = FALSE]
check_p(stats$p)
check_groups(points, "gene", genes, stats)
stopifnot(all(stats$model == "Baseline"), nrow(boxes) == length(genes) * 2L,
          !anyDuplicated(boxes[c("gene", "group")]), setequal(boxes$group, groups),
          setequal(densities$group, groups), all(densities$half_width_mm >= 0))

parts <- list()
for (gene in genes) {
  for (group in groups) {
    pts <- points[points$gene == gene & points$group == group, , drop = FALSE]
    den <- densities[densities$gene == gene & densities$group == group, , drop = FALSE]
    box <- boxes[boxes$gene == gene & boxes$group == group, , drop = FALSE]
    den <- den[order(den$value), , drop = FALSE]
    stopifnot(nrow(den) >= 2L, all(diff(den$value) > 0), nrow(box) == 1L,
              all(abs(den$centre_x_mm - box$x_mm) <= 1e-10), box$n == nrow(pts),
              max(abs(grDevices::boxplot.stats(pts$value)$stats - unlist(box[hinges]))) <= 1e-10)
    parts[[paste(gene, group)]] <- list(points = pts, density = den, box = box)
  }
}

width <- 101
height <- 70
xlim <- range(c(points$x_mm, densities$centre_x_mm + densities$half_width_mm,
                densities$centre_x_mm - densities$half_width_mm)) + c(-5, 5)
xpos <- function(x) scale_to(x, xlim, c(13, width - 3))
y_range <- range(c(-3, 4, points$value, densities$value))
ypos <- function(y) scale_to(y, y_range, c(13, height - 14))
line_col <- c(Low = "#496E80", High = "#A96958")
fill_col <- c(Low = "#D9E5EB", High = "#F0DDD3")
draw_pdf(args[[5L]], width, height, function() {
  left <- 13
  right <- width - 3
  bottom <- 13
  line_mm(left, ypos(0), right, ypos(0), "#E2E7E9", .45)
  line_mm(left, bottom, left, ypos(y_range[2L]))
  line_mm(left, bottom, right, bottom)
  ticks <- pretty(y_range, n = 7L)
  ticks <- ticks[ticks >= y_range[1L] & ticks <= y_range[2L]]
  line_mm(left - .8, ypos(ticks), left, ypos(ticks), lwd = .6)
  text_mm(ticks, left - 1.75, ypos(ticks), 7.3, "right")
  text_mm("RNA expression", 3.75, mean(c(bottom, ypos(y_range[2L]))), 8.4, rotation = 90)
  for (gene in genes) {
    centres <- numeric(length(groups))
    for (i in seq_along(groups)) {
      group <- groups[i]
      part <- parts[[paste(gene, group)]]
      den <- part$density
      centre <- part$box$x_mm
      centres[i] <- xpos(centre)
      polygon_x <- xpos(c(centre - den$half_width_mm, rev(centre + den$half_width_mm)))
      polygon_y <- ypos(c(den$value, rev(den$value)))
      grid.polygon(mm(polygon_x), mm(polygon_y),
                   gp = gpar(fill = fill_col[group], col = line_col[group], lwd = .7))
      points_mm(xpos(part$points$x_mm), ypos(part$points$value),
                grDevices::adjustcolor(line_col[group], alpha.f = .53), .31)
      draw_box(centres[i], ypos(unlist(part$box[hinges])), 2.1, line_col[group], "#FFFFFFDE")
      text_mm(paste0("CIN-", tolower(group)), centres[i], bottom - 3.4, 7.3, col = line_col[group])
    }
    p <- stats$p[match(gene, stats$gene)]
    if (p > 0 && p < .001) {
      scientific <- strsplit(formatC(p, digits = 1L, format = "e"), "e", fixed = TRUE)[[1L]]
      coefficient <- as.numeric(scientific[1L])
      exponent <- as.integer(scientific[2L])
      p_label <- bquote(P == .(coefficient) %*% 10^.(exponent))
    } else {
      p_label <- sprintf("P = %s", format(p, digits = 3))
    }
    draw_bracket(centres, height - 10.9, p_label)
    line_mm(min(centres) - 3, 6.7, max(centres) + 3, 6.7, "#A9B1B7", .5)
    text_mm(gene, mean(centres), 3.1, 8.4)
  }
})

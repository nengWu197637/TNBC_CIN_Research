#!/usr/bin/env Rscript
plot_script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(dirname(plot_script), "plot_table_helpers.R"))
args <- plot_args(c("POINTS.tsv", "BOXES.tsv", "TESTS.tsv", "OUTPUT.pdf"))

labels <- c(
  TNK_c4_Cytotoxic_CD8 = "Cytotoxic\nCD8 T",
  TNK_c3_NK_rich = "NK-rich\nT/NK",
  MY_c3_FCN1_Monocyte = "FCN1\nMono",
  MY_c0_FOLR2_SELENOP_Mac = "FOLR2/SELENOP\nMac"
)
targets <- names(labels)
groups <- c("Low", "High")
point_values <- c("display_z", "display_x_mm")
box_values <- c("lower_whisker", "lower_hinge", "median", "upper_hinge", "upper_whisker")
test_values <- c("n", "nHigh", "nLow", "P")
points <- read_plot_tsv(args[[1L]], c("method", "denominator", "target", "patient_key",
                                      "group", point_values), point_values)
boxes <- read_plot_tsv(args[[2L]], c("target", "group", "n", box_values), c("n", box_values))
stats <- read_plot_tsv(args[[3L]], c("method", "denominator", "target", "status", test_values), test_values)

check_p(stats$P)
check_groups(points, "target", targets, stats)
stopifnot(all(points$method == "dtangle"), all(stats$method == "dtangle"),
          all(points$denominator == "full37"), all(stats$denominator == "full37"),
          all(stats$status == "ESTIMABLE_CONDITIONAL_REFERENCE_HC3"), nrow(boxes) == length(targets) * 2L,
          !anyDuplicated(boxes[c("target", "group")]), setequal(boxes$group, groups))
centres <- setNames(seq(40.875, 160.125, length.out = length(targets)), targets)
parts <- list()
for (target in targets) {
  for (group in groups) {
    pts <- points[points$target == target & points$group == group, , drop = FALSE]
    box <- boxes[boxes$target == target & boxes$group == group, , drop = FALSE]
    centre <- centres[[target]] + if (group == "Low") -8 else 8
    stopifnot(nrow(box) == 1L, box$n == nrow(pts),
              max(abs(grDevices::boxplot.stats(pts$display_z)$stats - unlist(box[box_values]))) <= 1e-10,
              all(abs(pts$display_x_mm - centre) <= 5.4))
    parts[[paste(target, group)]] <- list(points = pts, box = box, centre = centre)
  }
}

width <- 132
height <- 73
left <- 18
right <- width - 2
bottom <- 20
xpos <- function(x) scale_to(x, c(21, 180), c(left, right))
y_range <- range(c(-2.8, 4.65, points$display_z))
ypos <- function(y) scale_to(y, y_range, c(bottom, height - 15))
draw_pdf(args[[4L]], width, height, function() {
  line_mm(left, ypos(0), right, ypos(0), "#DEE3E6", .6, 2)
  line_mm(left, bottom, left, ypos(y_range[2L]))
  line_mm(left, bottom, right, bottom)
  ticks <- pretty(y_range, n = 8L)
  ticks <- ticks[ticks >= y_range[1L] & ticks <= y_range[2L]]
  line_mm(left - .8, ypos(ticks), left, ypos(ticks), lwd = .6)
  text_mm(ticks, left - 1.7, ypos(ticks), 7.3, "right")
  text_mm("Relative reference weight", 9.2, mean(c(bottom, ypos(y_range[2L]))), 8.5, rotation = 90)

  for (target in targets) {
    x <- numeric(length(groups))
    for (i in seq_along(groups)) {
      group <- groups[i]
      part <- parts[[paste(target, group)]]
      x[i] <- xpos(part$centre)
      colour <- group_col[group]
      y_box <- ypos(unlist(part$box[box_values]))
      box_width <- diff(c(left, right)) * 10.8 / 159
      draw_box(x[i], y_box, box_width, colour, grDevices::adjustcolor(colour, alpha.f = .17), ink)
      points_mm(xpos(part$points$display_x_mm), ypos(part$points$display_z),
                grDevices::adjustcolor(colour, alpha.f = .48), .28)
      line_mm(x[i] - box_width / 2, y_box[3L], x[i] + box_width / 2, y_box[3L], ink, .85)
      text_mm(group, x[i], bottom - 4.4, 8.0)
    }
    p <- stats$P[match(target, stats$target)]
    p_label <- if (p >= .001) format(round(p, 4), nsmall = 2) else formatC(p, digits = 2, format = "e")
    draw_bracket(x, height - 12, paste0("P = ", p_label))
    line_mm(xpos(centres[[target]] - 17), 11.8, xpos(centres[[target]] + 17), 11.8, "#89959D", .5)
    text_mm(labels[[target]], mean(x), 6.2, 7.9)
  }
})
